"""Derive study-balanced cell-type defaults and test transfer with the Studio scorer."""

import argparse
from collections import Counter, defaultdict
import csv
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np
from scipy import sparse
from scipy.io import mmwrite
from sklearn.metrics import average_precision_score

TISSUE = Path(__file__).resolve().parents[1] / "tissue_validation"
sys.path.insert(0, str(TISSUE))
from compare_tissue_scores import compare
from evaluate_tissue_recovery import write

MIN_POS = 20
MIN_NEG = 40
MARKER_POOL = 150
SIGNATURE_SIZE = 30
EVAL_CELLS = 2048
# Eliminate mitochondrial and cytosolic ribosomal housekeeping genes without excluding
# cell-type markers with coincident prefixes (e.g. MT1X or RPS6KA1).
HOUSEKEEPING = re.compile(r"^(MT-|RPL(?:\d+[AL]?|P\d+)$|RPS\d+[A-Z]?$)", re.I)


@dataclass
class Dataset:
    path: Path
    species: str
    study: str
    tissue: str
    genes: list
    ids: list
    labels: np.ndarray
    transform: str

    @classmethod
    def read(cls, path):
        meta = json.loads((path / "manifest.json").read_text())
        genes = (path / "genes.txt").read_text().splitlines()
        with (path / "cells.tsv").open(newline="") as f:
            cells = list(csv.DictReader(f, delimiter="\t"))
        ids = [r["cell_id"] for r in cells]
        labels = np.array([r["cell_type"] for r in cells])
        transform = (
            meta.get("expression")
            or meta.get("expression_transform")
            or meta.get("transform")
        )
        if (
            not genes
            or not cells
            or len(genes) != len(set(genes))
            or len(ids) != len(set(ids))
            or not all(ids)
            or not all(genes)
            or transform not in ("counts", "log_normalized")
            or meta["species"] not in ("Human", "Mouse")
        ):
            raise ValueError(f"Invalid identifiers, species or input scale in {path}")
        return cls(
            path,
            meta["species"],
            meta["study"],
            meta["tissue"],
            genes,
            ids,
            labels,
            transform,
        )

    def matrix(self, subset=None):
        x = sparse.load_npz(self.path / "matrix.npz").tocsr()
        if x.shape != (len(self.ids), len(self.genes)):
            raise ValueError(f"Matrix and metadata dimensions differ in {self.path}")
        if subset is not None:
            x = x[subset]
        x = x.astype(np.float64, copy=False)
        x.sum_duplicates()
        x.eliminate_zeros()
        if not np.isfinite(x.data).all() or (x.data < 0).any():
            raise ValueError(f"Expected nonnegative finite expression in {self.path}")
        if self.transform == "counts":
            sizes = np.asarray(x.sum(axis=1)).ravel()
            x = x.multiply((1e4 / np.maximum(sizes, 1))[:, None]).tocsr()
            np.log1p(x.data, out=x.data)
        return x

    def sample(self):
        # Natural prevalence, independent of cell type and original row order.
        return sorted(
            sorted(
                range(len(self.ids)),
                key=lambda i: (sha256(self.ids[i].encode()).digest(), self.ids[i]),
            )[:EVAL_CELLS]
        )


def markers(dataset):
    x = dataset.matrix()
    n = x.shape[0]
    total = np.asarray(x.sum(axis=0)).ravel()
    square = x.copy()
    np.square(square.data, out=square.data)
    variance = np.maximum(
        np.asarray(square.sum(axis=0)).ravel() / n - (total / n) ** 2, 0
    )
    del square
    sd = np.sqrt(variance)
    if not np.any(sd > 0):
        return {}
    floor = 0.25 * np.quantile(sd[sd > 0], 0.9)
    groups = {}
    for cell_type, count in Counter(dataset.labels).items():
        if count >= MIN_POS:
            pop = x[dataset.labels == cell_type]
            groups[cell_type] = (
                count,
                np.asarray(pop.sum(axis=0)).ravel() / count,
                np.asarray(pop.getnnz(axis=0)).ravel() / count,
            )
    result = {}
    keep = np.array([not HOUSEKEEPING.match(g) for g in dataset.genes])
    for cell_type, (count, mean, detected) in groups.items():
        if cell_type == "OTHER" or n - count < MIN_NEG:
            continue
        rest = (total - mean * count) / (n - count)
        contrast = (mean - rest) / (sd + floor)
        # Reduce the weight of markers also abundant in another annotated lineage.
        others = [v[1] for k, v in groups.items() if k != cell_type]
        rival = np.maximum.reduce(others) if others else rest
        specificity = np.clip((mean - rival) / (np.abs(mean - rest) + floor), 0, 1)
        effect = contrast * np.sqrt(detected) * (0.25 + 0.75 * specificity)
        ids = np.flatnonzero(keep & (sd > 0) & (detected >= 0.10) & (effect > 0))
        ordered = sorted(ids, key=lambda i: (-effect[i], dataset.genes[i]))[
            :MARKER_POOL
        ]
        result[cell_type] = [dataset.genes[i] for i in ordered]
    return result


def study_evidence(lists):
    # Each study votes once even when it contributes multiple tissues or batches.
    scores = Counter()
    for genes in lists:
        for rank, gene in enumerate(genes, start=1):
            scores[gene] += 1 / np.sqrt(rank)
    return {g: v / len(lists) for g, v in scores.items()}


def consensus(evidence):
    if not evidence:
        return []
    support, strength = Counter(), Counter()
    for by_gene in evidence.values():
        support.update(by_gene.keys())
        strength.update(by_gene)
    required = max(1 if len(evidence) == 1 else 2, ceil(0.6 * len(evidence)))
    passed = [g for g in support if support[g] >= required]
    passed.sort(key=lambda g: (-strength[g] / len(evidence), -support[g], g))
    return passed[:SIGNATURE_SIZE]


def original_catalog(path):
    result = {}
    for species, cell_type, _, genes in csv.reader(
        path.read_text().splitlines(), delimiter="\t"
    ):
        result[("Human" if species == "Hs" else "Mouse", cell_type)] = genes.split(",")
    return result


def native_symbols(genes, dataset):
    if dataset.species != "Mouse":
        return genes
    casing = defaultdict(list)
    for g in dataset.genes:
        casing[g.upper()].append(g)
    return [casing[g][0] if len(casing[g]) == 1 else g for g in genes]


def write_matrix(dataset, rows, folder, *, reference_csc=False):
    folder.mkdir()
    x = dataset.matrix(rows)
    mmwrite(str(folder / "matrix.mtx"), x.T.tocoo(), precision=17, symmetry="general")
    if reference_csc:
        # R's text reader can round an otherwise round-trippable decimal by one
        # ULP. Sparse Z-score ties make that observable in the released scorer.
        # CSR cells x genes has the same arrays as CSC genes x cells.
        x.sort_indices()
        dimensions = (x.shape[1], x.shape[0], x.nnz)
        if max(dimensions) > np.iinfo(np.int32).max:
            raise ValueError("Sparse input exceeds R's dgCMatrix index capacity")
        with (folder / "expression.csc").open("wb") as stream:
            np.asarray(dimensions, dtype="<i4").tofile(stream)
            x.indptr.astype("<i4", copy=False).tofile(stream)
            x.indices.astype("<i4", copy=False).tofile(stream)
            x.data.astype("<f8", copy=False).tofile(stream)
    (folder / "features.tsv").write_text(
        "".join(f"{i}\t{g}\tGene Expression\n" for i, g in enumerate(dataset.genes))
    )
    (folder / "barcodes.tsv").write_text("".join(dataset.ids[i] + "\n" for i in rows))


def held_out(dataset, evidence, baselines, binary, release, output):
    rows = dataset.sample()
    truth = dataset.labels[rows]
    counts = Counter(truth)
    sets, training, candidates = {}, {}, {}
    for (species, cell_type), studies in sorted(evidence.items()):
        if (
            species != dataset.species
            or dataset.study not in studies
            or len(studies) < 2
        ):
            continue
        other = {s: genes for s, genes in studies.items() if s != dataset.study}
        genes = consensus(other)
        if counts[cell_type] < MIN_POS or len(rows) - counts[cell_type] < MIN_NEG:
            continue
        training[cell_type] = sorted(other)
        candidates[cell_type] = genes
        if len(genes) >= 5:
            sets["Candidate / " + cell_type] = genes
        if (species, cell_type) in baselines:
            sets["Atlas / " + cell_type] = native_symbols(
                baselines[species, cell_type], dataset
            )
    result = []
    if not candidates:
        return result, None
    if not sets:
        # A nonempty comparator is needed by the scorer even if every proposed
        # set failed. Its (unused) score never enters the resulting AP table.
        sets["Unscored control"] = [dataset.genes[0]]
    folder = output / "folds" / dataset.path.name
    folder.mkdir(parents=True)
    gmt = folder / "heldout-signatures.gmt"
    with gmt.open("w") as f:
        for name, genes in sets.items():
            f.write("\t".join([name, "Held-out study comparison", *genes]) + "\n")
    with tempfile.TemporaryDirectory() as scratch:
        matrix = Path(scratch) / "expression"
        write_matrix(dataset, rows, matrix, reference_csc=bool(release))
        scores = folder / "studio.csv"
        subprocess.run(
            [binary, "--score", matrix, gmt, scores],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        parity = None
        if release:
            reference = folder / "reference.csv"
            with (folder / "r.log").open("w") as log:
                subprocess.run(
                    [
                        "Rscript",
                        TISSUE / "reference_tissue_scores.R",
                        release,
                        matrix,
                        gmt,
                        reference,
                        "reference-csc",
                    ],
                    check=True,
                    stdout=log,
                    stderr=log,
                )
            checked = compare(reference, scores)
            parity = {
                k: checked[k]
                for k in (
                    "cells",
                    "signatures",
                    "values",
                    "finite",
                    "undefined",
                    "different",
                    "max_abs_error",
                    "pass",
                )
            }
            (folder / "r-parity.json").write_text(json.dumps(parity, indent=2) + "\n")
            if not parity["pass"]:
                raise ValueError(f"Score mismatch with R in {folder}")
    with scores.open(newline="") as f:
        table = list(csv.DictReader(f))
    if [row["cell_id"] for row in table] != [dataset.ids[i] for i in rows]:
        raise ValueError(f"Score barcode order mismatch in {folder}")
    for cell_type, genes in candidates.items():
        y = truth == cell_type
        prevalence = y.mean()

        def ap(name):
            if name not in sets:
                return prevalence
            values = np.array([float(row[name]) for row in table])
            # A constant or undefined axis has the no-skill AP for this evaluation.
            return (
                average_precision_score(y, values)
                if np.all(np.isfinite(values))
                else prevalence
            )

        result.append(
            dict(
                species=dataset.species,
                cell_type=cell_type,
                dataset=dataset.path.name,
                study=dataset.study,
                tissue=dataset.tissue,
                cells=len(rows),
                positive=int(y.sum()),
                prevalence=prevalence,
                candidate_ap=ap("Candidate / " + cell_type),
                baseline_ap=ap("Atlas / " + cell_type),
                comparator="panglaodb"
                if (dataset.species, cell_type) in baselines
                else "prevalence",
                genes=len(genes),
                candidate_available=len(genes) >= 5,
                trained_on=",".join(training[cell_type]),
            )
        )
    return result, parity


def run(inputs, out, atlas, binary, release, jobs):
    datasets = [
        Dataset.read(path.parent) for path in sorted(inputs.glob("*/manifest.json"))
    ]
    if not datasets:
        raise ValueError("No converted study manifests found")
    out.mkdir(parents=True, exist_ok=False)
    per_dataset = out / "markers"
    per_dataset.mkdir()
    records = defaultdict(lambda: defaultdict(list))
    observed = defaultdict(set)
    for d in datasets:
        for label in set(d.labels) - {"OTHER"}:
            observed[d.species, label].add(d.study)
        ranked = markers(d)
        (per_dataset / (d.path.name + ".json")).write_text(
            json.dumps(ranked, indent=1) + "\n"
        )
        for cell_type, genes in ranked.items():
            records[d.species, cell_type][d.study].append(genes)
    evidence = {
        k: {s: study_evidence(lists) for s, lists in by_study.items()}
        for k, by_study in records.items()
    }
    baselines = original_catalog(atlas)
    metrics, parity = [], {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [
            (d, pool.submit(held_out, d, evidence, baselines, binary, release, out))
            for d in datasets
        ]
        for d, future in futures:
            measured, checked = future.result()
            metrics.extend(measured)
            if checked:
                parity[d.path.name] = checked
    if not metrics:
        raise ValueError("No cross-study measurements met the minimum cell counts")
    write(out / "heldout-performance.tsv", metrics)
    performance = defaultdict(lambda: defaultdict(list))
    for row in metrics:
        performance[row["species"], row["cell_type"]][row["study"]].append(row)
    bank, decisions = [], []
    with (out / "candidates.gmt").open("w") as gmt:
        for key in sorted(set(baselines) | set(observed) | set(evidence)):
            species, name = key
            studies = evidence.get(key, {})
            genes = consensus(studies)
            by_study = performance[key]
            vals = np.array(
                [
                    [
                        np.mean([r[col] for r in v])
                        for col in ("candidate_ap", "baseline_ap", "prevalence")
                    ]
                    for v in by_study.values()
                ]
            )
            reasons = []
            if not observed[key]:
                reasons.append("no matching annotated cells in this collection")
            elif len(observed[key]) == 1:
                reasons.append("observed in one study only")
            if any(
                not row["candidate_available"]
                for group in by_study.values()
                for row in group
            ):
                reasons.append("an eligible fold had fewer than five training markers")
            if len(genes) < 5:
                reasons.append("fewer than five recurrent markers")
            if len(by_study) < 2:
                reasons.append("fewer than two evaluable held-out studies")
            median_ap = median_atlas = median_delta = worst_delta = None
            if len(vals):
                ap, base, prev = vals.T
                delta = ap - base
                median_ap, median_atlas, median_delta, worst_delta = map(
                    float,
                    (np.median(ap), np.median(base), np.median(delta), np.min(delta)),
                )
                if median_ap < 0.65:
                    reasons.append("median AP below 0.65")
                if median_delta < 0.02:
                    reasons.append("median AP gain below 0.02")
                if worst_delta < -0.10:
                    reasons.append("study AP loss exceeds 0.10")
                if (delta >= 0).mean() < 0.60:
                    reasons.append("under 60% of studies match or improve")
                if np.any(ap - prev < 0.10):
                    reasons.append("study AP gain over prevalence below 0.10")
            study_names = ",".join(sorted(studies))
            if not reasons:
                bank.append(
                    dict(
                        species=species,
                        cell_type=name,
                        studies=study_names,
                        comparator="panglaodb" if key in baselines else "prevalence",
                        genes=",".join(genes),
                        evaluated_studies=len(vals),
                        median_ap=median_ap,
                        median_baseline_ap=median_atlas,
                        worst_paired_gain=worst_delta,
                    )
                )
            if len(studies) >= 2 and genes:
                gmt.write(
                    "\t".join([species + " · " + name, study_names, *genes]) + "\n"
                )
            decisions.append(
                dict(
                    species=species,
                    cell_type=name,
                    studies=study_names,
                    comparator="panglaodb" if key in baselines else "prevalence",
                    observed_studies=len(observed[key]),
                    evaluated=len(vals),
                    evaluated_tissues=",".join(
                        sorted({r["tissue"] for v in by_study.values() for r in v})
                    ),
                    markers=len(genes),
                    median_ap=median_ap,
                    median_baseline_ap=median_atlas,
                    median_paired_gain=median_delta,
                    worst_paired_gain=worst_delta,
                    promoted=not reasons,
                    reason=" / ".join(reasons),
                )
            )
    write(out / "decisions.tsv", decisions)
    write(
        out / "consensus.tsv",
        bank,
        [
            "species",
            "cell_type",
            "studies",
            "genes",
            "evaluated_studies",
            "median_ap",
            "median_baseline_ap",
            "worst_paired_gain",
            "comparator",
        ],
    )
    summary = dict(
        datasets=len(datasets),
        studies=len({d.study for d in datasets}),
        study_species_pairs=len({(d.species, d.study) for d in datasets}),
        input_cells=sum(len(d.ids) for d in datasets),
        dataset_metadata=[
            dict(
                dataset=d.path.name,
                study=d.study,
                species=d.species,
                tissue=d.tissue,
                cells=len(d.ids),
                genes=len(d.genes),
                expression=d.transform,
            )
            for d in datasets
        ],
        trained_types=len(evidence),
        observed_types=sum(bool(v) for v in observed.values()),
        replicated_types=sum(len(v) >= 2 for v in evidence.values()),
        assessed_types=len({(r["species"], r["cell_type"]) for r in metrics}),
        promoted=len(bank),
        equal_study_weight=True,
        validation_sample_cap=EVAL_CELLS,
        r_values=sum(d["values"] for d in parity.values()),
        r_parity=parity,
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(
        json.dumps(
            {
                k: v
                for k, v in summary.items()
                if k not in ("dataset_metadata", "r_parity")
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("studio", type=Path)
    cli.add_argument(
        "--atlas",
        type=Path,
        default=TISSUE.parents[1] / "crates/seqtometry-studio/assets/panglao.tsv",
    )
    cli.add_argument("--r-source", type=Path)
    cli.add_argument("--jobs", type=int, default=2)
    args = cli.parse_args()
    run(
        args.inputs.resolve(),
        args.output.resolve(),
        args.atlas.resolve(),
        args.studio.resolve(),
        args.r_source.resolve() if args.r_source else None,
        max(1, args.jobs),
    )
