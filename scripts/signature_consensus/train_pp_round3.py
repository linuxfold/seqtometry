"""Fit and test the prespecified PP recipes within independent training studies."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from sklearn.metrics import average_precision_score

from build import (
    Dataset,
    HOUSEKEEPING,
    consensus,
    markers,
    original_catalog,
    study_evidence,
    write_matrix,
)
from audit_external import table, write_rows
from evaluate_pp_transfer import ORIGINAL_STUDIES, TYPE, eligible, score


HERE = Path(__file__).resolve().parent
ASSETS = HERE.parents[1] / "crates/seqtometry-studio/assets"
ENDOCRINE = ("Alpha cells", "Beta cells", "Delta cells")
RESERVED = {"wang", "tritschler", "tosti", "vangurp", "marquina", "grun", "lawlor"}


def digest(path):
    hasher = sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            hasher.update(block)
    return hasher.hexdigest()


def check_training(d):
    slug = d.study.lower().replace("-", "").replace("_", "")
    if d.species != "Human" or any(name in slug for name in RESERVED):
        raise ValueError(f"Expected an independent human training study, got {d.study}")
    pos = np.sum(d.labels == TYPE)
    if pos < 20 or len(d.ids) - pos < 40:
        raise ValueError(f"Insufficient PP or control cells in {d.study}")


def specific_markers(d):
    """Accumulate sparse gene moments by block to bound temporary memory."""
    x = d.matrix()
    p = len(d.genes)
    groups = ["all", TYPE, *ENDOCRINE]
    totals = {g: np.zeros(p) for g in groups}
    detected = {g: np.zeros(p) for g in groups}
    counts = Counter()
    squared = np.zeros(p)
    for start in range(0, len(d.ids), 1024):
        block = x[start : start + 1024]
        labels = d.labels[start : start + 1024]
        squared += np.asarray(block.power(2).sum(axis=0)).ravel()
        for group in groups:
            cells = block if group == "all" else block[labels == group]
            counts[group] += cells.shape[0]
            totals[group] += np.asarray(cells.sum(axis=0)).ravel()
            detected[group] += cells.getnnz(axis=0)
    n, pos = counts["all"], counts[TYPE]
    mean = totals[TYPE] / pos
    det = detected[TYPE] / pos
    sd = np.sqrt(np.maximum(0, squared / n - (totals["all"] / n) ** 2))
    if not np.any(sd > 0):
        raise ValueError(f"No variable genes in {d.study}")
    floor = 0.25 * np.quantile(sd[sd > 0], 0.90)
    mean_rest = (totals["all"] - totals[TYPE]) / (n - pos)
    det_rest = (detected["all"] - detected[TYPE]) / (n - pos)
    rivals = [g for g in ENDOCRINE if counts[g] >= 5]
    max_mean = np.maximum.reduce([mean_rest, *[totals[g] / counts[g] for g in rivals]])
    max_det = np.maximum.reduce([det_rest, *[detected[g] / counts[g] for g in rivals]])
    effect = (
        (mean - max_mean)
        / (sd + floor)
        * np.sqrt(det)
        * (1 + np.maximum(0, det - max_det))
        / 2
    )
    keep = np.flatnonzero((effect > 0) & (det >= 0.1) & (sd > 0))
    ordered = sorted(keep, key=lambda i: (-effect[i], d.genes[i]))
    return [d.genes[i] for i in ordered if not HOUSEKEEPING.match(d.genes[i])][:250]


def evidence_for(d, out):
    check_training(d)
    folder = out / "evidence"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / (d.study + ".json")
    inputs = {
        name: digest(d.path / name)
        for name in ("matrix.npz", "cells.tsv", "genes.txt", "manifest.json")
    }
    protocol = digest(HERE / "PP_ROUND3.md")
    if path.is_file():
        saved = json.loads(path.read_text())
        if saved["inputs"] != inputs or saved["protocol"] != protocol:
            raise ValueError(f"Stale evidence at {path}")
        return saved["ranked"]
    ranked = specific_markers(d)
    path.write_text(
        json.dumps(
            dict(study=d.study, protocol=protocol, inputs=inputs, ranked=ranked),
            indent=2,
        )
        + "\n"
    )
    print(f"{d.study}: {len(ranked)} within-study markers", flush=True)
    return ranked


def recipes(studies, atlas):
    support, strength = Counter(), Counter()
    for study in sorted(studies):
        genes = studies[study]
        support.update(genes)
        strength.update(study_evidence([genes]))

    def order(g):
        return -strength[g], -support[g], g

    ranked = sorted(
        (g for g in support if support[g] >= max(2, ceil(len(studies) / 2))), key=order
    )
    anchors = sorted(atlas, key=order)
    novel = [g for g in ranked if g not in atlas]
    result = {"specific16": ranked[:16], "specific32": ranked[:32]}
    for a, n in [(8, 12), (12, 16), (16, 16)]:
        result[f"anchor{a}plus{n}"] = anchors[:a] + novel[:n]
    for n in [6, 12, 24]:
        result[f"atlasplus{n}"] = list(atlas) + novel[:n]
    for n in [16, 24]:
        leading = ranked[:n]
        result[f"recurrent{n}plus8"] = (
            leading + [g for g in anchors if g not in leading][:8]
        )
    return result


def contexts(d):
    order = sorted(
        range(len(d.ids)), key=lambda i: (sha256(d.ids[i].encode()).digest(), d.ids[i])
    )
    for cap in (2048, 4096, 8192):
        rows = np.array(sorted(order[:cap]))
        if np.sum(d.labels[rows] == TYPE) >= 10:
            break
    endocrine = rows[np.isin(d.labels[rows], [TYPE, *ENDOCRINE])]
    result = {"full": rows}
    if len(endocrine) != len(rows):
        result["endocrine"] = endocrine
    for context, idx in result.items():
        pos = np.sum(d.labels[idx] == TYPE)
        if pos < 10 or len(idx) - pos < 10:
            raise ValueError(
                f"Too few positive or negative cells in {d.study}/{context}"
            )
    return result


def baseline(history, available):
    return consensus(
        {s: history[s] for s in sorted(ORIGINAL_STUDIES.intersection(available))}
    )


def families_for(held, specific, historic, atlas):
    sets = {"atlas": atlas}
    available = set(specific) - {held}
    for outer in ["", *sorted(available)]:
        training = sorted(available - {outer})
        prefix = outer + "/" if outer else ""
        sets[prefix + "previous"] = baseline(historic, training)
        sets.update(
            {
                prefix + k: v
                for k, v in recipes({s: specific[s] for s in training}, atlas).items()
            }
        )
    return sets


def native_fold(binary, d, rows, sets, dest):
    """Score each distinct marker membership once using the shipping CLI."""
    dest.mkdir(parents=True, exist_ok=True)
    keys, aliases, unique = {}, {}, {}
    for name, genes in sets.items():
        membership = tuple(sorted(genes))
        if len(membership) != len(set(membership)) or not membership:
            raise ValueError(f"Invalid recipe {name} in {d.study}")
        if membership not in keys:
            keys[membership] = f"set{len(keys):03d}"
            unique[keys[membership]] = genes
        aliases[name] = keys[membership]
    (dest / "key.json").write_text(json.dumps(aliases, indent=2) + "\n")
    gmt = dest / "families.gmt"
    gmt.write_text(
        "".join(
            "\t".join([name, "Training transfer", *genes]) + "\n"
            for name, genes in unique.items()
        )
    )
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "expression"
        write_matrix(d, rows, matrix)
        subprocess.run(
            [binary, "--score", matrix, gmt, dest / "studio.csv"],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    data = table(dest / "studio.csv", ",")
    if [r["cell_id"] for r in data] != [d.ids[i] for i in rows]:
        raise ValueError(f"Cell identifiers differ in {dest}")
    truth = d.labels[rows] == TYPE
    aps = {}
    for key in unique:
        values = np.array([float(r[key]) for r in data])
        aps[key] = (
            float(average_precision_score(truth, values))
            if np.isfinite(values).all()
            else float(truth.mean())
        )
    results = {
        name: dict(
            genes=len(sets[name]),
            ap=aps[key],
            prevalence=float(truth.mean()),
            cells=len(rows),
            positives=int(truth.sum()),
        )
        for name, key in aliases.items()
    }
    write_rows(
        dest / "performance.tsv", [dict(name=k, **v) for k, v in results.items()]
    )
    return results


def choose(results, families, outer=""):
    factors = []
    prefix = outer + "/" if outer else ""
    for family in sorted(families):
        name = prefix + family
        differences, full, sizes = [], [], []
        for study, scopes in sorted(results.items()):
            if study == outer:
                continue
            values = scopes["full"][name]
            full.append(values["ap"])
            sizes.append(values["genes"])
            differences.append(
                min(
                    sample[name]["ap"]
                    - max(sample["atlas"]["ap"], sample[prefix + "previous"]["ap"])
                    for sample in scopes.values()
                )
            )
        if min(sizes) >= 5:
            factors.append(
                (
                    -np.quantile(differences, 0.25),
                    -np.mean(differences),
                    -np.median(full),
                    np.median(sizes),
                    family,
                )
            )
    if not factors:
        raise ValueError("No eligible recipe family")
    return min(factors)[-1]


def train(args, datasets, evidence):
    if len(datasets) < 6 or not (ORIGINAL_STUDIES | {"tapic"}).issubset(datasets):
        raise ValueError(
            "Require the five initial studies and at least one new training study"
        )
    atlas = original_catalog(ASSETS / "panglao.tsv")["Human", TYPE]
    historic = {}
    refitted = {}
    for study in sorted(ORIGINAL_STUDIES):
        dataset = datasets[study]
        manifest = json.loads((dataset.path / "manifest.json").read_text())
        if manifest.get("excluded_training_donors"):
            # A saved historical marker list may include the external donors.
            # Refit the same historical procedure on the filtered counts.
            pp_markers = markers(dataset)[TYPE]
            refitted[study] = pp_markers
        else:
            path = args.saved_markers / ("pancreas-" + study + ".json")
            pp_markers = json.loads(path.read_text())[TYPE]
        historic[study] = study_evidence([pp_markers])
    shipped = [
        r
        for r in table(ASSETS / "archived-consensus.tsv", "\t")
        if r["species"] == "Human"
        and r["cell_type"] == TYPE
        and set(r["studies"].split(",")) == ORIGINAL_STUDIES
    ]
    if len(shipped) != 1:
        raise ValueError("Expected the archived four-study PP marker bank")
    previous = shipped[0]["genes"].split(",")
    if not refitted and previous != baseline(historic, datasets):
        raise ValueError("Could not reconstruct the prior four-study comparator")
    if refitted:
        (args.out / "historical-markers-refitted.json").write_text(
            json.dumps(refitted, indent=2) + "\n"
        )
    fold_sets = {s: families_for(s, evidence, historic, atlas) for s in datasets}
    samples = {s: contexts(d) for s, d in datasets.items()}

    def run_fold(study):
        result = {}
        for context, rows in samples[study].items():
            dest = args.out / "selection" / study / context
            result[context] = native_fold(
                args.studio, datasets[study], rows, fold_sets[study], dest
            )
        print(f"Selected on native scores from {study}", flush=True)
        return study, result

    with ThreadPoolExecutor(args.jobs) as pool:
        results = dict(pool.map(run_fold, sorted(datasets)))
    final = recipes(evidence, atlas)
    chosen = choose(results, final)
    all_full = [scopes["full"] for scopes in results.values()]
    outer_families = {s: choose(results, final, s) for s in datasets}
    rows = []
    for study, scopes in sorted(results.items()):
        for context, data in scopes.items():
            key = outer_families[study]
            rows.append(
                dict(
                    study=study,
                    context=context,
                    nested_family=key,
                    nested_ap=data[key]["ap"],
                    selected_family=chosen,
                    selected_ap=data[chosen]["ap"],
                    atlas_ap=data["atlas"]["ap"],
                    historic_ap=data["previous"]["ap"],
                    positives=data[key]["positives"],
                    cells=data[key]["cells"],
                    prevalence=data[key]["prevalence"],
                )
            )
    write_rows(args.out / "nested-study-validation.tsv", rows)
    evaluation = [r for r in rows if r["context"] == "full"]
    nested = [
        {
            "nested": {"ap": r["nested_ap"], "prevalence": r["prevalence"]},
            "atlas": {"ap": r["atlas_ap"]},
        }
        for r in evaluation
    ]
    aps = np.array([r["nested_ap"] for r in evaluation])
    atlas_aps = np.array([r["atlas_ap"] for r in evaluation])
    frozen = dict(
        winner=chosen,
        genes=final[chosen],
        atlas=atlas,
        previous=previous,
        training_studies=sorted(datasets),
        nested_median_ap=float(np.median(aps)),
        nested_median_atlas_ap=float(np.median(atlas_aps)),
        nested_worst_gain=float(min(aps - atlas_aps)),
        nested_selection_passed=eligible(nested, "nested"),
        selected_recipe_passed=eligible(all_full, chosen),
        protocol_sha256=digest(HERE / "PP_ROUND3.md"),
        studio_sha256=digest(args.studio),
        training_evidence_sha256={
            s: digest(args.out / "evidence" / (s + ".json")) for s in sorted(datasets)
        },
    )
    lock = args.out / "frozen.json"
    if refitted:
        frozen["historical_marker_refit_sha256"] = digest(
            args.out / "historical-markers-refitted.json"
        )
    payload = json.dumps(frozen, indent=2) + "\n"
    if lock.exists() and lock.read_text() != payload:
        raise ValueError("Conflicting existing freeze")
    lock.write_text(payload)
    (args.out / "frozen.sha256").write_text(digest(lock) + "\n")
    print(
        f"FROZEN {digest(lock)} {chosen} nested={frozen['nested_selection_passed']} selected={frozen['selected_recipe_passed']}",
        flush=True,
    )

    def verify(study):
        sets = fold_sets[study]
        nested_key = outer_families[study]
        for context, indices in samples[study].items():
            dest = args.out / "reference" / study / context
            dest.parent.mkdir(parents=True, exist_ok=True)
            definitions = {
                k: sets[k]
                for k in dict.fromkeys(["atlas", "previous", chosen, nested_key])
            }
            # Publish complete receipts only. A failed R worker may be retried.
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                verified = Path(tmp) / "verified"
                checked = score(args, datasets[study], indices, definitions, verified)
                if not dest.exists():
                    verified.rename(dest)
                elif any(
                    digest(verified / name) != digest(dest / name)
                    for name in (
                        "definitions.gmt",
                        "studio-scaled.csv",
                        "reference-scaled.csv",
                        "r-parity.json",
                    )
                ):
                    raise ValueError(
                        f"Stored verification differs from rerun in {dest}"
                    )
            for k, v in checked.items():
                if v["ap"] != results[study][context][k]["ap"]:
                    raise ValueError(
                        f"Independent rerun differs in {study}/{context}/{k}"
                    )
            receipts = json.loads((dest / "r-parity.json").read_text())
            if any(
                r["different"] or r["max_abs_error"] != 0 or not r["pass"]
                for r in receipts
            ):
                raise ValueError(f"R parity failed in {dest}")
        print(f"Released R verified on {study}", flush=True)

    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(verify, sorted(datasets)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "train"])
    parser.add_argument("out", type=Path)
    parser.add_argument("datasets", type=Path, nargs="+")
    parser.add_argument("--studio", type=Path)
    parser.add_argument("--release", type=Path)
    parser.add_argument("--saved-markers", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    if args.action == "train" and not all(
        [args.studio, args.release, args.saved_markers]
    ):
        parser.error("train requires --studio, --release and --saved-markers")
    datasets = {}
    evidence = {}
    for path in args.datasets:
        data = Dataset.read(path)
        if data.study in datasets:
            raise ValueError(f"Duplicate training study {data.study}")
        datasets[data.study] = data
        evidence[data.study] = evidence_for(data, args.out)
    if args.action == "train":
        train(args, datasets, evidence)
