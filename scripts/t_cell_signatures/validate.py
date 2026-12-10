"""Compare T-cell program scores to released R in independent Kang and Monaco samples."""

import argparse
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy import io, sparse
from sklearn.metrics import average_precision_score

CONSENSUS = Path(__file__).resolve().parents[1] / "signature_consensus"
sys.path.insert(0, str(CONSENSUS))
from audit_external import compare, write_rows
from build import write_matrix
from prepare_lung import digest

CHECKSUMS = {
    "GSE107011_Processed_data_TPM.txt.gz": "8c4abbdd4a118a051e7ef8ef4858568a3e67e60135733b06dab80b430efc1eb9",
    "GSE107011_family.soft.gz": "e863bd67f6d539587d8934afd8943dc40256c4d5e0a24aa38f205123d2df433b",
    "GSE96583_RAW.tar": "e5d41a3248a813f99d68fd5c9eb9773de7f46a83680a67f4a02d683b8955fe80",
    "GSE96583_batch2.genes.tsv.gz": "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca",
    "GSE96583_batch2.total.tsne.df.tsv.gz": "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
    "rna_immune_cell_schmiedel.tsv.zip": "402535c5749ef047daa13229e6753f438fffc06e49c3717c805c182833b107b0",
}
IFN = {
    "T cell · Tissue module · interferon response",
    "T cell · CD4 naive-origin · IFN-beta response",
    "T cell · CD4 memory-origin · IFN-beta response",
}
SORTS = {
    "TFH": "Follicular helper T cells",
    "Treg": "T regulatory cells",
    "Th1": "Th1 cells",
    "Th1/Th17": "Th1/Th17 cells",
    "Th17": "Th17 cells",
    "Th2": "Th2 cells",
    "CD4_naive": "Naive CD4 T cells",
}
# Monaco validates sorted identity directly and pooled Treg identity more broadly.
# It has neither stimulation controls nor naive/memory gates within Treg.
MONACO_TARGETS = {
    **{
        "T cell · CD4 sorted " + s: (s, "direct sorted phenotype")
        for s in ("TFH", "Th1", "Th1/Th17", "Th17", "Th2")
    },
    "T cell · CD4 sorted naive": ("CD4_naive", "direct sorted phenotype"),
    "T cell · Resting CD4 · naive": ("CD4_naive", "direct sorted phenotype"),
    "T cell · Tissue module · regulatory T cells": ("Treg", "direct sorted phenotype"),
    "T cell · Resting CD4 · natural Treg": ("Treg", "pooled Treg gate"),
    "T cell · CD4 sorted memory Treg": ("Treg", "pooled Treg, memory unresolved"),
    "T cell · CD4 sorted naive Treg": ("Treg", "pooled Treg, naive unresolved"),
}


def verified_sources(root, fetch):
    root.mkdir(parents=True, exist_ok=True)
    for file, checksum in CHECKSUMS.items():
        path = root / file
        if file.startswith("GSE"):
            accession = file.partition("_")[0]
            group = accession[:-3] + "nnn"
            area = "soft" if file.endswith("family.soft.gz") else "suppl"
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{group}/{accession}/{area}/{file}"
        else:
            url = "https://v24.proteinatlas.org/download/tsv/" + file
        if fetch and not path.exists():
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                pending = Path(tmp) / file
                with urlopen(url, timeout=180) as response, pending.open("wb") as out:
                    shutil.copyfileobj(response, out)
                if digest(pending) != checksum:
                    raise ValueError(f"Download digest differs for {file}")
                pending.replace(path)
        if digest(path) != checksum:
            raise ValueError(f"Source digest differs for {file}")


@dataclass
class Cohort:
    expression: sparse.csr_matrix
    genes: list
    cells: pd.DataFrame
    inputs: dict

    @property
    def ids(self):
        return self.cells.index

    def matrix(self, rows):
        return self.expression[rows]


def gene_matrix(expression, genes):
    """Sum duplicated gene symbols before applying a nonlinear transformation."""
    codes, symbols = pd.factorize(pd.Index(genes), sort=False)
    if (codes < 0).any() or "" in symbols:
        raise ValueError("Missing feature identifier")
    remap = sparse.csr_matrix(
        (np.ones(len(genes)), (np.arange(len(genes)), codes)),
        shape=(len(genes), len(symbols)),
    )
    x = (expression @ remap).tocsr()
    x.eliminate_zeros()
    if not np.isfinite(x.data).all() or (x.data < 0).any():
        raise ValueError("Nonnegative finite expression required")
    return x, symbols.tolist()


def kang(source, features):
    meta = pd.read_table(
        source / "GSE96583_batch2.total.tsne.df.tsv.gz", index_col=0, dtype={"ind": str}
    )
    # Only the stimulated replicate gains a trailing 1 on barcodes reused in controls.
    replicates = [("GSM2560248", "2.1", "ctrl"), ("GSM2560249", "2.2", "stim")]
    blocks, metadata, ctrl_barcodes = [], [], set()
    with tarfile.open(source / "GSE96583_RAW.tar") as archive:
        for sample, lane, condition in replicates:
            with gzip.open(archive.extractfile(sample + "_barcodes.tsv.gz"), "rt") as f:
                barcodes = [line.strip() for line in f]
            study_ids = [b + "1" if b in ctrl_barcodes else b for b in barcodes]
            annotations = meta[meta.stim == condition]
            if (
                not annotations.index.is_unique
                or set(study_ids) != set(annotations.index)
                or len(study_ids) != len(annotations)
            ):
                raise ValueError("Condition-specific barcode annotation mismatch")
            records = annotations.loc[
                study_ids, ["ind", "stim", "cell", "multiplets"]
            ].copy()
            records.index = pd.Index(
                [sample + "/" + b for b in barcodes], name="cell_id"
            )
            keep = records.cell.isin(["CD4 T cells", "CD8 T cells"]) & (
                records.multiplets == "singlet"
            )
            with gzip.open(archive.extractfile(f"{sample}_{lane}.mtx.gz")) as f:
                counts = io.mmread(f).tocsc()
            if counts.shape != (len(features), len(barcodes)) or not np.array_equal(
                counts.data, counts.data.astype(np.int32)
            ):
                raise ValueError("Kang matrix axes or counts disagree with the source")
            metadata.append(records[keep])
            blocks.append(counts[:, np.flatnonzero(keep)].T.tocsr())
            if condition == "ctrl":
                ctrl_barcodes.update(barcodes)
    cells = pd.concat(metadata, verify_integrity=True).rename(
        columns={"ind": "donor", "stim": "truth"}
    )
    # Draw across eligible cells before reading their treatment or donor labels for evaluation.
    rows = sorted(
        sorted(
            range(len(cells)), key=lambda i: sha256(cells.index[i].encode()).digest()
        )[:2048]
    )
    x, genes = gene_matrix(sparse.vstack(blocks, format="csr")[rows], features.symbol)
    sizes = x.sum(axis=1).A1
    if (sizes <= 0).any():
        raise ValueError("Empty Kang singlet")
    x = x.multiply((10000 / sizes)[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        genes,
        cells.iloc[rows],
        dict(
            eligible=len(cells),
            treatment="6 h IFN-beta versus control",
            selection="2048 lowest SHA256 of accession/barcode over eligible CD4/CD8 T singlets",
            expression="Library size normalized to 10,000 then log1p",
        ),
    )


def monaco(source, features):
    with gzip.open(source / "GSE107011_family.soft.gz", "rt") as stream:
        blocks = stream.read().split("^SAMPLE = ")[1:]
    profiles = {}
    for block in blocks:
        title = re.search(r"^!Sample_title = (.+)_rep\d+$", block, re.M)
        if title is None:
            continue
        sample = title[1]
        donor, _, sort = sample.partition("_")
        if sort in SORTS:
            expected = "!Sample_characteristics_ch1 = cell type: " + SORTS[sort]
            if (
                expected not in block.splitlines()
                or "!Sample_characteristics_ch1 = disease status: healthy"
                not in block.splitlines()
            ):
                raise ValueError(
                    f"Monaco sorting or health metadata disagree for {sample}"
                )
            if sample in profiles:
                raise ValueError(f"Duplicate sorted sample {sample}")
            profiles[sample] = (donor, sort, SORTS[sort])
    cells = pd.DataFrame.from_dict(
        profiles, orient="index", columns=["donor", "truth", "author_sort"]
    )
    cells.index.name = "cell_id"
    if len(cells) != 28 or not (pd.crosstab(cells.donor, cells.truth) == 1).all().all():
        raise ValueError("Expected all seven sorted profiles from each of four donors")
    path = source / "GSE107011_Processed_data_TPM.txt.gz"
    tpm = pd.read_table(
        path, usecols=lambda c: c.startswith("Unnamed:") or c in profiles, index_col=0
    )
    tpm = tpm.loc[:, cells.index]
    keep = ~tpm.index.str.startswith("ERCC-")
    ensembl = tpm.index[keep].str.split(".").str[0]
    if not ensembl.str.fullmatch(r"ENSG\d+").all() or not tpm.index.is_unique:
        raise ValueError("Expected gene-level Ensembl rows")
    hpa = pd.read_table(
        source / "rna_immune_cell_schmiedel.tsv.zip", usecols=["Gene", "Gene name"]
    ).drop_duplicates()
    published = hpa.set_index("Gene")["Gene name"]
    supplemental = features.set_index("ensembl").symbol
    if not published.index.is_unique or not supplemental.index.is_unique:
        raise ValueError("Ambiguous Ensembl-to-symbol map")
    symbols = published.reindex(ensembl)
    from_hpa = int(symbols.notna().sum())
    symbols = symbols.fillna(supplemental.reindex(ensembl))
    unmapped = int(symbols.isna().sum())
    symbols = symbols.fillna(pd.Series(ensembl, index=ensembl))
    x, genes = gene_matrix(sparse.csr_matrix(tpm[keep].to_numpy().T), symbols)
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        genes,
        cells,
        dict(
            expression="log1p of summed published gene TPM",
            excluded_ERCC_controls=int((~keep).sum()),
            ensembl_mapped_hpa=from_hpa,
            ensembl_mapped_kang=len(ensembl) - from_hpa - unmapped,
            unresolved_ensembl=unmapped,
            selection="Seven CD4 subsets sorted in every donor",
        ),
    )


def validate(cohort, signatures, targets, name, args, dest):
    dest.mkdir()
    cohort.cells.to_csv(dest / "truth.tsv", sep="\t")
    gmt = dest / "definitions.gmt"
    gmt.write_text(
        "".join(
            "\t".join([k, "Published T-cell program", *g]) + "\n"
            for k, g in signatures.items()
        )
    )
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "matrix"
        write_matrix(cohort, list(range(len(cohort.ids))), matrix, reference_csc=True)
        with (dest / "R.log").open("w") as log:
            subprocess.run(
                [
                    "Rscript",
                    CONSENSUS / "reference_pp_scores.R",
                    args.release,
                    matrix,
                    gmt,
                    dest,
                    str(args.workers),
                ],
                check=True,
                stdout=log,
                stderr=log,
            )
        receipts = {}
        for mode in ("scaled", "raw"):
            native = dest / f"studio-{mode}.csv"
            subprocess.run(
                [
                    args.studio,
                    "--score",
                    matrix,
                    gmt,
                    native,
                    *(["--raw"] if mode == "raw" else []),
                ],
                check=True,
            )
            receipts[mode] = compare(dest / f"reference-{mode}.csv", native)
        (dest / "r-parity.json").write_text(json.dumps(receipts, indent=2) + "\n")
        if not all(v["pass"] for v in receipts.values()):
            raise ValueError(f"Exact R parity failed for {name}")

    scores = pd.read_csv(dest / "studio-scaled.csv", index_col=0, dtype=str).astype(
        float
    )
    if not scores.index.equals(cohort.ids):
        raise ValueError("Score barcodes differ from source")
    x = cohort.expression
    measured = set(cohort.genes)
    variable = set(
        np.asarray(cohort.genes)[
            x.max(axis=0).toarray().ravel() != x.min(axis=0).toarray().ravel()
        ]
    )
    coverage, metrics = [], []
    for signature, markers in signatures.items():
        target, match = targets.get(
            signature, (None, "target absent or experimental condition unobserved")
        )
        coverage.append(
            dict(
                signature=signature,
                genes=len(markers),
                measured=len(measured.intersection(markers)),
                variable=len(variable.intersection(markers)),
                ground_truth=target,
                match=match,
            )
        )
        if target is None:
            continue
        for donor, data in [("pooled", cohort.cells), *cohort.cells.groupby("donor")]:
            truth = data.truth == target
            values = scores.loc[data.index, signature]
            if not np.isfinite(values).all() or truth.nunique() != 2:
                raise ValueError(f"Cannot rank {signature} in {donor}")
            metrics.append(
                dict(
                    signature=signature,
                    donor=donor,
                    target=target,
                    match=match,
                    profiles=len(truth),
                    positives=int(truth.sum()),
                    prevalence=float(truth.mean()),
                    average_precision=float(average_precision_score(truth, values)),
                )
            )
    write_rows(dest / "coverage.tsv", coverage)
    write_rows(dest / "performance.tsv", metrics)
    (dest / "cohort.json").write_text(
        json.dumps(
            dict(
                study=name,
                profiles=len(cohort.ids),
                genes=len(cohort.genes),
                **cohort.inputs,
            ),
            indent=2,
        )
        + "\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for p in ("sources", "bank", "studio", "release", "output"):
        parser.add_argument(p, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--fetch", action="store_true", help="Download missing checksummed source files"
    )
    args = parser.parse_args()
    if (
        args.workers < 1
        or "Version: 1.2.0"
        not in (args.release / "DESCRIPTION").read_text().splitlines()
    ):
        raise ValueError("Require positive worker count and the 1.2.0 source release")
    verified_sources(args.sources, args.fetch)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate T-cell program names")
    signatures = {k: v.split(",") for k, v in bank.genes.items()}
    if set(MONACO_TARGETS).union(IFN) - signatures.keys() or any(
        len(set(g)) != len(g) or not all(g) for g in signatures.values()
    ):
        raise ValueError(
            "Bank has missing expected programs or invalid gene definitions"
        )
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "verification"
        stage.mkdir()
        (stage / "inputs.json").write_text(
            json.dumps(dict(sources=CHECKSUMS, bank_sha256=digest(args.bank)), indent=2)
            + "\n"
        )
        features = pd.read_table(
            args.sources / "GSE96583_batch2.genes.tsv.gz", names=["ensembl", "symbol"]
        )
        validate(
            monaco(args.sources, features),
            signatures,
            MONACO_TARGETS,
            "Monaco",
            args,
            stage / "monaco",
        )
        validate(
            kang(args.sources, features),
            {k: g for k, g in signatures.items() if k in IFN},
            {k: ("stim", "6 h IFN-beta treatment") for k in IFN},
            "Kang",
            args,
            stage / "kang",
        )
        stage.rename(args.output)


if __name__ == "__main__":
    main()
