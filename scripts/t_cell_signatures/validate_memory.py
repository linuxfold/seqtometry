"""Test fixed CD4 memory programs on independent protein-sorted memory CD4 populations."""

import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from validate import CHECKSUMS, Cohort, digest, gene_matrix, monaco, validate
from validate_polarization import FILES as PUBLISHED_SOURCES, geo_metadata
from prepare_gamma_cohorts import check_sources, read_count_table

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
PATIL = {
    "GSE106540_matrix.gz": (
        GEO + "/GSE106nnn/GSE106540/matrix/GSE106540_series_matrix.txt.gz",
        "301e3804daae16facc142d187fbb240eafedd8f3658f9440265b35b875a8df36",
    ),
    "GSE106540_SC_raw_counts.txt.gz": (
        GEO + "/GSE106nnn/GSE106540/suppl/GSE106540_SC_raw_counts.txt.gz",
        "b1bde979a1364eaf66cd5cb53ab27b8d24bdf3ca5282fd73fe1fa90ba289a6c4",
    ),
}
SHARED = {
    name: PUBLISHED_SOURCES[name]
    for name in ("rna_immune_cell_schmiedel.tsv.zip", "GSE96583_batch2.genes.tsv.gz")
}
for name in ("GSE107011_family.soft.gz", "GSE107011_Processed_data_TPM.txt.gz"):
    area = "soft" if name.endswith("soft.gz") else "suppl"
    SHARED[name] = (f"{GEO}/GSE107nnn/GSE107011/{area}/{name}", CHECKSUMS[name])

RESTING = "T cell · Resting CD4 · "
STIMULATED = "T cell · CD4 memory-origin · "
SORTS = {"TCM": "CD45RA-CCR7+", "TEM": "CD45RA-CCR7-", "TEMRA": "CD45RA+CCR7-"}
PATIL_TARGETS = {
    RESTING + label: (truth, "direct resting CD4 protein sort")
    for truth, label in [
        ("TCM", "central memory"),
        ("TEM", "effector memory"),
        ("TEMRA", "TEMRA"),
    ]
}
MONACO_TARGETS = {
    STIMULATED + "Th1": (
        "Th1",
        "ex vivo sorted memory Th1 transfer; induction unobserved",
    ),
    STIMULATED + "Th17 / induced Treg": (
        "Th17",
        "ex vivo sorted memory Th17 transfer only; induced Treg unobserved",
    ),
}


def patil(source, shared):
    meta = geo_metadata(source / "GSE106540_matrix.gz").rename(
        columns={
            "subject id": "donor",
            "cell subtype": "truth",
            "cell subtype surface markers": "protein_sort",
        }
    )
    eligible = meta.loc[meta.truth.isin(SORTS)].copy()
    eligible = eligible.groupby("donor").filter(
        lambda group: set(group.truth) == set(SORTS)
    )
    expected = "CD3+CD4+CD8α/CD14/CD19-" + eligible.truth.map(SORTS)
    if not eligible.protein_sort.equals(expected) or set(eligible.donor) != {
        "Subject3",
        "Subject6",
        "Subject12",
    }:
        raise ValueError("Paired donor design or CCR7/CD45RA gate differs")
    ids = pd.Index(
        eligible.title.str.replace("Single-cell_RNA-seq_", "SCRNA_", regex=False)
    )
    if not ids.is_unique or len(ids) != 716:
        raise ValueError("Unexpected matched single-cell expression IDs")
    counts, genes = read_count_table(source / "GSE106540_SC_raw_counts.txt.gz", ids)
    ensembl = pd.Index(genes).str.split(".").str[0]
    if not ensembl.is_unique or not ensembl.str.fullmatch(r"ENSGR?\d+").all():
        raise ValueError("Expected unique human Ensembl gene identifiers")
    hpa = pd.read_table(
        shared / "rna_immune_cell_schmiedel.tsv.zip", usecols=["Gene", "Gene name"]
    )
    published = hpa.drop_duplicates().set_index("Gene")["Gene name"]
    fallback = (
        pd.read_table(
            shared / "GSE96583_batch2.genes.tsv.gz", names=["ensembl", "symbol"]
        )
        .set_index("ensembl")
        .symbol
    )
    if not published.index.is_unique or not fallback.index.is_unique:
        raise ValueError("Ambiguous Ensembl-to-symbol mapping")
    symbols = published.reindex(ensembl).fillna(fallback.reindex(ensembl))
    x, unique = gene_matrix(counts, symbols.fillna(pd.Series(ensembl, index=ensembl)))
    sizes = np.asarray(x.sum(axis=1)).ravel()
    nonempty = sizes > 0
    cells = eligible.loc[
        nonempty,
        ["donor", "truth", "protein_sort", "title", "dengue infections history"],
    ].copy()
    x = x[nonempty].multiply((1e4 / sizes[nonempty])[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        unique,
        cells,
        dict(
            accession="GSE106540",
            expression="Library size normalized to 10,000 then log1p, duplicate symbols summed before normalization",
            selection="All nonempty standard TCM/TEM/TEMRA cells in donors having all three protein gates; exclude antigen-selected and IL7R-enriched sorts",
            pre_qc_profiles=len(eligible),
            empty_libraries=int((~nonempty).sum()),
            caveat="All three matched donors had prior dengue exposure; target is the memory phenotype.",
        ),
    )


def monaco_memory(shared):
    features = pd.read_table(
        shared / "GSE96583_batch2.genes.tsv.gz", names=["ensembl", "symbol"]
    )
    cohort = monaco(shared, features)
    keep = cohort.cells.truth.isin(["Th1", "Th2", "Th17", "Th1/Th17", "TFH"])
    return Cohort(
        cohort.expression[keep.to_numpy()],
        cohort.genes,
        cohort.cells.loc[keep],
        dict(
            **{k: v for k, v in cohort.inputs.items() if k != "selection"},
            accession="GSE107011",
            selection="All five sorted conventional effector/memory CD4 helper subsets in every healthy donor; exclude naive CD4 and unpartitioned Treg",
            caveat="Bulk ex vivo helper-lineage transfer. Neither a polarization treatment nor induced Treg was assayed.",
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("sources", "shared", "bank", "studio", "release", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if (
        args.workers < 1
        or "Version: 1.2.0"
        not in (args.release / "DESCRIPTION").read_text().splitlines()
    ):
        raise ValueError("Require a positive worker count and released R 1.2.0")
    if args.output.exists():
        raise FileExistsError(args.output)
    check_sources(args.sources, PATIL, args.fetch)
    check_sources(args.shared, SHARED, args.fetch)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate program names")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "validation"
        stage.mkdir()
        for name, cohort, targets in [
            ("patil", patil(args.sources, args.shared), PATIL_TARGETS),
            ("monaco", monaco_memory(args.shared), MONACO_TARGETS),
        ]:
            signatures = {key: bank.at[key, "genes"].split(",") for key in targets}
            validate(cohort, signatures, targets, name, args, stage / name)
        (stage / "sources.json").write_text(
            json.dumps(
                {"sources": PATIL | SHARED, "bank_sha256": digest(args.bank)}, indent=2
            )
            + "\n"
        )
        stage.rename(args.output)


if __name__ == "__main__":
    main()
