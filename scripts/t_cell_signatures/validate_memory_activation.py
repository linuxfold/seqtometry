"""Test memory-origin Th programs on published polyclonally activated memory CD4 cohorts."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse

from validate import Cohort, digest, validate
from validate_memory import GEO, STIMULATED
from validate_polarization import geo_metadata, table_section
from prepare_gamma_cohorts import check_sources

TH1 = STIMULATED + "Th1"
COMBINED = STIMULATED + "Th17 / induced Treg"
FILES = {}
for accession, matrix_digest, family_digest in [
    (
        "GSE32901",
        "b9e63f2652731f206dea4c8a9cb4d80ed3a3c52920673ce99c1ddb95a4f6e9ff",
        "228bb888c36e8e4f4e33a8a80f6965a405d636273d91c99ee65d4fbc6204ec98",
    ),
    (
        "GSE49703",
        "27ce4d04268b53605efb6d38ea92d6afc4126a8785d4145bc751e7ae50697191",
        "c0d4b1442630b8e90c8eaedc337264fe162f03eca3fae88fe63eed6c021a99cb",
    ),
]:
    base = f"{GEO}/{accession[:-3]}nnn/{accession}"
    FILES[f"{accession}_matrix.gz"] = (
        f"{base}/matrix/{accession}_series_matrix.txt.gz",
        matrix_digest,
    )
    FILES[f"{accession}_family.soft.gz"] = (
        f"{base}/soft/{accession}_family.soft.gz",
        family_digest,
    )

RAMESH_TARGETS = {
    TH1: (
        "Th1",
        "Th1 memory helper recall after 36 h activation; de novo Th1 polarization unobserved",
    ),
    COMBINED: (
        "Th17",
        "Th17 memory helper recall after 36 h activation; induced Treg unobserved",
    ),
}
ZHANG_TARGETS = {
    COMBINED: (
        "Th17-enriched",
        "matched Th17-polarized memory CD4, enriched versus negative precursors; induced Treg unobserved",
    )
}


def array_cohort(source, accession, cells, design, *, log2_rma):
    matrix = source / f"{accession}_matrix.gz"
    probes = table_section(matrix, "series_matrix").loc[:, cells.index]
    annotation = table_section(source / f"{accession}_family.soft.gz", "platform")
    if not probes.index.is_unique or not annotation.index.is_unique:
        raise ValueError("Duplicate probe identifiers")
    assignment = annotation.loc[probes.index, "gene_assignment"]

    def assigned_symbol(text):
        symbols = set()
        for entry in text.split(" /// "):
            parts = entry.split(" // ")
            if len(parts) < 2 or parts[1] in ("", "---"):
                return None
            symbols.add(parts[1])
        return symbols.pop() if len(symbols) == 1 else None

    symbols = assignment.map(assigned_symbol)
    unresolved = int(symbols.isna().sum())
    fallback = pd.Series("probe-" + probes.index.astype(str), index=probes.index)
    intensity = probes.groupby(symbols.fillna(fallback), sort=False).median()
    values = intensity.to_numpy(dtype=float).T
    linear = np.exp2(values) if log2_rma else values
    x = np.log1p(linear)
    if not np.isfinite(x).all():
        raise ValueError("Invalid RMA intensity")
    return Cohort(
        sparse.csr_matrix(x),
        list(intensity.index),
        cells,
        dict(
            accession=accession,
            expression="Median probe values per unambiguous symbol, then log1p of linear RMA; ambiguous or unmapped probes are unique background features.",
            source_rma_scale="log2" if log2_rma else "linear",
            source_probes=len(probes),
            unresolved_probes=unresolved,
            **design,
        ),
    )


def ramesh(source):
    path = source / "GSE49703_matrix.gz"
    cells = geo_metadata(path)
    fields = cells.title.str.extract(r"^(Th1|Th2|Th17|Th17\.1)_Media#(2|3)$")
    if fields.isna().any().any():
        raise ValueError("Expected only conventional activated CD4 memory helper sorts")
    cells["donor"] = "source replicate " + fields[1]
    cells["truth"] = fields[0]
    # Source-name strings record the actual FACS gates. The GEO summary has
    # discordant CXCR3 signs for Th2 and Th17.1 compared with these and the paper.
    with gzip.open(path, "rt") as stream:
        metadata = {}
        for row in csv.reader(stream, delimiter="\t"):
            if row and row[0] in ("!Sample_geo_accession", "!Sample_source_name_ch1"):
                metadata[row[0]] = row[1:]
            if row == ["!series_matrix_table_begin"]:
                break
    sorts = pd.Series(
        metadata["!Sample_source_name_ch1"], index=metadata["!Sample_geo_accession"]
    )
    cells["protein_sort"] = sorts.reindex(cells.index)
    phenotypes = {
        "Th1": "R6-X3+R4low",
        "Th2": "R6-X3-R4hi",
        "Th17": "R6+X3-R4hi",
        "Th17.1": "R6+X3+R4low",
    }
    expected = (
        "CD4+CD25-RO+" + cells.truth.map(phenotypes) + "R7low.act_36h#" + fields[1]
    )
    if (
        not cells.protein_sort.equals(expected)
        or not (pd.crosstab(cells.donor, cells.truth) == 1).all().all()
    ):
        raise ValueError("Ramesh memory sorts are not paired across the four gates")
    return array_cohort(
        source,
        "GSE49703",
        cells,
        dict(
            unit="Matched source replicate (#2 and #3); individual donor IDs not provided in GEO titles",
            selection="All eight expression profiles. Th1 and Th17 are each tested against the other three sort gates.",
            caveat="Sorted CD45RO+ conventional effector memory cells underwent 36 h anti-CD3/CD28 stimulation without polarizing cytokines; this tests recall of a pre-existing identity.",
        ),
        log2_rma=False,
    )


def zhang(source):
    meta = geo_metadata(source / "GSE32901_matrix.gz")
    fields = meta.title.str.extract(r"^(Th17-enriched|Th17-negative)_(Donor[1-5])$")
    cells = meta.loc[fields[0].notna()].copy()
    cells["donor"] = fields.loc[cells.index, 1]
    cells["truth"] = fields.loc[cells.index, 0]
    if len(cells) != 10 or not (pd.crosstab(cells.donor, cells.truth) == 1).all().all():
        raise ValueError("Expected paired enriched/negative profiles in five donors")
    return array_cohort(
        source,
        "GSE32901",
        cells,
        dict(
            unit="Matched individual donor",
            selection="All ten memory-origin cultures. Five donors with both CD45RO+CD161+CCR6+ Th17-enriched and CD45RO+CD161-CCR6- Th17-negative cells after seven days in identical Th17 conditions.",
            caveat="Phenotype-enriched bulk cultures, independently cytokine-stained by authors. No per-cell phenotype labels, neutral stimulation arm, or induced Treg. Naive-derived Th1 and resting naive samples excluded.",
        ),
        log2_rma=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("sources", "bank", "studio", "release", "output"):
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
    check_sources(args.sources, FILES, args.fetch)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate program names")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "validation"
        stage.mkdir()
        for name, builder, targets in [
            ("ramesh", ramesh, RAMESH_TARGETS),
            ("zhang", zhang, ZHANG_TARGETS),
        ]:
            signatures = {key: bank.at[key, "genes"].split(",") for key in targets}
            validate(
                builder(args.sources), signatures, targets, name, args, stage / name
            )
        (stage / "sources.json").write_text(
            json.dumps({"sources": FILES, "bank_sha256": digest(args.bank)}, indent=2)
            + "\n"
        )
        stage.rename(args.output)


if __name__ == "__main__":
    main()
