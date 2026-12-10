"""Evaluate fixed Cano naive-origin polarization programs using matched human bulk profiles."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import average_precision_score

from validate import (
    CHECKSUMS,
    Cohort,
    compare,
    digest,
    gene_matrix,
    validate,
    write_matrix,
    write_rows,
)
from prepare_gamma_cohorts import check_sources

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
PREFIX = "T cell · CD4 naive-origin · "
FILES = {
    "GSE71566-matrix.gz": (
        GEO + "/GSE71nnn/GSE71566/matrix/GSE71566_series_matrix.txt.gz",
        "b7000102767fcb85476914fe87c3ae272655e7be8796ba92241f475a09dd16ec",
    ),
    "GPL570.annot.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394",
    ),
    "GSE172317_matrix.txt.gz": (
        GEO + "/GSE172nnn/GSE172317/matrix/GSE172317_series_matrix.txt.gz",
        "336559981bb9ae7b7c882531cd02e46c11383f6b838cff36ba359d4b2ff140a4",
    ),
    "GSE172317_counts.txt.gz": (
        GEO
        + "/GSE172nnn/GSE172317/suppl/GSE172317_Deseq2_normalized_gene_expression_with_annotations.txt.gz",
        "71924d60ba6b5cab5bb15e8ffba2d0e9e3b4b5769b10bfc229f5003024f0d2ff",
    ),
    "GSE94396-matrix.gz": (
        GEO + "/GSE94nnn/GSE94396/matrix/GSE94396_series_matrix.txt.gz",
        "a276a0cdf6cf7bcf2de09b9a9f946b68d9a584aa13a4f821b5f7d7013995add5",
    ),
    "GSE94396_iTreg_raw_counts.txt.gz": (
        GEO + "/GSE94nnn/GSE94396/suppl/GSE94396_iTreg_raw_counts.txt.gz",
        "1cd45d3856d481acde97b2f3e3aeb3a04033832d3ddeea60e6bd6cc610374fdc",
    ),
    "rna_immune_cell_schmiedel.tsv.zip": (
        "https://v24.proteinatlas.org/download/tsv/rna_immune_cell_schmiedel.tsv.zip",
        "402535c5749ef047daa13229e6753f438fffc06e49c3717c805c182833b107b0",
    ),
    "GSE96583_batch2.genes.tsv.gz": (
        GEO + "/GSE96nnn/GSE96583/suppl/GSE96583_batch2.genes.tsv.gz",
        CHECKSUMS["GSE96583_batch2.genes.tsv.gz"],
    ),
}


def geo_metadata(path):
    with gzip.open(path, "rt") as f:
        rows = []
        for row in csv.reader(f, delimiter="\t"):
            if row == ["!series_matrix_table_begin"]:
                break
            if row and row[0].startswith("!Sample_"):
                rows.append(row)
    metadata = {}
    for key, *values in rows:
        if key == "!Sample_characteristics_ch1":
            field, _, _ = values[0].partition(": ")
            prefix = field + ": "
            if not all(v.startswith(prefix) for v in values):
                raise ValueError(f"Mixed characteristics for {field}")
            metadata[field] = [v.removeprefix(prefix) for v in values]
        elif key in ("!Sample_geo_accession", "!Sample_title", "!Sample_description"):
            metadata[key.removeprefix("!Sample_")] = values
    cells = pd.DataFrame(metadata).set_index("geo_accession")
    cells.index.name = "cell_id"
    if not cells.index.is_unique:
        raise ValueError("Duplicate GEO sample identifiers")
    return cells


def table_section(path, section):
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.strip() == "!" + section + "_table_begin":
                break
        else:
            raise ValueError(f"Missing {section} table in {path.name}")
        data = io.StringIO()
        for line in stream:
            if line.strip() == "!" + section + "_table_end":
                break
            data.write(line)
    data.seek(0)
    return pd.read_table(data, index_col=0, keep_default_na=False)


def kanduri(source):
    path = source / "GSE71566-matrix.gz"
    meta = geo_metadata(path)
    fields = meta.title.str.extract(
        r"^CordBlood_CD4\+_(Act(?:\+IL12|\+IL4)?)_72h_rep(\d+)$"
    )
    cells = meta.loc[fields[0].notna()].copy()
    cells["donor"] = "pool " + fields[1]
    cells["truth"] = fields[0].map({"Act": "Th0", "Act+IL12": "Th1", "Act+IL4": "Th2"})
    if len(cells) != 9 or not (pd.crosstab(cells.donor, cells.truth) == 1).all().all():
        raise ValueError("Expected three matched cord-blood pools and three conditions")
    probes = table_section(path, "series_matrix")[cells.index]
    symbols = table_section(source / "GPL570.annot.gz", "platform")[
        "Gene symbol"
    ].reindex(probes.index)
    unmapped = (
        symbols.isna()
        | symbols.eq("")
        | symbols.str.contains("///", regex=False, na=False)
    )
    symbols = symbols.mask(
        unmapped, pd.Series("probe-" + probes.index, index=probes.index)
    )
    # Preserve unknown probe sets as background. Aggregate multiple probes for a gene on the published RMA scale.
    intensity = probes.groupby(symbols, sort=False).median()
    values = np.log1p(np.exp2(intensity.to_numpy().T))
    return Cohort(
        sparse.csr_matrix(values),
        list(intensity.index),
        cells,
        dict(
            accession="GSE71566",
            study_unit="cord-blood donor pool",
            units=3,
            timing="72 h",
            expression="Median probe RMA per unambiguous symbol, then log1p(2^RMA). Unassigned or ambiguous probes retained as separate background features.",
            selection="All nine stimulated 72 h profiles from three biological pools. Naive precursors excluded.",
            source_probes=len(probes),
            unmapped_or_ambiguous_probes=int(unmapped.sum()),
        ),
    )


def capone(source):
    meta = geo_metadata(source / "GSE172317_matrix.txt.gz")
    fields = meta.title.str.extract(r"^(Th0|Th17) 5\s?days donor (\d+)$")
    cells = meta.loc[fields[0].notna()].copy()
    cells["truth"], cells["donor"] = fields[0], fields[1]
    counts = pd.crosstab(cells.donor, cells.truth)
    complete = counts.index[(counts == 1).all(axis=1)]
    cells = cells[cells.donor.isin(complete)]
    if len(cells) != 8 or set(complete) != {"1", "2", "4", "5"}:
        raise ValueError(
            "Expected the four complete five-day pairs in the published table"
        )
    values = pd.read_table(
        source / "GSE172317_counts.txt.gz",
        usecols=["FAST DB ID (2015_1)", "Symbol", *cells.description],
        dtype={"FAST DB ID (2015_1)": str, "Symbol": str},
    ).dropna(subset=["FAST DB ID (2015_1)"])
    ids = values["FAST DB ID (2015_1)"]
    if not ids.is_unique or not ids.str.fullmatch(r"GSHG\d+").all():
        raise ValueError("Invalid FAST DB identifiers")
    symbols = values.Symbol.mask(values.Symbol.isna() | values.Symbol.eq("---"), ids)
    x, genes = gene_matrix(
        sparse.csr_matrix(values[cells.description].to_numpy().T), symbols
    )
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        genes,
        cells,
        dict(
            accession="GSE172317",
            study_unit="adult peripheral-blood donor",
            units=4,
            timing="5 d",
            expression="log1p of summed author DESeq2-normalized counts. Unnamed FAST DB features retained by identifier.",
            selection="Standard Th17 and Th0 only. Donor 3 has no five-day Th0 profile. The modified Th17 condition was excluded.",
        ),
    )


def schmidt(source):
    meta = geo_metadata(source / "GSE94396-matrix.gz")
    cells = meta[
        (meta["sample.time"] == "144") & meta["sample.group"].isin(["G02", "G03"])
    ].copy()
    cells["truth"] = cells["sample.group"].map({"G02": "Th0", "G03": "induced Treg"})
    cells["donor"] = cells["experiment.donor"]
    if (
        len(cells) != 6
        or not (pd.crosstab(cells.donor, cells.truth) == 1).all().all()
        or not cells["sample.isolation.phenotype"].eq("naive CD4+ T cells").all()
    ):
        raise ValueError(
            "Expected three paired adult donors with prospectively isolated naive CD4 cells"
        )
    data = pd.read_table(
        source / "GSE94396_iTreg_raw_counts.txt.gz",
        usecols=["EnsemblID", *cells.title],
        index_col="EnsemblID",
    )
    ids = data.index.str.split(".").str[0]
    hpa = (
        pd.read_table(
            source / "rna_immune_cell_schmiedel.tsv.zip", usecols=["Gene", "Gene name"]
        )
        .drop_duplicates()
        .set_index("Gene")
    )
    fallback = pd.read_table(
        source / "GSE96583_batch2.genes.tsv.gz", names=["id", "symbol"], index_col="id"
    )
    if not hpa.index.is_unique or not fallback.index.is_unique or not ids.is_unique:
        raise ValueError("Ambiguous Ensembl feature lookup")
    symbols = (
        hpa["Gene name"]
        .reindex(ids)
        .fillna(fallback.symbol.reindex(ids))
        .fillna(pd.Series(ids, index=ids))
    )
    x, genes = gene_matrix(sparse.csr_matrix(data[cells.title].to_numpy().T), symbols)
    sizes = x.sum(axis=1).A1
    if (sizes <= 0).any():
        raise ValueError("Empty count library")
    x = x.multiply((1e6 / sizes)[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        genes,
        cells,
        dict(
            accession="GSE94396",
            study_unit="adult peripheral-blood donor",
            units=3,
            timing="6 d",
            expression="Sum GEO gene counts by matched gene symbol, then log1p counts per million. Unmapped Ensembl IDs retained.",
            selection="G03 induced Treg and G02 matched activated controls only at 144 hours. Other interventions and ex vivo Tregs excluded.",
        ),
    )


def pairwise(out, study, populations):
    scores = pd.read_csv(
        out / "studio-scaled.csv", index_col=0, float_precision="round_trip"
    )
    rows = []
    for target in populations:
        sig = PREFIX + target
        cells = study.cells[study.cells.truth.isin([target, "Th0"])]
        truth = cells.truth == target
        comparison = cells.assign(score=scores.loc[cells.index, sig]).pivot(
            index="donor", columns="truth", values="score"
        )
        delta = comparison[target] - comparison.Th0
        rows.append(
            dict(
                signature=sig,
                target=target,
                comparator="Th0",
                units=len(delta),
                profiles=len(cells),
                positives=int(truth.sum()),
                prevalence=float(truth.mean()),
                AP=average_precision_score(truth, scores.loc[cells.index, sig]),
                pairs_higher=int((delta > 0).sum()),
                pairs_tied=int((delta == 0).sum()),
                median_paired_difference=float(delta.median()),
            )
        )
    write_rows(out / "paired-th0.tsv", rows)


def verify_direct(study, release, out):
    # These small bulk studies can also call both public score() modes separately.
    reference = (
        Path(__file__).resolve().parents[1]
        / "tissue_validation/reference_tissue_scores.R"
    )
    receipts = {}
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "matrix"
        write_matrix(study, list(range(len(study.ids))), matrix, reference_csc=True)
        for mode in ("raw", "scaled"):
            path = out / f"direct-R-{mode}.csv"
            subprocess.run(
                [
                    "Rscript",
                    reference,
                    release,
                    matrix,
                    out / "definitions.gmt",
                    path,
                    "reference-csc",
                    "-",
                    mode,
                ],
                check=True,
            )
            receipts[mode] = compare(path, out / f"studio-{mode}.csv")
        if not all(result["pass"] for result in receipts.values()):
            raise ValueError("Direct R score() calls differ from native output")
    (out / "direct-r-parity.json").write_text(json.dumps(receipts, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["sources", "bank", "studio", "release", "output"]:
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    if (
        args.workers < 1
        or "Version: 1.2.0"
        not in (args.release / "DESCRIPTION").read_text().splitlines()
    ):
        raise ValueError("Released Seqtometry 1.2.0 and positive worker count required")
    check_sources(args.sources, FILES, args.fetch)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate program names")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "studies"
        stage.mkdir()
        for loader, populations in [
            (kanduri, ["Th1", "Th2"]),
            (capone, ["Th17"]),
            (schmidt, ["induced Treg"]),
        ]:
            study = loader(args.sources)
            dest = stage / loader.__name__
            names = [PREFIX + target for target in populations]
            programs = bank.loc[names]
            if (
                not programs.source.str.startswith("Cano-Gamez").all()
                or not (programs.category == "Cytokine polarization").all()
            ):
                raise ValueError(
                    "Unexpected source for naive-origin polarization signature"
                )
            sigs = {k: v.split(",") for k, v in programs.genes.items()}
            context = (
                " vs Th0 and the alternate polarizing arm"
                if loader == kanduri
                else " vs matched activated control"
            )
            targets = {
                PREFIX
                + target: (target, study.inputs["timing"] + " " + target + context)
                for target in populations
            }
            validate(study, sigs, targets, loader.__name__, args, dest)
            pairwise(dest, study, populations)
            verify_direct(study, args.release, dest)
        (stage / "inputs.json").write_text(
            json.dumps(
                dict(
                    source_files={
                        f: dict(url=u, sha256=h) for f, (u, h) in FILES.items()
                    },
                    bank_sha256=digest(args.bank),
                    native_sha256=digest(args.studio),
                    R_score_sha256=digest(args.release / "R/score.R"),
                    R_wks_sha256=digest(args.release / "src/wks.cpp"),
                ),
                indent=2,
            )
            + "\n"
        )
        stage.rename(args.output)


if __name__ == "__main__":
    main()
