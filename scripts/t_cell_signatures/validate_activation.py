"""Test Cano-Gamez activation programs against Szabo's paired human CD4 stimulation experiment."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import tarfile
import tempfile

import numpy as np
from openpyxl import load_workbook
import pandas as pd
from scipy import sparse
from sklearn.metrics import average_precision_score

from validate import Cohort, digest, gene_matrix, validate, write_rows

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126030"
SOURCE = "41467_2019_12464_MOESM9_ESM.xlsx"
FILES = {
    "GSE126030_RAW.tar": (
        GEO + "/suppl/GSE126030_RAW.tar",
        "6ddb6ccc60c537531425dfe55a42ddc6b3327a24d9ef7eace0e791028c174266",
    ),
    "GSE126030_family.soft.gz": (
        GEO + "/soft/GSE126030_family.soft.gz",
        "bfdbb72ea36c5408f38dbe76e8f2668e98a9c6b8f99dace3d4339fe05b5b9c23",
    ),
    SOURCE: (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-019-12464-3/MediaObjects/"
        + SOURCE,
        "ce3824f6a80a7928e6fb9af831f48afccc30056a231808dc70e53890f9712756",
    ),
}
TISSUES = {"Bone marrow": "BM", "Lymph node": "LN", "Lung": "LG", "Blood": "BL"}
TREATMENTS = {
    "none": "rest",
    "CD3/CD28 T Cell Activator (STEMCELL Technologies)": "act",
}


def samples(source):
    with gzip.open(source / "GSE126030_family.soft.gz", "rt") as stream:
        studies = stream.read().split("^SAMPLE = ")[1:]
    rows = []
    for block in studies:
        accession = block.splitlines()[0]
        title = re.search(r"^!Sample_title = (PP\d+)$", block, re.M)[1]
        fields = dict(
            re.findall(r"^!Sample_characteristics_ch1 = (\w+): (.+)$", block, re.M)
        )
        donor = "Donor" + fields["donor"].rsplit(" ", 1)[1]
        rows.append(
            (
                accession,
                title,
                donor,
                TISSUES[fields["tissue"]],
                TREATMENTS[fields["stimulation"]],
            )
        )
    return pd.DataFrame(rows, columns=["sample", "library", "donor", "tissue", "truth"])


def selected_cells(source, libraries):
    workbook = load_workbook(source / SOURCE, read_only=True, data_only=True)
    try:
        rows = iter(workbook["Fig6"].values)
        meta = pd.DataFrame(rows, columns=next(rows))
    finally:
        workbook.close()
    meta = meta[meta.cd4cd8_status == "CD4"].rename(
        columns={"stimulation_status": "truth"}
    )
    cells = meta.merge(
        libraries, on=["donor", "truth", "tissue"], how="left", validate="many_to_one"
    )
    if cells["sample"].isna().any():
        raise ValueError("Figure 6 study assignments disagree with GEO")
    cells.index = pd.Index(cells["sample"] + "/" + cells.barcode, name="cell_id")
    if not cells.index.is_unique:
        raise ValueError("Duplicated GEO sample/barcode")
    eligible = len(cells)
    # Selection across all eligible cells uses sample-qualified identifiers alone.
    selected = sorted(cells.index, key=lambda cid: sha256(cid.encode()).digest())[:2048]
    return (
        cells.loc[sorted(selected), ["sample", "donor", "tissue", "truth", "barcode"]],
        eligible,
    )


def cohort(source):
    libs = samples(source)
    cells, eligible = selected_cells(source, libs)
    blocks, frame_ids, first_axis = [], [], None
    with tarfile.open(source / "GSE126030_RAW.tar") as matrices:
        for lib in libs.itertuples(index=False):
            group = cells[cells["sample"] == lib.sample]
            filename = f"{lib.sample}_{lib.library}swap.filtered.matrix.txt.gz"
            # Read only sampled wells. GEO libraries vary in their gene row order.
            cols = ["Accession", "Gene", *group.barcode]
            with gzip.open(matrices.extractfile(filename), "rt") as stream:
                frame = pd.read_csv(
                    stream, sep="\t", usecols=cols, keep_default_na=False
                )
            frame = frame.set_index("Accession")
            if not frame.index.is_unique:
                raise ValueError("Duplicate versioned Ensembl identifier")
            if first_axis is None:
                first_axis = frame.Gene
            else:
                if len(frame) != len(first_axis):
                    raise ValueError("Different gene sets in GEO libraries")
                frame = frame.loc[first_axis.index]
                if not first_axis.equals(frame.Gene):
                    raise ValueError("Gene symbols differ for matched Ensembl identifiers")
            counts = frame[group.barcode].to_numpy().T
            if not np.issubdtype(counts.dtype, np.integer) or (counts < 0).any():
                raise ValueError("Expected nonnegative integer GEO molecule counts")
            blocks.append(sparse.csr_matrix(counts))
            frame_ids.extend(group.index)
    index = pd.Index(frame_ids)
    if not index.is_unique or set(index) != set(cells.index):
        raise ValueError("Incomplete GEO barcode join")
    counts = sparse.vstack(blocks, format="csr")[index.get_indexer(cells.index)]
    x, genes = gene_matrix(counts, first_axis)
    sizes = np.asarray(x.sum(axis=1)).ravel()
    if (sizes <= 0).any():
        raise ValueError("Empty author-labelled CD4 cell")
    x = x.multiply((10000 / sizes)[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    return Cohort(
        x,
        genes,
        cells,
        dict(
            accession="GSE126030",
            paper="https://doi.org/10.1038/s41467-019-12464-3",
            eligible=eligible,
            eligible_definition="All author-assigned CD4 cells in Source Data Fig6.",
            selection="Lowest 2,048 SHA256 digests of GEO accession/barcode across all eligible cells.",
            treatment="16 h anti-CD3/CD28 stimulation versus matched medium alone, four donors, eight paired donor/site groups.",
            expression="Sum repeated gene symbols in GEO molecular counts, library-size normalize to 10,000, then log1p.",
            timing="16 h matches the early assay. Five-day definitions are tested for transfer to 16 h.",
            origin="The CD4 labels do not resolve pre-stimulation naive versus memory origin.",
            donors="Two healthy adult blood volunteers, two organ donors free of chronic disease and cancer.",
            source_features=len(first_axis),
            merged_duplicate_symbols=len(first_axis) - len(genes),
        ),
    )


def site_metrics(out, data):
    scores = pd.read_csv(
        out / "studio-scaled.csv", index_col=0, float_precision="round_trip"
    )
    groups = [
        ("site", site, "all", rows) for site, rows in data.cells.groupby("tissue")
    ]
    groups.extend(
        ("donor/site", site, donor, rows)
        for (donor, site), rows in data.cells.groupby(["donor", "tissue"])
    )
    results = []
    for level, site, donor, group in groups:
        truth = group.truth == "act"
        if truth.nunique() != 2:
            raise ValueError(f"Both source conditions required for {donor} {site}")
        for sig in scores:
            v = scores.loc[group.index, sig]
            results.append(
                dict(
                    signature=sig,
                    level=level,
                    donor=donor,
                    tissue=site,
                    profiles=len(v),
                    positives=int(truth.sum()),
                    prevalence=float(truth.mean()),
                    average_precision=average_precision_score(truth, v),
                    median_active=float(v[truth].median()),
                    median_resting=float(v[~truth].median()),
                )
            )
    write_rows(out / "site-performance.tsv", results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["sources", "bank", "studio", "release", "output"]:
        parser.add_argument(key, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if (
        args.workers < 1
        or "Version: 1.2.0"
        not in (args.release / "DESCRIPTION").read_text().splitlines()
    ):
        raise ValueError("Released Seqtometry 1.2.0 and positive worker count required")
    # Share the independent-cohort checksum and atomic download implementation.
    from prepare_gamma_cohorts import check_sources

    check_sources(args.sources, FILES, args.fetch)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate signature name in source bank")
    data = bank.loc[
        (bank.category == "T-cell activation")
        & bank.source.str.startswith("Cano-Gamez")
    ]
    signatures = {name: genes.split(",") for name, genes in data.genes.items()}
    expected = {
        f"T cell · CD4 {origin}-origin · TCR/CD28 activation {duration}"
        for origin in ("naive", "memory")
        for duration in ("16 h", "5 d")
    }
    if set(signatures) != expected:
        raise ValueError("Expected exactly the four Cano-Gamez TCR/CD28 signatures")
    targets = {
        k: (
            "act",
            (
                "16 h stimulus; origin unresolved"
                if k.endswith("16 h")
                else "5 d program at 16 h; origin unresolved"
            ),
        )
        for k in signatures
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        out = Path(tmp) / "study"
        study = cohort(args.sources)
        validate(study, signatures, targets, "Szabo", args, out)
        site_metrics(out, study)
        (out / "inputs.json").write_text(
            json.dumps(
                {
                    "sources": {
                        f: {"url": url, "sha256": sha}
                        for f, (url, sha) in FILES.items()
                    },
                    "bank_sha256": digest(args.bank),
                    "studio_binary_sha256": digest(args.studio),
                    "R_score_sha256": digest(args.release / "R/score.R"),
                    "R_wks_sha256": digest(args.release / "src/wks.cpp"),
                    "SHA256_ordered_cell_ids": sha256(
                        ("\n".join(study.ids) + "\n").encode()
                    ).hexdigest(),
                },
                indent=2,
            )
            + "\n"
        )
        out.rename(args.output)


if __name__ == "__main__":
    main()
