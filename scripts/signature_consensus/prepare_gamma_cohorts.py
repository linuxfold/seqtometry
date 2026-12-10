"""Prepare independent human pancreas count matrices with published cell annotations."""

import argparse
import gzip
import json
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import tempfile
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy import io, sparse

from prepare_hpap_cohort import HPAP, hpap
from prepare_lung import digest

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
PATCHSEQ = "https://raw.githubusercontent.com/jcamunas/patchseq/61e29abdab6d7a22d4c0a5a6e55c83d3dd0a6663"
CAMUNAS = {
    "GSE124742_All_human.counts.tab.gz": (
        GEO + "/GSE124nnn/GSE124742/suppl/GSE124742_All_human.counts.tab.gz",
        "bbaac40af2ca48edb35baa00a83312b91500f547185ece543ee91d6de5f57b13",
    ),
    "patchclamp_wcryo_human.metadata.tab": (
        PATCHSEQ + "/data/patchclamp_wcryo_human.metadata.tab",
        "a02e695fc2b6a55d70e3881778cf8db8a01f92b8267cf86b3a45720bb0a4d430",
    ),
    "patchclamp_FACS_human.metadata.tab": (
        PATCHSEQ + "/data/patchclamp_FACS_human.metadata.tab",
        "675695f2da4f8cac175fd276d584c64f928effcbf2d6bcae6a80ad840975bc66",
    ),
    "cell_typing_merged.csv": (
        PATCHSEQ + "/analysis/cell_typing_merged.csv",
        "154681958ce444336748e2bea6c9950420cf25e3e13ae91db875c4c357bf6eae",
    ),
    "cell_typing_FACS_endocrine.csv": (
        PATCHSEQ + "/analysis/cell_typing_FACS_endocrine.csv",
        "7eb15c115e790fee382baf742f3d249006e396c227ca9183c4cb1f541c84d556",
    ),
}
TYPES = {
    "alpha": "Alpha cells",
    "alpha_mt": "Alpha cells",
    "beta": "Beta cells",
    "gamma": "Gamma (PP) cells",
    "delta": "Delta cells",
    "epsilon": "Epsilon cells",
    "ductal": "Ductal cells",
    "acinar": "Acinar cells",
    "endothelial": "Endothelial cells",
    "schwann": "Schwann cells",
    "macrophage": "Macrophages",
    "mast": "Mast cells",
}


def check_sources(source, files, fetch):
    source.mkdir(parents=True, exist_ok=True)
    for name, (url, checksum) in files.items():
        target = source / name
        if fetch and not target.exists():
            with tempfile.TemporaryDirectory(dir=source) as tmp:
                pending = Path(tmp) / name
                with urlopen(url, timeout=300) as response, pending.open("wb") as out:
                    shutil.copyfileobj(response, out)
                if digest(pending) != checksum:
                    raise ValueError(f"Download checksum mismatch for {name}")
                pending.replace(target)
        if digest(target) != checksum:
            raise ValueError(f"Source checksum mismatch for {name}")


def read_count_table(path, cell_ids):
    """Read dense gene-major releases in small blocks, retaining sparse integer counts."""
    with gzip.open(path, "rb") as f:
        columns = pd.Index(f.readline().decode().rstrip("\n\r").split("\t")[1:])
        if not columns.is_unique or not cell_ids.is_unique:
            raise ValueError("Duplicate source cell IDs")
        take = columns.get_indexer(cell_ids)
        if np.any(take < 0):
            raise ValueError("Unmatched author annotations")
        genes, blocks, rows = [], [], []
        for line in f:
            gene, values = line.split(b"\t", 1)
            # Published count fields are integers. Reject a fractional field or extra delimiter.
            values = np.fromstring(values, dtype=np.int32, sep="\t")
            if len(values) != len(columns) or (values < 0).any():
                raise ValueError(f"Invalid count fields in {gene!r}")
            genes.append(gene.decode())
            rows.append(values[take])
            if len(rows) == 64:
                blocks.append(sparse.csr_matrix(np.stack(rows)))
                rows.clear()
        if rows:
            blocks.append(sparse.csr_matrix(np.stack(rows)))
    return sparse.vstack(blocks, format="csr").T.tocsr(), genes


def camunas(source):
    metadata = pd.concat(
        [
            pd.read_csv(source / f, sep="\t", index_col=0)
            for f in CAMUNAS
            if f.endswith(".tab")
        ],
        verify_integrity=True,
    )
    labels = pd.concat(
        [
            pd.read_csv(
                source / f,
                sep="\t",
                header=None,
                names=["cell_id", "source_cell_type"],
                index_col=0,
            )
            for f in CAMUNAS
            if f.endswith(".csv")
        ],
        verify_integrity=True,
    )
    cells = labels.join(metadata[["DonorID", "DiabetesStatus"]], validate="one_to_one")
    if cells.DonorID.isna().any():
        raise ValueError("Cell annotations have missing donor metadata")
    # Unresolved endocrine cells might include unlabeled PP cells.
    cells = cells[
        cells.DiabetesStatus.isin(["healthy", "cryo_healthy"])
        & ~cells.source_cell_type.isin(["fail_qc", "endocrine", "other"])
    ].copy()
    cells["donor"] = cells.DonorID
    cells["cell_type"] = cells.source_cell_type.map(TYPES)
    matrix, genes = read_count_table(
        source / "GSE124742_All_human.counts.tab.gz", cells.index
    )
    info = dict(
        study="camunas-soler",
        accession="GSE124742",
        paper="https://doi.org/10.1016/j.cmet.2020.04.005",
        source_expression_field="GEO human HTSeq count table",
        selection="Published patch-seq and FACS cell-typing tables joined by unique plate/well ID. Both healthy donor statuses included. QC failures and unresolved endocrine/other calls excluded.",
        role="training reference",
    )
    return matrix, genes, cells, info


TOSTI_HOST = "https://singlecell.charite.de/cellbrowser/pancreas/Adult_Pancreas"
TOSTI = {
    "tosti-meta.tsv": (
        TOSTI_HOST + "/meta.tsv",
        "b02bbfc87fecbd208e3ad93abae551a9d2f83e8916503573885f37beaa310b47",
    ),
    "tosti-expr.tsv.gz": (
        TOSTI_HOST + "/exprMatrix.tsv.gz",
        "582e35e39f253d9df3873076123b60501add6623ce59ff7a37669ee20fd53d5e",
    ),
    "Tosti-source-metadata.xlsx": (
        "https://service.azul.data.humancellatlas.org/repository/files/024cd514-e2ac-5193-89e5-7e8739872f16?catalog=dcp60&version=2024-09-16T11%3A42%3A12.333000Z",
        "68e4cd9751d85e0e89de0fe13365f875703bb1a94d3ed7fe18c0a048f7f5acf7",
    ),
}


def tosti_donors(source, cells):
    """Crosswalk the HCA workbook's donor IDs and diagnoses to the Cell Browser."""
    from openpyxl import load_workbook

    workbook = load_workbook(
        source / "Tosti-source-metadata.xlsx", read_only=True, data_only=True
    )
    try:
        rows = list(workbook["Donor organism"].values)
    finally:
        workbook.close()
    table = pd.DataFrame(rows[5:], columns=rows[0]).set_index(
        "Biomaterial ID (Required)"
    )
    metadata = {}
    for donor, group in cells.groupby("patient_ID"):
        hca_id = donor + "_donor" if donor.startswith("TUM_") else donor
        if donor == "AFES365":
            hca_id = "AFHE365"
        row = table.loc[hca_id]
        if (
            not (group.age == float(row["Age"])).all()
            or not (group.sex == row["Biological sex (Required)"]).all()
        ):
            raise ValueError("HCA and Cell Browser donor demographics differ")
        metadata[donor] = dict(
            hca_id=hca_id,
            diagnosis=row["Disease (Required)"],
            alive_at_collection=row["Alive at collection (Required)"],
        )
    return metadata


def tosti(source):
    all_cells = pd.read_csv(source / "tosti-meta.tsv", sep="\t", index_col="Cell")
    cells = all_cells[all_cells.age >= 18].copy()
    cells["donor"] = cells.patient_ID
    cells["source_cell_type"] = cells.Cluster
    broad = cells.Cluster.replace(
        {
            "Acinar-s": "acinar",
            "Acinar-i": "acinar",
            "Acinar-REG+": "acinar",
            "MUC5B+ Ductal": "ductal",
            "Activated Stellate": "stellate",
            "Quiescent Stellate": "stellate",
        }
    )
    cells["cell_type"] = broad.str.lower().map(
        {**TYPES, "stellate": "Pancreatic stellate cells"}
    )
    matrix, feature_ids = read_count_table(source / "tosti-expr.tsv.gz", cells.index)
    genes = []
    for feature_id in feature_ids:
        symbol, sep, repeated = feature_id.partition("|")
        if not sep or repeated != symbol:
            raise ValueError(
                f"Unexpected UCSC Cell Browser gene identifier: {feature_id}"
            )
        genes.append(symbol)
    info = dict(
        study="tosti-adult",
        accession="EGAS00001004653",
        paper="https://doi.org/10.1053/j.gastro.2020.11.010",
        source_expression_field="Contributor adult single-nucleus Cell Browser integer expression matrix",
        role="external evaluation only",
        selection="All age >=18 nuclei in the author adult atlas. The 1.5-year-old donor, separate neonatal atlas and chronic pancreatitis atlas are excluded.",
        source_cells=len(all_cells),
        donor_context=tosti_donors(source, cells),
        donor_age_years=cells.groupby("donor").age.first().to_dict(),
        donor_labs=cells.groupby("donor").procurement_lab.first().to_dict(),
    )
    return matrix, genes, cells, info


VANGURP_GEO = GEO + "/GSE150nnn/GSE150724/suppl/"
VANGURP = {
    name: (VANGURP_GEO + name, sha256)
    for name, sha256 in {
        "GSE150724_Donor1_barcodes.tsv.gz": "bb40208ddcbb438c638eb32f42c9ff206c838babb916a43417f593030b12e1e1",
        "GSE150724_Donor1_genes.tsv.gz": "8039debe318ec24ba2ed7dbbdccc5ee053177e9fdfdf75b3a678a7e8f50d1c5d",
        "GSE150724_Donor1_matrix.mtx.gz": "c9f604cda31598ce8223f3c9415c38fb5021b3c28af5d3d8dcea3148ed67c244",
        "GSE150724_Donor2_barcodes.tsv.gz": "8bdd571e6a4dee3715577273b839f04fc21c35143f63b4b051f0cb347e62332d",
        "GSE150724_Donor2_genes.tsv.gz": "0c08cb389d28d1b0511bac5566215ff019fa41bde6648c6e34cdace299adfce8",
        "GSE150724_Donor2_matrix.mtx.gz": "00fc4446b7bdb21c47171bc32304a8fd4722fb9513f54c0e69a48144c60c9d71",
        "GSE150724_Donor3_barcodes.tsv.gz": "89f515ef416ce6c51a6ba16189658f7e59a98470259ef5c5eaf8e7f4f6d1e21d",
        "GSE150724_Donor3_genes.tsv.gz": "3ca085851dadbdf56b007f11ca3a0c146f9654feafc521380bbd3b281edaa557",
        "GSE150724_Donor3_matrix.mtx.gz": "b9c8c81f334b7ad8f790e5e29cac41eccf06c300ebb089192888ce226dadf358",
    }.items()
}
VANGURP["vangurp-UMAP.rds"] = (
    "https://gitlab.com/api/v4/projects/hirn-apps%2Fscpancmeta/repository/files/"
    "data%2FUMAP.rds/raw?ref=e164a140593b1d7dc54b6effda1e827d7f53d0d2",
    "04628629169ec202200d99f64c20874c11c152f0ce2fa167851d7bb7ec9fb90d",
)


def vangurp(source):
    # Select only the study's prospective 10x samples from the authors' Shiny atlas.
    query = (
        'a <- readRDS(commandArgs(TRUE)[1])[["vangurp"]]; '
        'write.table(a[c("cid","cell","celltype")], sep="\\t", row.names=FALSE, quote=FALSE)'
    )
    result = subprocess.run(
        ["Rscript", "--vanilla", "-e", query, str(source / "vangurp-UMAP.rds")],
        text=True,
        capture_output=True,
        check=True,
    )
    labels = (
        pd.read_csv(StringIO(result.stdout), sep="\t").set_index("cell").sort_index()
    )
    if (
        not np.array_equal(labels.index, np.arange(1, len(labels) + 1))
        or not labels.cid.is_unique
    ):
        raise ValueError("Invalid van Gurp source cell IDs or column indices")

    records, blocks, genes = [], [], None
    donors = {1: "SAMN11633049", 2: "SAMN11963659", 3: "SAMN12227196"}
    for i, donor in donors.items():
        prefix = f"GSE150724_Donor{i}_"
        with gzip.open(source / (prefix + "genes.tsv.gz"), "rt") as f:
            current_genes = f.read().splitlines()
        if genes is not None and current_genes != genes:
            raise ValueError("Different van Gurp gene axes")
        genes = current_genes
        with gzip.open(source / (prefix + "barcodes.tsv.gz"), "rt") as f:
            identifiers = f.read().splitlines()
        for source_id in identifiers:
            barcode, batch, fraction = source_id.split("_")
            if batch != f"d{i}":
                raise ValueError("Donor code differs between GEO file and barcode")
            # GEO and the Shiny app use different codes for the two sorted libraries.
            library = {"d": "d", "ge": "y"}[fraction]
            records.append((source_id, donor, f"{barcode}_{library}{i+2}"))
        block = io.mmread(source / (prefix + "matrix.mtx.gz"))
        if (
            block.shape != (len(genes), len(identifiers))
            or block.dtype.kind != "i"
            or block.data.min() < 0
            or block.data.max() > np.iinfo(np.int32).max
        ):
            raise ValueError("Invalid GEO count block")
        blocks.append(block.T.tocsr().astype(np.int32))

    cells = pd.DataFrame(records, columns=["cell_id", "donor", "cid"]).set_index(
        "cell_id"
    )
    # Every normalized barcode must also match the independently supplied GEO column order.
    if not np.array_equal(cells.cid, labels.cid):
        raise ValueError("Author barcodes disagree with their matrix column indices")
    cells["source_cell_type"] = labels.celltype.to_numpy()
    cells["cell_type"] = cells.source_cell_type.str.lower().map(
        {**TYPES, "non-endocrine": "OTHER"}
    )
    # Explicit mixed calls may include PP and cannot act as ground-truth negatives.
    keep = cells.source_cell_type != "Multi"
    matrix = sparse.vstack(blocks, format="csr")[keep.to_numpy()]
    info = dict(
        study="van-gurp-enriched",
        accession="GSE150724",
        paper="https://doi.org/10.1038/s41467-022-29588-8",
        source_expression_field="GEO donor-specific 10x Cell Ranger integer counts",
        selection="All three prospective non-diabetic donors and both FACS enrichment fractions. Per-cell Shiny atlas labels with mixed Multi excluded. Enrichment changes the prevalence of PP cells.",
        source_cells=len(cells),
        role="external evaluation only",
    )
    return matrix, genes, cells.loc[keep], info


COHORTS = {
    "camunas-soler": (CAMUNAS, camunas),
    "hpap-fasolino": (HPAP, hpap),
    "tosti-adult": (TOSTI, tosti),
    "van-gurp-enriched": (VANGURP, vangurp),
}


def convert(source, key, target, fetch):
    files, prepare = COHORTS[key]
    check_sources(source, files, fetch)
    matrix, genes, cells, info = prepare(source)
    if (
        not cells.index.is_unique
        or not pd.Index(genes).is_unique
        or matrix.shape != (len(cells), len(genes))
    ):
        raise ValueError(
            "Duplicate identifiers or matrix dimensions inconsistent with annotations"
        )
    cells = cells[["cell_type", "source_cell_type", "donor"]].copy()
    if cells.isna().any().any() or (cells == "").any().any():
        raise ValueError("Missing cell labels or donor IDs")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        dest = Path(tmp) / "study"
        dest.mkdir()
        (dest / "genes.txt").write_text("\n".join(genes) + "\n")
        cells.to_csv(
            dest / "cells.tsv", sep="\t", index_label="cell_id", lineterminator="\n"
        )
        matrix.sort_indices()
        matrix.eliminate_zeros()
        sparse.save_npz(dest / "matrix.npz", matrix)
        info.update(
            species="Human",
            tissue="pancreas",
            expression="counts",
            cells=len(cells),
            genes=len(genes),
            donors=sorted(cells.donor.unique()),
            label_counts=cells.cell_type.value_counts().to_dict(),
            source_label_counts=cells.source_cell_type.value_counts().to_dict(),
            source_files={k: {"url": u, "sha256": h} for k, (u, h) in files.items()},
            file_sha256={f.name: digest(f) for f in dest.iterdir()},
        )
        (dest / "manifest.json").write_text(json.dumps(info, indent=2) + "\n")
        dest.rename(target)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("cohort", choices=COHORTS)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--fetch", action="store_true", help="Download missing verified source files"
    )
    args = cli.parse_args()
    convert(args.source, args.cohort, args.output, args.fetch)
