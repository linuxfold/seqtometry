"""Convert independent human liver studies using published expression and annotations."""

import argparse
import csv
import gzip
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import h5py
import numpy as np
from scipy import sparse

from prepare_lung import column, digest, select_rows, write


GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115469/suppl/"
CXG = "https://datasets.cellxgene.cziscience.com/"
FILES = {
    "GSE115469_Data.csv.gz": (
        GEO + "GSE115469_Data.csv.gz",
        "9d20630b98dba970ef3ec616d48a18857d94aa38e29886ab358a6dbdb10cbdde",
    ),
    "GSE115469_CellClusterType.txt.gz": (
        GEO + "GSE115469_CellClusterType.txt.gz",
        "a83f30e231059abeed2e1a95c4a0677fcdeea905d80ecc3a8d7eb3371bb2ad07",
    ),
    "tabula.h5ad": (
        CXG + "a4b3a49e-062b-4e3f-8915-02f40607651f.h5ad",
        "bfdd75acc579482c9f0948a24634055cb99c3672e181d526cb837d0702e9113c",
    ),
    "guilliams.h5ad": (
        CXG + "a2ebec68-7e59-4c44-a88f-c9ef87139d2e.h5ad",
        "91ef856599cbd58e93540559c97702cc56121e999006ac0e7ce7dd71d081916d",
    ),
    "annot_humanAll.csv": (
        "https://livercellatlas.org/data_files/toDownload/annot_humanAll.csv",
        "993ec614e71e574ed68c350be59ed9d0c082626a6a65b1be7758325f120fca4f",
    ),
}

MACPARLAND = {
    **{f"Hepatocyte_{k}": "Hepatocytes" for k in range(1, 7)},
    "Central_venous_LSECs": "Liver sinusoidal endothelial cells",
    "Periportal_LSECs": "Liver sinusoidal endothelial cells",
    "Portal_endothelial_Cells": "Endothelial cells",
    "Hepatic_Stellate_Cells": "Hepatic stellate cells",
    "Cholangiocytes": "Cholangiocytes",
    "Inflammatory_Macrophage": "Macrophages",
    "Non-inflammatory_Macrophage": "Macrophages",
    "Mature_B_Cells": "B cells",
    "Plasma_Cells": "Plasma cells",
    "alpha-beta_T_Cells": "T cells",
    "gamma-delta_T_Cells_1": "Gamma delta T cells",
    "gamma-delta_T_Cells_2": "Gamma delta T cells",
}

TABULA = {
    "hepatocyte": "Hepatocytes",
    "cholangiocyte": "Cholangiocytes",
    "intrahepatic cholangiocyte": "Cholangiocytes",
    "hepatic stellate cell": "Hepatic stellate cells",
    "endothelial cell": "Endothelial cells",
    "macrophage": "Macrophages",
    "monocyte": "Monocytes",
    "classical monocyte": "Monocytes",
    "intermediate monocyte": "Monocytes",
    "b cell": "B cells",
    "t cell": "T cells",
    "plasma cell": "Plasma cells",
    "natural killer cell": "NK cells",
    "nk cell": "NK cells",
    "mature nk t cell": "Natural killer T cells",
    "nk t cell": "Natural killer T cells",
    "fibroblast": "Fibroblasts",
    "mast cell": "Mast cells",
    "neutrophil": "Neutrophils",
    "dendritic cell": "Dendritic cells",
}


def source_files(cache, names):
    cache.mkdir(parents=True, exist_ok=True)
    files = []
    for name in names:
        url, sha = FILES[name]
        path = cache / name
        if not path.exists():
            with TemporaryDirectory(dir=cache) as tmp:
                staged = Path(tmp) / name
                with urlopen(url, timeout=120) as response, staged.open("wb") as stream:
                    shutil.copyfileobj(response, stream, length=1024 * 1024)
                if digest(staged) != sha:
                    raise ValueError(f"Unexpected download checksum for {name}")
                staged.replace(path)
        elif digest(path) != sha:
            raise ValueError(f"Unexpected checksum for {name}")
        files.append(dict(name=name, url=url, sha256=sha))
    return files


def macparland(cache, output):
    data, annotations = "GSE115469_Data.csv.gz", "GSE115469_CellClusterType.txt.gz"
    files = source_files(cache, [data, annotations])
    with gzip.open(cache / annotations, "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    cells = {r["CellName"]: r for r in rows}
    genes, blocks, pending = [], [], []
    with gzip.open(cache / data, "rt") as f:
        ids = next(csv.reader([next(f)]))[1:]
        if set(ids) != set(cells) or len(rows) != len(cells):
            raise ValueError("The expression and annotation barcodes do not agree")
        for line in f:
            gene, values = line.split(",", 1)
            genes.append(gene.strip('"'))
            row = np.fromstring(values, sep=",")
            if len(row) != len(ids):
                raise ValueError(f"Invalid expression row for {gene}")
            pending.append(row)
            if len(pending) == 128:
                blocks.append(sparse.csr_matrix(np.vstack(pending)))
                pending.clear()
    if pending:
        blocks.append(sparse.csr_matrix(np.vstack(pending)))
    matrix = sparse.vstack(blocks, format="csc").T.tocsr()
    labels = [cells[i]["CellType"] for i in ids]
    meta = dict(
        tissue="liver",
        study="macparland",
        accession="GSE115469",
        publication="https://doi.org/10.1038/s41467-018-06318-7",
        sources=files,
        expression="log_normalized",
        expression_field="Author scran-normalized log2CPM, unchanged",
        inclusion="All five published donor liver samples passing the authors' QC.",
    )
    write(
        output,
        "macparland",
        meta,
        matrix,
        genes,
        ids,
        [MACPARLAND.get(k, "OTHER") for k in labels],
        labels,
        [cells[i]["Sample"] for i in ids],
    )


def gene_symbols(matrix, var):
    symbols = column(var, "feature_name")
    keep = np.flatnonzero(
        (column(var, "feature_reference") == "NCBITaxon:9606") & (symbols != "")
    )
    genes, inverse = np.unique(symbols[keep], return_inverse=True)
    projection = sparse.csr_matrix(
        (np.ones(len(keep), dtype=np.int32), (keep, inverse)),
        shape=(len(symbols), len(genes)),
    )
    if (
        matrix.nnz == 0
        or np.any(matrix.data < 0)
        or not np.all(matrix.data == np.rint(matrix.data))
    ):
        raise ValueError("Expected nonnegative integer RNA counts")
    return matrix.astype(np.int64) @ projection, genes


GUILLIAMS = {
    label: label
    for label in (
        "T cells",
        "B cells",
        "Hepatocytes",
        "Macrophages",
        "Neutrophils",
        "Endothelial cells",
        "Fibroblasts",
        "Plasma cells",
        "Cholangiocytes",
        "Basophils",
    )
}
GUILLIAMS.update(
    {
        "Resident NK": "NK cells",
        "cDC1s": "Dendritic cells",
        "cDC2s": "Dendritic cells",
        "Mig.cDCs": "Dendritic cells",
        "pDCs": "Plasmacytoid dendritic cells",
    }
)


def atlas(cache, output, study):
    tabula = study == "tabula"
    name = study + ".h5ad"
    files = source_files(cache, [name] if tabula else [name, "annot_humanAll.csv"])
    with h5py.File(cache / name) as f:
        obs = f["obs"]
        normal = column(obs, "disease") == "normal"
        if tabula:
            selected = np.flatnonzero(normal & (column(obs, "method") == "10X"))
            label_field = "free_annotation"
        else:
            selected = np.flatnonzero(
                normal
                & (column(obs, "diet") == "Lean")
                & (column(obs, "typeSample") == "scRnaSeq")
            )
            label_field = "author_cell_type"
        matrix, genes = gene_symbols(select_rows(f["raw/X"], selected), f["raw/var"])
        ids = column(obs, obs.attrs["_index"])[selected]
        labels = column(obs, label_field)[selected]
        donors = column(obs, "donor_id")[selected]
    if tabula:
        slug, accession, doi = (
            "tabula-sapiens",
            "6d41668c-168c-4500-b06a-4674ccf3e19d",
            "10.1126/science.abl4896",
        )
        subset, mapping = (
            "Normal 10x cells in the liver-only mirror of Tabula Sapiens.",
            TABULA,
        )
    else:
        with (cache / "annot_humanAll.csv").open(newline="") as stream:
            original = {
                row["cell"]: (row["annot"], row["patient"])
                for row in csv.DictReader(stream)
                if row["diet"] == "Lean" and row["typeSample"] == "scRnaSeq"
            }
        if dict(zip(ids, zip(labels, donors))) != original:
            raise ValueError(
                "Guilliams author annotations or donors differ from the RNA archive"
            )
        slug, accession, doi = "guilliams", "GSE192742", "10.1016/j.cell.2021.12.018"
        subset, mapping = (
            "Normal liver, author-designated lean donors, scRNA-seq only.",
            GUILLIAMS,
        )
    meta = dict(
        tissue="liver",
        study=slug,
        accession=accession,
        publication="https://doi.org/" + doi,
        sources=files,
        expression="counts",
        expression_field="raw/X, merged by human gene symbol",
        inclusion=subset,
    )
    write(
        output,
        slug,
        meta,
        matrix,
        genes,
        ids,
        [mapping.get(k, "OTHER") for k in labels],
        labels,
        donors,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=["macparland", "tabula", "guilliams"])
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.study == "macparland":
        macparland(args.cache, args.output)
    else:
        atlas(args.cache, args.output, args.study)
