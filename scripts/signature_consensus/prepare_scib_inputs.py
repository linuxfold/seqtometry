"""Extract study-disjoint expression references from the two public scIB human RNA benchmarks."""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

import h5py
import numpy as np
from scipy import sparse

DATASET_DOI = "https://doi.org/10.6084/m9.figshare.12420968.v8"
BENCHMARK_PAPER = "https://doi.org/10.1038/s41592-021-01336-8"
FILES = {
    "pancreas": (24539828, "5aa155652b998c90395a0c9bd731b4b3"),
    "immune": (25717328, "482a6a3117432d41a46effd8376b8ee0"),
}
# Different inDrop donor labels came from the same original Baron study.
PANCREAS_STUDIES = {
    "grun": (["celseq"], "GSE81076"),
    "muraro": (["celseq2"], "GSE85241"),
    "lawlor": (["fluidigmc1"], "GSE86469"),
    "baron": (["inDrop1", "inDrop2", "inDrop3", "inDrop4"], "GSE84133"),
    "segerstolpe": (["smartseq2"], "E-MTAB-5061"),
    "xin": (["smarter"], "GSE81608"),
}
PANCREAS_LABELS = {
    "acinar": "Acinar cells",
    "activated_stellate": "Pancreatic stellate cells",
    "alpha": "Alpha cells",
    "beta": "Beta cells",
    "delta": "Delta cells",
    "ductal": "Ductal cells",
    "endothelial": "Endothelial cells",
    "epsilon": "Epsilon cells",
    "gamma": "Gamma (PP) cells",
    "macrophage": "Macrophages",
    "mast": "Mast cells",
    "quiescent_stellate": "Pancreatic stellate cells",
    "schwann": "Schwann cells",
    "t_cell": "T cells",
}

IMMUNE_STUDIES = {
    "10x": (
        ["10X"],
        "https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0",
    ),
    "freytag": (["Freytag"], "GSE115189"),
    "oetjen": (["Oetjen_A", "Oetjen_P", "Oetjen_U"], "GSE120221"),
    "sun": (
        ["Sun_sample1_CS", "Sun_sample2_KC", "Sun_sample3_TB", "Sun_sample4_TC"],
        "GSE128066",
    ),
    "villani": (["Villani"], "GSE94820"),
}
# Broad lineage labels preserve specificity of the published annotations.
# Unmatched progenitors and mature erythrocytes remain negative/background cells.
IMMUNE_LABELS = {
    "CD4+ T cells": "T cells",
    "CD8+ T cells": "T cells",
    "CD10+ B cells": "B cells",
    "CD20+ B cells": "B cells",
    "CD14+ Monocytes": "Monocytes",
    "CD16+ Monocytes": "Monocytes",
    "Erythrocytes": "OTHER",
    "Erythroid progenitors": "Erythroid-like and erythroid precursor cells",
    "HSPCs": "OTHER",
    "Megakaryocyte progenitors": "OTHER",
    "Monocyte progenitors": "OTHER",
    "Monocyte-derived dendritic cells": "Dendritic cells",
    "NK cells": "NK cells",
    "NKT cells": "Natural killer T cells",
    "Plasma cells": "Plasma cells",
    "Plasmacytoid dendritic cells": "Plasmacytoid dendritic cells",
}
REPRODUCIBILITY = "https://github.com/theislab/scib-reproducibility/tree/3afbffd3674726e5146797be21cf6bd7470a2c5f/notebooks/data_preprocessing"


def digest(path, algorithm="sha256"):
    obj = hashlib.new(algorithm)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            obj.update(block)
    return obj.hexdigest()


def categorical(df, name):
    column = df[name]
    if "__categories" in df and name in df["__categories"]:
        codes = column[:]
        if np.any(codes < 0):
            raise ValueError(f"Missing categories in {name}")
        return df["__categories"][name].asstr()[:][codes]
    return column.asstr()[:]


def read_matrix(source):
    if isinstance(source, h5py.Dataset):
        return sparse.vstack(
            [
                sparse.csr_matrix(source[i : i + 256])
                for i in range(0, source.shape[0], 256)
            ],
            format="csr",
        )
    shape = tuple(source.attrs["shape"])
    data = (source["data"][:], source["indices"][:], source["indptr"][:])
    constructor = (
        sparse.csc_matrix
        if source.attrs.get("encoding-type") == "csc_matrix"
        else sparse.csr_matrix
    )
    return constructor(data, shape=shape).tocsr()


def accession_url(accession):
    if accession.startswith("GSE"):
        return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + accession
    if accession.startswith("E-MTAB-"):
        return "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/" + accession
    return accession


def convert(tissue, source_path, destination):
    identifier, expected_md5 = FILES[tissue]
    if digest(source_path, "md5") != expected_md5:
        raise ValueError(f"Unexpected scIB {tissue} H5AD checksum")
    sha = digest(source_path)
    with h5py.File(source_path) as f:
        obs = f["obs"]
        ids = obs[obs.attrs["_index"]].asstr()[:]
        genes = f["var"][f["var"].attrs["_index"]].asstr()[:]
        if tissue == "pancreas":
            studies, harmonized = PANCREAS_STUDIES, PANCREAS_LABELS
            batch_field, label_field = "tech", "celltype"
        else:
            studies, harmonized = IMMUNE_STUDIES, IMMUNE_LABELS
            batch_field, label_field = "batch", "final_annotation"
            if set(categorical(obs, "species")) != {"Human"}:
                raise ValueError("Expected a human-only atlas")
            study_labels = categorical(obs, "study")
        labels = categorical(obs, label_field)
        batches = categorical(obs, batch_field)
        matrix = read_matrix(f["X"])
        transform = "log_normalized"
        matrix_field = "X"
    if set(batches) != {item for values, _ in studies.values() for item in values}:
        raise ValueError(f"Unexpected batches: {sorted(set(batches))}")
    if set(labels) - harmonized.keys():
        raise ValueError(
            f"Unmapped source labels: {sorted(set(labels) - harmonized.keys())}"
        )
    if len(set(ids)) != len(ids) or len(set(genes)) != len(genes) or not all(genes):
        raise ValueError("Expected unique source cell IDs and gene symbols")
    if (
        matrix.shape != (len(ids), len(genes))
        or not np.isfinite(matrix.data).all()
        or np.any(matrix.data < 0)
    ):
        raise ValueError("Invalid native expression dimensions or values")
    if not all(gene in set(genes) for gene in ("ACTB", "B2M", "GAPDH")):
        raise ValueError("Expected human gene symbols")
    destination.mkdir(parents=True, exist_ok=True)
    for study, (source_batches, accession) in studies.items():
        output = destination / f"{tissue}-{study}"
        if output.exists():
            raise FileExistsError(output)
        rows = np.flatnonzero(np.isin(batches, source_batches))
        if tissue == "immune" and {key.lower() for key in study_labels[rows]} != {
            study
        }:
            raise ValueError(f"Source study conflicts with batch mapping for {study}")
        study_matrix = matrix[rows]
        normalization = {
            "villani": "Natural log1p of published TPM (RSEM).",
            "xin": "Natural log1p of published RPKM (size factor 1).",
        }.get(
            study,
            "Published nonintegrated scran size-factor normalization and natural log1p.",
        )
        anatomy = (
            "pancreas"
            if tissue == "pancreas"
            else ("bone marrow" if study == "oetjen" else "peripheral blood")
        )
        with tempfile.TemporaryDirectory(dir=destination, prefix=".extract-") as tmp:
            staged = Path(tmp) / "study"
            staged.mkdir()
            sparse.save_npz(staged / "matrix.npz", study_matrix)
            (staged / "genes.txt").write_text("\n".join(genes) + "\n")
            with (staged / "cells.tsv").open("w", newline="") as cells:
                writer = csv.writer(cells, delimiter="\t", lineterminator="\n")
                writer.writerow(
                    ["cell_id", "cell_type", "source_cell_type", "source_batch"]
                )
                for i in rows:
                    writer.writerow(
                        [ids[i], harmonized[labels[i]], labels[i], batches[i]]
                    )
            manifest = {
                "species": "Human",
                "study": study,
                "tissue": tissue,
                "accession": accession,
                "transform": transform,
                "expression_transform": transform,
                "source_expression_field": matrix_field,
                "normalization": normalization,
                "study_url": accession_url(accession),
                "dataset_doi": DATASET_DOI,
                "benchmark_paper": BENCHMARK_PAPER,
                "source_url": f"https://ndownloader.figshare.com/files/{identifier}",
                "source_md5": expected_md5,
                "source_sha256": sha,
                "batch_field": batch_field,
                "source_batches": source_batches,
                "label_field": label_field,
                "anatomical_tissue": anatomy,
                "preprocessing_source": REPRODUCIBILITY,
                "cells": len(rows),
                "genes": len(genes),
                "nonzero": study_matrix.nnz,
                "selection": "All published cells and gene symbols in this study; no additional QC or sampling.",
                "source_label_counts": dict(sorted(Counter(labels[rows]).items())),
                "label_counts": dict(
                    sorted(Counter(harmonized[label] for label in labels[rows]).items())
                ),
                "file_sha256": {p.name: digest(p) for p in sorted(staged.iterdir())},
            }
            (staged / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
            staged.rename(output)
        print(f"{output.name}: {study_matrix.shape}", flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tissue", choices=FILES)
    cli.add_argument("destination", type=Path)
    cli.add_argument("--source", type=Path, help="An existing official .h5ad file")
    args = cli.parse_args()
    if args.source is not None:
        convert(args.tissue, args.source, args.destination)
        return
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / "source.h5ad"
        url = f"https://ndownloader.figshare.com/files/{FILES[args.tissue][0]}"
        with urlopen(url, timeout=600) as src, source.open("wb") as output:
            shutil.copyfileobj(src, output)
        convert(args.tissue, source, args.destination)


if __name__ == "__main__":
    main()
