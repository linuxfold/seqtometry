"""Extract native lung expression by independent publication from scIB and HLCA.

Requires h5py, NumPy and SciPy. Download the corresponding H5AD at the immutable
SCIB_URL / HLCA_URL below, then run this script once per source in a new output
directory. The source study, protocols, original labels and checksums remain in
each export. The three scIB protocols all belong to one Vieira Braga publication.
"""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import h5py
import numpy as np
from scipy import sparse

SCIB_URL = "https://ndownloader.figshare.com/files/24539942"
HLCA_URL = "https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad"
SCIB_LABELS = {
    "B cell": "B cells",
    "Basal 1": "Basal cells",
    "Basal 2": "Basal cells",
    "Ciliated": "Ciliated cells",
    "Dendritic cell": "Dendritic cells",
    "Endothelium": "Endothelial cells",
    "Fibroblast": "Fibroblasts",
    "Ionocytes": "Ionocytes",
    "Lymphatic": "Endothelial cells",
    "Macrophage": "Macrophages",
    "Mast cell": "Mast cells",
    "Neutrophil_CD14_high": "Neutrophils",
    "Neutrophils_IL1R2": "Neutrophils",
    "Secretory": "OTHER",
    "T/NK cell": "OTHER",
    "Type 1": "Pulmonary alveolar type I cells",
    "Type 2": "Pulmonary alveolar type II cells",
}


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def column(table, key):
    field = table[key]
    if isinstance(field, h5py.Group):
        return np.append(field["categories"].asstr()[:], "Unknown")[field["codes"][:]]
    if "__categories" in table and key in table["__categories"]:
        return np.append(table["__categories"][key].asstr()[:], "Unknown")[field[:]]
    return field.asstr()[:]


def select_rows(group, rows):
    """Read only contiguous selected row ranges from the on-disk CSR matrix."""
    if group.attrs["encoding-type"] != "csr_matrix":
        raise ValueError("Expected a CSR expression matrix")
    shape = tuple(group.attrs["shape"])
    ptr = group["indptr"][:].astype(np.int64)
    local = np.r_[0, np.cumsum(ptr[rows + 1] - ptr[rows], dtype=np.int64)]
    data = np.empty(local[-1], dtype=group["data"].dtype)
    indices = np.empty(local[-1], dtype=group["indices"].dtype)
    starts = np.r_[0, np.flatnonzero(np.diff(rows) != 1) + 1, len(rows)]
    for first, end in zip(starts[:-1], starts[1:]):
        left, right = ptr[rows[first]], ptr[rows[end - 1] + 1]
        data[local[first] : local[end]] = group["data"][left:right]
        indices[local[first] : local[end]] = group["indices"][left:right]
    x = sparse.csr_matrix((data, indices, local), shape=(len(rows), shape[1]))
    x.eliminate_zeros()
    return x


def write(output, slug, meta, matrix, genes, barcodes, labels, source_labels, batches):
    if (
        matrix.shape != (len(labels), len(genes))
        or any(len(col) != len(labels) for col in (barcodes, source_labels, batches))
        or np.any(matrix.data < 0)
        or not np.all(np.isfinite(matrix.data))
    ):
        raise ValueError("Invalid expression or metadata shape")
    if len(set(genes)) != len(genes) or len(set(barcodes)) != len(barcodes):
        raise ValueError("Duplicate genes or cell identifiers")
    output.mkdir(exist_ok=True, parents=True)
    tissue = meta.get("tissue", "lung")
    dest = output / f"{tissue}-{slug}"
    if dest.exists():
        raise FileExistsError(dest)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp) / dest.name
        folder.mkdir()
        (folder / "genes.txt").write_text("".join(f"{g}\n" for g in genes))
        with (folder / "cells.tsv").open("w", newline="") as stream:
            w = csv.writer(stream, delimiter="\t", lineterminator="\n")
            w.writerow(["cell_id", "cell_type", "source_cell_type", "source_batch"])
            w.writerows(zip(barcodes, labels, source_labels, batches))
        sparse.save_npz(folder / "matrix.npz", matrix)
        meta.update(
            species="Human",
            tissue=tissue,
            cells=matrix.shape[0],
            genes=matrix.shape[1],
            nonzero=matrix.nnz,
            label_counts=Counter(labels),
            source_label_counts=Counter(source_labels),
            source_batches=sorted(set(batches)),
            file_sha256={p.name: digest(p) for p in sorted(folder.iterdir())},
        )
        (folder / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
        folder.rename(dest)
        print(dest, matrix.shape, flush=True)


def scib(path, output):
    if digest(path, "md5") != "aac0832c3e3413ae279343f5de02a2c6":
        raise ValueError("scIB release checksum differs")
    meta = dict(
        study="vieira-braga",
        accession="GSE130148 and author-supplied 10x samples",
        expression="log_normalized",
        source_expression_field="X",
        study_url="https://doi.org/10.1038/s41591-019-0468-5",
        benchmark_paper="https://doi.org/10.1038/s41592-021-01336-8",
        source_url=SCIB_URL,
        source_sha256=digest(path),
        normalization="Released scran size-factor normalization and log1p. Input to scIB included ambient-RNA-corrected SoupX gene counts for the two 10x cohorts and UMI counts for Drop-seq; no integrated embedding or batch-corrected expression used.",
        selection="All cells and all genes in published scIB lung task. Mixed secretory and T/NK labels kept as OTHER.",
        label_field="cell_type",
        batch_field="batch",
        dataset_doi="https://doi.org/10.6084/m9.figshare.12420968.v8",
    )
    with h5py.File(path) as f:
        obs = f["obs"]
        source = column(obs, "cell_type")
        labels = [SCIB_LABELS[x] for x in source]
        write(
            output,
            "vieira-braga",
            meta,
            select_rows(f["X"], np.arange(len(source))),
            f["var/index"].asstr()[:],
            obs["index"].asstr()[:],
            labels,
            source,
            column(obs, "batch"),
        )


# Only original author labels with a clear catalogue equivalent are pooled.
# Unlisted mixed/uncertain classes still contribute background expression.
HLCA_LABELS = {
    "Pulmonary alveolar type I cells": [
        "Alveolar Epithelial Type 1",
        "Alveolar epithelial type 1 cells",
        "8 AT1",
    ],
    "Pulmonary alveolar type II cells": [
        "Alveolar Epithelial Type 2",
        "Signaling Alveolar Epithelial Type 2",
        "Alveolar epithelial type 2 cells",
        "6 AT2",
    ],
    "Basal cells": [
        "Basal",
        "Proximal Basal",
        "Proliferating Basal",
        "Differentiating Basal",
    ],
    "Ciliated cells": [
        "Ciliated",
        "Proximal Ciliated",
        "Ciliated cells",
        "9 Ciliated Cell",
    ],
    "Clara cells": ["Club", "12 Club"],
    "Airway goblet cells": ["Goblet"],
    "Airway smooth muscle cells": ["Airway Smooth Muscle"],
    "Vascular smooth muscle cells": ["Vascular Smooth Muscle"],
    "Fibroblasts": ["Adventitial Fibroblast", "Alveolar Fibroblast", "Lipofibroblast"],
    "Myofibroblasts": ["Myofibroblast"],
    "Pericytes": ["Pericyte"],
    "Mesothelial cells": ["Mesothelial"],
    "Ionocytes": ["Ionocyte"],
    "Neuroendocrine cells": ["Neuroendocrine"],
    "Endothelial cells": [
        "Artery",
        "Vein",
        "Bronchial Vessel 1",
        "Bronchial Vessel 2",
        "Capillary",
        "Capillary Aerocyte",
        "Capillary Intermediate 1",
        "Capillary Intermediate 2",
        "Lymphatic",
        "Lymphatics",
        "Endothelial cells",
        "11 Lymphatic endothelial",
        "4 Endothelial",
    ],
    "B cells": ["B"],
    "Plasma cells": ["Plasma"],
    "NK cells": ["Natural Killer"],
    "Natural killer T cells": ["Natural Killer T"],
    "T cells": [
        "CD4+ Memory/Effector T",
        "CD4+ Naive T",
        "CD8+ Memory/Effector T",
        "CD8+ Naive T",
        "2 T-Cell",
    ],
    "Mast cells": ["Mast cells", "13 Mast cell"],
    "Dendritic cells": [
        "EREG+ Dendritic",
        "IGSF21+ Dendritic",
        "TREM2+ Dendritic",
        "Myeloid Dendritic Type 1",
        "Myeloid Dendritic Type 2",
        "Dendritic cells",
        "10 Dendritic cell",
    ],
    "Plasmacytoid dendritic cells": ["Plasmacytoid Dendritic"],
    "Macrophages": [
        "Macrophage",
        "Proliferating Macrophage",
        "Alveolar macrophages",
        "Macrophages, proliferating",
        "Not-alveolar macrophages",
        "0 FABP4hi Macrophage",
        "1 SPP1hi Macrophage",
    ],
    "Monocytes": [
        "Classical Monocyte",
        "Intermediate Monocyte",
        "Nonclassical Monocyte",
        "OLR1+ Classical Monocyte",
        "Monocytes",
        "3 FCN1hi monocyte",
    ],
}
HLCA_STUDIES = {
    "Krasnow_2020": (
        "travaglini",
        "syn21041850",
        "https://doi.org/10.1038/s41586-020-2922-4",
    ),
    "Misharin_Budinger_2018": (
        "reyfman",
        "GSE122960/GSE121611",
        "https://doi.org/10.1164/rccm.201712-2410OC",
    ),
    "Lafyatis_Rojas_2019": (
        "morse",
        "GSE128033",
        "https://doi.org/10.1183/13993003.02441-2018",
    ),
}


def split_counts(group, studies, gene_ids, gene_count):
    # The HLCA interleaves barcodes from different publications. Read each
    # contiguous chunk of compressed HDF5 only once, then split its CSR rows.
    parts = {name: [] for name in HLCA_STUDIES}
    shape = tuple(group.attrs["shape"])
    if group.attrs["encoding-type"] != "csr_matrix" or shape[0] != len(studies):
        raise ValueError("Invalid raw.X matrix")
    ptr = group["indptr"][:].astype(np.int64)
    for start in range(0, len(studies), 2048):
        end = min(start + 2048, len(studies))
        left, right = ptr[start], ptr[end]
        data = group["data"][left:right]
        if (
            not np.all(np.isfinite(data))
            or np.any(data < 0)
            or not np.all(data == np.rint(data))
            or np.any(data > np.iinfo(np.uint32).max)
        ):
            raise ValueError("Expected untransformed nonnegative integer counts")
        block = sparse.csr_matrix(
            (
                data.astype(np.uint32),
                gene_ids[group["indices"][left:right]],
                ptr[start : end + 1] - left,
            ),
            shape=(end - start, gene_count),
        )
        block.sum_duplicates()
        block.eliminate_zeros()
        if data.sum(dtype=np.float64) != block.sum(dtype=np.uint64):
            raise ValueError("Symbol collapsing changed count mass")
        for name in parts:
            mask = studies[start:end] == name
            if mask.any():
                parts[name].append(block[mask])
    return parts


def hlca(path, output):
    expected = "1cbdde1e513a31bdb6a3f70296e2d0612760d2af4032e239c94596ea87b44007"
    if digest(path) != expected:
        raise ValueError("HLCA release checksum differs")
    mapping = {
        label: canonical
        for canonical, labels in HLCA_LABELS.items()
        for label in labels
    }
    with h5py.File(path) as f:
        obs = f["obs"]
        study = column(obs, "study")
        source = column(obs, "original_ann_nonharmonized")
        barcodes = column(obs, "_index")
        batch = column(obs, "sample")
        protocol = column(obs, "assay")
        donors = column(obs, "donor_id")
        raw_symbols = column(f["raw/var"], "feature_name")
        genes = list(dict.fromkeys(raw_symbols))
        gene_index = {g: i for i, g in enumerate(genes)}
        gene_ids = np.array([gene_index[g] for g in raw_symbols], dtype=np.int32)
        parts = split_counts(f["raw/X"], study, gene_ids, len(genes))
        for name, (slug, acc, url) in HLCA_STUDIES.items():
            mask = study == name
            labels = [mapping.get(x, "OTHER") for x in source[mask]]
            meta = dict(
                study=slug,
                source_study=name,
                accession=acc,
                study_url=url,
                expression="counts",
                source_expression_field="raw.X",
                source_url=HLCA_URL,
                source_sha256=expected,
                dataset_doi="https://doi.org/10.1038/s41591-023-02327-2",
                label_field="original_ann_nonharmonized",
                batch_field="sample",
                source_assays=sorted(set(protocol[mask])),
                donor_count=len(set(donors[mask])),
                source_feature_count=len(raw_symbols),
                normalization="Untransformed, nonnegative integer gene counts. Ensembl features sharing a published gene symbol were summed, with total counts checked in every block.",
                selection="All cells of this original publication in the healthy HLCA core. Only original author labels supplied targets. All ambiguous or mixed labels stayed as OTHER. The core reuses data from Vieira Braga, so other studies carrying those cohorts were excluded.",
            )
            write(
                output,
                slug,
                meta,
                sparse.vstack(parts.pop(name), format="csr"),
                genes,
                barcodes[mask],
                labels,
                source[mask],
                batch[mask],
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=["scib", "hlca"])
    parser.add_argument("h5ad", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.source == "scib":
        scib(args.h5ad, args.output)
    else:
        hlca(args.h5ad, args.output)
