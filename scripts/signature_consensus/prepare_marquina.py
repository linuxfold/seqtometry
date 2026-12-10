"""Prepare GSE142465 vehicle-control islets as an external sensitivity cohort."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE142nnn/GSE142465/suppl/"
DIGESTS = {
    "Human1_2_correctedTPM_Matrix_genes.txt.gz": "6972587eb307a47ab45a8e333efd98f7b8dd56d732fa03b92cb4fffd73473c48",
    "Human1_2_correctedTPM_Matrix_barcodes.txt.gz": "7912c02c5ebce0a99ef647ff215cf329839e824a6f53a20e00079c803076b9bd",
    "Human1_2_CellAnnotation_final.tsv.gz": "69673ece2017cf740bd19b1dc149aa238a681a8dd79c33148310a393e140bfcd",
    "Human1_2_correctedTPM_Matrix.mtx.gz": "2e122d29c74730661f45583d11532703d3acd63684c618f88e6a7251b1b2356d",
    "Human3_correctedTPM_Matrix_genes.txt.gz": "0a7654025bdb3bb59d33cbe06759317d59efcbb22327a21656942eb4481eb7c0",
    "Human3_correctedTPM_Matrix_barcodes.txt.gz": "4326425d42256a0d1422e96e66499c83cd2b8796543202c9716026674c003649",
    "Human3_CellAnnotation_final.tsv.gz": "394403084ec78c216fbe96c15825bae9f7a9a4a6143b015fc66c91482c311e3f",
    "Human3_correctedTPM_Matrix.mtx.gz": "cd7a251ef40fb2612155e489328ead91a982519227a74b44c46aee9692366d5f"
}
TYPES = {"Gamma": "Gamma (PP) cells", "Alpha": "Alpha cells", "Beta": "Beta cells", "Delta": "Delta cells",
         "Ductal": "Ductal cells", "Acinar": "Acinar cells", "Acinar_like": "Acinar-like",
         "Endothelial": "Endothelial cells", "Endothelial1": "Endothelial cells", "Endothelial2": "Endothelial cells"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    args.source.mkdir(parents=True, exist_ok=True)
    all_genes, cells, matrices, receipts = {}, [], [], {}
    for group in ("Human1_2", "Human3"):
        def source(suffix):
            name = f"{group}_{suffix}"
            path = args.source / name
            url = f"{ROOT}GSE142465_{name}"
            if args.fetch and not path.exists():
                with TemporaryDirectory(dir=args.source) as tmp:
                    download = Path(tmp) / name
                    urlretrieve(url, download)
                    with download.open("rb") as stream:
                        if file_digest(stream, "sha256").hexdigest() != DIGESTS[name]:
                            raise ValueError(f"Downloaded file changed: {name}")
                    download.rename(path)
            with path.open("rb") as f:
                digest = file_digest(f, "sha256").hexdigest()
            if digest != DIGESTS[name]:
                raise ValueError(f"Source file changed: {name}")
            receipts[name] = dict(url=url, sha256=digest)
            return path

        def vector(suffix):
            with gzip.open(source(suffix), "rt") as f:
                return f.read().splitlines()

        genes = vector("correctedTPM_Matrix_genes.txt.gz")
        ids = vector("correctedTPM_Matrix_barcodes.txt.gz")
        if len(set(genes)) != len(genes) or len(set(ids)) != len(ids):
            raise ValueError("Duplicate source axis")
        g_index = np.array([all_genes.setdefault(g, len(all_genes)) for g in genes])
        with gzip.open(source("CellAnnotation_final.tsv.gz"), "rt") as f:
            selected = {r["rn"]: r for r in csv.DictReader(f, delimiter="\t") if r["treatment"] == "DMSO"
                        and r["spikeIn"] == "NA" and r["nGene.doublet"] == "Keep" and r["celltype"] in TYPES}
        if not selected.keys() <= set(ids):
            raise ValueError("Unmatched vehicle-control annotations")
        row_map = np.full(len(ids), -1)
        for i, barcode in enumerate(ids):
            if barcode in selected:
                row = selected[barcode]
                row_map[i] = len(cells)
                cells.append(dict(cell_id=f"{group}:{barcode}", donor="III" if group == "Human3" else row["replicate"], sample=row["sample"],
                                  author_label=row["celltype"], cell_type=TYPES[row["celltype"]]))
        path = source("correctedTPM_Matrix.mtx.gz")
        with gzip.open(path, "rt") as f:
            if f.readline().strip() != "%%MatrixMarket matrix coordinate real general":
                raise ValueError("Unexpected matrix format")
            n, m, expected = map(int, f.readline().split())
            if (n, m) != (len(genes), len(ids)):
                raise ValueError("Mismatched expression axes")
            total = 0
            for frame in pd.read_csv(f, sep=" ", names=["gene", "cell", "value"], chunksize=1000000):
                total += len(frame)
                mapped = row_map[frame.cell.to_numpy() - 1]
                keep = mapped >= 0
                matrices.append((mapped[keep], g_index[frame.gene.to_numpy()[keep] - 1], frame.value.to_numpy()[keep]))
            if total != expected:
                raise ValueError("Incomplete source matrix")
    rows, cols, values = (np.concatenate(x) for x in zip(*matrices))
    matrix = sparse.csr_matrix((values, (rows, cols)), shape=(len(cells), len(all_genes)))
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ValueError("Unexpected negative/nonfinite corrected expression")
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    matrix = matrix.multiply((10000.0 / np.maximum(totals, 1.0))[:, None]).tocsr()
    np.log1p(matrix.data, out=matrix.data)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        output = Path(tmp) / "dataset"
        output.mkdir()
        sparse.save_npz(output / "matrix.npz", matrix)
        (output / "genes.txt").write_text("\n".join(all_genes) + "\n")
        with (output / "cells.tsv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=cells[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(cells)
        manifest = dict(species="Human", study="marquina", tissue="Pancreas", expression="log_normalized",
                        description="Library-size normalization to 10,000 and log1p of the author's nonnegative linear, contamination-corrected expression. DMSO vehicle controls, Keep QC, primary named celltype annotations. Excludes spike-in cells and unassigned clusters.",
                        doi="10.1186/s13059-020-02006-2", accession="GSE142465", sources=receipts,
                        counts=Counter(r["cell_type"] for r in cells), donor_counts=Counter(r["donor"] for r in cells))
        (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        output.rename(args.output)


if __name__ == "__main__":
    main()
