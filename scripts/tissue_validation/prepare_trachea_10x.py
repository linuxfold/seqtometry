#!/usr/bin/env python3
"""Extract the official Tabula Muris Senis trachea or pancreas 10x counts and labels."""

import argparse
import csv
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

import h5py
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix


ARTICLE_URL = "https://doi.org/10.6084/m9.figshare.12654728.v1"
PAPER_URL = "https://doi.org/10.1038/s41586-020-2496-1"
RELEASES = {
    "trachea": {
        "file": "https://ndownloader.figshare.com/files/23872655",
        "sha256": "194191b9a5331da614faf7660bb2840f79fb3d8bdf2a683b0185bc1798b721b5",
        "md5": "1fe6faba991a1a25dcdd555cb4b8c3ae",
    },
    "pancreas": {
        "file": "https://ndownloader.figshare.com/files/23872580",
        "sha256": "0dec88ca26ebf50b5e65071ce4bb257806cddab210579850f737ecf2bdb795b1",
        "md5": "c6fba1219fadd833f9d7c1c6ac231eeb",
    },
}


def split_donors(tissue, donors):
    sizes = Counter(donors)
    if tissue == "trachea":
        pools = sorted(sizes)
        if pools != ["3-M-5/6", "3-M-7/8"]:
            raise ValueError(f"Unexpected pool IDs: {pools}")
        return ({pools[0]: "discovery", pools[1]: "holdout"},
                "Lexicographically first mouse pool for discovery, second for holdout")
    totals = {"discovery": 0, "holdout": 0}
    assignments = {}
    for donor, size in sorted(sizes.items(), key=lambda row: (-row[1], row[0])):
        fold = min(totals, key=totals.get)
        assignments[donor] = fold
        totals[fold] += size
    return (assignments,
            "Assign whole mice in descending barcode-count order to the smaller fold; "
            "break mouse ties by ID and fold ties in favor of discovery")


def hashes(path):
    sha256, md5 = hashlib.sha256(), hashlib.md5()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            sha256.update(block)
            md5.update(block)
    return {"sha256": sha256.hexdigest(), "md5": md5.hexdigest()}


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        csv.writer(output, delimiter="\t", lineterminator="\n").writerows(rows)


def extract(source, dest, tissue="trachea"):
    release = RELEASES[tissue]
    fingerprint = hashes(source)
    if fingerprint != {name: release[name] for name in ("sha256", "md5")}:
        raise ValueError(f"H5AD checksum differs from the official {tissue} release")
    with h5py.File(source, "r") as data:
        obs = data["obs"][:]
        def label(field):
            categories = data[f"uns/{field}_categories"].asstr()[:]
            return [categories[c] if c >= 0 and categories[c] != "nan" else "" for c in obs[field]]

        ids = [name.decode() for name in obs["index"]]
        symbols = [name.decode() for name in data["raw.var"]["index"]]
        donors = label("mouse.id")
        # Fix the split before decoding annotations or reading expression.
        assignments, rule = split_donors(tissue, donors)
        split = [assignments[pool] for pool in donors]
        types = label("cell_ontology_class")
        if not all(types) or set(label("method")) != {"droplet"}:
            raise ValueError("Expected published cell types for all droplet observations")
        if len(set(ids)) != len(ids) or len(set(symbols)) != len(symbols):
            raise ValueError("Expected unique cell IDs and gene symbols")

        group = data["raw.X"]
        counts = group["data"][:]
        if not np.all(np.isfinite(counts) & (counts > 0) & (counts == np.rint(counts))):
            raise ValueError("raw.X must contain positive integer UMI counts")
        matrix = csr_matrix((counts.astype(np.int32), group["indices"][:], group["indptr"][:]),
                            shape=tuple(group.attrs["h5sparse_shape"]))
        if matrix.shape != (len(ids), len(symbols)) or not np.array_equal(
                np.asarray(matrix.sum(axis=1)).ravel(), obs["n_counts"]):
            raise ValueError("Dimensions or cell totals disagree with the source metadata")
        ages, sexes, notes = label("age"), label("sex"), label("free_annotation")

    labels = list(zip(ids, types, donors, split, ages, sexes, notes))
    write_tsv(dest / "labels.tsv", [("cell_id", "cell_type", "donor", "split", "age", "sex",
                                     "free_annotation"), *labels])
    summary = {}
    for name in ["discovery", "holdout", "counts"]:
        rows = np.array([i for i, fold in enumerate(split) if name == "counts" or fold == name])
        folder = dest / name
        folder.mkdir()
        subset = matrix[rows]
        # raw.var provides official gene symbols only. Repeat each in the 10x v2 ID field.
        write_tsv(folder / "genes.tsv", ((symbol, symbol) for symbol in symbols))
        write_tsv(folder / "barcodes.tsv", ((ids[i],) for i in rows))
        mmwrite(str(folder / "matrix.mtx"), subset.transpose(), field="integer", symmetry="general")
        summary[name] = {"cells": len(rows), "genes": len(symbols), "nonzero_counts": subset.nnz,
                         "UMIs": int(subset.sum()), "pools": sorted({donors[i] for i in rows})}
    provenance = {"dataset": f"Tabula Muris Senis, droplet mouse {tissue}",
                  "article": ARTICLE_URL, "paper": PAPER_URL, "file": release["file"],
                  "file_bytes": source.stat().st_size, **fingerprint,
                  "matrix": "raw.X (integer UMI); excludes pre-normalized X",
                  "labels": "obs.cell_ontology_class",
                  "donor": "obs.mouse.id (pooled mice)" if tissue == "trachea" else "obs.mouse.id (individual mice)",
                  "split_rule": rule,
                  "age": sorted(set(ages)), "sex": sorted(set(sexes)),
                  "groups": summary,
                  "class_counts": {cls: types.count(cls) for cls in sorted(set(types))}}
    (dest / "dataset-provenance.json").write_text(json.dumps(provenance, indent=2) + "\n",
                                                   encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory for counts and metadata")
    parser.add_argument("--source", type=Path, help="Reuse the original official H5AD")
    parser.add_argument("--tissue", choices=RELEASES, default="trachea")
    args = parser.parse_args()
    dest = args.destination.resolve()
    if dest.exists():
        parser.error("Choose a new output directory")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{args.tissue}-", dir=dest.parent) as tmp:
        stage = Path(tmp) / "data"
        stage.mkdir()
        source = args.source or Path(tmp) / "source.h5ad"
        if args.source is None:
            with urlopen(RELEASES[args.tissue]["file"], timeout=180) as response, source.open("wb") as output:
                shutil.copyfileobj(response, output)
        extract(source, stage, args.tissue)
        os.rename(stage, dest)


if __name__ == "__main__":
    main()
