"""Audit deposited GSE142465 hormone expression and cell labels by barcode, independent of signature scores."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr

from prepare_lung import digest

HORMONES = ["PPY", "SST", "INS", "GCG"]
TYPES = ["Alpha", "Beta", "Gamma", "Delta"]


def examine(group, sources, manifest):
    def file(suffix):
        path = sources / f"{group}_{suffix}"
        if digest(path) != manifest["sources"][path.name]["sha256"]:
            raise ValueError(f"Source digest mismatch for {path.name}")
        return path

    def axis(suffix):
        with gzip.open(
            file("correctedTPM_Matrix_" + suffix + ".txt.gz"), "rt"
        ) as stream:
            result = pd.Index(stream.read().splitlines())
        if not result.is_unique:
            raise ValueError(f"Duplicate {suffix} in {group}")
        return result

    genes, ids = axis("genes"), axis("barcodes")
    annotation = pd.read_table(
        file("CellAnnotation_final.tsv.gz"), index_col="rn", keep_default_na=False
    )
    if not annotation.index.is_unique or len(annotation.index.difference(ids)):
        raise ValueError(f"Ambiguous or missing GEO barcodes for {group}")
    eligible = annotation[
        (annotation.treatment == "DMSO")
        & (annotation.spikeIn == "NA")
        & (annotation["nGene.doublet"] == "Keep")
        & annotation.celltype.isin(TYPES)
    ].copy()
    selected = ids.get_indexer(eligible.index)
    targets = genes.get_indexer(HORMONES)
    if min(targets) < 0 or min(selected) < 0:
        raise ValueError("Missing feature or observation")
    # Accumulate only four genes plus each source column's sum. MatrixMarket indices are one-based.
    total = np.zeros(len(ids))
    four = np.zeros((len(ids), len(HORMONES)))
    seen = 0
    with gzip.open(file("correctedTPM_Matrix.mtx.gz"), "rt") as stream:
        if stream.readline().strip() != "%%MatrixMarket matrix coordinate real general":
            raise ValueError("Unexpected matrix encoding")
        dims = list(map(int, stream.readline().split()))
        if dims[:2] != [len(genes), len(ids)]:
            raise ValueError(
                "Source coordinate dimensions disagree with GEO axis files"
            )
        for block in pd.read_csv(
            stream, sep=" ", names=["gene", "cell", "expression"], chunksize=500000
        ):
            cell = block.cell.to_numpy() - 1
            gene = block.gene.to_numpy() - 1
            values = block.expression.to_numpy()
            total += np.bincount(cell, weights=values, minlength=len(ids))
            for i, target in enumerate(targets):
                keep = gene == target
                np.add.at(four[:, i], cell[keep], values[keep])
            seen += len(block)
    if seen != dims[2] or (total[selected] <= 0).any():
        raise ValueError("Incomplete coordinate matrix or empty library")
    eligible["donor"] = "III" if group == "Human3" else eligible.replicate
    eligible["GEO_annotation_INS"] = pd.to_numeric(eligible["INS"])
    eligible["GEO_annotation_GCG"] = pd.to_numeric(eligible["GCG"])
    eligible[HORMONES] = np.log1p(10000 * four[selected] / total[selected, None])
    eligible.index = group + ":" + eligible.index
    return eligible, dict(
        group=group,
        matrix_barcodes=len(ids),
        annotated_barcodes=len(annotation),
        annotated_barcodes_absent=0,
        input_coordinates=seen,
        selected_endocrine=len(eligible),
    )


def comparator_markers(root):
    """Check the same hormone pairs in the two independent author-labeled releases."""
    result = []
    for study in ("tosti-adult", "van-gurp-enriched"):
        folder = root / study
        cells = pd.read_table(folder / "cells.tsv")
        endocrine = cells.source_cell_type.isin(TYPES)
        genes = pd.Index((folder / "genes.txt").read_text().splitlines())
        columns = genes.get_indexer(HORMONES)
        if min(columns) < 0:
            raise ValueError(f"Missing comparator hormone features for {study}")
        x = sparse.load_npz(folder / "matrix.npz")[np.flatnonzero(endocrine)]
        data = cells[endocrine].copy()
        sizes = x.sum(axis=1).A1
        if (sizes <= 0).any():
            raise ValueError(f"Empty reference cell in {study}")
        data[HORMONES] = np.log1p(
            10000 * x[:, columns].toarray().astype(float) / sizes[:, None]
        )
        for (donor, label), group in data.groupby(["donor", "source_cell_type"]):
            result.append(
                dict(
                    study=study,
                    donor=donor,
                    source_label=label,
                    cells=len(group),
                    pp_over_sst=int((group.PPY > group.SST).sum()),
                    sst_over_pp=int((group.SST > group.PPY).sum()),
                    **{g + "_median": group[g].median() for g in HORMONES},
                )
            )
    return pd.DataFrame(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "converted", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument(
        "--comparators",
        type=Path,
        help="Directory containing prepared Tosti and van Gurp studies",
    )
    args = parser.parse_args()
    meta = json.loads((args.converted / "manifest.json").read_text())
    if meta["accession"] != "GSE142465" or meta["expression"] != "log_normalized":
        raise ValueError("Expected normalized Marquina control aliquots")
    groups = ("Human1_2", "Human3")
    with ThreadPoolExecutor(max_workers=2) as pool:
        data = list(pool.map(lambda g: examine(g, args.source, meta), groups))
    cells = pd.concat([a for a, _ in data], verify_integrity=True)
    kept = pd.read_table(args.converted / "cells.tsv", index_col="cell_id")
    kept = kept[kept.author_label.isin(TYPES)]
    if not kept.index.is_unique or set(kept.index) != set(cells.index):
        raise ValueError("Converted endocrine barcode membership differs from source")
    cells = cells.loc[kept.index]
    if (
        not (cells.celltype == kept.author_label).all()
        or not (cells.donor == kept.donor).all()
    ):
        raise ValueError("Converted endocrine labels or donors differ from source")
    full = pd.read_table(args.converted / "cells.tsv", index_col="cell_id")
    features = pd.Index(
        (args.converted / "genes.txt").read_text().splitlines()
    ).get_indexer(HORMONES)
    if min(features) < 0:
        raise ValueError("Converted hormone features missing")
    x = sparse.load_npz(args.converted / "matrix.npz")[:, features][
        full.index.get_indexer(cells.index)
    ].toarray()
    direct = cells[HORMONES].to_numpy()
    error = float(np.max(np.abs(direct - x)))
    if not np.allclose(direct, x, rtol=0, atol=1e-10):
        raise ValueError(
            f"Converted hormone values differ from GEO coordinate rows: {error}"
        )
    records = []
    for (donor, label), frame in cells.groupby(["donor", "celltype"]):
        row = dict(
            donor=donor,
            source_label=label,
            cells=len(frame),
            pp_over_sst=int((frame.PPY > frame.SST).sum()),
            sst_over_pp=int((frame.SST > frame.PPY).sum()),
            celltype2_agrees=int((frame.celltype2 == label).sum()),
            predicted_label_agrees=int((frame.PredictedCell == label).sum()),
        )
        for g in HORMONES:
            row[g + "_median"] = frame[g].median()
            row[g + "_detected"] = int((frame[g] > 0).sum())
        records.append(row)
    alignment = dict(
        groups=[b for _, b in data],
        endocrine_barcodes_checked=len(cells),
        max_abs_hormone_difference=error,
        author_INS_GCG_spearman={
            g: float(spearmanr(cells[g], cells["GEO_annotation_" + g]).statistic)
            for g in ["INS", "GCG"]
        },
        source_files=meta["sources"],
    )
    args.output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records).to_csv(args.output / "hormones.tsv", sep="\t", index=False)
    (args.output / "alignment.json").write_text(json.dumps(alignment, indent=2) + "\n")

    if args.comparators:
        comparator_markers(args.comparators).to_csv(
            args.output / "comparator-markers.tsv", sep="\t", index=False
        )


if __name__ == "__main__":
    main()
