"""Convert author-annotated islet expression for independent transfer experiments."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import urlopen

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_lung import column, digest

FILES = {
    "tritschler-human": "d9a1c2e4-5dd2-4afa-96b1-98876ff00f51",
    "tritschler-mouse": "f307b57e-3fe9-4c29-b0ea-8a5be102a572",
    "tapic-human": "464a2c70-ebab-48c2-818d-be44c0a9c29e",
}
TYPES = {
    "alpha": "Alpha cells",
    "beta": "Beta cells",
    "delta": "Delta cells",
    "PP": "Gamma (PP) cells",
    "ductal": "Ductal cells",
    "acinar": "Acinar cells",
    "pancreatic A cell": "Alpha cells",
    "type B pancreatic cell": "Beta cells",
    "pancreatic D cell": "Delta cells",
    "pancreatic PP cell": "Gamma (PP) cells",
    "pancreatic acinar cell": "Acinar cells",
    "pancreatic ductal cell": "Ductal cells",
    "pancreatic epsilon cell": "Epsilon cells",
    "endothelial cell": "Endothelial cells",
    "mast cell": "Mast cells",
    "Schwann cell": "Schwann cells",
    "pancreatic stellate cell": "Pancreatic stellate cells",
}
CHECKSUMS = {
    "enge.tar": "24f5d1d5b89547adda3c083061beb896e9f061065f531e1deaf6704cb49a920c",
    "enge-series.gz": "bd29722adbc72d42c6971a6b8b79ed941168e6b5e44b2761188c8a14f40d7ed3",
    "tritschler-human.h5ad": "f93096ea4bc354ba43334a080f9081aced1f13b0e5956963bd95498cb8809ba2",
    "tritschler-mouse.h5ad": "eebd7b245e271197cd10d9679b5b84d8dd01d6927a0777d35971372ca96df593",
    "tapic-human.h5ad": "0e3c545b068a03ec5a04e09a968a8a56dde90079ea56449a3bf2aeafc59a0bc7",
}
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81547"


def verified_source(path):
    checksum = digest(path)
    if checksum != CHECKSUMS[path.name]:
        raise ValueError(f"Reference checksum mismatch for {path.name}")
    return checksum


def fetch_inputs(source, key):
    urls = (
        {
            "enge.tar": GEO + "/suppl/GSE81547_RAW.tar",
            "enge-series.gz": GEO + "/matrix/GSE81547_series_matrix.txt.gz",
        }
        if key == "enge"
        else {
            key
            + ".h5ad": "https://datasets.cellxgene.cziscience.com/"
            + FILES[key]
            + ".h5ad"
        }
    )
    source.mkdir(parents=True, exist_ok=True)
    for filename, url in urls.items():
        dest = source / filename
        if dest.exists():
            continue
        with tempfile.TemporaryDirectory(dir=source) as tmp:
            path = Path(tmp) / filename
            with urlopen(url, timeout=180) as response, path.open("wb") as out:
                shutil.copyfileobj(response, out)
            verified_source(path)
            path.replace(dest)


def read_counts(group, rows):
    """Read CSR in contiguous blocks and keep the selected source rows in order."""
    if group.attrs["encoding-type"] != "csr_matrix":
        raise ValueError("Expected a raw CSR count matrix")
    shape = tuple(group.attrs["shape"])
    ptr = group["indptr"][:]
    pieces = []
    for start in range(0, shape[0], 1024):
        end = min(start + 1024, shape[0])
        lo, hi = np.searchsorted(rows, [start, end])
        if lo == hi:
            continue
        a, b = ptr[start], ptr[end]
        data = group["data"][a:b]
        if (data < 0).any() or not np.array_equal(data, data.astype(np.int32)):
            raise ValueError("The declared raw counts must be nonnegative integers")
        block = sparse.csr_matrix(
            (data.astype(np.int32), group["indices"][a:b], ptr[start : end + 1] - a),
            shape=(end - start, shape[1]),
        )
        pieces.append(block[rows[lo:hi] - start])
    return sparse.vstack(pieces, format="csr")


def h5ad(source, key):
    study, species = key.split("-")
    species = species.title()
    path = source / (key + ".h5ad")
    with h5py.File(path) as h:
        obs = h["obs"]
        ids = column(obs, obs.attrs["_index"])
        eligible = column(obs, "disease") == "normal"
        primary = obs["is_primary_data"][:]
        # Tritschler redistributed the healthy controls from Sachs GSE128565.
        if key != "tritschler-mouse":
            eligible &= primary
        if "treatment" in obs:
            eligible &= column(obs, "treatment") == "Ctrl"
        rows = np.flatnonzero(eligible)
        if study == "tapic" and len(rows) > 30000:
            rows = np.array(
                sorted(
                    sorted(
                        rows, key=lambda i: hashlib.sha256(ids[i].encode()).digest()
                    )[:30000]
                )
            )
        cell_types = column(
            obs, "louvain_anno_broad" if study == "tritschler" else "cell_type"
        )[rows]
        records = list(
            zip(ids[rows], cell_types, column(obs, "donor_id")[rows], strict=True)
        )
        group = h["raw"]
        expression_field = group["X"].name
        matrix = read_counts(group["X"], rows)
        genes = list(column(group["var"], "feature_name"))
    # Features with the same published symbol contribute their summed integer counts.
    unique = list(dict.fromkeys(genes))
    if len(unique) != len(genes):
        lookup = {s: i for i, s in enumerate(unique)}
        index = [lookup[s] for s in genes]
        remap = sparse.csr_matrix(
            (np.ones(len(genes), dtype=np.int32), (np.arange(len(genes)), index)),
            shape=(len(genes), len(unique)),
        )
        matrix = matrix @ remap
    meta = dict(
        species=species,
        study=study,
        accession="GSE198623" if study == "tritschler" else "GSE221156",
        source_url="https://datasets.cellxgene.cziscience.com/" + FILES[key] + ".h5ad",
        paper="https://doi.org/"
        + (
            "10.1016/j.molmet.2022.101595"
            if study == "tritschler"
            else "10.1038/s44318-026-00744-w"
        ),
        source_sha256=verified_source(path),
        source_expression_field=expression_field,
        source_cells=len(ids),
        source_primary_cells=int(primary.sum()),
        eligible_normal_cells=int(eligible.sum()),
        merged_duplicate_symbol_columns=len(genes) - len(unique),
        selection="All primary normal cells for Tritschler; up to 30,000 primary normal TAPIC cells by ascending SHA256 barcode.",
    )
    if key == "tritschler-mouse":
        meta.update(
            study="sachs",
            accession="GSE128565",
            paper="https://doi.org/10.1038/s42255-020-0171-3",
            selection="Sachs healthy mice, three pooled controls. Counts and labels republished by Tritschler, DOI 10.1016/j.molmet.2022.101595.",
        )
    return matrix, unique, records, meta


def enge(source):
    archive, metadata = source / "enge.tar", source / "enge-series.gz"
    fields = {}
    with gzip.open(metadata, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and row[0] in ("!Sample_geo_accession", "!Sample_title"):
                fields[row[0]] = row[1:]
            if (
                row
                and row[0] == "!Sample_characteristics_ch1"
                and row[1].startswith("inferred_cell_type: ")
            ):
                fields["type"] = [
                    s.removeprefix("inferred_cell_type: ") for s in row[1:]
                ]
    ids = fields["!Sample_geo_accession"]
    by_id = {
        i: (i, t, title.rsplit("_cell", 1)[0])
        for i, t, title in zip(
            ids, fields["type"], fields["!Sample_title"], strict=True
        )
    }
    records, blocks, genes = [], [], None
    excluded = {
        "no_feature",
        "ambiguous",
        "too_low_aQual",
        "not_aligned",
        "alignment_not_unique",
    }
    with tarfile.open(archive, "r|") as files:
        for member in files:
            if not member.isfile():
                continue
            sid = member.name.split("_", 1)[0]
            with gzip.GzipFile(fileobj=files.extractfile(member)) as stream:
                frame = pd.read_csv(
                    stream,
                    sep="\t",
                    header=None,
                    names=["symbol", "count"],
                    keep_default_na=False,
                    dtype={"symbol": str, "count": np.int32},
                )
            if genes is None:
                keep = ~frame.symbol.isin(excluded).to_numpy()
                original = frame.symbol.to_numpy()
                genes = list(original[keep])
            elif not np.array_equal(frame.symbol.to_numpy(), original):
                raise ValueError("GEO sample feature order changed")
            values = frame["count"].to_numpy()[keep]
            if np.any(values < 0):
                raise ValueError("Negative GEO count")
            records.append(by_id[sid])
            blocks.append(sparse.csr_matrix(values[None, :]))
    if len(records) != len(ids) or {r[0] for r in records} != set(ids):
        raise ValueError("GEO sample membership differs from count archive")
    meta = dict(
        species="Human",
        study="enge",
        accession="GSE81547",
        source_url=GEO + "/suppl/GSE81547_RAW.tar",
        metadata_url=GEO + "/matrix/GSE81547_series_matrix.txt.gz",
        paper="https://doi.org/10.1016/j.cell.2017.09.004",
        source_sha256=verified_source(archive),
        metadata_sha256=verified_source(metadata),
        source_expression_field="GEO HTSeq raw reads",
        selection="All author samples, with unsure and mesenchymal labels in the comparison background. Five HTSeq QC counters excluded.",
    )
    return sparse.vstack(blocks, format="csr"), genes, records, meta


def convert(source, key, dest):
    matrix, genes, records, meta = enge(source) if key == "enge" else h5ad(source, key)
    ids = [r[0] for r in records]
    if (
        len(set(ids)) != len(ids)
        or len(set(genes)) != len(genes)
        or matrix.shape != (len(ids), len(genes))
    ):
        raise ValueError("Count dimensions or identifiers are inconsistent")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "study"
        stage.mkdir()
        (stage / "genes.txt").write_text("\n".join(genes) + "\n")
        matrix.sort_indices()
        matrix.eliminate_zeros()
        sparse.save_npz(stage / "matrix.npz", matrix)
        with (stage / "cells.tsv").open("w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("cell_id", "cell_type", "source_cell_type", "donor"))
            w.writerows((i, TYPES.get(t, "OTHER"), t, d) for i, t, d in records)
        meta.update(
            tissue="pancreas",
            expression="counts",
            cells=len(ids),
            genes=len(genes),
            role=(
                "external evaluation only"
                if key == "tritschler-human"
                else "training reference"
            ),
            label_counts=Counter(TYPES.get(t, "OTHER") for _, t, _ in records),
            source_label_counts=Counter(t for _, t, _ in records),
            donors=sorted(set(d for _, _, d in records)),
            file_sha256={f.name: digest(f) for f in stage.iterdir()},
        )
        (stage / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
        stage.rename(dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("cohort", choices=["enge", *FILES])
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--fetch", action="store_true", help="Download missing checksummed source files"
    )
    args = cli.parse_args()
    if args.fetch:
        fetch_inputs(args.source, args.cohort)
    convert(args.source, args.cohort, args.output)
