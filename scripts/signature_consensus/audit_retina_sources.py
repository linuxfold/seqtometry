"""Verify source hashes, conversions and cross-publication retinal profile overlap."""

import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse

from prepare_lung import column, digest, select_rows
from prepare_retina import STUDIES, collapse_symbols


def audit(inputs, external, cache):
    folders = sorted(inputs.glob("retina-*")) + [external]
    expected = set(STUDIES)
    metas = {p: json.loads((p / "manifest.json").read_text()) for p in folders}
    if {m["study"] for m in metas.values()} != expected or len(metas) != len(expected):
        raise ValueError("Missing or repeated source study")
    if len({m["accession"] for m in metas.values()}) != len(expected):
        raise ValueError("Duplicate study accession")
    genes = {p: (p / "genes.txt").read_text().splitlines() for p in folders}
    panel = sorted(set.intersection(*(set(g) for g in genes.values())))
    if len(panel) < 10000:
        raise ValueError("Insufficient shared symbols for duplicate checks")
    seen, ids, donors, reports = {}, {}, {}, {}
    for p in folders:
        m = metas[p]
        study = m["study"]
        for name, wanted in m["file_sha256"].items():
            if digest(p / name) != wanted:
                raise ValueError(f"Changed converted file in {p}")
        with (p / "cells.tsv").open(newline="") as stream:
            cells = list(csv.DictReader(stream, delimiter="\t"))
        ids[study] = {r["cell_id"] for r in cells}
        donors[study] = {r["source_batch"] for r in cells}
        x = sparse.load_npz(p / "matrix.npz").tocsr()
        if x.shape != (m["cells"], m["genes"]) or x.shape[0] != len(ids[study]):
            raise ValueError(f"Converted dimension mismatch in {p}")
        source = cache / (study + ".h5ad")
        if (
            digest(source) != STUDIES[study][1]
            or m["source_sha256"] != STUDIES[study][1]
        ):
            raise ValueError(f"Source changed for {p}")
        # Check independently chosen rows against the on-disk source expression,
        # matching cell identity, raw gene symbols, numeric counts and donor.
        checks = np.linspace(0, len(cells) - 1, min(97, len(cells)), dtype=int)
        with h5py.File(source) as h:
            obs = h["obs"]
            by_id = {cell: i for i, cell in enumerate(column(obs, obs.attrs["_index"]))}
            original_rows = np.array([by_id[cells[i]["cell_id"]] for i in checks])
            source_x = select_rows(
                h[m["source_expression_field"]], original_rows
            ).astype(np.int32)
            var = h["raw/var" if m["source_expression_field"] == "raw/X" else "var"]
            source_x, symbols = collapse_symbols(
                source_x, list(column(var, "feature_name"))
            )
            if symbols != genes[p] or (x[checks] != source_x).nnz:
                raise ValueError(f"Source count mismatch in {p}")
            if not np.array_equal(
                column(obs, "donor_id")[original_rows],
                [cells[i]["source_batch"] for i in checks],
            ):
                raise ValueError(f"Source donor mismatch in {p}")
        indices = {name: i for i, name in enumerate(genes[p])}
        common = x[:, [indices[g] for g in panel]]
        common.sort_indices()
        values = common.data.astype("<i4", copy=False)
        cols = common.indices.astype("<i4", copy=False)
        fingerprints = set()
        include = np.flatnonzero(np.diff(common.indptr) >= 100)
        for i in include:
            start, end = common.indptr[i : i + 2]
            fingerprint = hashlib.sha256(cols[start:end].tobytes())
            fingerprint.update(values[start:end].tobytes())
            fingerprints.add(fingerprint.digest())
        seen[study] = fingerprints
        reports[study] = dict(
            cells=len(cells),
            source_rows_rechecked=len(checks),
            fingerprinted_cells=len(include),
            donors=len(donors[study]),
            source_sha256=m["source_sha256"],
        )
    overlaps = {}
    for a, b in itertools.combinations(sorted(expected), 2):
        matched = len(seen[a] & seen[b])
        overlaps[f"{a} / {b}"] = dict(
            exact_profiles=matched,
            shared_cell_id_strings=len(ids[a] & ids[b]),
            shared_donor_id_strings=len(donors[a] & donors[b]),
        )
        if matched:
            raise ValueError(f"Shared expression profiles between {a} and {b}")
    return dict(
        studies=reports,
        shared_panel_genes=len(panel),
        pair_checks=overlaps,
        external_study=metas[external]["study"],
        source_counts="Original integer expression",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "external", "cache", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    result = audit(args.inputs, args.external, args.cache)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
