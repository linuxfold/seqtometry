"""Export independent, healthy adult retina cohorts for study-held-out validation."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import h5py
import numpy as np
from scipy import sparse

from prepare_lung import column, digest, select_rows


# Only these source fields enter marker learning. Each publication has one study vote.
STUDIES = {
    "menon": (
        "https://cells.ucsc.edu/hafler-retina-atlas/retina/hafler.h5ad",
        "fb626ccd7a7f41ba5afdd2f687d46c360bf624a4bf7bd9e77d5cc6555aee487d",
        "10.1038/s41467-019-12780-8",
        "GSE137847",
        "CellType",
        "X",
    ),
    "cowan": (
        "https://cells.ucsc.edu/roska-retina-atlas/fovea/fovea-cellxgene.h5ad",
        "0c648d2f26f0f96ba9cf02ed41526335ba02ad516b06aa827da94a01ce2e338f",
        "10.1016/j.cell.2020.08.013",
        "EGAS00001004561",
        "author_cell_type",
        "raw/X",
    ),
    "lukowski": (
        "https://datasets.cellxgene.cziscience.com/6c032332-4b89-49cb-a0b7-70564dbccf19.h5ad",
        "285709bd6c0471fc066a8b4d8a76538655fe3a6d4e05e00278edfa090acd1dfa",
        "10.15252/embj.2018100811",
        "E-MTAB-7316",
        "author_cell_type",
        "raw/X",
    ),
    "wang-2022": (
        "https://datasets.cellxgene.cziscience.com/74ec3a77-f1ff-4e90-af45-b8937cea0a8f.h5ad",
        "c7b45f2db9f2ccfe484960005db7ff85b61ac06a262a5353b481f0e7183e5c74",
        "10.1016/j.xgen.2022.100164",
        "GSE196235",
        "cell_type__custom",
        "raw/X",
    ),
    "orozco": (
        "https://cells.ucsc.edu/hackney-retina-atlas/all/all.h5ad",
        "adc85fa9c5b5d9892135dbb7e3be9b43bd5777b840036c4d0100fe97bcc2f05c",
        "10.1016/j.celrep.2019.12.082",
        "10.1016/j.celrep.2019.12.082",
        "author_cell_type",
        "raw/X",
    ),
}

# Retain author subclasses in the export. Ambiguous broad assignments stay as background.
LABELS = {
    "amacrine cell": "Retinal amacrine cells",
    "retinal rod cell": "Rod photoreceptors",
    "retinal cone cell": "Cone photoreceptors",
    "retinal bipolar neuron": "Retinal bipolar cells",
    "rod bipolar cell": "Retinal bipolar cells",
    "ON-bipolar cell": "Retinal bipolar cells",
    "OFF-bipolar cell": "Retinal bipolar cells",
    "retina horizontal cell": "Retinal horizontal cells",
    "retinal ganglion cell": "Retinal ganglion cells",
    "Mueller cell": "Müller cells",
    "microglial cell": "Microglia",
    "retinal pigment epithelial cell": "Retinal pigment epithelial cells",
    "retinal blood vessel endothelial cell": "Endothelial cells",
    "endothelial cell of vascular tree": "Endothelial cells",
    "astrocyte": "Astrocytes",
    "fibroblast": "Fibroblasts",
    "B cell": "B cells",
    "T cell": "T cells",
    "monocyte": "Monocytes",
    "natural killer cell": "NK cells",
    "pericyte": "Pericytes",
    "myeloid cell": "OTHER",
    "macroglial cell": "OTHER",
    "native cell": "OTHER",
    "unknown": "OTHER",
}


def fetch(study, cache):
    url, expected = STUDIES[study][:2]
    path = cache / (study + ".h5ad")
    if not path.exists():
        cache.mkdir(exist_ok=True, parents=True)
        with TemporaryDirectory(dir=cache) as tmp:
            stage = Path(tmp) / path.name
            subprocess.run(
                ["curl", "-fsSL", "--retry", "2", url, "-o", str(stage)], check=True
            )
            if digest(stage) != expected:
                raise ValueError(f"{study} source checksum differs")
            stage.rename(path)
    if digest(path) != expected:
        raise ValueError(f"{study} source checksum differs")
    return path


def source_labels(obs, key):
    field = obs[key]
    if isinstance(field, h5py.Group) and field["categories"].dtype.kind not in "OSU":
        codes = field["codes"][:]
        if (codes < 0).any():
            raise ValueError(f"Missing author assignments in {key}")
        return field["categories"][:].astype(str)[codes]
    if isinstance(field, h5py.Dataset) and field.dtype.kind not in "OSU":
        return field[:].astype(str)
    return column(obs, key)


def collapse_symbols(matrix, genes):
    if any(not g or g in ("Unknown", "unknown") for g in genes):
        raise ValueError("Empty or missing feature names")
    if len(set(genes)) == len(genes):
        return matrix, genes
    # CELLxGENE features have distinct Ensembl IDs; duplicate symbols refer to
    # multiple features. Preserve all counts under the supplied gene symbol.
    ordered = list(dict.fromkeys(genes))
    positions = {gene: i for i, gene in enumerate(ordered)}
    target = [positions[g] for g in genes]
    group = sparse.csr_matrix(
        (np.ones(len(genes), dtype=np.int32), (np.arange(len(genes)), target)),
        shape=(len(genes), len(ordered)),
    )
    return matrix @ group, ordered


def prepare(study, cache, output):
    url, expected, doi, accession, label_field, matrix_path = STUDIES[study]
    source = fetch(study, cache)
    with h5py.File(source) as h:
        obs = h["obs"]
        if "organism" in obs:
            if set(column(obs, "organism")) != {"Homo sapiens"}:
                raise ValueError("Unexpected organism")
        elif h["uns/organism"][()] != b"Homo sapiens":
            raise ValueError("Unexpected organism")
        healthy = column(obs, "disease") == "normal"
        primary = obs["is_primary_data"][:]
        keep = healthy & primary
        if "filtered_out_cells" in obs:
            keep &= ~obs["filtered_out_cells"][:]
        rows = np.flatnonzero(keep)
        if not len(rows):
            raise ValueError("No healthy primary cells")
        ids = column(obs, obs.attrs["_index"])[rows]
        named = column(obs, "cell_type")[rows]
        original = source_labels(obs, label_field)[rows]
        donors = column(obs, "donor_id")[rows]
        if (
            len(set(ids)) != len(ids)
            or not all(ids)
            or not all(donors)
            or "Unknown" in donors
        ):
            raise ValueError("Empty or duplicated cell ID or missing donor")
        labels = [LABELS[n] for n in named]
        matrix = select_rows(h[matrix_path], rows)
        var = h["raw/var" if matrix_path == "raw/X" else "var"]
        symbols = list(column(var, "feature_name"))
    if matrix.shape != (len(rows), len(symbols)) or not matrix.nnz:
        raise ValueError("Count matrix dimensions disagree with metadata")
    if (
        not np.isfinite(matrix.data).all()
        or (matrix.data < 0).any()
        or not np.equal(matrix.data, np.floor(matrix.data)).all()
    ):
        raise ValueError("Expected nonnegative integer counts")
    matrix, genes = collapse_symbols(matrix.astype(np.int32), symbols)
    matrix.sort_indices()
    output.mkdir(parents=True, exist_ok=True)
    dest = output / ("retina-" + study)
    if dest.exists():
        raise FileExistsError(dest)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / dest.name
        stage.mkdir()
        sparse.save_npz(stage / "matrix.npz", matrix)
        (stage / "genes.txt").write_text("\n".join(genes) + "\n")
        with (stage / "cells.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "cell_id",
                    "cell_type",
                    "source_cell_type",
                    "source_batch",
                    "ontology_cell_type",
                ]
            )
            writer.writerows(zip(ids, labels, original, donors, named))
        manifest = dict(
            species="Human",
            tissue="retina",
            study=study,
            accession=accession,
            study_url="https://doi.org/" + doi,
            source_url=url,
            source_sha256=expected,
            expression="counts",
            source_expression_field=matrix_path,
            source_label_field=label_field,
            role="external retinal evaluation" if study == "wang-2022" else "training",
            cells=len(rows),
            genes=len(genes),
            source_features=len(symbols),
            source_cells=len(keep),
            excluded_cells=len(keep) - len(rows),
            source_batches=sorted(set(donors)),
            class_counts=dict(sorted(Counter(labels).items())),
            source_label_counts=Counter(original),
            selection="Primary human retinal cells annotated as normal; exclude author-filtered cells.",
            file_sha256={f.name: digest(f) for f in sorted(stage.iterdir())},
        )
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(dest)
    print(f"{study}: {len(rows)} cells, {len(genes)} genes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=STUDIES)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.study, args.cache, args.output)
