"""Convert the independent Wang human-islet study (GSE83139) for external evaluation."""

import argparse
import csv
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
from urllib.request import urlopen
import shutil

import numpy as np
from scipy import sparse

ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE83nnn/GSE83139"
FILES = {
    "GSE83139_tbx-v-f-norm-ntv-cpms.csv.gz": (
        "suppl",
        "e66b0088f953bb4ba98c8039b68bedaeb20c49e6deed6318c56411bd2dd95ce8",
    ),
    "GSE83139-GPL11154_series_matrix.txt.gz": (
        "matrix",
        "55495e1b831150295fff8582f464144e1905b915d03b48fe62442317bf32aeb5",
    ),
    "GSE83139-GPL16791_series_matrix.txt.gz": (
        "matrix",
        "7d4743cdb33dff0f66b10601fb9375bb0a2a909de4d5ab17778ff1489eef3398",
    ),
}
TYPES = {
    "acinar": "Acinar cells",
    "alpha": "Alpha cells",
    "beta": "Beta cells",
    "delta": "Delta cells",
    "duct": "Ductal cells",
    "pp": "Gamma (PP) cells",
    "mesenchyme": "OTHER",
}


def sha(path):
    hasher = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            hasher.update(block)
    return hasher.hexdigest()


def samples(path):
    fields = {}
    with gzip.open(path, "rt") as file:
        for row in csv.reader(file, delimiter="\t"):
            if not row:
                continue
            if row[0] in ("!Sample_title", "!Sample_geo_accession"):
                fields[row[0]] = row[1:]
            if row[0] == "!Sample_characteristics_ch1":
                exploded = [s.split(": ", 1) for s in row[1:]]
                assert len({parts[0] for parts in exploded}) == 1
                fields[exploded[0][0]] = [parts[1] for parts in exploded]
    return [
        {
            "cell_id": gsm,
            "source_cell_type": cell_type,
            "health": health,
            "age": age,
            "sample_title": title,
            "matrix_column": "reads." + title.split()[-1],
        }
        for gsm, title, cell_type, health, age in zip(
            fields["!Sample_geo_accession"],
            fields["!Sample_title"],
            fields["curated-cell-type"],
            fields["health"],
            fields["age"],
            strict=True,
        )
    ]


def extract(source, dest):
    urls = {}
    for filename, (folder, expected) in FILES.items():
        urls[filename] = f"{ROOT}/{folder}/{filename}"
        path = source / filename
        if not path.exists():
            with (
                urlopen(urls[filename], timeout=180) as response,
                path.open("xb") as output,
            ):
                shutil.copyfileobj(response, output)
        if sha(path) != expected:
            raise ValueError(f"GEO checksum mismatch for {path}")
    metadata = [
        r
        for f in sorted(source.glob("GSE83139-*series_matrix.txt.gz"))
        for r in samples(f)
    ]
    by_column = {r["matrix_column"]: r for r in metadata}
    if len(by_column) != len(metadata) or len({r["cell_id"] for r in metadata}) != len(
        metadata
    ):
        raise ValueError("Duplicate GEO sample or matrix column ID")
    genes, data, no_symbol = [], [], []
    expression = source / next(iter(FILES))
    with gzip.open(expression, "rt") as file:
        reader = csv.reader(file, delimiter="\t")
        header = next(reader)
        assert header[:7] == [
            "chr",
            "start",
            "end",
            "strand",
            "transcript",
            "part",
            "gene",
        ]
        columns = header[7:]
        assert len(columns) == len(set(columns)) and set(columns) == set(by_column)
        rows = [by_column[col] for col in columns]
        include = [i for i, r in enumerate(rows) if r["source_cell_type"] != "dropped"]
        for values in reader:
            assert len(values) == len(header)
            if not values[6] or values[6] == "NA":
                no_symbol.append(values[4])
                continue
            genes.append(values[6])
            data.append(np.array(values[7:], dtype=np.float64)[include])
    matrix = np.array(data).T.copy()
    if (
        len(set(genes)) != len(genes)
        or not np.all(np.isfinite(matrix))
        or matrix.min() < 0
    ):
        raise ValueError("Invalid gene symbols or expression values")
    np.log1p(matrix, out=matrix)
    encoded = sparse.csr_matrix(matrix)
    fields = [
        "cell_id",
        "cell_type",
        "source_cell_type",
        "health",
        "age",
        "sample_title",
        "matrix_column",
    ]
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "study"
        stage.mkdir()
        (stage / "genes.txt").write_text("\n".join(genes) + "\n")
        sparse.save_npz(stage / "matrix.npz", encoded)
        for filename, records in [
            ("cells.tsv", [rows[i] for i in include]),
            ("excluded.tsv", [r for r in rows if r["source_cell_type"] == "dropped"]),
        ]:
            with (stage / filename).open("w", newline="") as f:
                writer = csv.DictWriter(
                    f, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                for r in records:
                    curated = r["source_cell_type"]
                    writer.writerow(
                        dict(
                            r, cell_type="" if curated == "dropped" else TYPES[curated]
                        )
                    )
        manifest = {
            "species": "Human",
            "study": "wang",
            "tissue": "pancreas",
            "accession": "GSE83139",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83139",
            "paper": "https://doi.org/10.2337/db16-0405",
            "expression_transform": "log_normalized",
            "normalization": "Natural log1p of author-normalized RPM for the representative transcript per gene; GEO reports normalization to the mean of the ten most deeply sequenced cells.",
            "role": "external evaluation only; never used for training or choosing defaults",
            "selection": "All published non-dropped curated single cells; no additional feature-count threshold, class filter or cell cap.",
            "gene_selection": "Native gene symbol required; discarded only blank/NA gene annotations.",
            "columns_original": len(columns),
            "cells": len(include),
            "genes": len(genes),
            "excluded_qc_by_authors": len(rows) - len(include),
            "excluded_missing_symbol": no_symbol,
            "label_counts": dict(
                sorted(
                    Counter(TYPES[rows[i]["source_cell_type"]] for i in include).items()
                )
            ),
            "source_labels": dict(
                sorted(Counter(rows[i]["source_cell_type"] for i in include).items())
            ),
            "source_files": {
                f: {"url": url, "sha256": FILES[f][1]} for f, url in urls.items()
            },
            "file_sha256": {f.name: sha(f) for f in sorted(stage.iterdir())},
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(dest)
    print(
        json.dumps(
            {
                "cells": len(include),
                "genes": len(genes),
                "labels": manifest["label_counts"],
            }
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source_cache", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    args.source_cache.mkdir(parents=True, exist_ok=True)
    args.destination.parent.mkdir(parents=True, exist_ok=True)
    if args.destination.exists():
        cli.error("Choose a new output directory")
    extract(args.source_cache, args.destination)
