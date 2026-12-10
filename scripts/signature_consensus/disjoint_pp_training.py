"""Exclude shared donors and documented probable matches before repeating PP selection."""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import shutil
import tempfile

from scipy import sparse

EXCLUDED = {
    "camunas-soler": {"R229": 29, "R237": 54, "R239": 40},
    "tapic": {"SAMN11633049": 1572},
    "segerstolpe": {"HP1504101T2D": 257, "HP1508501T2D": 297},
    "xin": {"T2D 1": 88, "T2D 2": 83, "T2D 3": 60, "Non T2D 5": 52},
}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def prepare(path, out, sdrf, soft):
    manifest = json.loads((path / "manifest.json").read_text())
    study = manifest["study"]
    remove = EXCLUDED[study]
    with (path / "cells.tsv").open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames
        cells = list(reader)
    if study == "segerstolpe":
        if (
            sdrf is None
            or digest(sdrf)
            != "6a71662786c3b8c6479447b642b9d29bc61ee25575058087027b663d457e9212"
        ):
            raise ValueError(
                "Expected the archived E-MTAB-5061 SDRF with original donor identifiers"
            )
        with sdrf.open(newline="") as stream:
            records = list(csv.DictReader(stream, delimiter="\t"))
        donors = {r["Source Name"]: r["Characteristics[individual]"] for r in records}
        if len(donors) != len(records):
            raise ValueError("Duplicate SDRF cell identifier")
        for row in cells:
            row["donor"] = donors[row["cell_id"]]
        columns = [*columns, "donor"]
        manifest["donor_metadata_sha256"] = digest(sdrf)
        manifest["donor_metadata_url"] = (
            "https://raw.githubusercontent.com/jcamunas/patchseq/61e29abdab6d7a22d4c0a5a6e55c83d3dd0a6663/data/Sandberg_E-MTAB-5061.sdrf.txt"
        )
        manifest["role"] = "training reference"
    elif study == "xin":
        if (
            soft is None
            or digest(soft)
            != "67c7253c326d725e1b98ed6fab61017e74afe380d4f43393e8dccf657684535f"
        ):
            raise ValueError("Expected original Xin GSE81608 GEO SOFT metadata")
        donors = {}
        cell = None
        with gzip.open(soft, "rt") as stream:
            for line in stream:
                if line.startswith("!Sample_title = Pancreatic islet cell sample "):
                    cell = "Sample_" + line.split()[-1]
                if line.startswith("!Sample_characteristics_ch1 = donor id: "):
                    if cell is None or cell in donors:
                        raise ValueError("Unmapped or duplicate GEO cell identifier")
                    donors[cell] = line.partition("donor id: ")[2].strip()
                    cell = None
        for row in cells:
            row["donor"] = donors[row["cell_id"]]
        columns = [*columns, "donor"]
        manifest["donor_metadata_sha256"] = digest(soft)
        manifest["donor_metadata_url"] = (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81608/soft/GSE81608_family.soft.gz"
        )
        manifest["role"] = "training reference"
    removed = Counter(r["donor"] for r in cells if r["donor"] in remove)
    if removed != remove or manifest["role"] != "training reference":
        raise ValueError(f"Unexpected donor enrollment or cohort role in {study}")
    hashes = {f: digest(path / f) for f in ["genes.txt", "matrix.npz", "cells.tsv"]}
    if hashes != manifest["file_sha256"]:
        raise ValueError(f"Source hashes differ for {study}")
    ids = [i for i, r in enumerate(cells) if r["donor"] not in remove]
    kept = [cells[i] for i in ids]
    matrix = sparse.load_npz(path / "matrix.npz").tocsr()
    if matrix.shape != (len(cells), manifest["genes"]):
        raise ValueError(f"Incorrect matrix dimensions in {study}")
    out.mkdir(parents=True, exist_ok=True)
    dest = out / ("pancreas-" + study)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp) / study
        work.mkdir()
        shutil.copyfile(path / "genes.txt", work / "genes.txt")
        filtered = matrix[ids]
        sparse.save_npz(work / "matrix.npz", filtered)
        if "nonzero" in manifest:
            manifest["nonzero"] = filtered.nnz
        with (work / "cells.tsv").open("w", newline="") as stream:
            writer = csv.DictWriter(
                stream, delimiter="\t", lineterminator="\n", fieldnames=columns
            )
            writer.writeheader()
            writer.writerows(kept)
        manifest.update(
            cells=len(kept),
            donors=sorted({r["donor"] for r in kept}),
            label_counts=dict(Counter(r["cell_type"] for r in kept)),
            source_label_counts=dict(Counter(r["source_cell_type"] for r in kept)),
            excluded_training_donors=dict(sorted(removed.items())),
            pre_exclusion_manifest_sha256=digest(path / "manifest.json"),
            file_sha256={f: digest(work / f) for f in hashes},
        )
        if study == "xin":
            manifest["selection"] += (
                " Excludes probable donor matches to Wang and Segerstolpe based on published clinical profiles."
            )
        else:
            manifest["selection"] += (
                " Excludes donors with confirmed identifiers shared with an external cohort."
            )
        (work / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        if dest.exists():
            if any(
                digest(dest / f) != digest(work / f) for f in [*hashes, "manifest.json"]
            ):
                raise ValueError(f"Conflicting prior output at {dest}")
        else:
            work.rename(dest)
    print(f"{study}: retained {len(kept)} cells, excluded {dict(removed)}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("datasets", type=Path, nargs="+")
    parser.add_argument("--segerstolpe-sdrf", type=Path)
    parser.add_argument("--xin-soft", type=Path)
    args = parser.parse_args()
    for path in args.datasets:
        prepare(path, args.out, args.segerstolpe_sdrf, args.xin_soft)
