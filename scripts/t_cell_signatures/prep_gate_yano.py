"""Build the experimental-origin day-14 iTreg comparison from GSE266541."""

import argparse
import gzip
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy import io, sparse

from validate import digest

# Titles in the deposited GEO SOFT metadata. Donor numbers are the study labels.
SAMPLES = {
    "GSM8249398_09": ("1", "expanded primary Treg", "primary CD25+CD127-Treg", "AMT"),
    "GSM8249399_11": ("2", "expanded primary Treg", "primary CD25+CD127-Treg", "AMT"),
    "GSM8249403_12": ("1", "induced Treg", "naive CD4", "AMRT"),
    "GSM8249404_15": ("2", "induced Treg", "naive CD4", "AMRT"),
}


def prepare(source, output, fetch):
    checks = dict(line.split()[::-1] for line in
                  Path(__file__).with_name("gate-inputs.sha256").read_text().splitlines())
    source.mkdir(parents=True, exist_ok=True)
    for name, checksum in checks.items():
        path = source / name
        if not path.exists() and fetch:
            accession = name.split("_")[0]
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8249nnn/{accession}/suppl/{name}"
            with tempfile.TemporaryDirectory(dir=source) as staging:
                pending = Path(staging) / name
                with urlopen(url, timeout=300) as response, pending.open("wb") as dest:
                    shutil.copyfileobj(response, dest)
                if digest(pending) != checksum:
                    raise ValueError(f"Downloaded GEO checksum differs for {name}")
                pending.replace(path)
        if digest(path) != checksum:
            raise ValueError(f"GEO checksum differs for {name}")

    frames, blocks, features, genes = [], [], None, None
    for prefix, (donor, label, origin, culture) in SAMPLES.items():
        axis = pd.read_table(source / f"{prefix}_features.tsv.gz", header=None,
                             dtype=str, keep_default_na=False)
        if axis.shape[1] != 3 or not axis[0].is_unique or not (axis[2] == "Gene Expression").all():
            raise ValueError(f"Invalid RNA features in {prefix}")
        if features is None:
            features = axis
            symbol_codes, genes = pd.factorize(features[1], sort=False)
            if "" in genes or (symbol_codes < 0).any():
                raise ValueError("Missing gene symbol")
        elif not features.equals(axis):
            raise ValueError(f"Inconsistent feature ID or symbol order in {prefix}")
        barcodes = pd.read_table(source / f"{prefix}_barcodes.tsv.gz", header=None, dtype=str)[0]
        if not barcodes.is_unique or barcodes.isna().any():
            raise ValueError(f"Invalid cell identifiers in {prefix}")
        with gzip.open(source / f"{prefix}_matrix.mtx.gz", "rb") as stream:
            counts = io.mmread(stream).T.tocsr()
        if (counts.shape != (len(barcodes), len(axis)) or
                counts.dtype.kind not in "iu" or (counts.data < 0).any() or
                (counts.sum(axis=1).A1 <= 0).any()):
            raise ValueError(f"Invalid Cell Ranger counts in {prefix}")
        # Keep integer counts while summing repeated HUGO symbols before normalization.
        code_axis = symbol_codes[counts.indices].astype(np.int32)
        counts = sparse.csr_matrix((counts.data.astype(np.int32), code_axis, counts.indptr),
                                   shape=(len(barcodes), len(genes)))
        counts.sum_duplicates()
        blocks.append(counts)
        accession = prefix.split("_")[0]
        frames.append(pd.DataFrame(dict(cell_id=accession + ":" + barcodes, donor=donor,
                                        cell_type=label, sample=accession, barcode=barcodes,
                                        condition=culture, origin=origin, day=14)))
    cells = pd.concat(frames, ignore_index=True)
    matrix = sparse.vstack(blocks, format="csr")
    if not cells.cell_id.is_unique or matrix.shape != (len(cells), len(genes)):
        raise ValueError("Cross-sample axis mismatch")

    manifest = dict(species="Human", study="Yano et al. 2024", accession="GSE266541",
                    tissue="peripheral blood-derived CD4 cultures",
                    paper="https://doi.org/10.1016/j.stem.2024.05.004",
                    source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266541",
                    expression="counts", expression_scale="counts",
                    target_labels={"induced Treg": "induced Treg"},
                    truth_type="Day-14 naive-CD4-derived iTreg culture versus expanded blood-sorted Treg",
                    comparator="The induction and expansion media also differ. Cell labels describe the starting population and culture, without an endpoint functional measurement per cell.",
                    qc="All submitted Cell Ranger barcodes for the four primary day-14 cultures; feature IDs and symbols aligned across samples, duplicate symbols summed, positive-count libraries required.",
                    cells_by_sample=cells.groupby("sample").size().to_dict(),
                    cells=len(cells), genes=len(genes), inputs=checks)
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / output.name
        staged.mkdir()
        sparse.save_npz(staged / "matrix.npz", matrix, compressed=False)
        cells.to_csv(staged / "cells.tsv", sep="\t", index=False)
        (staged / "genes.txt").write_text("\n".join(genes) + "\n")
        (staged / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        staged.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    prepare(args.source, args.output, args.fetch)
