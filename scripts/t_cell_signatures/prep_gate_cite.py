"""Prepare the healthy-donor protein-gated helper cohort from E-MTAB-10026."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy import io, sparse

from validate import digest

HERE = Path(__file__).resolve().parent
REV = "9322defce181539f65772f356dbe8f0535efcb65"
REF = "full_reference_return_model.rds"
SDRF = "E-MTAB-10026.sdrf.txt"
GATE_DIR = Path("Thelpers/data/gating_V2")
GATES = {
    "tfh": "Tfh", "th1": "Th1", "th17": "Th17", "th1_17": "Th1/Th17",
    "th2": "Th2", "th22": "Th22", "th2a": "Th2a", "treg": "blood Treg",
}


def verify_sources(source, fetch):
    urls = {REF: "https://ndownloader.figshare.com/files/45860319",
            SDRF: f"https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/{SDRF}"}
    urls.update({str(GATE_DIR / f"{gate}_citeseq.txt"):
                 f"https://raw.githubusercontent.com/kriukovav/Thelpers/{REV}/data/gating_V2/{gate}_citeseq.txt"
                 for gate in GATES})
    checks = {name: value for value, name in
              (line.split() for line in (HERE / "gate-cite-inputs.sha256").read_text().splitlines())}
    if set(urls) != set(checks):
        raise ValueError("Published file list differs from checksum list")
    for name, url in urls.items():
        path = source / name
        if not path.exists() and fetch:
            path.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
                pending = Path(tmp) / path.name
                with urlopen(url, timeout=300) as response, pending.open("wb") as stream:
                    shutil.copyfileobj(response, stream)
                if digest(pending) != checks[name]:
                    raise ValueError(f"Downloaded checksum differs for {name}")
                pending.rename(path)
        if digest(path) != checks[name]:
            raise ValueError(f"Source checksum differs for {name}")
    return checks


def prepare_export(source, extracted, output, checks):
    labels = pd.read_table(extracted / "labels.tsv", dtype=str, keep_default_na=False)
    genes = (extracted / "genes.txt").read_text().splitlines()
    x = io.mmread(extracted / "genes_by_cells.mtx").T.tocsr()
    if (set(labels.source_gate) != set(GATES) or not labels.cell_id.is_unique or
            x.shape != (len(labels), len(genes)) or len(set(genes)) != len(genes) or
            not all(genes) or not np.isfinite(x.data).all() or (x.data < 0).any() or
            x.dtype.kind not in "iu"):
        raise ValueError("Invalid raw RNA matrix or annotation axes")
    # Select health status without looking at expression or gate scores.
    mask = labels.Status_on_day_collection_summary.eq("Healthy").to_numpy()
    cells = labels.loc[mask].copy()
    patients = pd.read_table(source / SDRF, dtype=str, keep_default_na=False).set_index("Source Name")
    if not patients.index.is_unique or not set(cells.sample_id) <= set(patients.index):
        raise ValueError("Failed primary study donor and sample join")
    sample = patients.loc[cells.sample_id]
    if (not sample["Characteristics[disease]"].eq("normal").all() or
            not sample["Characteristics[stimulus]"].str.strip().isin(["", "none"]).all()):
        raise ValueError("Reference healthy label disagrees with study disease or stimulus")
    cells["donor"] = sample["Characteristics[individual]"].to_numpy()
    cells["cell_type"] = cells.source_gate.map(GATES)
    cells["condition"] = "healthy peripheral blood"
    fields = ["cell_id", "cell_type", "donor", "sample_id", "condition", "source_gate"]
    if cells[fields].isna().any().any() or cells[fields].eq("").any().any():
        raise ValueError("Missing healthy-donor gate assignment")
    manifest = dict(species="Human", accession="E-MTAB-10026", study="Stephenson et al. 2021; Lukyanov et al. 2025 gates",
                    tissue="peripheral blood", paper="https://doi.org/10.3389/fimmu.2025.1536302",
                    original_paper="https://doi.org/10.1038/s41591-021-01329-2",
                    source="https://figshare.com/articles/dataset/23790393",
                    gate_repository=f"https://github.com/kriukovav/Thelpers/tree/{REV}/data/gating_V2",
                    expression="counts", expression_scale="counts",
                    target_labels={k: k for k in ("Th1", "Th2", "Th17")},
                    truth_type="Healthy ex vivo CD4 subset gates based principally on CITE-seq proteins",
                    limitations="CCR10 was measured by RNA for Th17/Th22 separation. Authors tuned gates for RNA cluster concentration. Only barcodes assigned to the eight published gates are eligible. The comparator blood Treg gate has no induced-origin label.",
                    qc="Uniquely joined published barcode lists, reference metadata, and raw RNA count columns. Healthy status and absence of recorded stimulation checked against original sample metadata; individual IDs are from the original SDRF.",
                    cells_by_gate=cells.groupby("cell_type").size().to_dict(),
                    published_gated_cells=len(labels), cells=len(cells), donors=cells.donor.nunique(),
                    genes=len(genes), inputs=checks)
    sparse.save_npz(output / "matrix.npz", x[mask].astype(np.int32))
    cells[fields].to_csv(output / "cells.tsv", sep="\t", index=False)
    (output / "genes.txt").write_text("\n".join(genes) + "\n")
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    checks = verify_sources(args.source, args.fetch)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        extracted = Path(tmp)
        subprocess.run(["Rscript", str(HERE / "prep_gate_cite.R"), str(args.source / REF),
                        str(args.source / GATE_DIR), str(extracted)], check=True)
        staged = extracted / "cohort"
        staged.mkdir()
        prepare_export(args.source, extracted, staged, checks)
        staged.rename(args.output)


if __name__ == "__main__":
    main()
