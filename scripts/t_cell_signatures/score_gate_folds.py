"""Independently score donor-disjoint training and test roots with Studio and released R."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd

from validate import CONSENSUS, compare, digest, write_matrix
from validate_single_cell_gates import RULES, read_cohort, run_agent, table


COHORTS = {
    "healthy": (4, ("Th1", "Th2", "Th17")),
    "yano": (2, ("induced Treg",)),
}


def assign_folds(donors, count):
    sizes = donors.value_counts().to_dict()
    if len(sizes) < count or count < 2:
        raise ValueError("At least one independent donor per fold is required")
    loads = [0] * count
    assignments = []
    for donor in sorted(sizes, key=lambda d: (-sizes[d], d)):
        fold = min(range(count), key=loads.__getitem__)
        loads[fold] += sizes[donor]
        assignments.append({"donor": donor, "fold": fold, "cells": sizes[donor]})
    return pd.DataFrame(assignments).set_index("donor")


def score_root(args, data, rows, out, signatures, keep_matrix):
    out.mkdir(parents=True)
    gmt = out / "definitions.gmt"
    gmt.write_text("".join("\t".join([name, "Frozen Studio definition", *genes]) + "\n"
                           for name, genes in signatures.items()))
    truth = data.cells.iloc[rows][["donor", "cell_type"]]
    truth.to_csv(out / "truth.tsv", sep="\t")
    names = list(signatures)
    with tempfile.TemporaryDirectory() as tmp:
        matrix = (out if keep_matrix else Path(tmp)) / "expression"
        write_matrix(data, rows, matrix, reference_csc=True)
        result = subprocess.run(
            ["Rscript", CONSENSUS / "reference_pp_scores.R", args.release, matrix, gmt, out, str(args.workers)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        (out / "R.log").write_text(result.stdout)
        if result.returncode:
            raise RuntimeError(f"Released R failed for {out}: {result.stdout}")
        catalog = Path(tmp) / "installed.gmt"
        run_agent(args.studio, [
            {"op": "open", "path": str(matrix)},
            {"op": "list_signatures", "species": "Human", "limit": 10000, "gmt": str(catalog)},
            *[{"op": "score", "population": "root", "signatures": names, "scaled": mode == "scaled",
               "csv": str(out / f"studio-{mode}.csv")} for mode in ("raw", "scaled")],
        ])
        installed = {name: genes for name, _, *genes in
                     (line.split("\t") for line in catalog.read_text().splitlines())}
        if any(installed.get(name) != genes for name, genes in signatures.items()):
            raise ValueError("Packaged signature differs from released-R input")
    receipts = {}
    for mode in ("raw", "scaled"):
        reference = out / f"reference-{mode}.csv"
        with reference.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames != ["cell_id", *names] or [r["cell_id"] for r in reader] != list(truth.index):
                raise ValueError(f"Released-R {mode} axes differ from declared input")
        receipt = compare(reference, out / f"studio-{mode}.csv")
        if not receipt["pass"] or receipt["finite"] != len(truth) * len(signatures):
            raise ValueError(f"Studio {mode} scores differ or are undefined: {receipt}")
        receipts[mode] = receipt
    (out / "r-parity.json").write_text(json.dumps(receipts, indent=2) + "\n")


def score_cohort(args, out):
    data, eligible = read_cohort(args.source, 2048)
    count, targets = COHORTS[args.cohort]
    if set(data.inputs["target_labels"]) != set(targets):
        raise ValueError("Prepared cohort does not have the expected external label types")
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate names in signature bank")
    rules = {r["target"]: r["signature"] for r in table(RULES["polarization"], "\t")}
    signatures = {rules[target]: bank.at[rules[target], "genes"].split(",") for target in targets}
    assignments = assign_folds(data.cells.donor, count)
    assignments.to_csv(out / "donor-folds.tsv", sep="\t")
    fold_of_cell = data.cells.donor.map(assignments.fold)
    if fold_of_cell.isna().any():
        raise ValueError("Missing donor assignment")
    for fold in range(count):
        test = (fold_of_cell == fold).to_numpy()
        train_donors = set(data.cells.donor[~test])
        test_donors = set(data.cells.donor[test])
        if train_donors & test_donors or not train_donors or not test_donors:
            raise ValueError("Overlapping or empty donor split")
        for role, mask in (("train", ~test), ("test", test)):
            print(f"{args.cohort} fold {fold} {role}: {mask.sum()} cells", flush=True)
            score_root(args, data, np.flatnonzero(mask), out / f"fold-{fold}" / role, signatures,
                       keep_matrix=role == "test")
    score_root(args, data, np.arange(len(data.ids)), out / "full", signatures, keep_matrix=True)
    metadata = dict(source_manifest=data.inputs, eligible_cells=eligible, scored_cells=len(data.ids),
                    donors=len(assignments), folds=count, blind_cell_limit=2048,
                    fold_assignment="Descending donor sample size, ties by donor ID; assign to least loaded fold, ties by fold index.",
                    studio_sha256=digest(args.studio), bank_sha256=digest(args.bank),
                    bulk_rules_sha256=digest(RULES["polarization"]), r_score_sha256=digest(args.release / "R/score.R"),
                    r_wks_sha256=digest(args.release / "src/wks.cpp"),
                    inputs_sha256={f: digest(args.source / f) for f in ("cells.tsv", "genes.txt", "matrix.npz", "manifest.json")})
    (out / "cohort.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", choices=COHORTS)
    for key in ("source", "bank", "studio", "release", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1 or "Version: 1.2.0" not in (args.release / "DESCRIPTION").read_text().splitlines():
        raise ValueError("A positive worker count and released Seqtometry 1.2.0 are required")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        raise FileExistsError(args.output)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp).resolve() / args.output.name
        stage.mkdir()
        score_cohort(args, stage)
        stage.rename(args.output)
