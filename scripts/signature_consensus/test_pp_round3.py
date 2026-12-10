"""External-only comparison of the single frozen round-three PP candidate."""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

from audit_external import table, write_rows
from build import Dataset
from evaluate_pp_transfer import TYPE, frozen, score

PRIMARY = {"wang", "tritschler", "tosti-adult"}
SECONDARY = {"marquina", "van-gurp-enriched", "van-gurp-tapic-disjoint"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("studio", "release", "model", "dataset", "out", "tapic_challenger"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--reference-workers", type=int, default=4)
    parser.add_argument("--exclude-tapic-donors", type=Path, metavar="TRAINING_INPUT",
                        help="For the van Gurp sensitivity cohort, drop shared BioSamples before scoring.")
    args = parser.parse_args()
    model = frozen(args.model)
    ds = Dataset.read(args.dataset)
    if ds.study not in PRIMARY | SECONDARY or ds.study in model["training_studies"] or ds.species != "Human":
        raise ValueError("Expected a designated external human study")
    metadata = table(ds.path / "cells.tsv", "\t")
    excluded = []
    if args.exclude_tapic_donors:
        training = Dataset.read(args.exclude_tapic_donors)
        if ds.study != "van-gurp-enriched" or training.study != "tapic" or training.study not in model["training_studies"]:
            raise ValueError("Expected van Gurp source and TAPIC training BioSamples")
        training_donors = {r["donor"] for r in table(training.path / "cells.tsv", "\t")}
        source_donors = {r["donor"] for r in metadata}
        if not all(d.startswith("SAMN") for d in source_donors) or not any(d.startswith("SAMN") for d in training_donors):
            raise ValueError("Expected comparable van Gurp and TAPIC BioSample identifiers")
        excluded = sorted(source_donors & training_donors)
        rows = [i for i, r in enumerate(metadata) if r["donor"] not in training_donors]
        if not rows or not excluded:
            raise ValueError("Expected a shared donor and distinct remaining donors")
        ds = replace(ds, study="van-gurp-tapic-disjoint")
    elif ds.study == "marquina":
        # Supplemental vehicle controls. Cap by barcode alone, never PP status.
        rows = sorted(sorted(range(len(ds.ids)), key=lambda i: hashlib.sha256(ds.ids[i].encode()).digest())[:4096])
    else:
        rows = list(range(len(ds.ids)))
    old = frozen(args.tapic_challenger)
    if old["previous"] != model["previous"] or old["atlas"] != model["atlas"]:
        raise ValueError("Historical comparator changed")
    sets = {"revised": model["genes"], "shipped": model["previous"], "atlas": model["atlas"], "tapic": old["genes"]}
    dest = args.out / ds.study
    records = score(args, ds, rows, sets, dest, raw=True)
    ap = {name: entry["ap"] for name, entry in records.items()}
    threshold = max(0.65, ap["shipped"] + 0.02, ap["atlas"] - 0.005) if ds.study == "wang" else max(0.65, max(ap["shipped"], ap["atlas"]) - 0.02)
    if ds.study == "tosti-adult":
        threshold = max(threshold, records["revised"]["prevalence"] + 0.10)
    groups = [metadata[i].get("donor") or metadata[i]["sample_title"].split()[0].split("::")[0] for i in rows]
    scores = table(dest / "studio-scaled.csv", ",")
    by_donor = []
    for donor in sorted(set(groups)):
        keep = np.array(groups) == donor
        truth = ds.labels[np.array(rows)[keep]] == TYPE
        for name in sets:
            values = np.array([float(r[name]) for r in scores])[keep]
            by_donor.append(dict(donor=donor, name=name, cells=int(keep.sum()), positives=int(truth.sum()),
                                 ap=float(average_precision_score(truth, values)) if truth.any() and not truth.all() else None))
    write_rows(dest / "donors.tsv", by_donor)
    receipt = dict(study=ds.study, role="decision" if ds.study in PRIMARY else "sensitivity",
                   required_ap=threshold, observed_ap=ap["revised"], passed=ap["revised"] >= threshold,
                   excluded_donors=excluded, model_sha256=(args.model / "frozen.sha256").read_text().strip())
    (dest / "decision.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
