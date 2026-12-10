"""Apply the packaged calibration presets and verify the reopened full-cohort projects against R."""

import argparse
import json
from pathlib import Path
import tempfile

from score_gate_folds import COHORTS
from validate_single_cell_gates import compare, digest, run_agent, table


def verify(studio, study, root, rules, dest):
    dest.mkdir()
    project = dest / "Calibrated CD4 gates.seqstudio"
    names = [r["signature"] for r in rules]
    output = run_agent(studio, [
        {"op": "open", "path": str(root / "expression")},
        {"op": "list_signatures", "query": "CD4 naive-origin", "species": "Human", "limit": 100},
        *[{"op": "apply_calibrated_gate", "signature": r["signature"], "name": r["target"]} for r in rules],
        {"op": "save", "path": str(project)},
    ])
    catalog = {s["name"]: s for s in output[1]["signatures"]}
    for r in rules:
        calibration = catalog[r["signature"]]["t_cell_calibration"]
        if (catalog[r["signature"]]["genes"] != r["genes"].split(",")
                or calibration["target"] != r["target"] or calibration["source"] != r["source"]
                or not calibration["assay_note"]
                or any(calibration[k] != int(r[k]) for k in ("donors", "profiles", "positives"))
                or any(calibration[k] != float(r[k]) for k in ("threshold", "bulk_threshold"))
                or calibration["fold_thresholds"] != list(map(float, r["fold_thresholds"].split(",")))):
            raise ValueError(f"Incorrect packaged calibration for {r['target']}")
        for method in ("single_cell", "bulk"):
            c = calibration[method]
            for k in ("tp", "fp", "fn", "tn"):
                if c[k] != int(r[f"{method}_{k}"]):
                    raise ValueError(f"Incorrect held-out {method} {k} for {r['target']}")
            if c["precision"] != c["tp"] / (c["tp"] + c["fp"]) or c["recall"] != c["tp"] / (c["tp"] + c["fn"]):
                raise ValueError(f"Incorrect packaged precision or recall for {r['target']}")

    output = run_agent(studio, [
        {"op": "open", "path": str(project)},
        {"op": "inspect"},
        *[{"op": "members", "population": r["target"], "csv": str(dest / (r["target"] + ".csv"))} for r in rules],
        *[{"op": "score", "population": "root", "signatures": names, "scaled": s == "scaled",
           "csv": str(dest / (s + ".csv"))} for s in ("raw", "scaled")],
    ])
    gates = {g["name"]: g for g in output[1]["gates"]}
    if set(gates) != {r["target"] for r in rules}:
        raise ValueError(f"Unexpected gates in {study}")
    records = table(root / "reference-scaled.csv", ",")
    members = {}
    for r in rules:
        lower = float(r["threshold"])
        g = gates[r["target"]]
        if g["parent"] != "root" or g["x"] != r["signature"] or g["region"] != {"shape": "interval", "bounds": [lower, 1.0]}:
            raise ValueError(f"Saved preset differs from cutoff table for {r['target']}")
        ids = [cell["cell_id"] for cell in records if lower <= float(cell[r["signature"]]) <= 1.0]
        actual = [cell["cell_id"] for cell in table(dest / (r["target"] + ".csv"), ",")]
        if ids != actual:
            raise ValueError(f"Saved preset membership differs from released R for {r['target']}")
        members[r["target"]] = len(ids)
    checks = {s: compare(root / f"reference-{s}.csv", dest / (s + ".csv")) for s in ("scaled", "raw")}
    if not all(c["pass"] and c["values"] == c["finite"] for c in checks.values()):
        raise ValueError(f"Packaged preset project scores differ from R for {study}")
    return {"cells": len(records), "ordered_members_verified": members,
            "exact_scores": sum(c["values"] for c in checks.values()), "project": str(Path(study) / project.name)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("studio", "benchmark", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    studio, benchmark = args.studio.resolve(), args.benchmark.resolve()
    asset = benchmark / "evaluation" / "calibrated-gates.tsv"
    rules = {r["target"]: r for r in table(asset, "\t")}
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        dest = Path(tmp).resolve() / "presets"
        dest.mkdir()
        results = {study: verify(studio, study, benchmark / study / "full",
                                 [rules[t] for t in targets], dest / study)
                   for study, (_, targets) in COHORTS.items()}
        receipt = dict(studio_sha256=digest(studio), calibration_sha256=digest(asset), projects=results)
        (dest / "release-check.json").write_text(json.dumps(receipt, indent=2) + "\n")
        dest.rename(args.output)
