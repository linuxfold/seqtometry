"""Combine locked decisions and exact R receipts, retaining all external comparators."""
import argparse
import csv
import json
from pathlib import Path

from sklearn.metrics import average_precision_score

from audit_external import table, write_rows
from evaluate_pp_transfer import frozen
from test_pp_round3 import PRIMARY, SECONDARY


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("external", type=Path, nargs="+")
    p.add_argument("--tosti-input", type=Path, help="Summarize full-cohort scores by contributor-reported donor diagnosis.")
    args = p.parse_args()
    locked = frozen(args.model)
    digest = (args.model / "frozen.sha256").read_text().strip()
    training = json.loads((args.model / "r-parity-summary.json").read_text())
    if training["differences"] or training["undefined"] or training["max_abs_error"] or not training["finite"]:
        raise ValueError("Incomplete training R concordance")
    studies, values = {}, 0
    for folder in args.external:
        decision = json.loads((folder / "decision.json").read_text())
        study = decision["study"]
        if study in studies or study not in PRIMARY | SECONDARY or decision["model_sha256"] != digest:
            raise ValueError(f"Unexpected or duplicate evaluation: {study}")
        parity = json.loads((folder / "r-parity.json").read_text())
        if len(parity) != 2 or not all(r["pass"] and r["different"] == 0 and r["max_abs_error"] == 0 and r["undefined"] == 0 for r in parity):
            raise ValueError(f"Incomplete raw/scaled R concordance: {study}")
        with (folder / "performance.tsv").open() as f:
            metrics = {r["name"]: r for r in csv.DictReader(f, delimiter="\t")}
        aps = {k: float(v["ap"]) for k, v in metrics.items()}
        if set(aps) != {"shipped", "revised", "atlas", "tapic"} or aps["revised"] != decision["observed_ap"]:
            raise ValueError(f"Missing comparator or mismatched score: {study}")
        n = int(metrics["revised"]["cells"])
        if not all(r["cells"] == n and r["values"] == n * len(aps) for r in parity):
            raise ValueError(f"Wrong R comparison dimensions: {study}")
        values += sum(r["values"] for r in parity)
        decision.update(cells=n, positives=int(metrics["revised"]["positives"]), ap=aps)
        if study == "marquina":
            decision["interpretation"] = "Deposited Gamma/Delta annotations conflict with the authors' code and hormone measurements. Diagnostic only."
        studies[study] = decision
    if not PRIMARY.issubset(studies):
        raise ValueError(f"Required external evaluations missing: {PRIMARY - studies.keys()}")
    passed = (locked["nested_selection_passed"] and locked["selected_recipe_passed"]
              and all(studies[k]["passed"] for k in PRIMARY))
    report = dict(winner=locked["winner"], genes=locked["genes"], training=locked["training_studies"],
                  model_sha256=digest, promote_default=bool(passed), external=studies,
                  exact_raw_and_scaled_external_values=values, exact_scaled_training_values=training["finite"],
                  max_abs_error=0)
    args.output.mkdir(parents=True, exist_ok=True)
    if args.tosti_input:
        tosti = next(f for f in args.external if f.name == "tosti-adult")
        cells = table(args.tosti_input / "cells.tsv", "\t")
        scores = table(tosti / "reference-scaled.csv", ",")
        manifest = json.loads((args.tosti_input / "manifest.json").read_text())
        if manifest["study"] != "tosti-adult" or [c["cell_id"] for c in cells] != [s["cell_id"] for s in scores]:
            raise ValueError("Tosti subgroup metadata and scored barcodes differ")
        context = manifest["donor_context"]
        clinical = []
        for normal, group in [(True, "organ donors annotated normal"), (False, "pancreatectomy donors")]:
            indices = [i for i, c in enumerate(cells) if (context[c["donor"]]["diagnosis"] == "normal") == normal]
            truth = [cells[i]["cell_type"] == "Gamma (PP) cells" for i in indices]
            for model in ("shipped", "revised", "atlas", "tapic"):
                ap = average_precision_score(truth, [float(scores[i][model]) for i in indices])
                clinical.append(dict(group=group, signature=model, profiles=len(truth), positives=sum(truth), ap=float(ap)))
        write_rows(args.output / "tosti-clinical-context.tsv", clinical)
    (args.output / "decision.json").write_text(json.dumps(report, indent=2) + "\n")
    gmt = ["Experimental human gamma (PP) · seven-study candidate", "Training-only freeze " + digest, *locked["genes"]]
    (args.output / "gamma-PP-candidate.gmt").write_text("\t".join(gmt) + "\n")
    print(json.dumps({"promote": passed, "values": values}))


if __name__ == "__main__":
    main()
