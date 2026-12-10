"""Prepare independent donor folds and verify every frozen mouse signature score against released R."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from compare_tissue_scores import compare, compare_qc
from run_tissue_studio import FOLDS, export_defaults, run_agent

HERE = Path(__file__).resolve().parent


def prepare_counts(binary, data, project):
    run_agent(binary, [
        {"op": "prepare_counts", "path": str(data),
         "options": {"qc": True, "normalize": True, "magic": True, "seed": 1}},
        {"op": "save", "path": str(project)},
    ])


def freeze_catalog(binary, project, gmt):
    result = run_agent(binary, [
        {"op": "open", "path": str(project)},
        {"op": "list_signatures", "species": "Mouse", "limit": 10000, "gmt": str(gmt)},
    ])[-1]
    names = [entry["name"] for entry in result["signatures"]]
    if len(names) != result["total"] or len(set(names)) != len(names) or not names:
        raise ValueError("Incomplete or duplicate discovery signature catalogue")
    return names


def reference_scores(release, counts, matrix, gmt, scores):
    scorer = HERE / "reference_tissue_scores.R"
    subprocess.run(["Rscript", scorer, release, counts, "-", matrix, "qc-normalize-magic"],
                   check=True)
    subprocess.run(["Rscript", scorer, release, matrix, gmt, scores, "reference-rds"], check=True)


def summarize(data, results, reference, matrices):
    reports = {}
    for fold, matrix in matrices.items():
        scores = f"{fold}-defaults.csv"
        checked = compare(reference / scores, results / scores)
        r_qc = reference / f"{fold}-qc.csv"
        shutil.copyfile(str(matrix) + ".qc.csv", r_qc)
        shutil.copyfile(str(matrix) + ".session.txt", reference / f"{fold}-preparation-session.txt")
        checked["qc"] = compare_qc(r_qc, results / f"{fold}-qc.csv")
        checked["pass"] = checked["pass"] and checked["qc"]["pass"]
        (reference / f"{fold}-comparison.json").write_text(json.dumps(checked, indent=2) + "\n")
        reports[fold] = {k: v for k, v in checked.items() if k not in ("per_signature", "examples")}
    summary = {
        "dataset": json.loads((data / "dataset-provenance.json").read_text())["dataset"],
        "reference": (reference / "discovery-preparation-session.txt").read_text().splitlines()[0],
        "method": "Independent raw-count QC, normalization and MAGIC for each donor fold; "
                  "released R and Studio scoring use the same discovery-resolved gene sets.",
        "folds": reports,
        "values_compared": sum(r["values"] for r in reports.values()),
        "max_abs_error": max(r["max_abs_error"] for r in reports.values()),
        "pass": all(r["pass"] for r in reports.values()),
    }
    (reference / "comparison-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not summary["pass"]:
        raise ValueError("Score or per-barcode QC mismatch; inspect the fold comparisons")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("studio", type=Path)
    parser.add_argument("data", type=Path, help="10x donor folds from prepare_trachea_10x.py")
    parser.add_argument("results", type=Path, help="New output directory")
    parser.add_argument("--r-source", type=Path, required=True, help="Released Seqtometry source tree")
    args = parser.parse_args()
    studio, data, results = (p.resolve() for p in (args.studio, args.data, args.results))
    results.mkdir(parents=True, exist_ok=False)
    for filename in ("labels.tsv", "dataset-provenance.json"):
        shutil.copyfile(data / filename, results / filename)
    reference = results / "reference"
    reference.mkdir()
    with tempfile.TemporaryDirectory(dir=results) as tmp:
        temp = Path(tmp)
        projects = {fold: results / f"{fold}.seqstudio" for fold in FOLDS}
        matrices = {fold: temp / f"{fold}.rds" for fold in FOLDS}
        for fold in FOLDS:
            prepare_counts(studio, data / fold, projects[fold])
        gmt = results / "catalog.gmt"
        names = freeze_catalog(studio, projects["discovery"], gmt)
        for fold in FOLDS:
            export_defaults(studio, projects[fold], fold, results, temp, names)
            reference_scores(args.r_source.resolve(), data / fold, matrices[fold], gmt,
                             reference / f"{fold}-defaults.csv")
        summary = summarize(data, results, reference, matrices)
        print(json.dumps({"scores_compared": summary["values_compared"],
                          "max_abs_error": summary["max_abs_error"], "pass": summary["pass"]}))


if __name__ == "__main__":
    main()
