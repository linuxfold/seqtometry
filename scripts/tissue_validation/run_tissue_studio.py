"""Reproduce the donor-disjoint Tabula Muris Senis trachea benchmark using Studio's public agent CLI."""

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
FOLDS = ("discovery", "holdout")
FROZEN = "Discovery · "


def run_agent(binary, steps):
    result = subprocess.run(
        [binary, "agent", "run", "-"],
        input=json.dumps({"api_version": 1, "steps": steps}),
        text=True,
        capture_output=True,
    )
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="")
    try:
        receipt = json.loads(result.stdout)
    except ValueError as e:
        raise RuntimeError(f"Invalid Studio response: {result.stdout[:1000]}") from e
    if result.returncode or not receipt["ok"]:
        raise RuntimeError(f"Studio workflow failed: {receipt.get('error')}")
    return receipt["results"]


def write_tsv(path, headers, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)


def discovery_catalog(binary, project, dest):
    response = run_agent(
        binary,
        [
            {"op": "open", "path": str(project)},
            {"op": "inspect"},
            {
                "op": "list_signatures",
                "species": "Mouse",
                "limit": 10000,
                "gmt": str(dest / "catalog.gmt"),
            },
            {"op": "suggest", "species": "Mouse", "limit": 10000},
        ],
    )
    if response[1]["gates"] or response[1]["preparation"] is None:
        raise ValueError("Expected a prepared, ungated discovery project")
    listed, suggestions = response[2], response[3]["suggestions"]
    entries = listed["signatures"]
    if len(entries) != listed["total"]:
        raise ValueError("The full mouse catalog was not returned")
    gene_sets = {s["name"]: s for s in entries}
    with (dest / "top10.gmt").open("w", encoding="utf-8") as out:
        for r in suggestions[:10]:
            s = gene_sets[r["name"]]
            out.write("\t".join([s["name"], s["source"], *s["genes"]]) + "\n")
    write_tsv(
        dest / "suggestions.tsv",
        [
            "rank",
            "signature",
            "matched",
            "genes",
            "detection",
            "coexpression",
            "ranking_score",
            "source",
        ],
        (
            (
                i,
                r["name"],
                r["matched"],
                r["marker_count"],
                r["mean_detection"],
                r["coexpression"],
                r["rank"],
                r["source"],
            )
            for i, r in enumerate(suggestions, 1)
        ),
    )
    return list(gene_sets)


def catalog_steps(project, fold, dest):
    steps = [{"op": "open", "path": str(project)}]
    if fold == "holdout":
        steps.append(
            {
                "op": "import_signatures",
                "path": str(dest / "catalog.gmt"),
                "prefix": FROZEN,
            }
        )
    return steps


def export_defaults(binary, project, fold, dest, temp, names):
    steps = catalog_steps(project, fold, dest)
    held = fold == "holdout"
    columns = [FROZEN + n for n in names] if held else names
    final = dest / f"{fold}-defaults.csv"
    output = temp / "qualified.csv" if held else final
    run_agent(
        binary,
        steps
        + [
            {"op": "qc_export", "csv": str(dest / f"{fold}-qc.csv")},
            {
                "op": "score",
                "population": "root",
                "signatures": columns,
                "csv": str(output),
            },
        ],
    )
    if held:
        # The saved project keeps the qualified discovery definitions. Strip the
        # qualifier only in this comparison table; numeric CSV text passes through unchanged.
        with (
            output.open(encoding="utf-8", newline="") as source,
            final.open("w", encoding="utf-8", newline="") as out,
        ):
            if next(csv.reader(source)) != ["cell_id", *columns]:
                raise ValueError("Unexpected score columns in frozen catalog export")
            csv.writer(out, lineterminator="\n").writerow(["cell_id", *names])
            shutil.copyfileobj(source, out)


def run_gates(binary, project, fold, dest, temp):
    with (dest / "gates.tsv").open(encoding="utf-8", newline="") as f:
        gates = list(csv.DictReader(f, delimiter="\t"))
    names = [gate["cell_type"] for gate in gates]
    discovery = fold == "discovery"
    steps = catalog_steps(project, fold, dest)
    if not discovery:
        steps.append({"op": "import_signatures", "path": str(dest / "derived.gmt")})
    members = []
    derived = []
    for i, gate in enumerate(gates):
        target = gate["cell_type"]
        name = f"{target} · discovery interval"
        member_file = temp / f"{fold}-members-{i}.csv"
        members.append(member_file)
        axis = ("" if discovery else FROZEN) + gate["signature"]
        steps += [
            {
                "op": "gate",
                "name": name,
                "parent": "root",
                "x": axis,
                "region": {
                    "shape": "interval",
                    "bounds": [float(gate["threshold"]), 1.0],
                },
                "reason": "Interval fitted on annotated discovery cells and frozen for transfer.",
            },
            {"op": "members", "population": name, "csv": str(member_file)},
        ]
        if discovery:
            gmt = temp / f"derived-{i}.gmt"
            derived.append(gmt)
            steps.append(
                {
                    "op": "derive",
                    "population": name,
                    "name": target,
                    "limit": 30,
                    "gmt": str(gmt),
                }
            )
    steps += [
        {
            "op": "score",
            "population": "root",
            "signatures": names,
            "csv": str(dest / f"{fold}-derived.csv"),
        },
        {"op": "save", "path": str(dest / f"{fold}.seqstudio")},
    ]
    response = run_agent(binary, steps)
    if discovery:
        with (dest / "derived.gmt").open("w", encoding="utf-8") as out:
            for gmt in derived:
                out.write(gmt.read_text(encoding="utf-8"))
        write_tsv(
            dest / "derived-markers.tsv",
            ["cell_type", "rank", "gene", "effect"],
            (
                (r["name"], i, g["gene"], g["effect"])
                for r in response
                if r["op"] == "derive"
                for i, g in enumerate(r["markers"], 1)
            ),
        )

    def gate_members():
        for name, path in zip(names, members):
            with path.open(encoding="utf-8", newline="") as f:
                for row in csv.DictReader(f):
                    yield name, row["cell_id"]

    write_tsv(
        dest / f"{fold}-gate-members.tsv", ["cell_type", "cell_id"], gate_members()
    )


def compare_release(release, data, dest, temp):
    reference = dest / "reference"
    reference.mkdir()
    scorer = HERE / "reference_tissue_scores.R"
    comparator = HERE / "compare_tissue_scores.py"
    summary = {"reference": str(release), "seed": 1, "tolerance": 0, "folds": {}}
    for fold in FOLDS:
        matrix = temp / f"{fold}.rds"
        subprocess.run(
            [
                "Rscript",
                scorer,
                release,
                data / fold,
                "-",
                matrix,
                "qc-normalize-magic",
            ],
            check=True,
        )
        qc = reference / f"{fold}.rds.qc.csv"
        shutil.copyfile(str(matrix) + ".qc.csv", qc)
        shutil.copyfile(
            str(matrix) + ".session.txt", reference / f"{fold}.rds.session.txt"
        )
        results = {}
        for kind, gmt in [("defaults", "catalog.gmt"), ("derived", "derived.gmt")]:
            scores = reference / f"{fold}-{kind}.csv"
            subprocess.run(
                [
                    "Rscript",
                    scorer,
                    release,
                    matrix,
                    dest / gmt,
                    scores,
                    "reference-rds",
                ],
                check=True,
            )
            group = "default" if kind == "defaults" else kind
            receipt = reference / f"{fold}-{group}-comparison.json"
            compare = [sys.executable, comparator, scores, dest / scores.name, receipt]
            if kind == "defaults":
                compare += [
                    "--qc",
                    qc,
                    dest / f"{fold}-qc.csv",
                    "--gates",
                    dest / "gates.tsv",
                    dest / f"{fold}-gate-members.tsv",
                ]
            subprocess.run(compare, check=True)
            report = json.loads(receipt.read_text(encoding="utf-8"))
            results[kind] = {
                k: report[k]
                for k in ("cells", "signatures", "values", "max_abs_error", "pass")
            }
        summary["folds"][fold] = results
    summary["default_scores"] = sum(
        fold["defaults"]["values"] for fold in summary["folds"].values()
    )
    summary["derived_scores"] = sum(
        fold["derived"]["values"] for fold in summary["folds"].values()
    )
    summary["scores_compared"] = summary["default_scores"] + summary["derived_scores"]
    summary["max_absolute_error"] = max(
        result["max_abs_error"]
        for fold in summary["folds"].values()
        for result in fold.values()
    )
    summary["pass"] = all(
        result["pass"] for fold in summary["folds"].values() for result in fold.values()
    )
    (reference / "comparison-summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("studio", type=Path, help="Seqtometry Studio executable")
    cli.add_argument(
        "data",
        type=Path,
        help="Extracted tissue directory with labels.tsv and both 10x folds",
    )
    cli.add_argument("output", type=Path, help="New results directory")
    cli.add_argument(
        "--prepared",
        type=Path,
        help="Reuse discovery.seqstudio and holdout.seqstudio prepared separately from their raw counts",
    )
    cli.add_argument("--mapping", type=Path, default=HERE / "trachea_catalog.tsv")
    cli.add_argument(
        "--r-source",
        type=Path,
        help="Also regenerate and compare the independent released R workflow",
    )
    args = cli.parse_args()
    binary, data, dest = [p.resolve() for p in (args.studio, args.data, args.output)]
    if dest.exists():
        cli.error("Choose a new results directory")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=".trachea-study-", dir=dest.parent
    ) as scratch:
        temp = Path(scratch)
        stage = temp / "results"
        stage.mkdir()
        for file in ("labels.tsv", "dataset-provenance.json"):
            shutil.copyfile(data / file, stage / file)
        shutil.copyfile(args.mapping, stage / "trachea_catalog.tsv")
        prepared = args.prepared.resolve() if args.prepared else temp
        projects = {fold: prepared / f"{fold}.seqstudio" for fold in FOLDS}
        if args.prepared is None:
            for fold, path in projects.items():
                print(f"Preparing {fold} raw counts", file=sys.stderr, flush=True)
                run_agent(
                    binary,
                    [
                        {
                            "op": "prepare_counts",
                            "path": str(data / fold),
                            "options": {
                                "qc": True,
                                "normalize": True,
                                "magic": True,
                                "seed": 1,
                            },
                        },
                        {"op": "save", "path": str(path)},
                    ],
                )
        print("Ranking discovery signatures", file=sys.stderr, flush=True)
        names = discovery_catalog(binary, projects["discovery"], stage)

        def evaluate(action):
            subprocess.run(
                [
                    sys.executable,
                    HERE / "evaluate_tissue_recovery.py",
                    action,
                    stage / "labels.tsv",
                    stage / "trachea_catalog.tsv",
                    stage,
                ],
                check=True,
            )

        for fold, project in projects.items():
            print(f"Scoring {fold} catalog and gates", file=sys.stderr, flush=True)
            export_defaults(binary, project, fold, stage, temp, names)
            if fold == "discovery":
                evaluate("plan")
            run_gates(binary, project, fold, stage, temp)
        evaluate("evaluate")
        if args.r_source:
            compare_release(args.r_source.resolve(), data, stage, temp)
        stage.rename(dest)
    print(dest)


if __name__ == "__main__":
    main()
