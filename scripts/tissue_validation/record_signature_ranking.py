"""Record blind Studio suggestions or compare a complete frozen catalogue against released R."""

import argparse
import csv
import hashlib
import json
import tempfile
from pathlib import Path

from compare_tissue_scores import compare
from run_tissue_studio import run_agent, write_tsv


def record(binary, project, output):
    steps = run_agent(
        binary,
        [
            {"op": "open", "path": str(project)},
            {"op": "inspect"},
            {"op": "list_signatures", "species": "Mouse", "limit": 10000},
            {"op": "suggest", "population": "root", "species": "Mouse", "limit": 10000},
        ],
    )
    info, catalogue, result = steps[1:]
    entries = catalogue["signatures"]
    if (
        info["gates"]
        or len(entries) != catalogue["total"]
        or any(
            not e["name"].startswith("Mouse · ")
            or not e["source"].startswith(
                ("PanglaoDB · Mouse · ", "Cross-study consensus · Mouse · ")
            )
            for e in entries
        )
    ):
        raise ValueError(
            "Use an ungated discovery project containing only the original catalogue"
        )
    ranked = result["suggestions"]
    names = [r["name"] for r in ranked]
    if len(set(names)) != len(names) or not set(names) <= {e["name"] for e in entries}:
        raise ValueError("Invalid ranked catalogue")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.with_suffix(".json").write_text(
        json.dumps(
            {
                "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                "cells": info["cells"],
                "catalogue_size": len(entries),
                "result": result,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )
    write_tsv(
        output,
        ["rank", "signature", "ranking_score", "matched", "genes", "source"],
        (
            (i, r["name"], r["rank"], r["matched"], r["marker_count"], r["source"])
            for i, r in enumerate(ranked, 1)
        ),
    )


def parity(binary, project, catalogue, reference, output):
    # Freeze the same gene lists even when symbol resolution differs between mouse pools.
    with catalogue.open(encoding="utf-8") as f:
        signatures = [row[0] for row in csv.reader(f, delimiter="\t")]
    prefix = "R parity / "
    with tempfile.TemporaryDirectory() as scratch:
        actual = Path(scratch) / "scores.csv"
        run_agent(
            binary,
            [
                {"op": "open", "path": str(project)},
                {"op": "import_signatures", "path": str(catalogue), "prefix": prefix},
                {
                    "op": "score",
                    "population": "root",
                    "signatures": [prefix + s for s in signatures],
                    "csv": str(actual),
                },
            ],
        )
        unqualified = Path(scratch) / "aligned.csv"
        with (
            actual.open(newline="", encoding="utf-8") as src,
            unqualified.open("w", newline="", encoding="utf-8") as dst,
        ):
            reader = csv.reader(src)
            if next(reader) != ["cell_id", *(prefix + s for s in signatures)]:
                raise ValueError("Unexpected catalogue or score order in Studio")
            writer = csv.writer(dst)
            writer.writerow(["cell_id", *signatures])
            writer.writerows(reader)
        result = compare(reference, unqualified)
    result["binary_sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
    result["reference"] = reference.name
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    if not result["pass"]:
        raise ValueError(f"R score mismatch; see {output}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    rank = commands.add_parser(
        "rank", help="Rank the discovery project without cell labels"
    )
    score = commands.add_parser(
        "parity", help="Rescore the complete catalogue at zero tolerance"
    )
    for sub in (rank, score):
        sub.add_argument("binary", type=Path)
        sub.add_argument("project", type=Path)
    score.add_argument("catalogue", type=Path, help="Frozen discovery GMT")
    score.add_argument("reference", type=Path, help="Independent released R score CSV")
    for sub in (rank, score):
        sub.add_argument("output", type=Path)
    args = cli.parse_args()
    if args.command == "rank":
        record(args.binary.resolve(), args.project.resolve(), args.output.resolve())
    else:
        parity(
            args.binary.resolve(),
            args.project.resolve(),
            args.catalogue.resolve(),
            args.reference.resolve(),
            args.output.resolve(),
        )
