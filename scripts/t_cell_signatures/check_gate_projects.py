"""Reopen held-out gate projects in a packaged Studio and verify released-R outputs."""

import argparse
import json
from pathlib import Path
import tempfile

from validate_single_cell_gates import RULES, compare, digest, run_agent, table


COUNT_FIELDS = {
    "tp": "true_positives",
    "fp": "false_positives",
    "fn": "false_negatives",
    "tn": "true_negatives",
}


def check(studio, folder, tmp):
    meta = json.loads((folder / "cohort.json").read_text())
    # The original Yano receipt predates the panel field; bind it to the stored digest.
    panels = [p for p, file in RULES.items() if digest(file) == meta["rules_sha256"]]
    if len(panels) != 1 or meta.get("panel", panels[0]) != panels[0]:
        raise ValueError(f"{folder}: frozen gate definitions changed")
    rules = table(RULES[panels[0]], "\t")
    projects = list(folder.glob("*.seqstudio"))
    if len(projects) != 1:
        raise ValueError(f"{folder}: expected one saved Studio project")
    project = projects[0]
    study = meta["study"] + " · " + (meta.get("accession") or meta["doi"])
    names = [r["signature"] for r in rules]
    result = run_agent(
        studio,
        [
            {"op": "open", "path": str(project.resolve())},
            {"op": "inspect"},
            {
                "op": "list_signatures",
                "query": "T cell · CD4",
                "species": "Human",
                "limit": 10000,
            },
            *[
                {
                    "op": "score",
                    "population": "root",
                    "signatures": names,
                    "scaled": mode == "scaled",
                    "csv": str(tmp / f"{mode}.csv"),
                }
                for mode in ("raw", "scaled")
            ],
            *[
                {
                    "op": "members",
                    "population": r["target"],
                    "csv": str(tmp / (r["target"] + ".csv")),
                }
                for r in rules
            ],
        ],
    )
    values = {}
    for mode in ("raw", "scaled"):
        receipt = compare(folder / f"reference-{mode}.csv", tmp / f"{mode}.csv")
        if (
            not receipt["pass"]
            or receipt["undefined"]
            or receipt["signatures"] != len(rules)
        ):
            raise ValueError(
                f"{project}: {mode} scores differ from released R or are undefined"
            )
        values[mode] = receipt["values"]

    scaled = table(folder / "reference-scaled.csv", ",")
    truth = table(folder / "truth.tsv", "\t")
    ids = [r["cell_id"] for r in scaled]
    if ids != [r["cell_id"] for r in truth] or len(ids) != len(set(ids)):
        raise ValueError(f"{project}: reference/truth cell identities disagree")
    inspection, catalog = result[1:3]
    gates = {g["name"]: g for g in inspection["gates"]}
    if len(inspection["gates"]) != len(rules) or set(gates) != {
        r["target"] for r in rules
    }:
        raise ValueError(f"{project}: stored gate roster differs")
    entries = {r["name"]: r for r in catalog["signatures"]}
    definitions = {
        name: genes
        for name, _, *genes in (
            line.split("\t")
            for line in (folder / "definitions.gmt").read_text().splitlines()
        )
    }
    if any(entries[n]["genes"] != definitions[n] for n in names):
        raise ValueError(f"{project}: signature genes differ from scored GMT")
    rows = [
        r for r in table(folder / "performance.tsv", "\t") if r["donor"] == "pooled"
    ]
    pooled = {r["target"]: r for r in rows}
    if len(rows) != len(pooled) or set(pooled) != set(meta["target_labels"]):
        raise ValueError(f"{project}: missing or duplicate pooled comparison")
    members = {}
    for rule in rules:
        target, name, cutoff = (
            rule["target"],
            rule["signature"],
            float(rule["threshold"]),
        )
        gate = gates[target]
        if (
            gate["x"] != name
            or gate["parent"] != "root"
            or gate["region"] != {"shape": "interval", "bounds": [cutoff, 1.0]}
        ):
            raise ValueError(f"{project}: {target} axis or stored interval differs")
        expected = [r["cell_id"] for r in scaled if cutoff <= float(r[name]) <= 1.0]
        actual = [r["cell_id"] for r in table(tmp / (target + ".csv"), ",")]
        if actual != expected or gate["cells"] != len(expected):
            raise ValueError(f"{project}: {target} membership or order differs from R")
        members[target] = len(actual)
        if target not in pooled:
            continue
        row = pooled[target]
        if row["signature"] != name or float(row["threshold"]) != cutoff:
            raise ValueError(
                f"{project}: {target} performance and frozen gate disagree"
            )
        labels = meta["target_labels"][target]
        labels = [labels] if isinstance(labels, str) else labels
        positives = {r["cell_id"] for r in truth if r["cell_type"] in labels}
        hits = set(actual)
        counts = {
            "tp": len(hits & positives),
            "fp": len(hits - positives),
            "fn": len(positives - hits),
            "tn": len(ids) - len(hits | positives),
        }
        if any(counts[k] != int(row[k]) for k in COUNT_FIELDS):
            raise ValueError(
                f"{project}: {target} truth and reported confusion counts differ"
            )
        records = [
            e
            for e in entries[name]["t_cell_evidence"]
            if e["study"] == study and e["target"] == row["match"]
        ]
        if len(records) != 1:
            raise ValueError(
                f"{project}: {target} missing or ambiguous packaged evidence for {study}"
            )
        record = records[0]
        expected_gate = {
            "threshold": cutoff,
            **{field: counts[k] for k, field in COUNT_FIELDS.items()},
        }
        if (
            any(record["gate_recovery"][k] != v for k, v in expected_gate.items())
            or record["profiles"] != len(ids)
            or record["profiles"] != int(row["profiles"])
            or record["positives"] != len(positives)
            or record["positives"] != int(row["positives"])
            or record["average_precision"] != float(row["average_precision"])
        ):
            raise ValueError(
                f"{project}: {target} packaged performance differs from frozen results"
            )
    return dict(
        project=str(project.resolve()),
        cells=len(ids),
        exact_scores=values,
        ordered_gate_members=members,
        pooled_evidence_records=len(pooled),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("studio", type=Path)
    parser.add_argument("evaluations", nargs="+", type=Path)
    args = parser.parse_args()
    projects = []
    for folder in args.evaluations:
        with tempfile.TemporaryDirectory() as tmp:
            projects.append(check(args.studio.resolve(), folder, Path(tmp)))
    print(
        json.dumps(
            {"pass": True, "studio_sha256": digest(args.studio), "projects": projects},
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
