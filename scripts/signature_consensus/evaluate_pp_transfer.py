"""Select a human PP marker recipe on training studies and test its frozen list."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from sklearn.metrics import average_precision_score

from build import (
    Dataset,
    TISSUE,
    consensus,
    markers,
    original_catalog,
    study_evidence,
    write_matrix,
)
from audit_external import compare, table, write_rows

TYPE = "Gamma (PP) cells"
ORIGINAL_STUDIES = {"baron", "muraro", "segerstolpe", "xin"}
OPTIONS = [
    (family, k)
    for family in ("consensus", "atlas-supported")
    for k in (5, 10, 15, 20, 30)
]


def name(option):
    return "%s-%02d" % option


def variants(evidence, atlas):
    ordered = consensus(evidence)
    supported = [g for g in ordered if g in set(atlas)]
    return {
        name((family, k)): (supported if family == "atlas-supported" else ordered)[:k]
        for family, k in OPTIONS
    }


def score(args, ds, rows, sets, out, raw=False):
    out.mkdir(parents=True)
    gmt = out / "definitions.gmt"
    gmt.write_text(
        "".join("\t".join([k, "Study transfer", *v]) + "\n" for k, v in sets.items())
    )
    if any(len(v) == 0 or len(v) != len(set(v)) for v in sets.values()):
        raise ValueError("Each comparison requires unique markers")
    receipts = []
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "matrix"
        write_matrix(ds, rows, matrix, reference_csc=True)
        if raw and args.reference_workers > 1:
            with (out / "R-both.log").open("w") as log:
                subprocess.run(
                    [
                        "Rscript",
                        Path(__file__).with_name("reference_pp_scores.R"),
                        args.release,
                        matrix,
                        gmt,
                        out,
                        str(args.reference_workers),
                    ],
                    check=True,
                    stdout=log,
                    stderr=log,
                )
        for scale in ["scaled", "raw"] if raw else ["scaled"]:
            native, ref = out / f"studio-{scale}.csv", out / f"reference-{scale}.csv"
            subprocess.run(
                [
                    args.studio,
                    "--score",
                    matrix,
                    gmt,
                    native,
                    *(["--raw"] if scale == "raw" else []),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            if not raw or args.reference_workers == 1:
                with (out / f"R-{scale}.log").open("w") as log:
                    subprocess.run(
                        [
                            "Rscript",
                            TISSUE / "reference_tissue_scores.R",
                            args.release,
                            matrix,
                            gmt,
                            ref,
                            "reference-csc",
                            "-",
                            scale,
                        ],
                        check=True,
                        stdout=log,
                        stderr=log,
                    )
            comparison = compare(ref, native)
            if not comparison["pass"]:
                raise ValueError(f"Released R differs in {out}/{scale}")
            receipts.append(
                {
                    k: v
                    for k, v in comparison.items()
                    if k not in ("per_signature", "examples")
                }
            )
    (out / "r-parity.json").write_text(json.dumps(receipts, indent=2) + "\n")
    data = table(out / "studio-scaled.csv", ",")
    if [r["cell_id"] for r in data] != [ds.ids[i] for i in rows]:
        raise ValueError("Cell barcodes differ from source")
    truth = ds.labels[rows] == TYPE
    records = []
    for k, v in sets.items():
        values = np.array([float(r[k]) for r in data])
        if truth.any():
            ap = (
                average_precision_score(truth, values)
                if np.isfinite(values).all()
                else truth.mean()
            )
        else:
            ap = None
        records.append(
            dict(
                study=ds.study,
                name=k,
                cells=len(rows),
                positives=int(truth.sum()),
                prevalence=float(truth.mean()),
                genes=len(v),
                ap=None if ap is None else float(ap),
            )
        )
    write_rows(out / "performance.tsv", records)
    return {r["name"]: r for r in records}


def eligible(metrics, option):
    ap = np.array([v[option]["ap"] for v in metrics])
    base = np.array([v["atlas"]["ap"] for v in metrics])
    prev = np.array([v[option]["prevalence"] for v in metrics])
    gain = ap - base
    return bool(
        np.median(ap) >= 0.65
        and np.median(gain) >= 0.02
        and np.min(gain) >= -0.10
        and (gain >= 0).mean() >= 0.6
        and np.min(ap - prev) >= 0.1
    )


def winner(folds, prefix):
    ranked = []
    for option in OPTIONS:
        key = prefix + name(option)
        if all(key in m and m[key]["genes"] >= 5 for m in folds):
            aps = [m[key]["ap"] for m in folds]
            ranked.append(
                (-min(aps), -np.median(aps), -np.mean(aps), option[1], name(option))
            )
    if not ranked:
        raise ValueError("No valid recurrent marker recipe")
    return min(ranked)[-1]


def train(args):
    bank = [
        r
        for r in table(args.previous_bank, "\t")
        if r["species"] == "Human" and r["cell_type"] == TYPE
    ][0]
    if set(bank["studies"].split(",")) != ORIGINAL_STUDIES:
        raise ValueError("Use the previous shipped catalogue")
    atlas = original_catalog(args.atlas)["Human", TYPE]
    ds = {}
    evidence = {}
    for study in sorted(ORIGINAL_STUDIES | {"tapic"}):
        folder = (args.extra_inputs if study == "tapic" else args.inputs) / (
            "pancreas-" + study
        )
        d = Dataset.read(folder)
        if d.study != study or d.species != "Human" or np.sum(d.labels == TYPE) < 20:
            raise ValueError(f"Invalid training fold {study}")
        source = (
            markers(d)
            if study == "tapic"
            else json.loads((args.saved_markers / (d.path.name + ".json")).read_text())
        )
        ds[study] = d
        evidence[study] = study_evidence([source[TYPE]])
    original = consensus({k: v for k, v in evidence.items() if k in ORIGINAL_STUDIES})
    if original != bank["genes"].split(","):
        raise ValueError("Historical marker bank reconstruction failed")

    def folds(study):
        available = {k: v for k, v in evidence.items() if k != study}
        sets = {
            "atlas": atlas,
            "previous_procedure": consensus(
                {k: v for k, v in available.items() if k in ORIGINAL_STUDIES}
            ),
        }
        sets.update(variants(available, atlas))
        # Simulate inner CV using the same evaluation population once for all gene sets.
        for outer in available:
            genes = variants({k: v for k, v in available.items() if k != outer}, atlas)
            sets.update(
                {
                    "exclude_" + outer + "/" + k: v
                    for k, v in genes.items()
                    if len(v) >= 5
                }
            )
        sets = {k: v for k, v in sets.items() if len(v) >= 5}
        d = ds[study]
        rows = d.sample()
        if np.sum(d.labels[rows] == TYPE) < 20:
            raise ValueError(f"Too few held-out positives in {study}")
        return study, score(args, d, rows, sets, args.out / "folds" / study)

    with ThreadPoolExecutor(args.jobs) as pool:
        results = dict(pool.map(folds, sorted(ds)))
    sw = winner(list(results.values()), "")
    outer = []
    for held, metrics in results.items():
        selected = winner(
            [m for s, m in results.items() if s != held], "exclude_" + held + "/"
        )
        row = metrics[selected]
        outer.append(
            dict(
                study=held,
                inner_winner=selected,
                ap=row["ap"],
                atlas_ap=metrics["atlas"]["ap"],
                previous_procedure_ap=metrics["previous_procedure"]["ap"],
                prevalence=row["prevalence"],
                positives=row["positives"],
            )
        )
    write_rows(args.out / "nested-study-validation.tsv", outer)
    aps = [d["ap"] for d in outer]
    atl = [d["atlas_ap"] for d in outer]
    genes = variants(evidence, atlas)[sw]
    fixed = dict(
        winner=sw,
        training_studies=sorted(ds),
        genes=genes,
        atlas=atlas,
        previous=original,
        selected_recipe_passed=eligible(list(results.values()), sw),
        nested_selection_passed=eligible(
            [
                {
                    "selected": {"ap": r["ap"], "prevalence": r["prevalence"]},
                    "atlas": {"ap": r["atlas_ap"]},
                }
                for r in outer
            ],
            "selected",
        ),
        nested_median_ap=float(np.median(aps)),
        nested_median_atlas_ap=float(np.median(atl)),
        nested_worst_gain=float(np.min(np.array(aps) - atl)),
    )
    path = args.out / "frozen.json"
    path.write_text(json.dumps(fixed, indent=2) + "\n")
    (args.out / "frozen.sha256").write_text(
        sha256(path.read_bytes()).hexdigest() + "\n"
    )
    print(json.dumps(fixed), flush=True)


def frozen(output):
    path = output / "frozen.json"
    if (output / "frozen.sha256").read_text().strip() != sha256(
        path.read_bytes()
    ).hexdigest():
        raise ValueError("Frozen list changed")
    return json.loads(path.read_text())


def external(args):
    locked = frozen(args.out)
    data = Dataset.read(args.dataset)
    if (
        data.species != "Human"
        or data.study not in {"tritschler", "wang", "lawlor", "grun"}
        or data.study in locked["training_studies"]
    ):
        raise ValueError("Not a held-out human dataset")
    dest = args.out / "external" / data.study
    sets = {
        key: locked[which]
        for key, which in (
            ("revised", "genes"),
            ("atlas", "atlas"),
            ("shipped", "previous"),
        )
    }
    result = score(args, data, list(range(len(data.ids))), sets, dest, raw=True)
    if data.study in {"tritschler", "wang"}:
        subgroup_report(data, dest)
    print(json.dumps(result), flush=True)


def subgroup_report(data, dest):
    scores = table(dest / "studio-scaled.csv", ",")
    metadata = table(data.path / "cells.tsv", "\t")
    if [s["cell_id"] for s in scores] != [m["cell_id"] for m in metadata]:
        raise ValueError("Subgroup labels must match the scored barcodes")
    if data.study == "wang":
        # Fresh and cultured HP-15085 aliquots belong to the same source donor.
        grouping = {
            "donor": [r["sample_title"].split()[0].split("::")[0] for r in metadata],
            "health": [r["health"] for r in metadata],
        }
    else:
        grouping = {"donor": [r["donor"] for r in metadata]}
    for field, groups in grouping.items():
        details = []
        for group in sorted(set(groups)):
            keep = np.array(groups) == group
            truth = data.labels[keep] == TYPE
            for model in ("atlas", "shipped", "revised"):
                values = np.array([float(row[model]) for row in scores])[keep]
                ap = (
                    float(average_precision_score(truth, values))
                    if truth.any() and (~truth).any()
                    else "unavailable"
                )
                details.append(
                    {
                        field: group,
                        "model": model,
                        "cells": int(keep.sum()),
                        "positives": int(truth.sum()),
                        "ap": ap,
                    }
                )
        write_rows(dest / ("donors.tsv" if field == "donor" else "health.tsv"), details)


def decide(args):
    definition = frozen(args.out)
    if (
        not definition["nested_selection_passed"]
        or not definition["selected_recipe_passed"]
    ):
        raise ValueError("Training validation did not pass")
    studies = {}
    for study in ("wang", "tritschler", "grun", "lawlor"):
        rows = table(args.out / "external" / study / "performance.tsv", "\t")
        studies[study] = {r["name"]: float(r["ap"]) if r["ap"] else None for r in rows}
    w, t = studies["wang"], studies["tritschler"]
    wang_pass = (
        w["revised"] >= w["shipped"] + 0.02 and w["revised"] >= w["atlas"] - 0.005
    )
    tritschler_pass = t["revised"] >= max(0.65, max(t["atlas"], t["shipped"]) - 0.02)
    passed = wang_pass and tritschler_pass
    fallback = not passed and all(
        studies[s]["atlas"] > studies[s]["shipped"] for s in ("wang", "tritschler")
    )
    values = 0
    folders = [args.out / "folds" / s for s in definition["training_studies"]]
    folders.extend(args.out / "external" / s for s in studies)
    for folder in folders:
        path = folder / "r-parity.json"
        receipts = json.loads(path.read_text())
        if len(receipts) != (2 if folder.parent.name == "external" else 1):
            raise ValueError(f"Incomplete verification in {folder}")
        for receipt in receipts:
            if (
                not receipt["pass"]
                or receipt["max_abs_error"] != 0
                or receipt["different"]
            ):
                raise ValueError(f"R verification failed in {path}")
            values += receipt["values"]
    report = dict(
        selected_recipe=definition["winner"],
        frozen_sha256=(args.out / "frozen.sha256").read_text().strip(),
        study_ap=studies,
        wang_pass=wang_pass,
        tritschler_pass=tritschler_pass,
        action=(
            "promote" if passed else "restore_atlas" if fallback else "retain_shipped"
        ),
        r_values=values,
    )
    (args.out / "decision.json").write_text(json.dumps(report, indent=2) + "\n")
    (args.out / "pp-comparison.gmt").write_text(
        "\t".join(
            [
                "Human PP comparison - TAPIC candidate",
                "Five-study held-out evaluation",
                *definition["genes"],
            ]
        )
        + "\n"
        + "\t".join(
            [
                "Human PP comparison - PanglaoDB",
                "Original curated atlas",
                *definition["atlas"],
            ]
        )
        + "\n"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["train", "external", "decide"])
    parser.add_argument("studio", type=Path)
    parser.add_argument("release", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--extra-inputs", type=Path)
    parser.add_argument("--saved-markers", type=Path)
    parser.add_argument("--previous-bank", type=Path)
    parser.add_argument("--dataset", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--reference-workers",
        type=int,
        default=1,
        help="Parallel released R workers for full external cohorts on fork-capable systems",
    )
    parser.add_argument(
        "--atlas",
        type=Path,
        default=TISSUE.parents[1] / "crates/seqtometry-studio/assets/panglao.tsv",
    )
    args = parser.parse_args()
    if args.reference_workers < 1:
        parser.error("Reference worker count must be positive")
    if args.action == "train":
        train(args)
    elif args.action == "decide":
        decide(args)
    else:
        external(args)
