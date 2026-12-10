"""Verify a shipped macOS Studio launcher, from raw 10x counts to saved gates, against released R.

Run once per tissue. Supply the baseline score directory, its blind ranking TSV,
and the same prespecified cell-type map used in the ranker-only benchmark.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import file_digest, sha256
import json
import math
import os
from pathlib import Path
import plistlib
import shutil
import subprocess
import tempfile

from compare_signature_rankings import compare as compare_ranks
from record_signature_ranking import record
from run_ranking_scores import freeze_catalog, prepare_counts, summarize
from run_tissue_studio import FOLDS, FROZEN, export_defaults, run_agent, write_tsv

HERE = Path(__file__).resolve().parent


def table(path, delimiter=","):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def gmt(path):
    with path.open(newline="", encoding="utf-8") as f:
        entries = list(csv.reader(f, delimiter="\t"))
    names = {r[0]: r for r in entries}
    if (
        not entries
        or len(names) != len(entries)
        or any(len(r) < 3 or not r[0] for r in entries)
    ):
        raise ValueError(f"Empty, malformed or duplicated sets in {path}")
    return names


def catalog_changes(old, new):
    a, b = gmt(old / "catalog.gmt"), gmt(new / "catalog.gmt")
    changes = {}
    for name in sorted(a.keys() | b.keys()):
        prior, now = a.get(name, []), b.get(name, [])
        left, right = set(prior[2:]), set(now[2:])
        changes[name] = dict(
            signature=name,
            baseline_markers=len(left),
            shipped_markers=len(right),
            shared_markers=len(left & right),
            membership_changed=left != right,
            old_source=prior[1] if prior else None,
            new_source=now[1] if now else None,
        )
    for fold in FOLDS:
        with (
            (old / f"{fold}-defaults.csv").open(newline="") as fo,
            (new / f"{fold}-defaults.csv").open(newline="") as fn,
        ):
            old_rows, new_rows = csv.reader(fo), csv.reader(fn)
            ih, jh = next(old_rows), next(new_rows)
            if set(ih[1:]) != set(a) or set(jh[1:]) != set(b):
                raise ValueError(
                    f"Frozen catalogue does not match {fold} score columns"
                )
            shared = [
                (name, ih.index(name), jh.index(name)) for name in a.keys() & b.keys()
            ]
            differences = dict.fromkeys((name for name, _, _ in shared), 0)
            for row1, row2 in zip(old_rows, new_rows, strict=True):
                if row1[0] != row2[0]:
                    raise ValueError(f"Misaligned {fold} barcodes")
                for name, i, j in shared:
                    x, y = float(row1[i]), float(row2[j])
                    if x != y and not (math.isnan(x) and math.isnan(y)):
                        differences[name] += 1
            for name, row in changes.items():
                row[fold + "_different_scores"] = differences.get(name)
                if not row["membership_changed"] and differences.get(name, 0):
                    raise ValueError(
                        f"Unchanged genes gave different scores for {name} in {fold}"
                    )
    with (new / "catalog-changes.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=next(iter(changes.values())))
        w.writeheader()
        w.writerows(changes.values())
    changed = [name for name, r in changes.items() if r["membership_changed"]]
    adjusted = [
        name
        for name, r in changes.items()
        if any(r[k + "_different_scores"] for k in FOLDS)
    ]
    if not changed or not adjusted:
        raise ValueError(
            "No evidence of a changed deployed gene set and resulting scores"
        )
    return dict(
        baseline_signatures=len(a),
        shipped_signatures=len(b),
        changed_membership=changed,
        changed_scores=adjusted,
    )


def thresholds(data, rank, sets):
    names = [r["signature"] for r in table(rank, "\t")][:10]
    rows = table(data / "discovery-defaults.csv")
    bounds = {}
    for name in names:
        values = sorted(float(x[name]) for x in rows)
        if all(map(math.isfinite, values)) and values[0] != values[-1]:
            cutoff = values[math.ceil(0.9 * len(values)) - 1]
            bounds[name] = (
                cutoff,
                1.0 if cutoff < 1.0 else math.nextafter(1.0, math.inf),
            )
    if not bounds:
        raise ValueError("No usable top-decile gate")
    prefix = data / "top10.gmt"
    with prefix.open("w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(
            sets[n] for n in bounds
        )
    write_tsv(
        data / "gates.tsv",
        ["signature", "lower_inclusive", "upper_inclusive"],
        ((s, *interval) for s, interval in bounds.items()),
    )
    return bounds


def make_project(binary, project, fold, dest, bounds):
    steps = [dict(op="open", path=str(project))]
    held = fold == "holdout"
    if held:
        steps.append(
            dict(op="import_signatures", path=str(dest / "top10.gmt"), prefix=FROZEN)
        )
    outputs = dest / "members" / fold
    outputs.mkdir(parents=True)
    expected = table(dest / "reference" / f"{fold}-defaults.csv")
    for i, (name, interval) in enumerate(bounds.items(), 1):
        gate = f"Top decile {i} · {name}"
        steps.extend(
            [
                dict(
                    op="gate",
                    parent="root",
                    name=gate,
                    x=(FROZEN if held else "") + name,
                    region=dict(shape="interval", bounds=interval),
                    reason="Discovery 90th percentile, transferred unchanged.",
                ),
                dict(op="members", population=gate, csv=str(outputs / f"{i:02}.csv")),
            ]
        )
    steps.append(dict(op="save", path=str(dest / f"{fold}.seqstudio")))
    result = run_agent(binary, steps)
    measured = [r for r in result if r["op"] == "gate"]
    counts = {}
    for i, (name, interval) in enumerate(bounds.items(), 1):
        actual = [r["cell_id"] for r in table(outputs / f"{i:02}.csv")]
        wanted = [
            r["cell_id"]
            for r in expected
            if interval[0] <= float(r[name]) <= interval[1]
        ]
        if actual != wanted or measured[i - 1]["cells"] != len(actual):
            raise ValueError(f"Wrong {fold} barcodes from {name}")
        counts[name] = len(actual)
    return counts


def verify_training(tissue, inputs, source):
    # Publishers' barcode namespaces are consistent within, but not between, tissues.
    trained = table(inputs / f"mouse-tms-{tissue}" / "cells.tsv", "\t")
    labels = table(source / "labels.tsv", "\t")
    codes = {r["cell_id"] for r in trained}
    donors = {r["sample"] for r in trained}
    tests = [r for r in labels if r["split"] == "holdout"]
    if codes & {r["cell_id"] for r in tests} or donors & {r["donor"] for r in tests}:
        raise ValueError(
            "A held-out evaluation barcode or donor appears in consensus training"
        )
    return dict(
        training_cells=len(codes),
        training_donors=sorted(donors),
        heldout_donors=sorted({r["donor"] for r in tests}),
        shared_cells=0,
        shared_donors=0,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tissue", choices=["trachea", "pancreas"])
    cli.add_argument(
        "launcher",
        type=Path,
        help="The dist/seqtometry-studio symlink from the packaged macOS app",
    )
    cli.add_argument(
        "raw",
        type=Path,
        help="Original 10x discovery/holdout directories with labels.tsv",
    )
    cli.add_argument(
        "baseline_data", type=Path, help="Old catalog.gmt and baseline score CSVs"
    )
    cli.add_argument(
        "baseline_rank",
        type=Path,
        help="Saved discovery ranking TSV from the previous release",
    )
    cli.add_argument("result", type=Path, help="New destination")
    cli.add_argument("--r-source", type=Path, required=True)
    cli.add_argument(
        "--r-libs", help="External library search path for the independent R process"
    )
    cli.add_argument(
        "--reference-matrices",
        type=Path,
        help="Optional already prepared independent discovery.rds/holdout.rds and matching QC/session sidecars; otherwise prepare from the raw counts in R",
    )
    cli.add_argument(
        "--training-inputs",
        type=Path,
        help="Consensus training inputs for verification of the excluded evaluation donors",
    )
    cli.add_argument(
        "--catalog-map",
        type=Path,
        help="Previously specified annotation-to-catalogue mapping; defaults to the shipped tissue map",
    )
    args = cli.parse_args()
    app = args.launcher.absolute()
    if not app.is_symlink():
        raise ValueError("Select the packaged launcher symlink")
    bundle = app.resolve().parent.parent
    with (bundle / "Info.plist").open("rb") as f:
        info = plistlib.load(f)
    if not (bundle / "Resources/R/bin/Rscript").exists():
        raise ValueError("Missing packaged R runtime")
    reference_env = dict(os.environ)
    if args.r_libs:
        reference_env["R_LIBS"] = args.r_libs
    # In particular, keep the launcher symlink itself intact through subprocess
    # invocation. Resolving it here would hide an actual runtime-regression class.
    for key in (
        "R_LIBS",
        "R_LIBS_SITE",
        "R_LIBS_USER",
        "SEQTOMETRY_RSCRIPT",
        "R_HOME",
        "R_PROFILE",
        "R_PROFILE_USER",
        "R_ENVIRON",
        "R_ENVIRON_USER",
    ):
        os.environ.pop(key, None)
    source = args.raw.resolve()
    baseline = args.baseline_data.resolve()
    dest = args.result.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    ref = dest / "reference"
    ref.mkdir()
    map_path = (args.catalog_map or HERE / f"{args.tissue}_catalog.tsv").resolve()
    shutil.copyfile(args.baseline_rank, dest / "baseline.tsv")
    release = args.r_source.resolve()
    runner = HERE / "reference_tissue_scores.R"
    digest = sha256(app.read_bytes()).hexdigest()
    with tempfile.TemporaryDirectory(prefix="seqstudio-deployed-") as tmp:
        temp = Path(tmp)
        projects = {f: temp / f"{f}.seqstudio" for f in FOLDS}
        matrices = {
            f: (args.reference_matrices or temp).resolve() / f"{f}.rds" for f in FOLDS
        }

        def prepare(f):
            prepare_counts(app, source / f, projects[f])
            if not args.reference_matrices:
                subprocess.run(
                    [
                        "Rscript",
                        runner,
                        release,
                        source / f,
                        "-",
                        matrices[f],
                        "qc-normalize-magic",
                    ],
                    env=reference_env,
                    check=True,
                )

        with ThreadPoolExecutor(max_workers=2) as workers:
            list(workers.map(prepare, FOLDS))
        names = freeze_catalog(app, projects["discovery"], dest / "catalog.gmt")
        record(app, projects["discovery"], dest / "revised.tsv")

        def score(f):
            workspace = temp / f
            workspace.mkdir()
            export_defaults(app, projects[f], f, dest, workspace, names)
            subprocess.run(
                [
                    "Rscript",
                    runner,
                    release,
                    matrices[f],
                    dest / "catalog.gmt",
                    ref / f"{f}-defaults.csv",
                    "reference-rds",
                ],
                env=reference_env,
                check=True,
            )

        with ThreadPoolExecutor(max_workers=2) as workers:
            list(workers.map(score, FOLDS))
        parity = summarize(source, dest, ref, matrices)
        r_assets = {
            "R/score.R": release / "R/score.R",
            "src/wks.cpp": release / "src/wks.cpp",
            **{f"{f}.rds": matrices[f] for f in FOLDS},
        }
        reference_sha256 = {}
        for name, path in r_assets.items():
            with path.open("rb") as stream:
                reference_sha256[name] = file_digest(stream, "sha256").hexdigest()
        changed = catalog_changes(baseline, dest)
        bounds = thresholds(dest, dest / "revised.tsv", gmt(dest / "catalog.gmt"))
        memberships = {}
        with ThreadPoolExecutor(max_workers=2) as workers:
            jobs = {
                f: workers.submit(make_project, app, projects[f], f, dest, bounds)
                for f in FOLDS
            }
            memberships = {f: job.result() for f, job in jobs.items()}
    for name in ["labels.tsv", "dataset-provenance.json"]:
        shutil.copyfile(source / name, dest / name)
    compare_ranks(args.tissue, dest, map_path, dest, baseline_data=baseline)
    split = (
        verify_training(args.tissue, args.training_inputs, source)
        if args.training_inputs
        else None
    )
    if digest != sha256(app.read_bytes()).hexdigest():
        raise ValueError("Studio executable changed during verification")
    result = dict(
        tissue=args.tissue,
        revision=info["StudioSourceRevision"],
        launcher=str(app),
        binary_sha256=digest,
        released_r_score_values=parity["values_compared"],
        max_abs_error=parity["max_abs_error"],
        external_r_overrides_used_by_studio=False,
        independent_reference_sha256=reference_sha256,
        changed_catalogue=changed,
        gate_membership_vs_released_r=memberships,
        checked_gates=sum(map(len, memberships.values())),
        gate_barcode_differences=0,
        consensus_training_audit=split,
        discovery_training_note="The released bank can use the TMS discovery donors' annotated cells. Held-out pools were excluded from signature training. This is a donor-holdout deployment benchmark.",
    )
    (dest / "deployment.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(
        json.dumps(
            dict(
                tissue=args.tissue,
                cells=parity["folds"]["holdout"]["cells"],
                values=parity["values_compared"],
                changed=len(changed["changed_membership"]),
                gate_checks=result["checked_gates"],
            )
        )
    )


if __name__ == "__main__":
    main()
