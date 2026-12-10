"""Compare independent Studio and R PBMC outputs by original 10x barcode."""
import argparse
import csv
import json
import math
from pathlib import Path


def load_table(directory, filename, identifier, required):
    with (directory / filename).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        missing = {identifier, *required}.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{filename} missing columns {sorted(missing)}")
        records = {}
        for row in reader:
            key = row[identifier]
            if not key or key in records:
                raise ValueError(f"{filename} duplicate or empty barcode {key!r}")
            records[key] = row
    if not records:
        raise ValueError(f"{filename} contains no cells")
    return records


def boolean(value):
    if value.lower() in ("true", "1"):
        return True
    if value.lower() in ("false", "0"):
        return False
    raise ValueError(f"Invalid logical field {value!r}")


def number(value):
    return math.nan if value in ("", "NA") else float(value)


def membership(want, got):
    missing = sorted(want - got)
    extra = sorted(got - want)
    return {
        "reference_count": len(want),
        "studio_count": len(got),
        "missing_count": len(missing),
        "extra_count": len(extra),
        "missing_examples": missing[:10],
        "extra_examples": extra[:10],
    }


def compare_numbers(reference, studio, name, tolerance):
    errors = []
    mismatches = 0
    examples = []
    for key in sorted(reference.keys() & studio.keys()):
        want = number(reference[key][name])
        got = number(studio[key][name])
        if math.isnan(want) and math.isnan(got):
            continue
        if math.isfinite(want) and math.isfinite(got):
            error = abs(want - got)
            errors.append(error)
            if error <= tolerance:
                continue
        elif want == got:
            continue
        mismatches += 1
        if len(examples) < 5:
            examples.append(key)
    return {
        "finite_pairs": len(errors),
        "max_abs_error": max(errors, default=0.0),
        "mean_abs_error": math.fsum(errors) / len(errors) if errors else 0.0,
        "above_tolerance": mismatches,
        "tolerance": tolerance,
        "examples": sorted(examples),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("studio", type=Path)
    parser.add_argument("--score-atol", type=float, default=0.0)
    parser.add_argument("--qc-atol", type=float, default=0.0)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if min(args.score_atol, args.qc_atol) < 0:
        parser.error("Tolerances must be nonnegative")
    fields = ["counts", "detected", "mitochondrial_percent", "size_factor"]
    flags = ["low_library", "low_features", "high_mito", "discard"]
    specs = [
        ("qc.csv", "barcode", fields + flags),
        ("all-scores.csv", "cell_id", ["T cell", "B cell"]),
        ("gate-scores.csv", "cell_id", ["NK cell", "Monocyte"]),
    ]
    ref, got = [
        [load_table(path, *spec) for spec in specs]
        for path in [args.reference, args.studio]
    ]
    results = {}
    success = True
    for index, (filename, _, columns) in enumerate(specs):
        a, b = ref[index], got[index]
        group = membership(a.keys(), b.keys())
        success &= not (group["missing_count"] or group["extra_count"])
        group["original_order_equal"] = list(a) == list(b)
        success &= group["original_order_equal"]
        columns_report = {}
        for name in columns:
            if name in flags:
                bad = sum(boolean(a[k][name]) != boolean(b[k][name]) for k in a.keys() & b.keys())
                columns_report[name] = {"flag_mismatches": bad}
                success &= bad == 0
            else:
                tolerance = args.score_atol if index else (0.0 if name in ("counts", "detected") else args.qc_atol)
                column = compare_numbers(a, b, name, tolerance)
                columns_report[name] = column
                success &= column["above_tolerance"] == 0
        group["columns"] = columns_report
        results[filename] = group
    for label, (qc, all_scores, gated) in zip(["reference", "studio"], [ref, got]):
        retained = {k for k, row in qc.items() if not boolean(row["discard"])}
        gate = {k for k, row in all_scores.items()
                if number(row["T cell"]) < 0.5 and number(row["B cell"]) < 0.5}
        checks = {
            "scores_match_retained_barcodes": retained == all_scores.keys(),
            "gate_matches_strict_T_B_thresholds": gate == gated.keys(),
        }
        results[label + "_internal_checks"] = checks
        success &= all(checks.values())
    results["pass"] = bool(success)
    report = json.dumps(results, allow_nan=False, sort_keys=True, indent=2) + "\n"
    print(report, end="")
    if args.report:
        args.report.write_text(report, encoding="utf-8")
    return 0 if success else 1


if __name__ == "__main__":
    raise SystemExit(main())
