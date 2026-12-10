"""Compare all per-barcode, per-signature R and Studio score values at zero tolerance."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path


def compare_qc(reference, studio):
    keys = ("low_library", "low_features", "high_mito", "discard")
    def load(path):
        with path.open(encoding="utf-8", newline="") as f:
            rows = csv.DictReader(f)
            cell = "cell_id" if "cell_id" in rows.fieldnames else "barcode"
            records = {}
            for row in rows:
                if not row[cell] or row[cell] in records:
                    raise ValueError("Invalid barcode in QC table")
                flags = tuple(row[key].lower() for key in keys)
                if any(value not in {"true","false"} for value in flags):
                    raise ValueError("Invalid flag in QC table")
                records[row[cell]] = flags
            return records
    expected, actual = load(reference), load(studio)
    same_order = list(expected) == list(actual)
    differences = {name:sum(expected[c][i] != actual[c][i] for c in expected.keys() & actual.keys())
                   for i,name in enumerate(keys)}
    return {"input_cells":len(expected), "discarded":sum(flags[-1] == "true" for flags in expected.values()),
            "barcodes_and_order_identical":same_order, "flag_differences":differences,
            "pass":same_order and not any(differences.values())}


def compare_gates(reference_scores, boundaries, memberships):
    with boundaries.open(encoding="utf-8", newline="") as f:
        rules = list(csv.DictReader(f, delimiter="\t"))
    expected = {r["cell_type"]:[] for r in rules}
    if not rules or len(expected) != len(rules):
        raise ValueError("Gate definitions are empty or duplicated")
    with reference_scores.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            for rule in rules:
                if float(rule["threshold"]) <= float(row[rule["signature"]]) <= 1.0:
                    expected[rule["cell_type"]].append(row["cell_id"])
    actual = {name:[] for name in expected}
    with memberships.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            actual[row["cell_type"]].append(row["cell_id"])
    comparisons = {name:{"reference":len(ids), "studio":len(actual[name]),
                          "missing":len(set(ids)-set(actual[name])), "extra":len(set(actual[name])-set(ids)),
                          "barcodes_and_order_identical":ids==actual[name]} for name,ids in expected.items()}
    return {"pass":all(x["barcodes_and_order_identical"] for x in comparisons.values()), "populations":comparisons}


def compare(reference, studio):
    with reference.open(encoding="utf-8", newline="") as ref, studio.open(encoding="utf-8", newline="") as got:
        expected = csv.reader(ref)
        actual = csv.reader(got)
        names = next(expected)
        if names != next(actual) or names[0] != "cell_id" or len(set(names)) != len(names):
            raise ValueError("Score tables have different columns or an invalid header")
        by_signature = {name: {"finite": 0, "undefined": 0, "different": 0, "max_abs_error": 0.0}
                        for name in names[1:]}
        count = 0
        seen = set()
        examples = []
        for e, a in itertools.zip_longest(expected, actual):
            if not e or not a or len(e) != len(names) or len(a) != len(names):
                raise ValueError(f"Wrong score table dimensions at data row {count + 1}")
            if e[0] != a[0] or not e[0] or e[0] in seen:
                raise ValueError(f"Duplicate or misaligned cell barcode at row {count + 1}: {e[0]}, {a[0]}")
            seen.add(e[0])
            count += 1
            for col, name in enumerate(names[1:], start=1):
                stats = by_signature[name]
                x, y = float(e[col]), float(a[col])
                if math.isfinite(x) and math.isfinite(y):
                    stats["finite"] += 1
                    delta = abs(x-y)
                    stats["max_abs_error"] = max(stats["max_abs_error"], delta)
                    different = x != y
                elif math.isnan(x) and math.isnan(y):
                    stats["undefined"] += 1
                    different = False
                else:
                    different = True
                if different:
                    stats["different"] += 1
                    if len(examples) < 8:
                        examples.append({"cell_id": e[0], "signature": name, "R":e[col], "Studio":a[col]})
        if not count:
            raise ValueError("Both score tables are empty")
        differences = sum(c["different"] for c in by_signature.values())
        return {"cells":count, "barcodes_and_order_identical":True, "signatures":len(by_signature),
                "values":count*len(by_signature), "finite":sum(c["finite"] for c in by_signature.values()),
                "undefined":sum(c["undefined"] for c in by_signature.values()),
                "different":differences, "max_abs_error":max(c["max_abs_error"] for c in by_signature.values()),
                "pass":differences==0, "examples":examples, "per_signature":by_signature}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("studio", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--qc", type=Path, nargs=2, metavar=("R_QC","STUDIO_QC"))
    parser.add_argument("--gates", type=Path, nargs=2, metavar=("BOUNDARIES_TSV","STUDIO_MEMBERS_TSV"))
    args = parser.parse_args()
    results = compare(args.reference, args.studio)
    if args.qc:
        results["qc"] = compare_qc(*args.qc)
        results["pass"] = results["pass"] and results["qc"]["pass"]
    if args.gates:
        results["gates"] = compare_gates(args.reference, *args.gates)
        results["pass"] = results["pass"] and results["gates"]["pass"]
    args.report.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in results.items() if k not in {"per_signature","examples"}}))
    raise SystemExit(0 if results["pass"] else 1)
