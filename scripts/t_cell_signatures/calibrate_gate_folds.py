"""Fit single-cell cutoffs on training donors and compare both gate methods on held-out donors."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import tempfile

import numpy as np

from score_gate_folds import COHORTS
from validate import write_rows
from validate_single_cell_gates import RULES, compare, digest, run_agent, table

METHODS = ("bulk", "single_cell")
COUNT_KEYS = ("tp", "fp", "fn", "tn")


def json_file(path):
    return json.loads(path.read_text())


def read_scored_root(path, names):
    truth = table(path / "truth.tsv", "\t")
    ids = [r["cell_id"] for r in truth]
    reference = table(path / "reference-scaled.csv", ",")
    if not ids or len(set(ids)) != len(ids) or ids != [r["cell_id"] for r in reference]:
        raise ValueError(f"Duplicate or mismatched reference barcodes in {path}")
    parity = json_file(path / "r-parity.json")
    for mode in ("raw", "scaled"):
        if not parity[mode]["pass"] or parity[mode]["finite"] != len(names) * len(ids):
            raise ValueError(f"Invalid R comparison in {path}")
    scores = {n: np.array([float(row[n]) for row in reference]) for n in names}
    if any(not ((v >= 0) & (v <= 1)).all() for v in scores.values()):
        raise ValueError(f"Undefined or unscaled released-R score in {path}")
    return truth, scores


def counts(labels, picks):
    return dict(tp=int((labels & picks).sum()), fp=int((~labels & picks).sum()),
                fn=int((labels & ~picks).sum()), tn=int((~labels & ~picks).sum()))


def fit_threshold(labels, scores):
    if not labels.any() or labels.all():
        raise ValueError("Training requires positive and negative cells")
    # Compare exact rational metrics so floating-point roundoff cannot decide a tie.
    def objective(i):
        c = counts(labels, scores >= i / 100)
        tp, fp, fn = c["tp"], c["fp"], c["fn"]
        return Fraction(2 * tp, 2 * tp + fp + fn), Fraction(tp, max(1, tp + fp)), i
    return max(range(100), key=objective) / 100


def metrics(c):
    tp, fp, fn, tn = (c[k] for k in COUNT_KEYS)
    def ratio(n, d):
        return n / d if d else None
    return dict(cells=tp + fp + fn + tn, positives=tp + fn, **c,
                precision=ratio(tp, tp + fp), recall=ratio(tp, tp + fn),
                f1=ratio(2 * tp, 2 * tp + fp + fn))


def check_split(truth, expected, donors):
    actual = {r["cell_id"]: (r["donor"], r["cell_type"]) for r in truth}
    if actual != {cid: meta for cid, meta in expected.items() if meta[0] in donors}:
        raise ValueError("Split barcodes, donor IDs or labels differ from the prespecified assignment")


def native_gates(studio, test, project, rules, truth, scores, create):
    gates = [(r["target"] + " · " + method, r["signature"], r[method])
             for r in rules for method in METHODS]
    if create:
        project.parent.mkdir(parents=True)
        run_agent(studio, [
            {"op": "open", "path": str(test / "expression")},
            *[{"op": "gate", "name": gate, "x": name, "parent": "root",
               "region": {"shape": "interval", "bounds": [cutoff, 1]}}
              for gate, name, cutoff in gates],
            {"op": "save", "path": str(project)}])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        names = [r["signature"] for r in rules]
        result = run_agent(studio, [
            {"op": "open", "path": str(project)}, {"op": "inspect"},
            *[{"op": "score", "population": "root", "signatures": names, "scaled": mode == "scaled",
               "csv": str(tmp / (mode + ".csv"))} for mode in ("raw", "scaled")],
            *[{"op": "members", "population": gate, "csv": str(tmp / (gate + ".csv"))}
              for gate, _, _ in gates]])
        modes = {}
        for mode in ("raw", "scaled"):
            check = compare(test / f"reference-{mode}.csv", tmp / f"{mode}.csv")
            if not check["pass"] or check["finite"] != len(names) * len(truth):
                raise ValueError(f"{project} differs from released R in {mode} scoring")
            modes[mode] = check["finite"]
        saved = {g["name"]: g for g in result[1]["gates"]}
        if len(result[1]["gates"]) != len(gates) or set(saved) != {g[0] for g in gates}:
            raise ValueError(f"Saved gates differ in {project}")
        members = {}
        for gate, name, cutoff in gates:
            meta = saved[gate]
            expected = [r["cell_id"] for r, value in zip(truth, scores[name]) if cutoff <= value <= 1]
            actual = [r["cell_id"] for r in table(tmp / (gate + ".csv"), ",")]
            if (meta["x"] != name or meta["parent"] != "root"
                    or meta["region"] != {"shape": "interval", "bounds": [cutoff, 1.0]}
                    or meta["cells"] != len(expected) or actual != expected):
                raise ValueError(f"{project}: {gate} differs from frozen rule or ordered R membership")
            members[gate] = len(actual)
    return dict(exact_scores=modes, ordered_gate_members=members, project_sha256=digest(project))


def evaluate(root, projects, studio, create):
    bulk = {r["target"]: r for r in table(RULES["polarization"], "\t")}
    performance, thresholds, calibrations, checks = [], [], [], []
    for study, (folds, targets) in COHORTS.items():
        cohort = root / study
        meta = json_file(cohort / "cohort.json")
        if meta["bulk_rules_sha256"] != digest(RULES["polarization"]):
            raise ValueError("Bulk comparison no longer corresponds to prespecified cutoffs")
        names = [bulk[t]["signature"] for t in targets]
        definitions = dict((n, genes) for n, _, *genes in (
            line.split("\t") for line in (cohort / "full" / "definitions.gmt").read_text().splitlines()))
        labels = meta["source_manifest"]["target_labels"]
        groups = {t: {labels[t]} if isinstance(labels[t], str) else set(labels[t]) for t in targets}
        full_truth, full_scores = read_scored_root(cohort / "full", names)
        origin = {r["cell_id"]: (r["donor"], r["cell_type"]) for r in full_truth}
        assignments = {r["donor"]: int(r["fold"]) for r in table(cohort / "donor-folds.tsv", "\t")}
        if set(assignments) != {m[0] for m in origin.values()} or set(assignments.values()) != set(range(folds)):
            raise ValueError("Donor assignments do not match complete study")
        pooled = {(t, m): dict.fromkeys(COUNT_KEYS, 0) for t in targets for m in METHODS}
        fold_cutoffs = {t: [] for t in targets}
        for fold in range(folds):
            fold_name = f"fold-{fold}"
            path = cohort / fold_name
            train, train_scores = read_scored_root(path / "train", names)
            train_donors = {d for d, f in assignments.items() if f != fold}
            test_donors = set(assignments) - train_donors
            check_split(train, origin, train_donors)
            rules = []
            for target, name in zip(targets, names):
                y = np.array([r["cell_type"] in groups[target] for r in train])
                cutoff = fit_threshold(y, train_scores[name])
                fold_cutoffs[target].append(cutoff)
                rules.append(dict(target=target, signature=name, bulk=float(bulk[target]["threshold"]), single_cell=cutoff))
                thresholds.append(dict(study=study, fold=fold, target=target, signature=name,
                                       train_donors=",".join(sorted(train_donors)), test_donors=",".join(sorted(test_donors)),
                                       threshold=cutoff, **metrics(counts(y, train_scores[name] >= cutoff))))
            test, test_scores = read_scored_root(path / "test", names)
            check_split(test, origin, test_donors)
            project = projects / study / fold_name / "gates.seqstudio"
            receipt = native_gates(studio, path / "test", project, rules, test, test_scores, create)
            checks.append(dict(study=study, fold=fold, **receipt))
            donors = np.array([r["donor"] for r in test])
            for r in rules:
                target = r["target"]
                y = np.array([cell["cell_type"] in groups[target] for cell in test])
                for method in METHODS:
                    selected = test_scores[r["signature"]] >= r[method]
                    c = counts(y, selected)
                    row = dict(study=study, target=target, signature=r["signature"], method=method,
                               fold=fold, threshold=r[method])
                    performance.append(dict(**row, level="fold", donor="", **metrics(c)))
                    for k in COUNT_KEYS:
                        pooled[target, method][k] += c[k]
                    for d in sorted(test_donors):
                        keep = donors == d
                        performance.append(dict(**row, level="donor", donor=d, **metrics(counts(y[keep], selected[keep]))))
        for target, name in zip(targets, names):
            y = np.array([r["cell_type"] in groups[target] for r in full_truth])
            for method in METHODS:
                c = pooled[target, method]
                if sum(c.values()) != len(full_truth) or c["tp"] + c["fn"] != int(y.sum()):
                    raise ValueError("Out-of-fold comparison missed or duplicated cells")
                performance.append(dict(study=study, target=target, signature=name, method=method,
                                        fold="", threshold="", level="pooled", donor="", **metrics(c)))
            calibrations.append(dict(target=target, signature=name, genes=",".join(definitions[name]),
                                     source=meta["source_manifest"]["accession"], donors=len(assignments),
                                     profiles=len(y), positives=int(y.sum()), threshold=fit_threshold(y, full_scores[name]),
                                     bulk_threshold=float(bulk[target]["threshold"]),
                                     fold_thresholds=",".join(f"{x:.2f}" for x in fold_cutoffs[target]),
                                     **{f"{m}_{k}": pooled[target, m][k] for m in METHODS for k in COUNT_KEYS}))
    return {"performance.tsv": performance, "fold-thresholds.tsv": thresholds,
            "calibrated-gates.tsv": calibrations}, checks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scores", type=Path, help="Parent of the healthy and yano scored partitions")
    p.add_argument("studio", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--replay", action="store_true", help="Verify existing projects and reports using this Studio executable")
    args = p.parse_args()
    out = args.output.resolve()
    if out.exists() and not args.replay:
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "evaluation"
        stage.mkdir()
        data, checks = evaluate(args.scores.resolve(), out if args.replay else stage, args.studio.resolve(), not args.replay)
        for file, rows in data.items():
            write_rows(stage / file, rows)
            if args.replay and (stage / file).read_bytes() != (out / file).read_bytes():
                raise ValueError(f"Replayed {file} differs from original evaluation")
        receipt = dict(studio_sha256=digest(args.studio), projects=checks, passed=True)
        if args.replay:
            print(json.dumps(receipt))
        else:
            (stage / "replay.json").write_text(json.dumps(receipt, indent=2) + "\n")
            stage.rename(out)


if __name__ == "__main__":
    main()
