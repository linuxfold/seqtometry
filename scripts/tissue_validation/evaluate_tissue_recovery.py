"""Evaluate production Seqtometry scores on nonoverlapping discovery and holdout pools."""

import argparse
from collections import Counter
import csv
from itertools import groupby
import math
import json
from statistics import median
from pathlib import Path
from tempfile import NamedTemporaryFile

TOP_K = 10
MIN_DISCOVERY = 20


def records(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write(path, rows, fields=None):
    rows = list(rows)
    fields = list(fields or rows[0])
    with NamedTemporaryFile(
        "w", dir=path.parent, delete=False, newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fields,
            delimiter="\t" if path.suffix == ".tsv" else ",",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
        staged = Path(stream.name)
    staged.replace(path)


def keyed(rows, column):
    result = {row[column]: row for row in rows}
    if len(result) != len(rows) or "" in result:
        raise ValueError(f"Missing or duplicate {column}")
    return result


def load_scores(path):
    rows = records(path, ",")
    keyed(rows, "cell_id")
    ids = [r["cell_id"] for r in rows]
    scores = {col: [float(r[col]) for r in rows] for col in rows[0] if col != "cell_id"}
    if any(v < 0 or v > 1 for col in scores.values() for v in col if math.isfinite(v)):
        raise ValueError(f"{path}: expected min-max scaled scores")
    return ids, scores


def groups(scores, positives):
    order = sorted(range(len(scores)), key=scores.__getitem__, reverse=True)
    for value, idx in groupby(order, key=scores.__getitem__):
        hits = size = 0
        for i in idx:
            hits += positives[i]
            size += 1
        yield value, hits, size - hits


def fit_boundary(scores, y):
    """F1 optimum inclusive high interval, then higher precision and higher boundary."""
    if not scores or not all(map(math.isfinite, scores)) or min(scores) == max(scores):
        return None
    total = sum(y)
    true = size = 0
    best = None
    for threshold, hits, misses in groups(scores, y):
        true += hits
        size += hits + misses
        if 2 <= size <= len(y) - 2 and true:
            key = (2 * true / (total + size), true / size, threshold)
            if best is None or key > best[0]:
                best = (key, threshold)
    return best


def metrics(scores, y, threshold):
    n = len(y)
    pos = sum(y)
    neg = n - pos
    finite = sum(map(math.isfinite, scores))
    out = dict(
        n=n,
        positive=pos,
        prevalence=pos / n if n else None,
        scored=finite,
        auroc=None,
        average_precision=None,
        threshold=threshold,
        predicted=None,
        tp=None,
        fp=None,
        fn=None,
        tn=None,
        precision=None,
        recall=None,
        f1=None,
    )
    if finite == n and pos and neg:
        tp = fp = 0
        concordant = ap = 0.0
        for _, hits, misses in groups(scores, y):
            concordant += hits * (neg - fp - misses / 2)
            tp += hits
            fp += misses
            ap += hits * tp / (tp + fp)
        out.update(auroc=concordant / (pos * neg), average_precision=ap / pos)
    if threshold is not None:
        selected = [math.isfinite(v) and v >= threshold for v in scores]
        tp = sum(a and b for a, b in zip(selected, y))
        n_sel = sum(selected)
        out.update(
            predicted=n_sel,
            tp=tp,
            fp=n_sel - tp,
            fn=pos - tp,
            tn=neg - n_sel + tp,
            precision=tp / n_sel if n_sel else None,
            recall=tp / pos if pos else None,
            f1=2 * tp / (n_sel + pos) if pos else None,
        )
    return out


def gene_sets(path):
    with path.open(newline="", encoding="utf-8") as stream:
        result = {}
        for row in csv.reader(stream, delimiter="\t"):
            if len(row) < 3 or row[0] in result:
                raise ValueError(f"Invalid GMT: {path}")
            result[row[0]] = set(row[2:])
        return result


def inputs(args):
    labels = keyed(records(args.labels), "cell_id")
    catalog = keyed(records(args.catalog), "cell_type")
    observed = {r["cell_type"] for r in labels.values()}
    if set(catalog) != observed:
        raise ValueError(
            f"Prespecified catalog map differs from labels: {set(catalog) ^ observed}"
        )
    ranked = sorted(
        records(args.output / "suggestions.tsv"), key=lambda r: int(r["rank"])
    )
    ranks = {r["signature"]: int(r["rank"]) for r in ranked}
    if len(ranks) != len(ranked) or sorted(ranks.values()) != list(
        range(1, len(ranked) + 1)
    ):
        raise ValueError("Recommendation ranks must be unique and contiguous from one")
    return labels, catalog, ranks


def plan(args):
    labels, catalog, ranks = inputs(args)
    ids, scores = load_scores(args.output / "discovery-defaults.csv")
    if any(labels[k]["split"] != "discovery" for k in ids):
        raise ValueError(
            "Discovery scores contain cells outside the preregistered discovery pool"
        )
    truth = [labels[k]["cell_type"] for k in ids]
    counts = Counter(truth)
    top = [s for s in ranks if ranks[s] <= TOP_K]
    candidates, direct, blind, members = [], [], [], []
    for cell_type in sorted(catalog):
        if min(counts[cell_type], len(ids) - counts[cell_type]) < MIN_DISCOVERY:
            continue
        y = [c == cell_type for c in truth]
        best = None
        for signature in top:
            fitted = fit_boundary(scores[signature], y)
            if fitted:
                (f1, ppv, _), threshold = fitted
                # Across equally predictive candidates prefer the earlier blind recommendation.
                key = f1, ppv, -ranks[signature]
                if best is None or key > best[0]:
                    best = key, signature, threshold
        if best:
            key, signature, threshold = best
            gated = [k for k, v in zip(ids, scores[signature]) if v >= threshold]
            candidates.append(
                dict(
                    cell_type=cell_type,
                    signature=signature,
                    threshold=threshold,
                    rank=ranks[signature],
                    discovery_positive=sum(y),
                    gated=len(gated),
                    discovery_f1=key[0],
                )
            )
            members.extend(dict(cell_type=cell_type, cell_id=k) for k in gated)
        signature = catalog[cell_type]["signature"]
        if signature in scores:
            fitted = fit_boundary(scores[signature], y)
            if fitted:
                direct.append(
                    dict(cell_type=cell_type, signature=signature, threshold=fitted[1])
                )
    for signature in top:
        vals = scores[signature]
        if not all(map(math.isfinite, vals)) or min(vals) == max(vals):
            blind.append(
                dict(
                    rank=ranks[signature],
                    signature=signature,
                    threshold=None,
                    discovery_majority=None,
                    discovery_gated=0,
                    discovery_purity=None,
                )
            )
            continue
        threshold = sorted(vals)[math.ceil(0.9 * len(vals)) - 1]
        gated = Counter(c for c, v in zip(truth, vals) if v >= threshold)
        maximum = max(gated.values())
        majority = min(c for c, k in gated.items() if k == maximum)
        blind.append(
            dict(
                rank=ranks[signature],
                signature=signature,
                threshold=threshold,
                discovery_majority=majority,
                discovery_gated=sum(gated.values()),
                discovery_purity=gated[majority] / sum(gated.values()),
            )
        )
    write(args.output / "discovery-members.tsv", members, ["cell_type", "cell_id"])
    write(
        args.output / "direct-boundaries.tsv",
        direct,
        ["cell_type", "signature", "threshold"],
    )
    write(args.output / "blind-boundaries.tsv", blind)
    write(
        args.output / "gates.tsv",
        candidates,
        [
            "cell_type",
            "signature",
            "threshold",
            "rank",
            "discovery_positive",
            "gated",
            "discovery_f1",
        ],
    )


def evaluate(args):
    labels, catalog, ranks = inputs(args)
    result_dir = args.output
    disc_ids, _ = load_scores(result_dir / "discovery-defaults.csv")
    test_ids, test_default = load_scores(result_dir / "holdout-defaults.csv")
    dd_ids, disc_derived = load_scores(result_dir / "discovery-derived.csv")
    td_ids, test_derived = load_scores(result_dir / "holdout-derived.csv")
    if dd_ids != disc_ids or td_ids != test_ids or set(disc_ids) & set(test_ids):
        raise ValueError("Default and derived cells must align within disjoint cohorts")
    if any(labels[k]["split"] != "discovery" for k in disc_ids) or any(
        labels[k]["split"] != "holdout" for k in test_ids
    ):
        raise ValueError(
            "Discovery and holdout cells violate their published pool allocation"
        )
    if {labels[k]["donor"] for k in disc_ids} & {labels[k]["donor"] for k in test_ids}:
        raise ValueError("Discovery and held-out donor/pool identifiers overlap")
    disc_truth = [labels[k]["cell_type"] for k in disc_ids]
    test_truth = [labels[k]["cell_type"] for k in test_ids]
    learned = keyed(records(result_dir / "gates.tsv"), "cell_type")
    direct = keyed(records(result_dir / "direct-boundaries.tsv"), "cell_type")
    blind = records(result_dir / "blind-boundaries.tsv")
    uncovered = [math.nan] * len(test_ids)
    class_rows, blind_rows, composition, derived_boundaries = [], [], [], []
    for c in sorted(catalog):
        y = [t == c for t in test_truth]
        disc_y = [t == c for t in disc_truth]
        for method in ("named_default", "best_of_top10", "gate_derived"):
            base_sig = learned.get(c, {}).get("signature", "")
            if method == "named_default":
                signature = catalog[c]["signature"]
                vals = test_default.get(signature, uncovered)
                threshold = float(direct[c]["threshold"]) if c in direct else None
                rank = ranks.get(signature)
            elif method == "best_of_top10":
                signature = base_sig
                vals = test_default.get(signature, uncovered)
                threshold = float(learned[c]["threshold"]) if c in learned else None
                rank = ranks.get(signature)
            else:
                signature = c if c in test_derived else ""
                vals = test_derived.get(c, uncovered)
                fitted = fit_boundary(disc_derived.get(c, []), disc_y)
                threshold = fitted[1] if fitted else None
                rank = None
                if fitted:
                    derived_boundaries.append(
                        dict(
                            cell_type=c, threshold=threshold, discovery_f1=fitted[0][0]
                        )
                    )
            measured = metrics(vals, y, threshold)
            reasons = []
            if not signature:
                reasons.append("no gene set")
            if not measured["scored"] and signature:
                reasons.append("undefined scores")
            if sum(disc_y) < MIN_DISCOVERY:
                reasons.append("fewer than 20 discovery positives")
            if sum(y) < MIN_DISCOVERY:
                reasons.append("fewer than 20 held-out positives")
            if threshold is None and signature:
                reasons.append("no fitted boundary")
            class_rows.append(
                dict(
                    cell_type=c,
                    method=method,
                    signature=signature,
                    rank=rank,
                    parent_signature=base_sig if method == "gate_derived" else "",
                    discovery_positive=sum(disc_y),
                    status="; ".join(reasons) or "evaluated",
                    **measured,
                )
            )
            if threshold is not None:
                distribution = Counter(
                    t
                    for t, v in zip(test_truth, vals)
                    if math.isfinite(v) and v >= threshold
                )
                composition.extend(
                    dict(
                        target=c,
                        method=method,
                        signature=signature,
                        observed=t,
                        count=distribution[t],
                    )
                    for t in sorted(catalog)
                )
    for b in blind:
        signature = b["signature"]
        assigned = b["discovery_majority"]
        vals = test_default[signature]
        threshold = float(b["threshold"]) if b["threshold"] else None
        y = [t == assigned for t in test_truth]
        blind_rows.append(
            dict(
                **{k: v for k, v in b.items() if k != "threshold"},
                **metrics(vals, y, threshold),
            )
        )
        if threshold is not None:
            dist = Counter(
                t
                for t, v in zip(test_truth, vals)
                if math.isfinite(v) and v >= threshold
            )
            composition.extend(
                dict(
                    target=assigned,
                    method="blind_top_decile",
                    signature=signature,
                    observed=t,
                    count=dist[t],
                )
                for t in sorted(catalog)
            )
    write(
        result_dir / "derived-boundaries.tsv",
        derived_boundaries,
        ["cell_type", "threshold", "discovery_f1"],
    )
    write(result_dir / "population-recovery.csv", class_rows)
    write(result_dir / "blind-recommendations.csv", blind_rows)
    write(result_dir / "gate-composition.csv", composition)
    # Count individual true/false calls gained or lost when reusing a derived marker list.
    original_sets = gene_sets(result_dir / "catalog.gmt")
    derived_sets = gene_sets(result_dir / "derived.gmt")
    mfile = result_dir / "discovery-gate-members.tsv"

    def membership(p):
        grouped = {}
        for r in records(p):
            grouped.setdefault(r["cell_type"], []).append(r["cell_id"])
        return grouped

    if membership(mfile) != membership(result_dir / "discovery-members.tsv"):
        raise ValueError(
            "Studio discovery gate barcodes or order differ from the inclusive interval"
        )
    expected_holdout = {}
    for c, r in learned.items():
        threshold = float(r["threshold"])
        inside = [
            k
            for k, value in zip(test_ids, test_default[r["signature"]])
            if math.isfinite(value) and value >= threshold
        ]
        if inside:
            expected_holdout[c] = inside
    if membership(result_dir / "holdout-gate-members.tsv") != expected_holdout:
        raise ValueError(
            "Studio holdout gate barcodes or order differ from the locked interval"
        )
    changed = []
    for c in sorted(learned):
        if c not in test_derived:
            continue
        rows = {r["method"]: r for r in class_rows if r["cell_type"] == c}
        first = rows["best_of_top10"]
        second = rows["gate_derived"]
        if first["threshold"] is None or second["threshold"] is None:
            continue
        transitions = Counter()
        for truth, v, d in zip(
            test_truth, test_default[first["signature"]], test_derived[c]
        ):
            before = math.isfinite(v) and v >= first["threshold"]
            after = math.isfinite(d) and d >= second["threshold"]
            if before != after:
                kind = ("true_" if truth == c else "false_") + (
                    "added" if after else "removed"
                )
                transitions[kind] += 1
        parent_genes = original_sets[first["signature"]]
        derived_genes = derived_sets[c]
        overlap = parent_genes & derived_genes
        changed.append(
            dict(
                cell_type=c,
                parent_signature=first["signature"],
                derived_genes=len(derived_genes),
                shared_genes=len(overlap),
                shared_symbols=",".join(sorted(overlap)),
                **{
                    key: transitions[key]
                    for key in [
                        "true_added",
                        "true_removed",
                        "false_added",
                        "false_removed",
                    ]
                },
            )
        )
    write(
        result_dir / "transfer-changes.csv",
        changed,
        [
            "cell_type",
            "parent_signature",
            "derived_genes",
            "shared_genes",
            "shared_symbols",
            "true_added",
            "true_removed",
            "false_added",
            "false_removed",
        ],
    )
    eligible = sorted(
        c
        for c in catalog
        if disc_truth.count(c) >= MIN_DISCOVERY and test_truth.count(c) >= MIN_DISCOVERY
    )
    summary = dict(
        discovery_cells=len(disc_ids),
        holdout_cells=len(test_ids),
        discovery_pools=sorted({labels[k]["donor"] for k in disc_ids}),
        holdout_pools=sorted({labels[k]["donor"] for k in test_ids}),
        eligible_classes=eligible,
        blind_top10_distinct_pluralities=sorted(
            set(r["discovery_majority"] for r in blind_rows)
        ),
        named_controls=sum(bool(r["signature"]) for r in catalog.values()),
        named_controls_in_top10=sum(
            ranks.get(r["signature"], TOP_K + 1) <= TOP_K for r in catalog.values()
        ),
        methods={},
    )
    for method in ["named_default", "best_of_top10", "gate_derived"]:
        rows = [
            r
            for r in class_rows
            if r["cell_type"] in eligible
            and r["method"] == method
            and r["threshold"] is not None
        ]
        summary["methods"][method] = {"n_classes": len(rows)}
        for key in ["auroc", "average_precision", "f1", "recall", "precision"]:
            values = [r[key] for r in rows if r[key] is not None]
            summary["methods"][method]["median_" + key] = (
                median(values) if values else None
            )
    (result_dir / "recovery-summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    split = {"discovery": set(disc_ids), "holdout": set(test_ids)}
    counts = Counter((r["donor"], r["cell_type"]) for r in labels.values())
    flow = []
    for name, included in split.items():
        donors = sorted({labels[k]["donor"] for k in included})
        for donor in donors:
            kept = Counter(
                labels[k]["cell_type"] for k in included if labels[k]["donor"] == donor
            )
            for celltype in sorted(catalog):
                flow.append(
                    dict(
                        split=name,
                        donor=donor,
                        cell_type=celltype,
                        input=counts[(donor, celltype)],
                        evaluated=kept[celltype],
                    )
                )
    write(result_dir / "class-counts.csv", flow)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["plan", "evaluate"])
    cli.add_argument("labels", type=Path)
    cli.add_argument("catalog", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    (plan if args.action == "plan" else evaluate)(args)
