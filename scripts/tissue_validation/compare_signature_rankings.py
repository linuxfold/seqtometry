"""Compare frozen candidate lists on annotated discovery and held-out mouse pools."""

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

from evaluate_tissue_recovery import (
    fit_boundary,
    keyed,
    load_scores,
    metrics,
    records,
    write,
)


def read_ranks(path, available):
    rows = records(path)
    names = keyed(rows, "signature")
    by_rank = sorted(rows, key=lambda row: int(row["rank"]))
    if [int(row["rank"]) for row in by_rank] != list(range(1, len(rows) + 1)):
        raise ValueError(f"Expected consecutive ranks in {path}")
    if not names or set(names) - available:
        raise ValueError(f"Empty ranking or candidates without scores in {path}")
    return [row["signature"] for row in by_rank]


def plurality(counts):
    return min(counts, key=lambda label: (-counts[label], label)) if counts else ""


def blind_gate(signature, discovery, holdout, labels, heldout_counts):
    train, test = discovery[signature], holdout[signature]
    train_labels, test_labels = labels
    row = {
        "signature": signature,
        "threshold": None,
        "discovery_gated": 0,
        "discovery_plurality": "",
        "discovery_purity": None,
        "holdout_gated": 0,
        "holdout_plurality": "",
        "holdout_prevalence": None,
        "holdout_precision": None,
        "holdout_recall": None,
        "holdout_f1": None,
        "holdout_enrichment": None,
    }
    if not all(map(math.isfinite, train)) or min(train) == max(train):
        return row
    threshold = sorted(train)[math.ceil(0.9 * len(train)) - 1]
    counts = Counter(
        label for label, value in zip(train_labels, train) if value >= threshold
    )
    target = plurality(counts)
    heldout = Counter(
        label
        for label, value in zip(test_labels, test)
        if math.isfinite(value) and value >= threshold
    )
    ntrain, ntest = sum(counts.values()), sum(heldout.values())
    prevalence = heldout_counts[target] / len(test)
    precision = heldout[target] / ntest if ntest else None
    row.update(
        threshold=threshold,
        discovery_gated=ntrain,
        discovery_plurality=target,
        discovery_purity=counts[target] / ntrain,
        holdout_gated=ntest,
        holdout_plurality=plurality(heldout),
        holdout_prevalence=prevalence,
        holdout_precision=precision,
        holdout_recall=heldout[target] / heldout_counts[target]
        if heldout_counts[target]
        else None,
        holdout_f1=2 * heldout[target] / (ntest + heldout_counts[target])
        if heldout_counts[target]
        else None,
        holdout_enrichment=precision / prevalence
        if precision is not None and prevalence
        else None,
    )
    return row


def compare(tissue, data, map_path, result, baseline_data=None):
    mapping = keyed(records(map_path), "cell_type")
    labels = keyed(records(data / "labels.tsv"), "cell_id")
    if {item["cell_type"] for item in labels.values()} != set(mapping):
        raise ValueError("Label vocabulary differs from the prespecified map")
    ids, scores, truth, donors = {}, {}, {}, {}
    for split in ("discovery", "holdout"):
        ids[split], scores[split] = load_scores(data / f"{split}-defaults.csv")
        selected = [labels[cell] for cell in ids[split]]
        if any(cell["split"] != split for cell in selected):
            raise ValueError(f"{split} score IDs include cells from the other split")
        truth[split] = [cell["cell_type"] for cell in selected]
        donors[split] = sorted({cell["donor"] for cell in selected})
    if set(ids["discovery"]) & set(ids["holdout"]) or set(donors["discovery"]) & set(
        donors["holdout"]
    ):
        raise ValueError("Training and evaluation share donors or cell IDs")
    train, test = scores["discovery"], scores["holdout"]
    if train.keys() != test.keys() or any(not s.startswith("Mouse · ") for s in train):
        raise ValueError("Expected identical built-in mouse score columns")
    method_scores = {"baseline": scores, "revised": scores}
    if baseline_data:
        previous = {}
        for split in ("discovery", "holdout"):
            barcodes, previous[split] = load_scores(baseline_data / f"{split}-defaults.csv")
            if barcodes != ids[split]:
                raise ValueError(f"Different {split} cells across catalogue versions")
        if previous["discovery"].keys() != previous["holdout"].keys():
            raise ValueError("Inconsistent baseline catalogue across folds")
        method_scores["baseline"] = previous
    ntrain, ntest = Counter(truth["discovery"]), Counter(truth["holdout"])
    eligible = sorted(c for c in mapping if ntrain[c] >= 20 and ntest[c] >= 20)
    if not eligible:
        raise ValueError("No class has at least 20 retained cells in each split")
    methods = ("baseline", "revised")
    paths = [result / f"{method}.tsv" for method in methods]
    ranking = {
        method: read_ranks(path, set(method_scores[method]["discovery"])) for method, path in zip(methods, paths)
    }
    rank = {
        method: {name: i for i, name in enumerate(names, 1)}
        for method, names in ranking.items()
    }
    controls = []
    for cell_type, row in sorted(mapping.items()):
        name = row["signature"]
        if name and name not in train:
            raise ValueError(f"Missing prespecified control {name}")
        controls.append(
            {
                **row,
                "discovery_cells": ntrain[cell_type],
                "holdout_cells": ntest[cell_type],
                "eligible": cell_type in eligible,
                **{method + "_rank": rank[method].get(name) for method in methods},
            }
        )
    summary = {
        "tissue": tissue,
        "ranked_on": "discovery",
        "donors": donors,
        "cells": {split: len(rows) for split, rows in ids.items()},
        "eligible_classes": eligible,
        "classes_observed": len(mapping),
        "scored_signatures": len(train),
        "named_controls": sum(bool(row["signature"]) for row in controls),
        "eligible_named_controls": sum(
            bool(row["signature"]) and row["eligible"] for row in controls
        ),
        "inputs_sha256": {
            p.name: sha256(p.read_bytes()).hexdigest() for p in [map_path, *paths]
        },
        "results": {},
    }

    @lru_cache(maxsize=None)
    def fit(method, c, name):
        return fit_boundary(method_scores[method]["discovery"][name], [t == c for t in truth["discovery"]])

    @lru_cache(maxsize=None)
    def transfer(method, c, name, boundary):
        return metrics(method_scores[method]["holdout"][name], [t == c for t in truth["holdout"]], boundary)

    @lru_cache(maxsize=None)
    def blind(method, name):
        table = method_scores[method]
        return blind_gate(
            name, table["discovery"], table["holdout"], (truth["discovery"], truth["holdout"]), ntest
        )

    gates, recovery = [], []
    for k in (10, 20):
        stats = {}
        for method in methods:
            top = ranking[method][:k]
            blind_rows = [
                dict(method=method, k=k, rank=i, **blind(method, name))
                for i, name in enumerate(top, 1)
            ]
            gates.extend(blind_rows)
            consistent = [
                g
                for g in blind_rows
                if g["discovery_plurality"]
                and g["discovery_plurality"] == g["holdout_plurality"]
            ]
            enriched = [g for g in consistent if (g["holdout_enrichment"] or 0.0) >= 2]
            rows = []
            for c in eligible:
                choices = []
                for i, name in enumerate(top, 1):
                    fitted = fit(method, c, name)
                    if fitted is not None:
                        (f1, precision, _), boundary = fitted
                        choices.append((f1, precision, -i, name, boundary))
                if not choices:
                    raise ValueError(f"No variable score in {method} top {k} for {c}")
                f1, _, negative_rank, name, boundary = max(choices)
                measured = transfer(method, c, name, boundary)
                rows.append(
                    dict(
                        method=method,
                        k=k,
                        cell_type=c,
                        signature=name,
                        rank=-negative_rank,
                        discovery_positive=ntrain[c],
                        discovery_f1=f1,
                        **measured,
                    )
                )
            recovery.extend(rows)
            hits = [r for r in controls if r["signature"] and r["signature"] in top]
            stats[method] = {
                "slots_returned": len(top),
                "named_hits": len(hits),
                "eligible_named_hits": sum(r["eligible"] for r in hits),
                "discovery_pluralities": sorted(
                    {
                        r["discovery_plurality"]
                        for r in blind_rows
                        if r["discovery_plurality"]
                    }
                ),
                "consistent_pluralities": sorted(
                    {r["discovery_plurality"] for r in consistent}
                ),
                "enriched_consistent_pluralities": sorted(
                    {r["discovery_plurality"] for r in enriched}
                ),
                "median_heldout_average_precision": median(
                    r["average_precision"] for r in rows
                ),
                "median_heldout_f1": median(r["f1"] for r in rows),
            }
        by_class = {
            method: {
                r["cell_type"]: r
                for r in recovery
                if r["method"] == method and r["k"] == k
            }
            for method in methods
        }
        for key in ("average_precision", "f1"):
            signs = Counter()
            for c in eligible:
                delta = by_class["revised"][c][key] - by_class["baseline"][c][key]
                signs[
                    "increased" if delta > 0 else "decreased" if delta < 0 else "tied"
                ] += 1
            stats["paired_" + key] = {
                name: signs[name] for name in ("increased", "decreased", "tied")
            }
        summary["results"][str(k)] = stats
    write(result / "named-control-ranks.csv", controls)
    write(result / "blind-gates.csv", gates)
    write(result / "class-recovery.csv", recovery)
    full = [
        {
            "signature": name,
            **{method + "_rank": rank[method].get(name) for method in methods},
        }
        for name in sorted(train)
    ]
    write(result / "rank-comparison.csv", full)
    (result / "comparison.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tissue")
    cli.add_argument("data", type=Path)
    cli.add_argument("catalog_map", type=Path)
    cli.add_argument("result", type=Path)
    cli.add_argument("--baseline-data", type=Path, help="Original score tables when comparing different catalogue definitions")
    args = cli.parse_args()
    compare(args.tissue, args.data, args.catalog_map, args.result, args.baseline_data)
