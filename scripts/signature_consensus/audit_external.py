"""Evaluate a fixed Studio library against a separate author-annotated study and released R."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from sklearn.metrics import average_precision_score

from build import Dataset, TISSUE, original_catalog, native_symbols, write_matrix

sys.path.insert(0, str(TISSUE))
from compare_tissue_scores import compare
from run_tissue_studio import run_agent


def table(path, delimiter):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter=delimiter))


def write_rows(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def gene_sets(path):
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    return {r[0]: (r[1], r[2:]) for r in rows}


def write_gmt(path, sets):
    with path.open("w") as f:
        for name, (description, genes) in sets.items():
            f.write("\t".join([name, description, *genes]) + "\n")


def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(studio, atlas, data, output, release, bank, previous=None):
    ds = Dataset.read(data)
    meta = json.loads((data / "manifest.json").read_text())
    if not meta.get("role", "").startswith("external"):
        raise ValueError("The study must have been designated for external evaluation")
    provenance = table(bank, "\t")
    for row in provenance:
        if ds.study in row["studies"].split(","):
            raise ValueError("The evaluation study contributed training markers")
    bank_sets = {
        r["cell_type"]: r["genes"].split(",")
        for r in provenance
        if r["species"] == ds.species
    }
    baselines = original_catalog(atlas)
    targets = sorted(set(ds.labels) - {"OTHER"})
    for t in targets:
        if (ds.species, t) not in baselines:
            raise ValueError(f"Missing the original atlas comparison for {t}")
    defaults = [ds.species + " · " + t for t in targets]
    # Import references after asking for blind suggestions so the added references are never candidates.
    earlier = {
        "Original atlas / " + t: (
            "Previous PanglaoDB reference",
            native_symbols(baselines[ds.species, t], ds),
        )
        for t in targets
    }
    write_gmt(output / "original-atlas.gmt", earlier)
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "matrix"
        write_matrix(ds, range(len(ds.ids)), matrix, reference_csc=True)
        open_data = {"op": "open", "path": str(matrix)}
        blind = {"op": "suggest", "species": ds.species, "limit": 10}

        def score_suggestions(which):
            return {
                "op": "score",
                "population": "root",
                "signatures": "last_suggestions",
                "csv": str(output / f"blind-{which}-scores.csv"),
            }

        result = run_agent(
            studio,
            [
                open_data,
                {
                    "op": "list_signatures",
                    "species": ds.species,
                    "limit": 10000,
                    "gmt": str(output / "native-catalog.gmt"),
                },
                blind,
                score_suggestions("native"),
                {"op": "import_signatures", "path": str(output / "original-atlas.gmt")},
                {
                    "op": "score",
                    "population": "root",
                    "signatures": defaults + list(earlier),
                    "csv": str(output / "studio.csv"),
                },
                {
                    "op": "score",
                    "population": "root",
                    "signatures": defaults + list(earlier),
                    "scaled": False,
                    "csv": str(output / "studio-raw.csv"),
                },
            ],
        )
        catalog = gene_sets(output / "native-catalog.gmt")
        for target, native in zip(targets, defaults):
            genes = catalog[native][1]
            expected = bank_sets.get(target, earlier["Original atlas / " + target][1])
            if genes != expected:
                raise ValueError(
                    f"Native default for {target} differs from its frozen marker list"
                )
        frozen = {name: catalog[name] for name in defaults}
        frozen.update(earlier)
        gmt = output / "compared-signatures.gmt"
        write_gmt(gmt, frozen)
        checks = {}
        for scale, suffix in (("scaled", ""), ("raw", "-raw")):
            reference = output / f"reference{suffix}.csv"
            with (output / f"reference{suffix}.log").open("w") as log:
                subprocess.run(
                    [
                        "Rscript",
                        TISSUE / "reference_tissue_scores.R",
                        release,
                        matrix,
                        gmt,
                        reference,
                        "reference-csc",
                        "-",
                        scale,
                    ],
                    check=True,
                    stdout=log,
                    stderr=log,
                )
            check = compare(reference, output / f"studio{suffix}.csv")
            checks[scale] = {
                k: v for k, v in check.items() if k not in ("per_signature", "examples")
            }
            if not check["pass"]:
                raise ValueError(f"Released R {scale} score differs")
        rankings = {"native": result[2]["suggestions"]}
        if previous:
            prior_result = run_agent(
                previous, [open_data, blind, score_suggestions("previous_library")]
            )[1]
            if prior_result.get("ranking_method") != result[2].get("ranking_method"):
                raise ValueError(
                    "Use the same label-free ranker for both blind library rankings"
                )
            rankings["previous_library"] = prior_result["suggestions"]
    named = set(defaults)
    blind_metrics = []
    for which, suggestions in rankings.items():
        scored = table(output / f"blind-{which}-scores.csv", ",")
        if [r["cell_id"] for r in scored] != ds.ids:
            raise ValueError("Blind score barcodes differ from external cells")
        for target in targets:
            truth = ds.labels == target
            for rank, suggestion in enumerate(suggestions, 1):
                name = suggestion["name"]
                values = np.array([float(r[name]) for r in scored])
                ap = (
                    average_precision_score(truth, values)
                    if np.isfinite(values).all()
                    else truth.mean()
                )
                blind_metrics.append(
                    dict(
                        library=which,
                        rank=rank,
                        signature=name,
                        cell_type=target,
                        n_positive=int(truth.sum()),
                        prevalence=float(truth.mean()),
                        ap=float(ap),
                    )
                )
        for i, suggestion in enumerate(suggestions, 1):
            suggestion["position"] = i
            suggestion["matches_study_label"] = suggestion["name"] in named
    write_rows(output / "blind-top10-performance.tsv", blind_metrics)
    (output / "blind-suggestions.json").write_text(
        json.dumps(rankings, indent=2) + "\n"
    )
    scored = table(output / "studio.csv", ",")
    if [r["cell_id"] for r in scored] != ds.ids:
        raise ValueError("Score rows differ from source labels or order")
    size = len(ds.ids)
    results = []
    for target, native in zip(targets, defaults):
        positive = ds.labels == target
        n = int(positive.sum())

        def ap(key):
            values = np.array([float(r[key]) for r in scored])
            return (
                float(average_precision_score(positive, values))
                if np.isfinite(values).all()
                else float(positive.mean())
            )

        new, old = ap(native), ap("Original atlas / " + target)
        results.append(
            {
                "cell_type": target,
                "cells": size,
                "positive": n,
                "prevalence": n / size,
                "default_source": "promoted consensus"
                if target in bank_sets
                else "original PanglaoDB",
                "default_gene_count": len(catalog[native][1]),
                "atlas_gene_count": len(earlier["Original atlas / " + target][1]),
                "default_ap": new,
                "original_ap": old,
                "paired_gain": new - old,
                "small_n": n < 20,
                "blind_top10_rank": next(
                    (r["position"] for r in rankings["native"] if r["name"] == native),
                    None,
                ),
            }
        )
    write_rows(output / "external-performance.tsv", results)
    meta = {
        "dataset": data.name,
        "study": ds.study,
        "input_cells": size,
        "source": meta["source_url"],
        "paper": meta["paper"],
        "ordered_barcodes_exact": True,
        "used_in_training": False,
        "study_role": meta["role"],
        "other_background": int((ds.labels == "OTHER").sum()),
        "cell_types_scored": len(targets),
        "eligible_at_20": sum(not r["small_n"] for r in results),
        "promoted_types": sum(
            r["default_source"] == "promoted consensus" for r in results
        ),
        "native_binary_sha256": file_sha(Path(studio)),
        "final_bank_sha256": file_sha(bank),
        "original_atlas_sha256": file_sha(atlas),
        "released_reference": checks,
        "blind_top10_named": {
            k: [r["name"] for r in entries if r["matches_study_label"]]
            for k, entries in rankings.items()
        },
    }
    if previous:
        meta["previous_binary_sha256"] = file_sha(Path(previous))
    (output / "summary.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("studio", type=Path)
    cli.add_argument("data", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--r-source", required=True, type=Path)
    cli.add_argument("--bank", required=True, type=Path)
    cli.add_argument(
        "--atlas",
        type=Path,
        default=TISSUE.parents[1] / "crates/seqtometry-studio/assets/panglao.tsv",
    )
    cli.add_argument(
        "--previous-studio",
        type=Path,
        help="Previous frozen library with the same ranking algorithm",
    )
    args = cli.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        cli.error("Choose a new output directory")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "validation"
        stage.mkdir()
        summary = evaluate(
            args.studio.resolve(),
            args.atlas.resolve(),
            args.data.resolve(),
            stage.resolve(),
            args.r_source.resolve(),
            args.bank.resolve(),
            args.previous_studio.resolve() if args.previous_studio else None,
        )
        stage.rename(args.output)
        print(json.dumps(summary))
