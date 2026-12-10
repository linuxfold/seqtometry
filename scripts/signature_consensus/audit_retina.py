"""Measure the fixed retinal defaults on an untouched four-donor cohort."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from sklearn.metrics import average_precision_score

from audit_external import compare, gene_sets, run_agent, table, write_gmt, write_rows
from build import Dataset, TISSUE, original_catalog, write_matrix
from prepare_lung import digest


def bank_sets(path, ds):
    rows = table(path, "\t")
    if any(ds.study in r["studies"].split(",") for r in rows):
        raise ValueError(f"{ds.study} contributed training cells")
    return {
        r["cell_type"]: r["genes"].split(",")
        for r in rows
        if r["species"] == ds.species
    }


def audit(studio, release, bank, previous, atlas, data, output, previous_studio):
    ds = Dataset.read(data)
    meta = json.loads((data / "manifest.json").read_text())
    if meta.get("role") != "external retinal evaluation" or ds.study != "wang-2022":
        raise ValueError("Expected the independently reserved adult retina cohort")
    rows = sorted(
        sorted(
            range(len(ds.ids)),
            key=lambda i: (hashlib.sha256(ds.ids[i].encode()).digest(), ds.ids[i]),
        )[:8192]
    )
    ids = [ds.ids[i] for i in rows]
    labels = ds.labels[rows]
    new, old = bank_sets(bank, ds), bank_sets(previous, ds)
    atlas_sets = {
        n: g for (s, n), g in original_catalog(atlas).items() if s == ds.species
    }
    classes = sorted(set(labels) - {"OTHER"})
    with TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "expression"
        write_matrix(ds, rows, matrix, reference_csc=True)
        with (output / "truth.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["cell_id", "cell_type"])
            writer.writerows(zip(ids, labels))
        steps = [
            {"op": "open", "path": str(matrix)},
            {
                "op": "list_signatures",
                "species": ds.species,
                "limit": 10000,
                "gmt": str(output / "catalog.gmt"),
            },
        ]
        blind = {
            "op": "suggest",
            "species": ds.species,
            "population": "root",
            "limit": 10,
            "catalog_only": True,
        }
        revised_result = run_agent(studio, [*steps, blind])[-1]
        previous_result = run_agent(previous_studio, [steps[0], blind])[-1]
        if revised_result["ranking_method"] != previous_result["ranking_method"]:
            raise ValueError("Expected the same expression-only ranking method")
        ranks = {
            key: [r["name"] for r in result["suggestions"]]
            for key, result in (
                ("previous", previous_result),
                ("current", revised_result),
            )
        }
        (output / "blind-top-ten.json").write_text(
            json.dumps(ranks, indent=2, ensure_ascii=False) + "\n"
        )
        catalog = gene_sets(output / "catalog.gmt")
        native, prior = {}, {}
        for t in classes:
            name = ds.species + " · " + t
            if t in new or t in atlas_sets:
                expected = new[t] if t in new else atlas_sets[t]
                if name not in catalog or catalog[name][1] != expected:
                    raise ValueError(
                        f"Native {name} differs from the final definitions"
                    )
                native[name] = catalog[name]
            if t in old or t in atlas_sets:
                prior["Previous / " + t] = (
                    "Previous studio definition",
                    old[t] if t in old else atlas_sets[t],
                )
        broad = "Previous / Photoreceptor cells"
        prior[broad] = (
            "Previous broad photoreceptor definition",
            old.get("Photoreceptor cells", atlas_sets["Photoreceptor cells"]),
        )
        write_gmt(output / "previous.gmt", prior)
        write_gmt(output / "compared.gmt", {**native, **prior})
        checks = {}
        for mode in ("scaled", "raw"):
            studio_scores = output / (mode + "-studio.csv")
            reference = output / (mode + "-R.csv")
            run_agent(
                studio,
                [
                    steps[0],
                    {"op": "import_signatures", "path": str(output / "previous.gmt")},
                    {
                        "op": "score",
                        "population": "root",
                        "signatures": list(native) + list(prior),
                        "scaled": mode == "scaled",
                        "csv": str(studio_scores),
                    },
                ],
            )
            with (output / (mode + "-R.log")).open("w") as log:
                subprocess.run(
                    [
                        "Rscript",
                        TISSUE / "reference_tissue_scores.R",
                        release,
                        matrix,
                        output / "compared.gmt",
                        reference,
                        "reference-csc",
                        "-",
                        mode,
                    ],
                    check=True,
                    stdout=log,
                    stderr=log,
                )
            checks[mode] = {
                k: v
                for k, v in compare(reference, studio_scores).items()
                if k not in ("examples", "per_signature")
            }
            if not checks[mode]["pass"]:
                raise ValueError("External retinal score parity failure")
    score_rows = table(output / "scaled-studio.csv", ",")
    if [row["cell_id"] for row in score_rows] != ids:
        raise ValueError("Scores disagree with original cell order")
    metrics = []
    for t in classes:
        truth = labels == t
        prevalence = float(truth.mean())

        def ap(signature):
            if signature not in score_rows[0]:
                return prevalence
            x = np.array([float(r[signature]) for r in score_rows])
            return (
                float(average_precision_score(truth, x))
                if np.isfinite(x).all()
                else prevalence
            )

        after, before = ds.species + " · " + t, "Previous / " + t
        current_ap, previous_ap = ap(after), ap(before)
        n = int(truth.sum())
        evaluable = n >= 20 and len(rows) - n >= 40
        external_pass = (
            current_ap >= 0.65
            and current_ap >= prevalence + 0.10
            and current_ap >= previous_ap - 0.10
        )
        metrics.append(
            dict(
                cell_type=t,
                positives=int(truth.sum()),
                sample_size=len(rows),
                prevalence=prevalence,
                current_ap=current_ap,
                previous_ap=previous_ap,
                previous_broad_photoreceptor_ap=ap(broad)
                if t in ("Rod photoreceptors", "Cone photoreceptors")
                else "",
                acceptance_check="pass"
                if evaluable and external_pass
                else "fail"
                if evaluable
                else "insufficient cells",
                current_source="consensus"
                if t in new
                else "PanglaoDB"
                if t in atlas_sets
                else "prevalence",
                previous_source="consensus"
                if t in old
                else "PanglaoDB"
                if t in atlas_sets
                else "prevalence",
            )
        )
    write_rows(output / "performance.tsv", metrics)
    summary = dict(
        study=ds.study,
        accession=meta["accession"],
        source_cells=len(ds.ids),
        scored_cells=len(rows),
        sample_rule="First 8192 SHA-256 barcode hashes at natural prevalence, restored to source order",
        original_cell_order=True,
        used_in_training=False,
        previous_binary_sha256=digest(previous_studio),
        blind_top_ten_named={
            k: [t for t in names if t.removeprefix("Human · ") in classes]
            for k, names in ranks.items()
        },
        binary_sha256=digest(studio),
        bank_sha256=digest(bank),
        previous_bank_sha256=digest(previous),
        released_r=checks,
    )
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("studio", "release", "bank", "previous", "data", "output"):
        p.add_argument(key, type=Path)
    p.add_argument(
        "--atlas",
        type=Path,
        default=TISSUE.parents[1] / "crates/seqtometry-studio/assets/panglao.tsv",
    )
    p.add_argument("--previous-studio", required=True, type=Path)
    a = p.parse_args()
    a.output.parent.mkdir(exist_ok=True, parents=True)
    if a.output.exists():
        raise FileExistsError(a.output)
    with TemporaryDirectory(dir=a.output.parent) as temp:
        stage = Path(temp) / "audit"
        stage.mkdir()
        audit(
            a.studio.resolve(),
            a.release.resolve(),
            a.bank.resolve(),
            a.previous.resolve(),
            a.atlas.resolve(),
            a.data.resolve(),
            stage,
            a.previous_studio.resolve(),
        )
        stage.rename(a.output)
