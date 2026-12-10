"""Confirm the proposed human beta-cell default on two independent islet studies."""

import argparse
from pathlib import Path
import json
import subprocess
import tempfile

import numpy as np
from sklearn.metrics import average_precision_score

from assemble_extension import passes_external
from audit_external import file_sha, run_agent, table, write_gmt
from build import Dataset, TISSUE, original_catalog, write_matrix


TARGET = "Human · Beta cells"
CELL_TYPE = "Beta cells"
STUDIES = {"wang", "tritschler"}


def expected_signature(bank, atlas, *, require_consensus):
    rows = [
        r
        for r in table(bank, "\t")
        if r["species"] == "Human" and r["cell_type"] == CELL_TYPE
    ]
    if not rows and not require_consensus:
        return (
            "PanglaoDB · Human · Pancreas",
            original_catalog(atlas)["Human", CELL_TYPE],
        )
    if len(rows) != 1 or STUDIES.intersection(rows[0]["studies"].split(",")):
        raise ValueError(f"Expected one independently trained beta signature in {bank}")
    return (
        "Cross-study consensus · Human · Pancreas · " + rows[0]["studies"],
        rows[0]["genes"].split(","),
    )


def score_studio(binary, matrix, dest, label, expected):
    steps = [
        {"op": "open", "path": str(matrix)},
        {"op": "list_signatures", "species": "Human", "query": TARGET},
    ]
    for mode in ("raw", "scaled"):
        steps.append(
            {
                "op": "score",
                "signatures": [TARGET],
                "scaled": mode == "scaled",
                "csv": str(dest / f"{label}-{mode}.csv"),
            }
        )
    _, catalogue, *_ = run_agent(binary, steps)
    hits = [entry for entry in catalogue["signatures"] if entry["name"] == TARGET]
    if len(hits) != 1 or (hits[0]["source"], hits[0]["genes"]) != expected:
        raise ValueError(f"{label} executable and frozen beta definition do not match")
    return hits[0]["id"]


def donor_summary(ds, rows, truth, values):
    cells = table(ds.path / "cells.tsv", "\t")
    if [r["cell_id"] for r in cells] != ds.ids:
        raise ValueError("Donor table and expression barcodes differ")
    donors = np.asarray([cells[i]["donor"] for i in rows])
    if any(d.casefold() in ("", "unknown") for d in donors):
        raise ValueError("Missing Tritschler donor")
    result = {}
    for donor in sorted(set(donors)):
        keep = donors == donor
        y = truth[keep]
        result[donor] = dict(
            cells=int(keep.sum()),
            positives=int(y.sum()),
            ap=float(average_precision_score(y, values[keep]))
            if y.any() and not y.all()
            else None,
        )
    return result


def check_study(study, dataset, output, binaries, definitions, release):
    ds = Dataset.read(dataset)
    manifest = json.loads((dataset / "manifest.json").read_text())
    if (
        ds.study != study
        or ds.species != "Human"
        or not manifest.get("role", "").startswith("external")
    ):
        raise ValueError(f"Expected independently reserved human {study} islet data")
    rows = list(range(len(ds.ids))) if study == "wang" else ds.sample()
    if len(rows) != {"wang": 457, "tritschler": min(len(ds.ids), 2048)}[study]:
        raise ValueError(f"Unexpected sample size for {study}")
    ordered = [ds.ids[i] for i in rows]
    dest = output / study
    dest.mkdir()
    barcodes = dest / "barcodes.txt"
    barcodes.write_text("\n".join(ordered) + "\n")
    truth = ds.labels[rows] == CELL_TYPE
    if not truth.any() or truth.all():
        raise ValueError(
            f"Average precision needs beta and comparison cells in {study}"
        )

    scaled = {}
    concordant = {}
    signature_ids = {}
    with tempfile.TemporaryDirectory() as scratch:
        matrix = Path(scratch) / "expression"
        write_matrix(ds, rows, matrix, reference_csc=True)
        for label in ("current", "previous"):
            signature_ids[label] = score_studio(
                binaries[label], matrix, dest, label, definitions[label]
            )
        gmt = dest / "compared.gmt"
        write_gmt(gmt, definitions)
        for mode in ("raw", "scaled"):
            reference = dest / f"reference-{mode}.csv"
            with (dest / f"reference-{mode}.log").open("w") as log:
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
                        mode,
                    ],
                    stdout=log,
                    stderr=log,
                    check=True,
                )
            reference_rows = table(reference, ",")
            if [r["cell_id"] for r in reference_rows] != ordered:
                raise ValueError(f"Released R barcode order differs for {study}")
            for label in ("current", "previous"):
                scored = table(dest / f"{label}-{mode}.csv", ",")
                actual = np.array([float(r[TARGET]) for r in scored])
                expected = np.array([float(r[label]) for r in reference_rows])
                if (
                    [r["cell_id"] for r in scored] != ordered
                    or not np.isfinite(actual).all()
                    or not np.array_equal(actual, expected)
                ):
                    raise ValueError(
                        f"Studio and released R differ for {study} {label} {mode}"
                    )
                if mode == "scaled":
                    scaled[label] = actual
            concordant[mode] = len(rows) * len(binaries)
    aps = {
        label: float(average_precision_score(truth, col))
        for label, col in scaled.items()
    }
    data = dict(
        cells=len(rows),
        positive=int(truth.sum()),
        current_ap=aps["current"],
        previous_ap=aps["previous"],
        paired_gain=aps["current"] - aps["previous"],
        prevalence=float(truth.mean()),
        concordant_values=concordant,
        parity_pass=True,
        maximum_absolute_difference=0,
        barcodes_and_order_match=True,
        barcodes_sha256=file_sha(barcodes),
        candidate_signature_id=signature_ids["current"],
        previous_signature_id=signature_ids["previous"],
        candidate_genes=len(definitions["current"][1]),
        previous_genes=len(definitions["previous"][1]),
    )
    data["gates_pass"] = (
        data["positive"] >= 20
        and data["cells"] - data["positive"] >= 40
        and passes_external(data)
    )
    donors = {
        label: dict(
            all_cells=len(rows),
            positives=int(truth.sum()),
            average_precision=aps[label],
            donors=donor_summary(ds, rows, truth, col) if study == "tritschler" else {},
        )
        for label, col in scaled.items()
    }
    (dest / "study.json").write_text(json.dumps(data, indent=2) + "\n")
    return data, donors


def run(args):
    banks = {"current": args.candidate_bank, "previous": args.previous_bank}
    binaries = {
        "current": args.candidate_studio.resolve(),
        "previous": args.previous_studio.resolve(),
    }
    definitions = {
        k: expected_signature(bank, args.atlas, require_consensus=k == "current")
        for k, bank in banks.items()
    }
    if "Version: 1.2.0" not in (args.r_source / "DESCRIPTION").read_text().splitlines():
        raise ValueError("Supply released Bioconductor Seqtometry 1.2.0")
    args.output.mkdir(parents=True, exist_ok=False)
    hashes = {k: file_sha(v) for k, v in banks.items()}
    protocol = dict(
        target=TARGET,
        candidate_bank_sha256=hashes["current"],
        previous_bank_sha256=hashes["previous"],
        binaries_sha256={k: file_sha(v.resolve()) for k, v in binaries.items()},
        reference_sha256={
            f: file_sha(args.r_source / f) for f in ("R/score.R", "src/wks.cpp")
        },
        sampling="All Wang cells and up to 2,048 Tritschler cells by smallest barcode SHA256 in source order.",
        decision="Each study needs >=20 positives and >=40 other cells, AP >=0.65, AP gain over prevalence >=0.10, AP change vs previous >=-0.10, and exact raw and scaled R parity.",
    )
    protocol_file = args.output / "protocol.json"
    protocol_file.write_text(json.dumps(protocol, indent=2) + "\n")
    studies, donors = {}, {}
    for study, path in (("wang", args.wang), ("tritschler", args.tritschler)):
        studies[study], donors[study] = check_study(
            study, path, args.output, binaries, definitions, args.r_source
        )
    (args.output / "donor-sensitivity.json").write_text(
        json.dumps(donors, indent=2) + "\n"
    )
    summary = dict(
        candidate_bank_sha256=hashes["current"],
        previous_bank_sha256=hashes["previous"],
        studies=studies,
        promote=all(r["gates_pass"] for r in studies.values()),
        total_R_score_values=sum(
            sum(r["concordant_values"].values()) for r in studies.values()
        ),
        binaries_sha256=protocol["binaries_sha256"],
        protocol_sha256=file_sha(protocol_file),
    )
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in (
        "previous-studio",
        "candidate-studio",
        "previous-bank",
        "candidate-bank",
        "wang",
        "tritschler",
        "r-source",
        "output",
    ):
        cli.add_argument("--" + name, required=True, type=Path)
    cli.add_argument(
        "--atlas",
        type=Path,
        default=TISSUE.parents[1] / "crates/seqtometry-studio/assets/panglao.tsv",
    )
    run(cli.parse_args())
