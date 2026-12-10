"""Combine previously released defaults with independently validated additions."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def keyed(rows):
    lookup = {(r["species"], r["cell_type"]): r for r in rows}
    if len(lookup) != len(rows):
        raise ValueError("Repeated species and cell type")
    return lookup


def serialize(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(
        stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def passes_external(result):
    ap, old, prevalence = (
        float(result[k]) for k in ("current_ap", "previous_ap", "prevalence")
    )
    if not all(math.isfinite(v) and 0 <= v <= 1 for v in (ap, old, prevalence)):
        raise ValueError("Invalid external precision or prevalence")
    return ap >= 0.65 and ap - prevalence >= 0.10 and ap - old >= -0.10


def assemble(previous, expanded, output, external, beta_confirmation=None):
    retained = keyed(table(previous))
    promoted = keyed(table(expanded / "consensus.tsv"))
    decisions = keyed(table(expanded / "decisions.tsv"))
    if ("Human", "Gamma (PP) cells") not in retained:
        raise ValueError("Expected the previously shipped gamma/PP definition")
    retina = {}
    beta_pass = None
    if external:
        receipt = json.loads(external.with_name("summary.json").read_text())
        preview = list(retained.values()) + [
            r for k, r in sorted(promoted.items()) if k not in retained
        ]
        pending_hash = hashlib.sha256(serialize(preview)).hexdigest()
        previous_hash = hashlib.sha256(previous.read_bytes()).hexdigest()
        if (
            receipt["study"] != "wang-2022"
            or receipt["used_in_training"]
            or receipt["bank_sha256"] != pending_hash
            or receipt["previous_bank_sha256"] != previous_hash
            or not all(
                receipt["released_r"][mode]["pass"] for mode in ("raw", "scaled")
            )
        ):
            raise ValueError(
                "External scores must use the exact pending and previous banks and match released R"
            )
        measured = table(external)
        retina = {r["cell_type"]: r for r in measured}
        if not retina or len(retina) != len(measured):
            raise ValueError(
                "Expected one measurement per externally observed cell type"
            )
        if ("Human", "Beta cells") in promoted and (
            "Human",
            "Beta cells",
        ) not in retained:
            if not beta_confirmation:
                raise ValueError(
                    "Supply external beta confirmation for the proposed human beta default"
                )
            beta = json.loads(beta_confirmation.read_text())
            studies = beta["studies"]
            if (
                beta["candidate_bank_sha256"] != pending_hash
                or beta["previous_bank_sha256"] != previous_hash
                or set(studies) != {"wang", "tritschler"}
                or any(
                    not s["parity_pass"]
                    or s["positive"] < 20
                    or s["cells"] - s["positive"] < 40
                    for s in studies.values()
                )
            ):
                raise ValueError(
                    "Expected two evaluable, R-verified beta studies using the pending definitions"
                )
            beta_pass = all(passes_external(s) for s in studies.values())
    additions, excluded, inconclusive = [], [], []
    for key, proposed in sorted(promoted.items()):
        if key in retained:
            continue
        if key == ("Human", "Beta cells") and beta_pass is False:
            excluded.append(key)
            continue
        if (
            external
            and key[0] == "Human"
            and decisions[key]["evaluated_tissues"] == "retina"
        ):
            result = retina.get(key[1])
            if result and result["current_source"] != "consensus":
                raise ValueError(f"External study did not score the proposed {key}")
            if (
                not result
                or int(result["positives"]) < 20
                or int(result["sample_size"]) - int(result["positives"]) < 40
            ):
                inconclusive.append(key)
            elif not passes_external(result):
                excluded.append(key)
                continue
        additions.append(proposed)
    output.write_bytes(serialize([*retained.values(), *additions]))
    return dict(
        previous_defaults=len(retained),
        added=[[r["species"], r["cell_type"]] for r in additions],
        withheld_external=excluded,
        inconclusive_external=inconclusive,
        retinal_confirmation=external is not None,
        human_beta_confirmation=beta_pass,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("previous_bank", type=Path)
    cli.add_argument("expanded_results", type=Path)
    cli.add_argument("output_bank", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--preview",
        action="store_true",
        help="Write the preliminary bank for external validation",
    )
    mode.add_argument(
        "--retina-performance",
        type=Path,
        help="Apply the locked external release criteria",
    )
    cli.add_argument(
        "--beta-confirmation", type=Path, help="Wang and Tritschler beta score receipt"
    )
    args = cli.parse_args()
    print(
        json.dumps(
            assemble(
                args.previous_bank,
                args.expanded_results,
                args.output_bank,
                args.retina_performance,
                args.beta_confirmation,
            ),
            indent=2,
        )
    )
