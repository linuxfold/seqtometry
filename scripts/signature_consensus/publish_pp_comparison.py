"""Generate the shipped PP comparator asset from the final round-three decision and freeze."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path


COHORTS = {
    "wang": "Wang",
    "tritschler": "Tritschler",
    "tosti-adult": "Tosti adult",
    "van-gurp-enriched": "van Gurp (enriched)",
}

# Study design and donor audit details documented in PP_ROUND3_RESULTS.md.
COHORT_NOTES = {
    "wang": "Two Wang donors also contributed to development of the shipped default.",
    "tosti-adult": "Adult single-nucleus atlas including organ donors and surgical samples.",
    "van-gurp-enriched": "The study enriched rare endocrine populations before sequencing.",
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("model", "decision", "assets", "output"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    freeze = (args.model / "frozen.json").read_bytes()
    model_hash = sha256(freeze).hexdigest()
    locked = json.loads(freeze)
    release = json.loads(args.decision.read_text())
    if not (
        model_hash
        == (args.model / "frozen.sha256").read_text().strip()
        == release["model_sha256"]
        and release["genes"] == locked["genes"]
        and release["winner"] == locked["winner"]
        and release["max_abs_error"] == 0
        and release["exact_raw_and_scaled_external_values"] > 0
        and release["promote_default"] is False
    ):
        raise ValueError("Expected the verified decision retaining the shipped default")
    label = "Gamma (PP) cells"
    with (args.assets / "consensus.tsv").open() as f:
        (row,) = (
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["species"] == "Human" and r["cell_type"] == label
        )
    with (args.assets / "panglao.tsv").open() as f:
        (atlas,) = (r for r in csv.reader(f, delimiter="\t") if r[:2] == ["Hs", label])
    if (
        row["genes"].split(",") != locked["previous"]
        or atlas[3].split(",") != locked["atlas"]
    ):
        raise ValueError(
            "Shipped or original atlas definition differs from the frozen comparators"
        )
    definition = dict(
        name=f"Human · {label}",
        source=f"Cross-study consensus · Human · {atlas[2]} · {row['studies']}",
        genes=locked["previous"],
    )
    cohorts = []
    for key, name in COHORTS.items():
        study = release["external"][key]
        aps = study["ap"]
        if (
            study["model_sha256"] != model_hash
            or study["study"] != key
            or study["observed_ap"] != aps["revised"]
            or not 0 < study["positives"] < study["cells"]
            or not all(0 <= aps[k] <= 1 for k in ("shipped", "atlas", "revised"))
        ):
            raise ValueError(f"Invalid external comparison in {key}")
        cohorts.append(
            dict(
                study=name,
                positives=study["positives"],
                cells=study["cells"],
                shipped_average_precision=aps["shipped"],
                atlas_average_precision=aps["atlas"],
                candidate_average_precision=aps["revised"],
                **({"note": COHORT_NOTES[key]} if key in COHORT_NOTES else {}),
            )
        )
    comparison = dict(
        candidate=locked["winner"], candidate_model_sha256=model_hash, cohorts=cohorts
    )
    args.output.write_text(
        json.dumps(
            dict(definition=definition, comparison=comparison),
            indent=2,
            ensure_ascii=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
