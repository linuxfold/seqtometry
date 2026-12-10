"""Reconcile published donor IDs with archived benchmark cells before donor exclusions."""

import argparse
from collections import defaultdict
from itertools import combinations
import gzip
from pathlib import Path
import re

import pandas as pd


def xin_donors(path):
    with gzip.open(path, "rt") as stream:
        samples = stream.read().split("^SAMPLE = ")[1:]
    lookup = {}
    for block in samples:
        no = re.search(
            r"^!Sample_title = Pancreatic islet cell sample (\d+)$", block, re.M
        )[1]
        donor = re.search(
            r"^!Sample_characteristics_ch1 = donor id: (.+)$", block, re.M
        )[1].strip()
        key = "Sample_" + no
        if key in lookup:
            raise ValueError("Duplicate Xin cell identifier")
        lookup[key] = donor
    return lookup


def common_id(identifier):
    """Common published sample IDs. HP Prodo islet-preparation suffixes identify aliquots."""
    candidate = re.sub("[^A-Z0-9]", "", identifier.upper()).removeprefix("CRYO")
    prodo = re.fullmatch(r"HP(\d{5})(?:01)?(?:T2D)?", candidate)
    return "HP" + prodo[1] if prodo else candidate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "results",
        type=Path,
        help="Archive root containing consensus, extension and islet-round3",
    )
    p.add_argument("xin_soft", type=Path, help="GSE81608_family.soft.gz")
    p.add_argument(
        "segerstolpe_sdrf",
        type=Path,
        help="Original Sandberg_E-MTAB-5061.sdrf.txt with Prodo IDs",
    )
    p.add_argument("output", type=Path)
    args = p.parse_args()
    root = args.results
    original = root / "consensus"
    extension = root / "extension/islet"
    round3 = root / "islet-round3"
    datasets = {
        "Segerstolpe": original / "inputs/pancreas-segerstolpe",
        "Xin": original / "inputs/pancreas-xin",
        "Wang": original / "external/pancreas-wang",
        "TAPIC": extension / "training/pancreas-tapic",
        "Tritschler": extension / "external/pancreas-tritschler",
        "Camunas-Soler": round3 / "extra-inputs/camunas-soler",
        "Tosti": round3 / "extra-inputs/tosti-adult",
        "van Gurp": round3 / "extra-inputs/van-gurp-enriched",
        "HPAP": round3 / "hpap-inputs/pancreas-hpap-fasolino",
    }
    sdrf = pd.read_table(args.segerstolpe_sdrf).set_index("Source Name")
    if not sdrf.index.is_unique or "HP1508501T2D" not in set(
        sdrf["Characteristics[individual]"]
    ):
        raise ValueError(
            "Expected the unique-barcode original Segerstolpe donor mapping"
        )
    xin = xin_donors(args.xin_soft)
    records, lookup = [], defaultdict(list)
    for study, folder in datasets.items():
        cells = pd.read_table(folder / "cells.tsv", dtype=str)
        if study == "Wang":
            cells["donor"] = (
                cells.sample_title.str.split().str[0].str.split("::").str[0]
            )
        elif study == "Segerstolpe":
            cells["donor"] = cells.cell_id.map(sdrf["Characteristics[individual]"])
        elif study == "Xin":
            cells["donor"] = cells.cell_id.map(xin)
        if cells.donor.isna().any() or not cells.cell_id.is_unique:
            raise ValueError(f"Missing donor or duplicate barcode in {study}")
        for donor, part in cells.groupby("donor"):
            records.append(
                dict(
                    study=study,
                    source_donor=donor,
                    cells=len(part),
                    pp=int((part.cell_type == "Gamma (PP) cells").sum()),
                )
            )
            if study != "Xin":  # Its aliases are study-local.
                lookup[common_id(donor)].append((study, donor))
    shared = []
    for key, entries in sorted(lookup.items()):
        for a, b in combinations(entries, 2):
            if a[0] != b[0]:
                shared.append(
                    dict(
                        common_id=key,
                        study_a=a[0],
                        donor_a=a[1],
                        study_b=b[0],
                        donor_b=b[1],
                    )
                )
    args.output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records).to_csv(
        args.output / "cohort-donors.tsv", sep="\t", index=False
    )
    pd.DataFrame(shared).to_csv(args.output / "shared-ids.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
