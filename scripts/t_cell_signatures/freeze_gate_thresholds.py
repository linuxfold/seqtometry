"""Freeze four gate lower bounds using the earlier independent bulk benchmarks."""

import argparse
import csv
from pathlib import Path


def rows(path, delimiter):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def calibration(directory, panel):
    studies = [
        ("kanduri", "GSE71566", ["Th1", "Th2"]),
        ("capone", "GSE172317", ["Th17"]),
        ("schmidt", "GSE94396", ["induced Treg"]),
    ]
    prefix = "T cell · CD4 naive-origin · "
    if panel == "sorted":
        studies = [("monaco", "GSE107011", ["Th1", "Th2", "Th17"])]
        prefix = "T cell · CD4 sorted "
    for folder, accession, targets in studies:
        source = directory / folder
        truth = rows(source / "truth.tsv", "\t")
        scores = rows(source / "reference-scaled.csv", ",")
        ids = [row["cell_id"] for row in truth]
        if len(set(ids)) != len(ids) or ids != [row["cell_id"] for row in scores]:
            raise ValueError(f"Source ID mismatch in {accession}")
        for target in targets:
            signature = prefix + target
            positives, negatives = [], []
            for cell, score in zip(truth, scores):
                group = positives if cell["truth"] == target else negatives
                group.append(float(score[signature]))
            lower, upper = max(negatives), min(positives)
            if not 0 <= lower < upper <= 1:
                raise ValueError(f"No calibration interval for {target}")
            yield (target, signature, accession, len(ids), len(positives),
                   lower, upper, (lower + upper) / 2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bulk", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--panel", choices=["polarization", "sorted"], default="polarization")
    args = parser.parse_args()
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["target", "signature", "calibration_study", "profiles", "positives",
                         "highest_negative", "lowest_positive", "threshold"])
        writer.writerows(calibration(args.bulk, args.panel))
