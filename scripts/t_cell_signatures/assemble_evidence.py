"""Attach only explicitly evaluated external targets to the exact scored GMT definitions."""
import argparse
import csv
import json
from pathlib import Path


def read_rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bank", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("results", nargs="+", type=Path)
    args = p.parse_args()
    bank = {r["name"]: r for r in read_rows(args.bank)}
    table = []
    for directory in args.results:
        matches = {line[0]: line[2:] for line in
                   (line.split("\t") for line in (directory / "definitions.gmt").read_text().splitlines())}
        studies = {"kang": "Kang · GSE96583", "monaco": "Monaco · GSE107011",
                   "activation": "Szabo · GSE126030", "kanduri": "Kanduri · GSE71566",
                   "capone": "Capone · GSE172317", "schmidt": "Schmidt · GSE94396"}
        cohort = json.loads((directory / "cohort.json").read_text())
        study = studies.get(directory.name)
        if study is None:
            author = cohort["study"]
            identifier = cohort.get("accession") or cohort["doi"]
            study = (author.capitalize() if author.islower() else author) + " · " + identifier
        parity = json.loads((directory / "r-parity.json").read_text())
        if not all(parity[mode]["pass"] for mode in ("raw", "scaled")):
            raise ValueError(f"Missing exact R parity in {study}")
        for r in read_rows(directory / "performance.tsv"):
            if r["donor"] != "pooled":
                continue
            name = r["signature"]
            genes = bank[name]["genes"]
            if genes.split(",") != matches[name]:
                raise ValueError(f"Definition changed since scoring {name}")
            if directory.name == "monaco" and "accession" not in cohort:
                target = r["target"].replace("CD4_naive", "naive CD4") + " vs other sorted CD4 subsets"
                if r["target"] == "Treg":
                    target = "pooled Treg vs other sorted CD4 subsets"
            elif directory.name == "activation":
                target = "16 h TCR/CD28 stimulus vs resting CD4, mixed origins"
            else:
                target = r["match"]
            if not r["average_precision"] or not 0 < int(r["positives"]) < int(r["profiles"]):
                raise ValueError(f"No pooled case/control comparison for {name}")
            gate = [r.get(key, "") for key in ("threshold", "tp", "fp", "fn", "tn")]
            if any(gate):
                if not all(gate):
                    raise ValueError(f"Incomplete gate evidence for {name}")
                tp, fp, fn, tn = map(int, gate[1:])
                if (min(tp, fp, fn, tn) < 0 or tp + fn != int(r["positives"])
                        or tp + fp + fn + tn != int(r["profiles"])
                        or not 0 <= float(gate[0]) <= 1):
                    raise ValueError(f"Inconsistent gate evidence for {name}")
            note = (cohort.get("limitations") or cohort.get("comparator", "")) if any(gate) else ""
            table.append((name, study, target, r["profiles"], r["positives"], r["average_precision"], *gate, note, genes))
    if len({r[:3] for r in table}) != len(table):
        raise ValueError("Duplicate evaluation")
    with args.output.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("name", "study", "target", "profiles", "positives", "average_precision", "threshold", "tp", "fp", "fn", "tn", "assay_note", "genes"))
        w.writerows(table)


if __name__ == "__main__":
    main()
