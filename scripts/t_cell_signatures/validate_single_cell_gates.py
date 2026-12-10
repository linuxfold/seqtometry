"""Evaluate frozen gates through the installed Studio agent and released R scorer."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import average_precision_score

from validate import CONSENSUS, Cohort, compare, digest, gene_matrix, write_matrix, write_rows
from audit_external import run_agent, table

HERE = Path(__file__).resolve().parent
RULES = {"polarization": HERE / "polarization-gates.tsv", "sorted": HERE / "sorted-helper-gates.tsv"}


def read_cohort(folder, limit):
    manifest = json.loads((folder / "manifest.json").read_text())
    cells = pd.read_table(folder / "cells.tsv", dtype=str, keep_default_na=False).set_index("cell_id")
    genes = (folder / "genes.txt").read_text().splitlines()
    x = sparse.load_npz(folder / "matrix.npz").tocsr()
    if (not cells.index.is_unique or x.shape != (len(cells), len(genes))
            or cells.index.hasnans or "" in cells.index
            or cells[["cell_type", "donor"]].eq("").any().any()):
        raise ValueError("Invalid expression axes or incomplete truth metadata")
    if not np.isfinite(x.data).all() or (x.data < 0).any():
        raise ValueError("Expected nonnegative finite expression")
    eligible = len(cells)
    selected = sorted(range(eligible), key=lambda i: sha256(cells.index[i].encode()).digest())[:limit]
    selected.sort()
    cells = cells.iloc[selected]
    x = x[selected]
    scale = manifest["expression_scale"]
    if scale == "counts":
        if (x.data != np.floor(x.data)).any():
            raise ValueError("Fractional count in source")
        x, genes = gene_matrix(x, genes)
        totals = x.sum(axis=1).A1
        if (totals <= 0).any():
            raise ValueError("Empty library")
        x = x.multiply((10000 / totals)[:, None]).tocsr()
        np.log1p(x.data, out=x.data)
    elif scale != "log_normalized" or len(set(genes)) != len(genes):
        raise ValueError("Processed input requires declared log normalization and unique genes")
    return Cohort(x, genes, cells, manifest), eligible


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def evaluate_groups(out, cohort, rules, scores, selected):
    truth_table = cohort.cells
    groups = [("pooled", truth_table), *truth_table.groupby("donor", sort=True)]
    metrics, overlaps = [], []
    known = cohort.inputs["target_labels"]
    if not known or not set(known) <= {r["target"] for r in rules}:
        raise ValueError("Manifest must specify the observed targets")
    for donor, group in groups:
        gates = selected.loc[group.index]
        for label, block in group.groupby("cell_type", sort=True):
            hits = gates.loc[block.index]
            n = hits.sum(axis=1)
            overlaps.append(dict(donor=donor, population=label, cells=len(hits),
                                 no_gate=int((n == 0).sum()), one_gate=int((n == 1).sum()),
                                 multiple_gates=int((n > 1).sum()), **hits.sum().astype(int).to_dict()))
        for rule in rules:
            target = rule["target"]
            if target not in known:
                continue
            labels = known[target]
            labels = [labels] if isinstance(labels, str) else labels
            if not labels or not set(labels) <= set(truth_table.cell_type):
                raise ValueError(f"Missing declared test population for {target}")
            y = group.cell_type.isin(labels)
            picked = gates[target]
            tp, fp = int((y & picked).sum()), int((~y & picked).sum())
            fn, tn = int((y & ~picked).sum()), int((~y & ~picked).sum())
            v = scores.loc[group.index, rule["signature"]]
            if not np.isfinite(v).all():
                raise ValueError(f"Undefined score for evaluated target {target}")
            metrics.append(dict(signature=rule["signature"], donor=donor, target=target,
                                match=cohort.inputs["truth_type"] + " · " + " / ".join(labels),
                                profiles=len(y), positives=tp + fn, prevalence=float(y.mean()),
                                average_precision=(average_precision_score(y, v) if y.nunique() == 2 else None),
                                threshold=rule["threshold"], tp=tp, fp=fp, fn=fn, tn=tn,
                                precision=ratio(tp, tp + fp), recall=ratio(tp, tp + fn),
                                specificity=ratio(tn, tn + fp), f1=ratio(2 * tp, 2 * tp + fp + fn)))
    write_rows(out / "performance.tsv", metrics)
    write_rows(out / "gate-overlap.tsv", overlaps)


def run(args, out):
    data, eligible = read_cohort(args.source, args.limit)
    rules = table(RULES[args.panel], "\t")
    names = [r["signature"] for r in rules]
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate signature name in source bank")
    gmt = out / "definitions.gmt"
    signatures = {name: bank.loc[name, "genes"].split(",") for name in names}
    gmt.write_text("".join("\t".join([n, "Frozen Studio definition", *g]) + "\n"
                           for n, g in signatures.items()))
    with tempfile.TemporaryDirectory() as tmp:
        matrix = Path(tmp) / "expression"
        write_matrix(data, range(len(data.ids)), matrix, reference_csc=True)
        with (out / "R.log").open("w") as log:
            subprocess.run(["Rscript", CONSENSUS / "reference_pp_scores.R", args.release,
                            matrix, gmt, out, str(args.workers)], check=True, stdout=log, stderr=log)
        project = out / ("Polarization gates.seqstudio" if args.panel == "polarization" else "Sorted helper gates.seqstudio")
        catalog = Path(tmp) / "installed.gmt"
        run_agent(args.studio, [
            {"op": "open", "path": str(matrix)},
            {"op": "list_signatures", "species": "Human", "limit": 10000, "gmt": str(catalog)},
            *[{"op": "gate", "name": r["target"], "x": r["signature"], "parent": "root",
               "region": {"shape": "interval", "bounds": [float(r["threshold"]), 1.0]}} for r in rules],
            {"op": "save", "path": str(project)}])
        installed = {name: genes for name, _, *genes in
                     (line.split("\t") for line in catalog.read_text().splitlines())}
        if any(installed.get(n) != g for n, g in signatures.items()):
            raise ValueError("Installed library differs from reference definitions")
        run_agent(args.studio, [
            {"op": "open", "path": str(project)},
            *[{"op": "score", "population": "root", "signatures": names, "scaled": scale == "scaled",
               "csv": str(out / f"studio-{scale}.csv")} for scale in ("raw", "scaled")],
            *[{"op": "members", "population": r["target"], "csv": str(out / (r["target"] + ".csv"))}
              for r in rules]])
    receipts = {s: compare(out / f"reference-{s}.csv", out / f"studio-{s}.csv")
                for s in ("raw", "scaled")}
    if not all(v["pass"] for v in receipts.values()):
        raise ValueError("Packaged Studio raw or scaled scores differ from released R")
    scores = pd.read_csv(out / "reference-scaled.csv", dtype=str, keep_default_na=False).set_index("cell_id").astype(float)
    if not data.ids.equals(scores.index):
        raise ValueError("Reference barcodes differ from cohort metadata")
    selected = pd.DataFrame(index=data.ids)
    gates = {}
    for rule in rules:
        target = rule["target"]
        selected[target] = scores[rule["signature"]].between(float(rule["threshold"]), 1.0)
        expected = list(selected.index[selected[target]])
        actual = [r["cell_id"] for r in table(out / (target + ".csv"), ",")]
        if expected != actual:
            raise ValueError(f"Reopened {target} gate membership differs from R")
        gates[target] = dict(members=len(actual), ordered_identical=True)
    evaluate_groups(out, data, rules, scores, selected)
    data.cells.to_csv(out / "truth.tsv", sep="\t")
    measured = set(data.genes)
    variable = set(np.asarray(data.genes)[data.expression.max(axis=0).toarray().ravel()
                                          != data.expression.min(axis=0).toarray().ravel()])
    write_rows(out / "coverage.tsv", [
        dict(signature=n, genes=len(g), measured=len(measured.intersection(g)), variable=len(variable.intersection(g)))
        for n, g in signatures.items()])
    (out / "r-parity.json").write_text(json.dumps(receipts, indent=2) + "\n")
    manifest = dict(data.inputs, eligible=eligible, profiles=len(data.ids), selection_limit=args.limit,
                    membership=gates, studio_sha256=digest(args.studio), bank_sha256=digest(args.bank),
                    panel=args.panel, rules_sha256=digest(RULES[args.panel]), r_score_sha256=digest(args.release / "R" / "score.R"),
                    inputs_sha256={f: digest(args.source / f)
                                   for f in ("genes.txt", "cells.tsv", "matrix.npz", "manifest.json")})
    (out / "cohort.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "bank", "studio", "release", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--panel", choices=RULES, default="polarization")
    parser.add_argument("--limit", type=int, default=2048)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if min(args.limit, args.workers) < 1 or "Version: 1.2.0" not in (args.release / "DESCRIPTION").read_text().splitlines():
        raise ValueError("Positive sizes and released Seqtometry 1.2.0 are required")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        raise FileExistsError(args.output)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        out = Path(tmp).resolve() / "evaluation"
        out.mkdir()
        run(args, out)
        out.rename(args.output)


if __name__ == "__main__":
    main()
