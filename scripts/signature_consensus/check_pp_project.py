"""Verify a saved Wang comparison project through the packaged Studio agent API."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from audit_external import run_agent, table
from build import Dataset, write_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("studio", "wang", "external_wang", "release_result", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    data = Dataset.read(args.wang)
    candidate = args.release_result / "gamma-PP-candidate.gmt"
    label = candidate.read_text().split("\t")[0]
    shipped = "Human · Gamma (PP) cells"
    atlas = "PanglaoDB reference · " + shipped
    scaled = table(args.external_wang / "reference-scaled.csv", ",")
    raw = table(args.external_wang / "reference-raw.csv", ",")
    bound = float(np.quantile([float(r["revised"]) for r in scaled], 0.95, method="higher"))
    expected = [r["cell_id"] for r in scaled if float(r["revised"]) >= bound]
    args.out.mkdir(parents=True, exist_ok=True)
    project = args.out / "Wang gamma-PP comparison.seqstudio"
    matrix = args.out / "Wang expression"
    write_matrix(data, list(range(len(data.ids))), matrix)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        gate = "Candidate top 5 percent"
        names = [shipped, atlas, label]
        run_agent(args.studio, [
            {"op": "open", "path": str(matrix.resolve())},
            {"op": "add_atlas_reference", "signature": shipped},
            {"op": "import_signatures", "path": str(candidate)},
            {"op": "gate", "name": gate, "parent": "root", "x": label, "y": atlas,
             "region": {"shape": "box", "bounds": [bound, 1.0, 0.0, 1.0]}},
            {"op": "save", "path": str(project)},
        ])
        run_agent(args.studio, [
            {"op": "open", "path": str(project)},
            {"op": "members", "population": gate, "csv": str(tmp / "members.csv")},
            *[{"op": "score", "population": "root", "signatures": names, "scaled": mode == "scaled",
               "csv": str(tmp / (mode + ".csv"))} for mode in ("scaled", "raw")],
        ])
        members = [r["cell_id"] for r in table(tmp / "members.csv", ",")]
        if members != expected:
            raise ValueError("Saved gate differs from the ordered R membership")
        for mode, reference in (("scaled", scaled), ("raw", raw)):
            scores = table(tmp / (mode + ".csv"), ",")
            if [r["cell_id"] for r in scores] != data.ids or [r["cell_id"] for r in reference] != data.ids:
                raise ValueError("Barcode mismatch")
            for column, key in zip(names, ("shipped", "atlas", "revised")):
                if [float(r[column]) for r in scores] != [float(r[key]) for r in reference]:
                    raise ValueError(f"{mode} {column} differs from released R")
    summary = dict(project=project.name, cells=len(data.ids), axes=[label, atlas],
                   gate=gate, threshold=bound, members=len(expected), score_values=6 * len(data.ids),
                   ordered_membership_identical_to_R=True, max_abs_error=0)
    (args.out / "project-check.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
