"""Compare both R column extraction paths across every cell of a separate study."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

from build import Dataset, TISSUE, compare, write_matrix


def verify(args):
    study = Dataset.read(args.dataset)
    args.out.mkdir(parents=True, exist_ok=False)
    runner = Path(__file__).with_name("reference_pp_scores.R")
    times = {}
    with tempfile.TemporaryDirectory() as scratch:
        matrix = Path(scratch) / "expression"
        write_matrix(study, range(len(study.ids)), matrix, reference_csc=True)
        for mode in ("indexed", "standard"):
            dest = args.out / mode
            dest.mkdir()
            with (dest / "r.log").open("w") as log:
                subprocess.run(
                    [
                        "Rscript",
                        runner,
                        args.release,
                        matrix,
                        args.gmt,
                        dest,
                        str(args.workers),
                    ],
                    env={**os.environ, "SEQTOMETRY_REFERENCE_COLUMNS": mode},
                    check=True,
                    stdout=log,
                    stderr=log,
                )
            session = (dest / "reference-raw.csv.session.txt").read_text()
            times[mode] = float(re.search(r"([\d.]+) seconds", session).group(1))
        # Check minmax=TRUE inside score() itself against the two-mode runner's
        # single raw pass plus the released scaling helper.
        direct = args.out / "direct-scaled.csv"
        with (args.out / "direct-r.log").open("w") as log:
            subprocess.run(
                [
                    "Rscript",
                    TISSUE / "reference_tissue_scores.R",
                    args.release,
                    matrix,
                    args.gmt,
                    direct,
                    "reference-csc",
                    "-",
                    "scaled",
                ],
                check=True,
                stdout=log,
                stderr=log,
            )
        if (
            direct.read_bytes()
            != (args.out / "indexed" / "reference-scaled.csv").read_bytes()
        ):
            raise ValueError(
                "Released score(minmax=TRUE) differs on an ordinary dgCMatrix"
            )
    scales = {}
    for scale in ("raw", "scaled"):
        name = "reference-" + scale + ".csv"
        expected, actual = (args.out / mode / name for mode in ("standard", "indexed"))
        result = compare(expected, actual)
        if not result["pass"] or result["cells"] != len(study.ids):
            raise ValueError(
                f"Released R disagreed between CSC extraction modes for {scale}"
            )
        if expected.read_bytes() != actual.read_bytes():
            raise ValueError(f"R output files have different bytes for {scale}")
        scales[scale] = dict(
            values=result["values"],
            finite=result["finite"],
            undefined=result["undefined"],
            max_abs_error=result["max_abs_error"],
            identical_csv_sha256=sha256(actual.read_bytes()).hexdigest(),
        )
    report = dict(
        study=study.study,
        cells=len(study.ids),
        genes=len(study.genes),
        workers=args.workers,
        direct_minmax_verified=True,
        elapsed_seconds=times,
        speedup=times["standard"] / times["indexed"],
        scales=scales,
    )
    (args.out / "proof.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "dataset", "gmt", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=2)
    verify(parser.parse_args())
