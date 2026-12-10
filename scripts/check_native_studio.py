#!/usr/bin/env python3
"""Exercise a native Studio executable using disposable local projects."""

import argparse
import csv
import json
import math
import struct
import subprocess
import tempfile
from pathlib import Path


GENES = ["CD3D", "CD3E", "MS4A1", "CD79A", "LYZ", "NKG7"]
IDS = ["001", "002", "003", "004", "005", "006"]
# Rotations have equal library sizes and distinct expression ranks within each cell.
PROFILE = [1, 2, 4, 7, 11, 17]
COUNTS = [PROFILE[i:] + PROFILE[:i] for i in range(len(IDS))]
SIGNATURE = "Smoke T markers"


def run(binary, folder, *args, request=None):
    result = subprocess.run(
        [str(binary), *args], cwd=folder, input=request, capture_output=True,
        encoding="utf-8", errors="replace", timeout=180,
    )
    if result.returncode:
        raise SystemExit(f"{args[0]} exited {result.returncode}\n{result.stdout}{result.stderr}")
    return result.stdout


def workflow(binary, folder, *steps):
    request = json.dumps({"api_version": 1, "steps": steps})
    reply = json.loads(run(binary, folder, "agent", "run", "-", request=request))
    if not reply["ok"]:
        raise SystemExit(f"Studio workflow failed: {reply}")
    return reply["results"]


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def make_counts(folder):
    folder.mkdir()
    (folder / "barcodes.tsv").write_text("\n".join([*IDS, "empty"]) + "\n", encoding="ascii")
    (folder / "features.tsv").write_text(
        "".join(f"id-{g}\t{g}\tGene Expression\n" for g in GENES), encoding="ascii"
    )
    entries = [f"{g} {c} {n}\n" for c, row in enumerate(COUNTS, 1)
               for g, n in enumerate(row, 1)]
    (folder / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n"
        f"{len(GENES)} {len(IDS) + 1} {len(entries)}\n" + "".join(entries), encoding="ascii"
    )


def score_and_gate(binary, folder, source, expected_scores=None):
    workflow(
        binary, folder, {"op": "open", "path": source},
        {"op": "define_signature", "name": SIGNATURE, "genes": GENES[:2]},
        {"op": "score", "signatures": [SIGNATURE], "csv": "scores.csv"},
        {"op": "gate", "name": "High", "x": SIGNATURE,
         "region": {"shape": "interval", "bounds": [0.5, 1]}},
        {"op": "select", "population": "High"}, {"op": "save", "path": "gated.seqstudio"},
    )
    rows = csv_rows(folder / "scores.csv")
    if [row["cell_id"] for row in rows] != IDS:
        raise SystemExit("Root scores lost or reordered barcodes")
    scores = [float(row[SIGNATURE]) for row in rows]
    if not all(0 <= s <= 1 for s in scores) or min(scores) != 0 or max(scores) != 1:
        raise SystemExit(f"Unexpected scaled scores: {scores}")
    if expected_scores and not all(math.isclose(s, ref) for s, ref in zip(scores, expected_scores)):
        raise SystemExit(f"Expected {expected_scores} for the dense matrix, got {scores}")
    expected = [cell for cell, score in zip(IDS, scores) if score >= 0.5]
    info, members = workflow(
        binary, folder, {"op": "open", "path": "gated.seqstudio"},
        {"op": "members", "csv": "selected.csv"},
    )
    if (info["population"] != info["gates"][0]["id"] or
            members["cells"] != len(expected) or
            [row["cell_id"] for row in csv_rows(folder / "selected.csv")] != expected):
        raise SystemExit(f"Reopened gate did not select the expected barcodes: {expected}")
    print(f"{source}: {len(rows)} scaled scores, reopened gate selected {', '.join(expected)}")
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="path to the native Studio executable")
    parser.add_argument("--magic", action="store_true", help="also prepare 10x counts with MAGIC")
    parser.add_argument("--gui", action="store_true", help="render the project using a display")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="Studio native check ") as temp:
        folder = Path(temp)
        with (folder / "matrix.csv").open("w", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream)
            writer.writerow(["cell_id", *GENES])
            writer.writerows([cell, *row] for cell, row in zip(IDS, COUNTS))
        # The two markers occupy successive ranks. Their unscaled walks give
        # -1, -1/2, 0, 1/2, 1 and 1/5 respectively for this tie-free matrix.
        score_and_gate(binary, folder, "matrix.csv", [0, 0.25, 0.5, 0.75, 1, 0.6])
        if args.magic:
            folder = folder / "10x check"
            folder.mkdir()
            make_counts(folder / "raw counts")
            run(binary, folder, "--preprocess", "raw counts", "prepared.seqstudio", "--seed", "17")
            report = score_and_gate(binary, folder, "prepared.seqstudio")["preparation"]
            if (report["options"] != {"qc": True, "normalize": True, "magic": True, "seed": 17}
                    or report["input_cells"] != len(IDS) + 1 or report["retained_cells"] != len(IDS)
                    or report["output_genes"] != len(GENES) or not 1 <= report["diffusion_steps"] <= 17):
                raise SystemExit(f"Unexpected preprocessing summary: {report}")
            print(f"QC retained {len(IDS)} barcodes, MAGIC applied {report['diffusion_steps']} diffusion steps")
        if args.gui:
            run(binary, folder, "--check-interface", "gated.seqstudio", "interface.png")
            png = (folder / "interface.png").read_bytes()
            if not png.startswith(b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR") or not png.endswith(b"IEND\xaeB`\x82"):
                raise SystemExit("Studio did not produce a complete PNG")
            width, height = struct.unpack(">II", png[16:24])
            if min(width, height) < 100:
                raise SystemExit(f"Unexpected interface dimensions: {width} x {height}")
            print(f"Native interface rendered {width} x {height} PNG")


if __name__ == "__main__":
    main()
