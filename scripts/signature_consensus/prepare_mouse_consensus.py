"""Convert original mouse atlas counts and author annotations to the consensus input format."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
FIG = "https://ndownloader.figshare.com/files/"
FILES = {
    "wu-counts.gz": (
        GEO + "/GSE119nnn/GSE119531/suppl/GSE119531_Healthy.combined.dge.txt.gz",
        "c84e95bfeb2ab3e18d141577eaeb14326511048ec48db35cc62d76c96b5bcfa8",
    ),
    "wu-labels.gz": (
        GEO
        + "/GSE119nnn/GSE119531/suppl/GSE119531_Healthy.combined.cell.annotation.txt.gz",
        "e99aa7e4763dbf32ea6905e4c39d45d737b5960347472db3ee5a500c9f7a7dd0",
    ),
    "kirita-counts.gz": (
        GEO + "/GSE139nnn/GSE139107/suppl/GSE139107_MouseIRI_control.dge.txt.gz",
        "626a4a354bd0263cbf68f91cb2de1304e629a7bfa9664aa34cbb899fb3427628",
    ),
    "kirita-labels.gz": (
        GEO + "/GSE139nnn/GSE139107/suppl/GSE139107_MouseIRI.metadata.txt.gz",
        "ac607fa70c7ee0c6b269009893cb0ca06b463b3c846db613d7dec6a2b5ee9a11",
    ),
    "zeisel.tsv.gz": (
        GEO + "/GSE60nnn/GSE60361/suppl/GSE60361_C1-3005-Expression.txt.gz",
        "dd09532c73822b632b1914356bfca8e186aff2300b30299e066a6105205e5c4c",
    ),
    "zeisel-labels.h5": (
        "https://gypsum.artifactdb.com/file/scRNAseq%2Fzeisel-brain-2015%2F2023-12-14%2Fcolumn_data%2Fbasic_columns.h5",
        "cce45fbdfe97eb01e0b0be080d1b644bdb0a09461a4c530288a54bd278b72489",
    ),
    "baron.tar": (
        "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE84133&format=file",
        "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc",
    ),
    "angelidis.RData.gz": (
        GEO + "/GSE124nnn/GSE124872/suppl/GSE124872_raw_counts_single_cell.RData.gz",
        "d99caae3e6d4ae9dd95df6772b37c49e2a80d7792999a29c033b582630493c0d",
    ),
    "angelidis.csv.gz": (
        GEO + "/GSE124nnn/GSE124872/suppl/GSE124872_Angelidis_2018_metadata.csv.gz",
        "053b4910a1dec96b90caa896cc23afd478a6b86bc7b42e2a5e1dc696f2136c64",
    ),
    "han-counts.tar.gz": (
        FIG + "10756798",
        "28e49bdd87891e428f6d342bfa7f5e82f842e089efcad96fbea20e172122014d",
    ),
    "han-assignments.csv": (
        FIG + "11083451",
        "b0f4e456c28864b61fdd32863f4adca06cd988151f72f8cc66e5615ececa0cd5",
    ),
}


def fetch(cache, name):
    path = cache / name
    url, checksum = FILES[name]
    if not path.is_file():
        stage = path.with_suffix(".download")
        subprocess.run(
            [
                "curl",
                "--fail",
                "--silent",
                "--show-error",
                "--location",
                "--retry",
                "2",
                url,
                "--output",
                str(stage),
            ],
            check=True,
        )
        stage.replace(path)
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != checksum:
        raise ValueError(f"{name} does not match the pinned source hash")
    return path


def assets(names):
    return [{"url": FILES[k][0], "sha256": FILES[k][1]} for k in names]


def write_input(root, slug, matrix, genes, ids, labels, donors, mapping, metadata):
    matrix = sparse.csr_matrix(matrix)
    matrix.eliminate_zeros()
    matrix.sort_indices()
    genes, ids = list(genes), list(ids)
    if (
        matrix.shape != (len(ids), len(genes))
        or len(ids) != len(labels)
        or len(ids) != len(donors)
    ):
        raise ValueError(f"{slug}: dimension mismatch")
    if (
        len(set(ids)) != len(ids)
        or len(set(genes)) != len(genes)
        or not all(genes)
        or not all(ids)
    ):
        raise ValueError(f"{slug}: duplicate or empty cell or gene ID")
    if (
        matrix.nnz == 0
        or not np.isfinite(matrix.data).all()
        or (matrix.data < 0).any()
        or not np.equal(matrix.data, np.floor(matrix.data)).all()
    ):
        raise ValueError(f"{slug}: invalid raw count")
    assigned = [mapping.get(c, "OTHER") for c in labels]
    destination = root / slug
    if destination.exists():
        raise ValueError(f"{destination} exists")
    with TemporaryDirectory(dir=root) as dirname:
        stage = Path(dirname) / slug
        stage.mkdir()
        sparse.save_npz(stage / "matrix.npz", matrix.astype(np.int32))
        (stage / "genes.txt").write_text("\n".join(genes) + "\n")
        with (stage / "cells.tsv").open("w", newline="") as stream:
            tab = csv.writer(stream, delimiter="\t", lineterminator="\n")
            tab.writerow(["cell_id", "cell_type", "source_cell_type", "sample"])
            tab.writerows(zip(ids, assigned, labels, donors))
        manifest = dict(
            species="Mouse",
            expression="counts",
            transform="counts",
            publication_id=metadata["accession"],
            study_url=(
                metadata["accession"]
                if metadata["accession"].startswith("https://")
                else "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
                + metadata["accession"]
            ),
            source_url=metadata["sources"][0]["url"],
            source_sha256=metadata["sources"][0]["sha256"],
            cells=len(ids),
            genes=len(genes),
            class_counts=dict(sorted(Counter(assigned).items())),
            **metadata,
        )
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(destination)
    print(slug, matrix.shape, len(set(assigned)), flush=True)


def tms(root, results, maps, tissue):
    d = results / tissue / "source"
    source = json.loads((d / "dataset-provenance.json").read_text())
    folder = d / "discovery"
    suffix = ".gz" if (folder / "barcodes.tsv.gz").is_file() else ""
    barcode = pd.read_csv(folder / ("barcodes.tsv" + suffix), header=None)[0].tolist()
    genes = pd.read_csv(folder / ("genes.tsv" + suffix), sep="\t", header=None)[
        1
    ].tolist()
    labels = (
        pd.read_csv(d / "labels.tsv", sep="\t", keep_default_na=False)
        .set_index("cell_id", verify_integrity=True)
        .loc[barcode]
    )
    if not (labels["split"] == "discovery").all() or set(labels.donor) != set(
        source["groups"]["discovery"]["pools"]
    ):
        raise ValueError("Unexpected TMS donors or held-out cells")
    if set(labels.donor) & set(source["groups"]["holdout"]["pools"]):
        raise ValueError("Shared TMS donor")
    matrix = mmread(str(folder / ("matrix.mtx" + suffix))).T.tocsr()
    metadata = {
        "study": "Tabula Muris Senis 2020",
        "tissue": tissue,
        "accession": source["article"],
        "sources": [{"url": source["file"], "sha256": source["sha256"]}],
        "donors": sorted(set(labels.donor)),
        "selection": "Previously locked discovery donors only. Filtered raw author cells before Studio QC.",
    }
    write_input(
        root,
        "mouse-tms-" + tissue,
        matrix,
        genes,
        barcode,
        labels.cell_type.tolist(),
        labels.donor.tolist(),
        maps["tms-" + tissue],
        metadata,
    )


def baron(cache, root, maps):
    path = fetch(cache, "baron.tar")
    blocks, ids, labels, donors = [], [], [], []
    genes = None
    with tarfile.open(path) as tar:
        for member in sorted(
            (
                a
                for a in tar
                if re.fullmatch(r"GSM\d+_mouse[12]_umifm_counts.csv.gz", a.name)
            ),
            key=lambda a: a.name,
        ):
            with gzip.open(tar.extractfile(member), "rt") as stream:
                for frame in pd.read_csv(stream, chunksize=256, keep_default_na=False):
                    current = frame.columns[3:].tolist()
                    if genes is None:
                        genes = current
                    if genes != current:
                        raise ValueError(
                            "Different feature panels in Baron mouse samples"
                        )
                    blocks.append(
                        sparse.csr_matrix(frame.iloc[:, 3:].to_numpy(dtype=np.int32))
                    )
                    ids.extend(frame.iloc[:, 0])
                    labels.extend(frame.assigned_cluster)
                    donors.extend([member.name.split("_")[0]] * len(frame))
    if len(set(donors)) != 2:
        raise ValueError("Expected two mouse islet samples")
    write_input(
        root,
        "mouse-baron-pancreas",
        sparse.vstack(blocks),
        genes,
        ids,
        labels,
        donors,
        maps["baron"],
        {
            "study": "baron",
            "tissue": "pancreas",
            "accession": "GSE84133",
            "sources": assets(["baron.tar"]),
            "selection": "Both mouse sample matrices; source author assigned_cluster labels.",
        },
    )


def angelidis(cache, root, maps):
    count = fetch(cache, "angelidis.RData.gz")
    meta = fetch(cache, "angelidis.csv.gz")
    with TemporaryDirectory(dir=cache) as tmp:
        tmp = Path(tmp)
        with gzip.open(count, "rb") as a, (tmp / "raw.RData").open("wb") as b:
            shutil.copyfileobj(a, b)
        r = 'library(Matrix); a<-commandArgs(TRUE);load(file.path(a[1],"raw.RData"));writeLines(rownames(raw_counts),file.path(a[1],"genes"));writeLines(colnames(raw_counts),file.path(a[1],"cells"));writeMM(raw_counts,file.path(a[1],"raw.mtx"))'
        subprocess.run(["Rscript", "-e", r, str(tmp)], check=True)
        matrix = mmread(str(tmp / "raw.mtx")).T.tocsr()
        ids = (tmp / "cells").read_text().splitlines()
        genes = (tmp / "genes").read_text().splitlines()
    tab = pd.read_csv(meta, index_col=0, keep_default_na=False)
    if [c.split(":")[-1] for c in ids] != [c.split(":")[-1] for c in tab.index]:
        raise ValueError("Angelidis barcode order mismatch")
    pairs = set(zip([c.split(":")[0] for c in ids], tab.identifier))
    if len(pairs) != len(set(tab.identifier)) or len(pairs) != len(
        set(d for d, _ in pairs)
    ):
        raise ValueError("Sample mapping is not bijective")
    write_input(
        root,
        "mouse-angelidis-lung",
        matrix,
        genes,
        ids,
        tab.celltype.tolist(),
        tab.identifier.tolist(),
        maps["angelidis"],
        {
            "study": "Angelidis 2019",
            "tissue": "lung",
            "accession": "GSE124872",
            "sources": assets(["angelidis.RData.gz", "angelidis.csv.gz"]),
            "selection": "All source single cells. Low-quality and ambiguous labels remain background.",
        },
    )


HAN_TISSUES = {
    "Pancreas": "Pancreas",
    "Lung": "Lung",
    "Brain": "Brain",
    "Bladder": "Bladder",
    "Liver": "Liver",
    "Spleen": "Spleen",
    "Kidney": "Kidney",
    "BoneMarrow": "Bone-Marrow",
    "PeripheralBlood": "Peripheral_Blood",
}


def read_han_batch(path, annotations):
    with gzip.open(path, "rb") as stream:
        ids = [x.strip('"') for x in stream.readline().decode().split()]
        selected = np.flatnonzero([x in annotations.index for x in ids])
        if not len(selected):
            return None
        genes = []
        indices = []
        values = []
        indptr = [0]
        for row in stream:
            gene, data = row.split(None, 1)
            genes.append(gene.strip(b'"').decode())
            full = np.fromstring(data, dtype=np.int32, sep=" ")
            if len(full) != len(ids):
                raise ValueError(f"Incomplete Han count row in {path.name}")
            sub = full[selected]
            nonzero = np.flatnonzero(sub)
            indices.append(nonzero.astype(np.int32))
            values.append(sub[nonzero])
            indptr.append(indptr[-1] + len(nonzero))
        matrix = sparse.csr_matrix(
            (np.concatenate(values), np.concatenate(indices), indptr),
            shape=(len(genes), len(selected)),
        ).T.tocsr()
    return matrix, genes, [ids[j] for j in selected]


def han(cache, root, maps):
    from concurrent.futures import ThreadPoolExecutor

    archive = fetch(cache, "han-counts.tar.gz")
    source = fetch(cache, "han-assignments.csv")
    tab = pd.read_csv(source, keep_default_na=False).set_index(
        "Cell.name", verify_integrity=True
    )
    with TemporaryDirectory(dir=cache) as tmp:
        paths = {k: [] for k in HAN_TISSUES}
        with tarfile.open(archive, mode="r|gz") as tar:
            for member in tar:
                name = Path(member.name).name
                match = re.fullmatch(r"([A-Za-z]+)\d*_dge.txt.gz", name)
                if not match or match[1] not in paths:
                    continue
                dest = Path(tmp) / name
                paths[match[1]].append(dest)
                with dest.open("wb") as w:
                    shutil.copyfileobj(tar.extractfile(member), w)

        def one(item):
            tissue, files = item
            expected = tab[tab.Tissue == HAN_TISSUES[tissue]]
            matched = [(p, read_han_batch(p, expected)) for p in sorted(files)]
            blocks = [b for _, b in matched if b is not None]
            if not blocks:
                raise ValueError(f"No author cell IDs found for {tissue}")
            ids = [x for _, _, subset in blocks for x in subset]
            genes = sorted({g for _, subset, _ in blocks for g in subset})
            lookup = {g: j for j, g in enumerate(genes)}
            matrices = []
            for matrix, local_genes, _ in blocks:
                if len(set(local_genes)) != len(local_genes):
                    raise ValueError("Duplicate Han symbols")
                columns = np.array([lookup[g] for g in local_genes])
                matrices.append(
                    sparse.csr_matrix(
                        (matrix.data, columns[matrix.indices], matrix.indptr),
                        shape=(matrix.shape[0], len(genes)),
                    )
                )
            selected = expected.loc[ids]
            write_input(
                root,
                "mouse-han-" + tissue.lower(),
                sparse.vstack(matrices),
                genes,
                ids,
                selected.Annotation.tolist(),
                selected.Batch.tolist(),
                maps["han"],
                {
                    "study": "Han 2018",
                    "tissue": HAN_TISSUES[tissue],
                    "accession": "https://doi.org/10.6084/m9.figshare.5435866.v8",
                    "sources": assets(["han-counts.tar.gz", "han-assignments.csv"]),
                    "batches": [p.name for p, b in matched if b is not None],
                    "no_matching_cell_ids": [p.name for p, b in matched if b is None],
                    "author_labels_available": len(expected),
                    "selection": "Annotated cells with exact source cell-ID match among raw >500 UMI cells. Adult organ batches; no developmental or sorted progenitor subsets.",
                },
            )

        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(one, paths.items()))


def zeisel(cache, root, maps):
    import h5py

    counts = fetch(cache, "zeisel.tsv.gz")
    labels_file = fetch(cache, "zeisel-labels.h5")
    with h5py.File(labels_file) as h:
        f = h["data_frame"]
        columns = list(f["column_names"].asstr()[:])
        values = f["data"]
        ids = list(f["row_names"].asstr()[:])

        def field(key):
            return list(values[str(columns.index(key))].asstr()[:])

        annotations = pd.DataFrame(
            {
                "cell_id": ids,
                "sample": field("tissue"),
                "level1": field("level1class"),
                "level2": field("level2class"),
            }
        ).set_index("cell_id", verify_integrity=True)
    with gzip.open(counts, "rt") as stream:
        ids = next(stream).rstrip().split("\t")[1:]
        if set(ids) != set(annotations.index):
            raise ValueError("GEO and Bioconductor Zeisel cell IDs differ")
        blocks = []
        genes = []
        for batch in pd.read_csv(
            stream, sep="\t", index_col=0, header=None, chunksize=256
        ):
            valid = [
                not re.fullmatch(
                    r"(?:Mar|Sep|Oct|Dec)-\d{1,2}", str(symbol), flags=re.I
                )
                for symbol in batch.index
            ]
            batch = batch.loc[valid]
            genes.extend(batch.index.astype(str))
            blocks.append(sparse.csr_matrix(batch.to_numpy(dtype=np.int32)))
    aligned = annotations.loc[ids]
    combined = [f"{a}|{b}" for a, b in zip(aligned.level1, aligned.level2)]
    write_input(
        root,
        "mouse-zeisel-brain",
        sparse.vstack(blocks).T,
        genes,
        ids,
        combined,
        aligned["sample"].tolist(),
        maps["zeisel"],
        {
            "study": "Zeisel 2015",
            "tissue": "cortex and hippocampus",
            "accession": "GSE60361",
            "sources": assets(["zeisel.tsv.gz", "zeisel-labels.h5"]),
            "selection": "All 3,005 cells. Ambiguous date-like feature names from the GEO text file were discarded. Native GEO counts matched to original published annotation levels 1 and 2 from the versioned Bioconductor record by unique cell ID; sample column records brain region.",
        },
    )


def kidney(cache, root, maps, study):
    names = [study + "-counts.gz", study + "-labels.gz"]
    count_file, annotation_file = [fetch(cache, n) for n in names]
    if study == "wu":
        info = pd.read_csv(annotation_file, sep="\t", keep_default_na=False).set_index(
            "CellBarcode", verify_integrity=True
        )
        # The GEO metadata uses a hyphen where the DGE file uses a period.
        info.index = info.index.str.replace(r"^sNuc-10x_", "sNuc.10x_", regex=True)
        if not info.index.is_unique:
            raise ValueError(
                "Ambiguous Wu cell barcode after technology-prefix normalization"
            )
        types = info.CellType
        samples = [c.split("_")[0] for c in info.index]
        accession = "GSE119531"
        selection = "All cells and nuclei in the authors' healthy adult mouse kidney data; collection technology is retained in the sample field."
    else:
        info = pd.read_csv(
            annotation_file, sep="\t", index_col=0, keep_default_na=False
        )
        info = info.loc[info.Group == "Control"]
        types = info.celltype
        samples = info.Replicates.tolist()
        accession = "GSE139107"
        selection = "Only the sham-operated control group; independent 10x single-nucleus collection, four libraries. All ischemic injury timepoints excluded."
    source_samples = dict(zip(info.index, samples))
    with gzip.open(count_file, "rb") as stream:
        ids = next(stream).decode().rstrip().split("\t")
        if set(ids) != set(info.index) or len(ids) != len(info):
            raise ValueError(f"{study}: count-matrix and author metadata IDs differ")
        genes = []
        values = []
        indices = []
        indptr = [0]
        for row in stream:
            gene, data = row.split(b"\t", 1)
            genes.append(gene.decode())
            counts = np.fromstring(data, dtype=np.int32, sep="\t")
            if len(counts) != len(ids):
                raise ValueError(f"{study}: invalid count row")
            nonzero = np.flatnonzero(counts)
            values.append(counts[nonzero])
            indices.append(nonzero.astype(np.int32))
            indptr.append(indptr[-1] + len(nonzero))
    expression = sparse.csr_matrix(
        (np.concatenate(values), np.concatenate(indices), indptr),
        shape=(len(genes), len(ids)),
    ).T
    write_input(
        root,
        "mouse-" + study + "-kidney",
        expression,
        genes,
        ids,
        types.loc[ids].tolist(),
        [source_samples[i] for i in ids],
        maps[study],
        {
            "study": "Wu 2019" if study == "wu" else "Kirita 2020",
            "tissue": "kidney",
            "accession": accession,
            "sources": assets(names),
            "selection": selection,
        },
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "dataset",
        choices=[
            "tms-trachea",
            "tms-pancreas",
            "baron",
            "angelidis",
            "han",
            "zeisel",
            "wu",
            "kirita",
        ],
    )
    cli.add_argument("cache", type=Path)
    cli.add_argument("results", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    maps = {}
    with Path(__file__).with_name("mouse_consensus_labels.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            maps.setdefault(row["dataset"], {})[row["source_cell_type"]] = row[
                "cell_type"
            ]
    if args.dataset.startswith("tms-"):
        tms(args.output, args.results, maps, args.dataset.split("-")[1])
    elif args.dataset in {"wu", "kirita"}:
        kidney(args.cache, args.output, maps, args.dataset)
    else:
        globals()[args.dataset](args.cache, args.output, maps)


if __name__ == "__main__":
    main()
