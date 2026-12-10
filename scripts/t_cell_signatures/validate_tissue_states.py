"""Benchmark five fixed Szabo programs against independent sorts and protein measures.

Each run accepts one study and creates an atomic directory of raw/minmax R receipts,
untuned ranking metrics, matched source labels, and the exact GMT definitions.
"""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import tempfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr

from validate import Cohort, digest, gene_matrix, validate
from validate_polarization import FILES as POLAR_SOURCES
from prepare_gamma_cohorts import check_sources

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
NICOLET = "GSE125497_Raw_2Gcat_counts_genome_aligned_18-07-18.csv.gz"
DIVISIONS = "GSE119139_ZinaidaGood-10X-CD8-T-cells-Day3-Division-0-1-2.csv.gz"
UMIS = "GSE119139_POP0_1_2_filtered_gene_bc_matrices_h5.h5"
WEERAKOON = "41540_2024_346_MOESM1_ESM.xlsx"
CPM = "GSE137967_CPM.txt.gz"
HASHES = {
    NICOLET: "ad9d3345b16ed0268603703745ce8996450773537671b376605bfe97443a1ca1",
    "GSE125497_family.soft.gz": "6f8b9539d3d783b0ccc11e3373ca616e7660369cae5c040578283c12c29265d0",
    DIVISIONS: "aed97a166a2f4750ec8fe3d4dfc45be059dc9f30e15f31eacce6f820adfa2c45",
    UMIS: "206639efbcbb26436ee30af64c5e22902f71238d920a1410c31d148e73b1b728",
    WEERAKOON: "73c85ca91b425f7894126828154bc35a1343a4e48d18651381979c4d3486fbf1",
    CPM: "5220b0ecd6dbc5b9a2d909f8d3444f494543cc854c64e31fcd77d7d065fe3cbb",
    "GSE137967_family.soft.gz": "7c82d348b5eb28045e65798b870a9645e041b787ff0f6ed37fe8b14b910726a4",
}
SOURCES = {
    "good": [DIVISIONS, UMIS],
    "nicolet": [NICOLET, "GSE125497_family.soft.gz"],
    "schoettler": [CPM, "GSE137967_family.soft.gz"],
    "weerakoon": [WEERAKOON],
}
SHARED = {
    k: POLAR_SOURCES[k]
    for k in ("rna_immune_cell_schmiedel.tsv.zip", "GSE96583_batch2.genes.tsv.gz")
}
PREFIX = "T cell · Tissue module · "
MEMORY = PREFIX + "resting naive / central memory CD4"
REST = PREFIX + "resting CD4 / CD8"
DIV = PREFIX + "proliferation"
CYTO = PREFIX + "CD8 cytotoxicity"
CYTOKINE = PREFIX + "CD8 cytokine expression"


def source_manifest(study):
    result = {}
    for file in SOURCES[study]:
        if file == WEERAKOON:
            url = f"https://pmc-oa-opendata.s3.amazonaws.com/PMC10901835.1/{file}"
        else:
            accession = file.split("_")[0]
            area = "soft" if file.endswith("soft.gz") else "suppl"
            url = f"{GEO}/{accession[:-3]}nnn/{accession}/{area}/{file}"
        result[file] = (url, HASHES[file])
    return result


def soft_samples(path):
    with gzip.open(path, "rt") as f:
        return f.read().split("^SAMPLE = ")[1:]


def normalized(expression, symbols, cells, inputs, *, counts=True):
    x, genes = gene_matrix(sparse.csr_matrix(expression), symbols)
    if counts:
        sizes = np.asarray(x.sum(axis=1)).ravel()
        if (sizes <= 0).any():
            raise ValueError("Empty cell or bulk library")
        x = x.multiply((1e4 / sizes)[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    cells.index.name = "cell_id"
    return Cohort(
        x,
        genes,
        cells,
        dict(
            expression="log1p counts per 10,000"
            if counts
            else "log1p of published CPM",
            **inputs,
        ),
    )


def select(cohort, cells, **inputs):
    ix = cohort.ids.get_indexer(cells.index)
    if (ix < 0).any() or not cells.index.is_unique:
        raise ValueError("Unmatched or duplicate target profile")
    return Cohort(
        cohort.expression[ix], cohort.genes, cells, dict(cohort.inputs, **inputs)
    )


def good(source):
    with h5py.File(source / UMIS) as f:
        group = f["GRCh38"]
        ids = group["barcodes"].asstr()[:]
        genes = group["gene_names"].asstr()[:]
        x = sparse.csr_matrix(
            (group["data"][:], group["indices"][:], group["indptr"][:]),
            shape=tuple(reversed(group["shape"][:])),
        )
    # Sorted libraries have distinct Cell Ranger GEM suffixes. Verify all author
    # division assignments in the published division-ordered table, not expression.
    divisions = np.array([int(b.rsplit("-", 1)[1]) - 1 for b in ids])
    author = pd.read_csv(source / DIVISIONS, usecols=["Division"]).Division.to_numpy()
    if not np.array_equal(divisions, author) or Counter(divisions) != {
        0: 552,
        1: 1777,
        2: 1731,
    }:
        raise ValueError("Library/CFSE division assignments differ from the release")
    cells = pd.DataFrame(
        dict(
            donor="one-experiment",
            sorted_division=divisions,
            truth=np.where(divisions > 0, "divided", "undivided"),
        ),
        index=ids,
    )
    return normalized(
        x,
        genes,
        cells,
        dict(
            accession="GSE119139",
            selection="All day-3 CD8 singles from CFSE sorts 0, 1 and 2",
            replication="One scRNA-seq experiment; no independent donor-level replication",
            endpoint="Completed at least one division, not instantaneous cell-cycle phase",
        ),
    )


def schoettler(source):
    rows = []
    for block in soft_samples(source / "GSE137967_family.soft.gz"):
        metadata = dict(
            re.findall(r"^!Sample_characteristics_ch1 = ([^:\n]+): (.+)$", block, re.M)
        )
        if metadata["cell type"] != "CD4 T cells":
            continue
        title = re.search(r"^!Sample_title = (.+)$", block, re.M)[1]
        tissue, lineage, label, sample = title.split(", ")
        if [tissue, lineage, label] != [
            metadata["tissue"],
            metadata["cell type"],
            metadata["cell subset"],
        ]:
            raise ValueError("Tissue/subset title and author metadata disagree")
        rows.append(
            (sample, metadata["individual"], tissue, label, block.splitlines()[0])
        )
    cells = pd.DataFrame(
        rows, columns=["cell_id", "donor", "tissue", "protein_sort", "GSM"]
    ).set_index("cell_id")
    cells = cells.groupby(["donor", "tissue"]).filter(
        lambda g: Counter(g.protein_sort) == {"naive": 1, "CM": 1, "EM": 1, "TRM": 1}
    )
    cells["truth"] = np.where(
        cells.protein_sort.isin(["naive", "CM"]), "naive-or-CM", "EM-or-TRM"
    )
    cpm = pd.read_table(source / CPM, index_col=0).loc[:, cells.index]
    return normalized(
        cpm.to_numpy().T,
        cpm.index,
        cells,
        dict(
            accession="GSE137967",
            selection="All donor × tissue blocks containing all four FACS-sorted CD4 populations: naive, CM, EM and TRM",
            endpoint="Naive or central memory vs effector memory or tissue-resident memory CD4",
        ),
        counts=False,
    )


def nicolet(source, shared):
    by_code = {}
    for block in soft_samples(source / "GSE125497_family.soft.gz"):
        label, pool, code = re.search(
            r"^!Sample_title = (IL2|IFNG|DP|DN)-sorted CD8\+#(\d) \[(001-\d+)\]$",
            block,
            re.M,
        ).groups()
        if "tissue: 40 pooled human CD8+ donors" not in block:
            raise ValueError("Source donor-pool design differs")
        by_code[code] = (block.splitlines()[0], "pool-" + pool, label)
    raw = pd.read_csv(source / NICOLET, sep=";", index_col=0)
    rows = [by_code[re.fullmatch(r".*\((001-\d+)\)", col)[1]] for col in raw]
    cells = pd.DataFrame(rows, columns=["cell_id", "donor", "cytokine_sort"]).set_index(
        "cell_id"
    )
    if (
        len(by_code) != 12
        or not pd.crosstab(cells.donor, cells.cytokine_sort).eq(1).all().all()
    ):
        raise ValueError("Expected all four protein sorts in each of three pools")
    cells["truth"] = np.where(cells.cytokine_sort.eq("DN"), "neither", "IFNG-or-IL2")
    hpa = (
        pd.read_table(
            shared / "rna_immune_cell_schmiedel.tsv.zip", usecols=["Gene", "Gene name"]
        )
        .drop_duplicates()
        .set_index("Gene")["Gene name"]
    )
    kang = (
        pd.read_table(
            shared / "GSE96583_batch2.genes.tsv.gz", names=["ensembl", "symbol"]
        )
        .set_index("ensembl")
        .symbol
    )
    symbols = (
        hpa.reindex(raw.index)
        .fillna(kang.reindex(raw.index))
        .fillna(raw.index.to_series())
    )
    return normalized(
        raw.to_numpy().T,
        symbols,
        cells,
        dict(
            accession="GSE125497",
            selection="All intracellular IFNG/IL2 protein sorts: IFNG-only, IL2-only, double positive, double negative",
            replication="Three biological donor pools, 40 donors per pool. No individual donor profiles.",
        ),
    )


def weerakoon(source):
    from openpyxl import load_workbook

    book = load_workbook(source / WEERAKOON, read_only=True, data_only=True)
    rows = book["Supp. Table6"].values
    next(rows)
    header = next(rows)
    sample_cols = [
        (i, re.fullmatch(r"Rep([1-3])(CD[48])(0h|6h|12h|24h|3d|7d)", str(x)))
        for i, x in enumerate(header)
    ]
    sample_cols = [(i, m) for i, m in sample_cols if m]
    cols = [i for i, _ in sample_cols]
    cells = pd.DataFrame(
        [("Rep" + m[1], m[2], m[3]) for _, m in sample_cols],
        index=[header[i] for i in cols],
        columns=["donor", "lineage", "time"],
    )
    if len(cells.drop_duplicates()) != 36:
        raise ValueError("Expected 6 time points per matched lineage and donor")
    symbols, values = [], []
    for row in rows:
        if row[0] is None:
            continue
        symbols.append(str(row[1] or row[0]).strip())
        values.append([row[i] for i in cols])
    cells["truth"] = np.where(cells.time == "0h", "unstimulated", "stimulated")
    rows = book["Supp. Table2"].values
    next(rows)
    ph = next(rows)
    for row in rows:
        for gene_col, first_col, lineage in [(3, 5, "CD4"), (37, 39, "CD8")]:
            marker = row[gene_col]
            if marker not in ("MKI67", "PRF1", "GZMB"):
                continue
            for i in range(first_col, first_col + 18):
                m = re.fullmatch(
                    r"CD4_Rep([123])_(.+)"
                    if lineage == "CD4"
                    else r"Rep_([123])_CD8_(.+)",
                    ph[i],
                )
                cells.loc["Rep" + m[1] + lineage + m[2], marker] = row[i]
    book.close()
    if cells[["MKI67", "PRF1", "GZMB"]].isna().any().any():
        raise ValueError("Missing paired protein abundance")
    return normalized(
        np.asarray(values, dtype=float).T,
        symbols,
        cells,
        dict(
            doi="10.1038/s41540-024-00346-4",
            selection="36 original RNA libraries, 3 matched donors, CD4/CD8 at 0, 6, 12, 24 h / 3, 7 d; exclude four duplicate libraries",
            protein_assay="Supplementary Table 2 processed log-scale mass-spectrometry intensities on matched bulk samples",
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", choices=SOURCES)
    for name in ("sources", "shared", "bank", "studio", "release", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", default=1, type=int)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    if (
        args.workers < 1
        or "Version: 1.2.0"
        not in (args.release / "DESCRIPTION").read_text().splitlines()
    ):
        raise ValueError("Released Seqtometry 1.2.0 and positive worker count required")
    sources = source_manifest(args.study)
    check_sources(args.sources, sources, args.fetch)
    if args.study == "nicolet":
        check_sources(args.shared, SHARED, args.fetch)
        sources = dict(sources, **SHARED)
    bank = pd.read_table(args.bank).set_index("name")
    if not bank.index.is_unique:
        raise ValueError("Duplicate signature names")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "validation"
        stage.mkdir()
        (stage / "inputs.json").write_text(
            json.dumps(
                dict(
                    sources=sources,
                    bank_sha256=digest(args.bank),
                    studio_sha256=digest(args.studio),
                ),
                indent=2,
            )
            + "\n"
        )

        def assess(cohort, signature, target, match, dirname):
            dest = stage / dirname
            validate(
                cohort,
                {signature: bank.loc[signature, "genes"].split(",")},
                {signature: (target, match)},
                args.study,
                args,
                dest,
            )
            return dest

        if args.study == "schoettler":
            assess(
                schoettler(args.sources),
                MEMORY,
                "naive-or-CM",
                "direct CD4 FACS-sorted naive / central memory vs EM / TRM",
                "naive-central-memory",
            )
        if args.study == "good":
            assess(
                good(args.sources),
                DIV,
                "divided",
                "direct day-3 CFSE CD8 division history, 1 or 2 vs 0",
                "division-history",
            )
        if args.study == "nicolet":
            cohort = nicolet(args.sources, args.shared)
            assess(
                cohort,
                CYTOKINE,
                "IFNG-or-IL2",
                "any measured IFNG or IL2 protein vs neither in stimulated CD8 sorts",
                "cytokine",
            )
            pairs = cohort.cells.loc[
                cohort.cells.cytokine_sort.isin(["IFNG", "IL2"])
            ].copy()
            pairs["truth"] = pairs.cytokine_sort
            assess(
                select(cohort, pairs),
                CYTO,
                "IFNG",
                "IFNG-only vs IL2-only CD8 producers; cytotoxic-potential proxy, no killing assay per profile",
                "cytotoxic-proxy",
            )
        if args.study == "weerakoon":
            cohort = weerakoon(args.sources)
            assess(
                cohort,
                REST,
                "unstimulated",
                "direct matched 0h CD4/CD8 vs CD3/CD28 stimulation, 6h to 7d",
                "resting",
            )
            for marker, signature in [("MKI67", DIV), ("GZMB", CYTO), ("PRF1", CYTO)]:
                cells = (
                    cohort.cells.copy()
                    if marker == "MKI67"
                    else cohort.cells.loc[cohort.cells.lineage == "CD8"].copy()
                )
                median = cells.groupby(["donor", "lineage"])[marker].transform("median")
                cells["truth"] = np.where(
                    cells[marker] > median, "high-" + marker, "low-" + marker
                )
                endpoint = (
                    "bulk cycling-marker abundance"
                    if marker == "MKI67"
                    else "bulk cytotoxic effector protein, not killing"
                )
                dest = assess(
                    select(cohort, cells),
                    signature,
                    "high-" + marker,
                    f"{marker} protein above donor/lineage median; {endpoint}",
                    marker.lower(),
                )
                score = pd.read_csv(dest / "studio-raw.csv", index_col=0)[signature]
                groups = [("pooled", cells), *cells.groupby("donor")]
                metrics = [
                    dict(
                        donor=d,
                        profiles=len(g),
                        spearman_rho=float(
                            spearmanr(g[marker], score.loc[g.index]).statistic
                        ),
                    )
                    for d, g in groups
                ]
                pd.DataFrame(metrics).to_csv(
                    dest / "protein-correlation.tsv", sep="\t", index=False
                )
        stage.rename(args.output)


if __name__ == "__main__":
    main()
