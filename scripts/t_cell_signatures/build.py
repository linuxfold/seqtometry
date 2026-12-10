"""Build the human T-cell bank from checksummed published source tables."""
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
import io
from math import log2
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile

import openpyxl

SZABO = "Szabo et al. 2019 · doi:10.1038/s41467-019-12464-3"
CANO = "Cano-Gamez et al. 2020 · doi:10.1038/s41467-020-15543-y"
DICE = "Schmiedel et al. 2018 · doi:10.1016/j.cell.2018.10.022 · Human Protein Atlas v24"
FILES = {
    "41467_2019_12464_MOESM7_ESM.xlsx": "edd4601b70ce9e8a876ada8939452ffd5b005e532b78c66f2afb0197a930bc28",
    "41467_2020_15543_MOESM9_ESM.xlsx": "e521bcd5b17e3d1a810859ecba38e772c1b46ea1e77ea31aafafe89ef681e509",
    "41467_2020_15543_MOESM6_ESM.xlsx": "f7685b63b5e7040d27547b30a2ff435c51e180525b12da4c71e7e83bbe6dafb4",
    "41467_2020_15543_MOESM10_ESM.xlsx": "27e65f9fb4f0885770b3e2a7d0680e04d9afad1a662bbe2626474012b4763ad0",
    "rna_immune_cell_schmiedel.tsv.zip": "402535c5749ef047daa13229e6753f438fffc06e49c3717c805c182833b107b0",
}
MODULES = {"Treg": "regulatory T cells", "CD4 NV/CM": "resting naive / central memory CD4",
           "CD4/CD8": "resting CD4 / CD8", "IFN Response": "interferon response",
           "Proliferation": "proliferation", "CD8 Cytotoxic": "CD8 cytotoxicity", "CD8 Cytokine": "CD8 cytokine expression"}
POLAR = {"Th1": "Th1", "Th2": "Th2", "Th17": "Th17", "iTreg": "induced Treg",
         "Th17/iTreg": "Th17 / induced Treg", "IFNB": "IFN-beta response"}
REST = {"T naive": "naive", "T CM": "central memory", "T EM": "effector memory",
        "T EMRA": "TEMRA", "nTreg": "natural Treg"}
SORTED = {**{"Memory CD4 T-cell " + k: k for k in ("TFH", "Th1", "Th1/Th17", "Th17", "Th2")},
          "Memory T-reg": "memory Treg", "Naive T-reg": "naive Treg", "naive CD4 T-cell": "naive"}


def source_url(name):
    if name.endswith(".zip"):
        return "https://v24.proteinatlas.org/download/tsv/" + name
    doi = "019-12464-3" if "_2019_" in name else "020-15543-y"
    return f"https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-{doi}/MediaObjects/{name}"


def sources(folder, fetch):
    folder.mkdir(parents=True, exist_ok=True)
    for name, digest in FILES.items():
        path = folder / name
        if fetch and not path.exists():
            urlretrieve(source_url(name), path)
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest differs for {name}")


def sorted_programs(path):
    # Compare each sorted resting CD4 subset to its closest CD4 rival, with a
    # one-TPM pseudocount and an abundance floor. This is a within-CD4 contrast.
    with ZipFile(path) as z, z.open("rna_immune_cell_schmiedel.tsv") as raw:
        expr = defaultdict(dict)
        symbols = {}
        for r in csv.DictReader(io.TextIOWrapper(raw), delimiter="\t"):
            if r["Immune cell"] in SORTED:
                symbols[r["Gene"]] = r["Gene name"]
                expr[r["Gene"]][r["Immune cell"]] = float(r["TPM"])
    symbol_counts = Counter(symbols.values())
    for label, pretty in SORTED.items():
        contrasts = []
        for gene, values in expr.items():
            symbol = symbols[gene]
            if not symbol or symbol_counts[symbol] != 1 or values.keys() != SORTED.keys():
                continue
            target = values[label]
            rival = max(v for k, v in values.items() if k != label)
            if target >= 2 and target > rival:
                contrasts.append((-log2((target + 1) / (rival + 1)), -target, symbol))
        yield f"CD4 sorted {pretty}", "Sorted CD4 phenotype", DICE + " · top 30 positive nearest-subset contrasts", [g for _, _, g in sorted(contrasts)[:30]]


def definitions(folder):
    def book(name):
        return openpyxl.load_workbook(folder / name, read_only=True, data_only=True)
    szabo, polar, activation, resting, dice = FILES
    rows = list(book(szabo).active.values)
    if set(rows[1]) != set(MODULES):
        raise ValueError("Unexpected Szabo modules")
    for i, header in enumerate(rows[1]):
        yield "Tissue module · " + MODULES[header], "Tissue T-cell state", SZABO + " · Data 5 · published scHPF module", [r[i] for r in rows[2:] if r[i]]
    for s in book(polar):
        origin = "naive" if " TN " in s.title else "memory"
        labels = defaultdict(list)
        for state, gene, *_ in list(s.values)[3:]:
            labels[state].append(gene)
        for state, genes in labels.items():
            yield f"CD4 {origin}-origin · {POLAR[state]}", "Cytokine polarization", CANO + " · Data 5 · published proteogenomic signature", genes
    for s in book(activation):
        if " stim " not in s.title:
            continue
        origin, _, duration = s.title.split(", ")[1].split()
        origin = {"TN": "naive", "TM": "memory"}[origin]
        hours = {"16h": "16 h", "5d": "5 d"}[duration]
        ranked = sorted((-lfc, gene) for gene, kind, mean, lfc, _, _, adj in list(s.values)[4:]
                        if kind == "protein_coding" and adj is not None and adj <= 0.01 and mean >= 10 and lfc > 1)
        yield f"CD4 {origin}-origin · TCR/CD28 activation {hours}", "T-cell activation", CANO + " · Data 2 · top 30 induced transcripts vs resting", [g for _, g in ranked[:30]]
    groups = defaultdict(list)
    for cluster, gene, lfc, _, adj, inside, outside in list(book(resting).worksheets[0].values)[4:]:
        if lfc > 0.25 and adj <= 0.05 and inside > outside:
            groups[REST[cluster]].append((-lfc, gene))
    for label, candidates in groups.items():
        yield f"Resting CD4 · {label}", "CD4 differentiation", CANO + " · Data 6 · top 30 elevated resting cluster markers", [g for _, g in sorted(candidates)[:30]]
    yield from sorted_programs(folder / dice)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument("bank", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    sources(args.sources, args.fetch)
    rows = []
    for name, category, source, genes in definitions(args.sources):
        # A handful of published modules list repeated gene symbols.
        genes = list(dict.fromkeys(genes))
        if len(genes) < 3 or any(not isinstance(g, str) or not g or g != g.strip() or any(c in g for c in ",\t\n") for g in genes):
            raise ValueError(f"Invalid markers in {name}")
        rows.append(("T cell · " + name, category, source, ",".join(genes)))
    if len({r[0] for r in rows}) != len(rows):
        raise ValueError("Duplicate signature name")
    with args.bank.open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(("name", "category", "source", "genes"))
        out.writerows(rows)


if __name__ == "__main__":
    main()
