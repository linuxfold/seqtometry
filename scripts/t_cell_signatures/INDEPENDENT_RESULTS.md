# Independent T-cell signature and gate results

## Ten previously untested programs

AP is average precision. The fraction of positives is the prevalence baseline for ranking. Each row uses the published signature, including every original gene even when the assay could measure only a subset. Cells from the same donor share a biological replicate.

| Studio program | Independent target | Positive / total | AP | Prevalence |
|---|---|---:|---:|---:|
| Resting CD4 central memory | Patil, resting CD4 CCR7/CD45RA protein sort | 143 / 716 cells | .249 | .200 |
| Resting CD4 effector memory | Patil, same three donors and sibling sorts | 144 / 716 cells | .314 | .201 |
| Resting CD4 TEMRA | Patil, same three donors and sibling sorts | 429 / 716 cells | .771 | .599 |
| Memory-origin Th1 | Ramesh, sorted memory Th1 after 36 h of activation | 2 / 8 bulk profiles | .667 | .250 |
| Memory-origin Th17 / induced Treg | Zhang, Th17-enriched and comparator memory precursors after seven days under the same Th17 conditions | 5 / 10 bulk profiles | .768 | .500 |
| Tissue resting naive / central memory CD4 | Schoettler, sorted naive or central memory versus effector or tissue-resident memory | 30 / 60 bulk profiles | .823 | .500 |
| Tissue resting CD4 / CD8 | Weerakoon, unstimulated versus stimulated samples from the same three donors | 6 / 36 bulk profiles | 1.000 | .167 |
| Tissue proliferation | Good, CD8 cells physically sorted by division-tracking dye on day 3 | 3,508 / 4,060 cells | .954 | .864 |
| Tissue CD8 cytokine expression | Nicolet, stimulated CD8 sorts positive for IFNγ or IL-2 protein versus double negative | 9 / 12 pooled profiles | .936 | .750 |
| Tissue CD8 cytotoxicity | Weerakoon, donor-relative high perforin protein / high granzyme B protein in the same samples | 9 / 18 per protein | .867 / .377 | .500 |

Effector memory and TEMRA ranked above prevalence in all three Patil donors. Central memory fell below prevalence in one donor. The previously sorted Th1 identity persisted to a degree after activation in Ramesh. De novo Th1 induction from memory precursors remains untested. The combined memory Th17 / induced Treg program ranked the enriched population higher in three of five paired Zhang donors. The memory-derived induced Treg arm remains untested. Additional ex vivo sorted memory comparisons in Monaco reached AP .466 for Th1 and .573 for Th17, each at .200 prevalence. [Patil](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106540) · [Ramesh](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49703) · [Zhang](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32901) · [Monaco](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011)

The division-tracking experiment supplies one single-cell RNA experiment without donor-level replication. Proliferation scored poorly against high Ki-67 protein in a separate three-donor time course (AP .405 against .500 prevalence). Cytotoxicity tracked perforin better than granzyme B. Nicolet's small IFNγ-only versus IL-2-only comparison reached AP 1.000 across six pooled profiles. Direct killing was unmeasured in these comparisons. [Good](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119139) · [Weerakoon](https://doi.org/10.1038/s41540-024-00346-4) · [Nicolet](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125497) · [Schoettler](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137967)

## Four polarization gates

Lower bounds were fixed on independent bulk datasets before measuring single-cell performance. Each rule uses the shipped naive-origin signature and includes scores up to 1.0 on its cohort's Studio root. The three helper populations were evaluated in the same 512 healthy peripheral blood cells from 17 people. The induced Treg experiment used a deterministic sample of 2,048 of the 37,740 cells across both day-14 cultures from two donors. [Thresholds and calibration ranges](polarization-gates.tsv) · [Protocol](SINGLE_CELL_GATES.md)

| Target | Lower bound | Target cells | Recovered | False positives | Precision | Recall | F1 | AP / prevalence |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Th1 | .7876 | 224 | 26 | 10 | .722 | .116 | .200 | .559 / .438 |
| Th2 | .5730 | 34 | 8 | 90 | .082 | .235 | .121 | .092 / .066 |
| Th17 | .4342 | 39 | 29 | 335 | .080 | .744 | .144 | .122 / .076 |
| Induced Treg | .4682 | 980 | 475 | 487 | .494 | .485 | .489 | .495 / .479 |

The healthy reference covers eight published helper and regulatory subsets. Each labeled cell contributes to every applicable one-versus-rest test. The labels mainly use surface proteins, although the investigators used RNA for CCR10 in the Th17/Th22 split and consulted RNA clusters when setting gates. These cells provide a test of transfer to resting helper phenotypes. The induced Treg comparison instead tests provenance in primary cell cultures. Both cell origin and media differ between the induced and expanded blood Treg arms. The induced gate recovered 57.3% in donor 1 and 39.3% in donor 2. Functional suppression was unmeasured per cell. [Cell-level labels and count sources](POLARIZATION_SOURCES.md)

A second panel used the three resting sorted-helper signatures and thresholds calibrated in Monaco before testing on the same 512 cells. Th1 precision and recall were .704 and .254, Th2 .143 and .147, and Th17 .286 and .359. Ranking AP improved to .598, .114 and .234 respectively. Even the better-ranked signatures had limited recovery at the transferred cutoffs. [Sorted-helper thresholds](sorted-helper-gates.tsv)

## Reproduction

The 15 external reference datasets together contribute 67,000 exact raw and min–max scaled comparisons with released Seqtometry R 1.2.0. This extension contributed 36,472 finite score comparisons. All 11 reopened gate membership lists across the three projects agreed in membership and barcode order. The seven gate/target comparisons with positive and negative labels are available in the Studio library and through the agent's `list_signatures` operation. Each gate record contains its cutoff, confusion counts and assay note. The metrics describe the measured comparator populations.

Run the original six benchmarks first using the [validation instructions](README.md). The program adapters and frozen gate runners below use the same release, Studio binary and signature bank. Set `NEW` to a fresh output directory and `SOURCES` to the original shared source cache.

```sh
S=scripts/t_cell_signatures
BANK=crates/seqtometry-studio/assets/t-cell-programs.tsv
python "$S/validate_memory.py" "$NEW/sources/memory" "$SOURCES" "$BANK" "$STUDIO" "$RELEASE" "$NEW/programs/memory/validation" --fetch --workers 4
python "$S/validate_memory_activation.py" "$NEW/sources/memory" "$BANK" "$STUDIO" "$RELEASE" "$NEW/programs/memory/activation" --fetch --workers 4
for study in good nicolet schoettler weerakoon; do
  python "$S/validate_tissue_states.py" "$study" "$NEW/sources/states" "$SOURCES" "$BANK" "$STUDIO" "$RELEASE" "$NEW/programs/states/$study" --fetch --workers 4
done
python "$S/prep_gate_yano.py" "$NEW/sources/yano" "$NEW/gates/yano" --fetch
python "$S/prep_gate_cite.py" "$NEW/sources/cite" "$NEW/gates/healthy-cite" --fetch
python "$S/validate_single_cell_gates.py" "$NEW/gates/yano" "$BANK" "$STUDIO" "$RELEASE" "$NEW/gates/evaluation/yano" --workers 4
for panel in polarization sorted; do
  python "$S/validate_single_cell_gates.py" "$NEW/gates/healthy-cite" "$BANK" "$STUDIO" "$RELEASE" "$NEW/gates/evaluation/healthy-$panel" --panel "$panel" --workers 2
done
```

Each evaluation directory contains the ordered cell IDs, frozen definitions, measured gene counts, raw and scaled score tables, R session information and per-donor performance. The single-cell gate evaluations also include the saved Studio project, overlaps by source population and every gate member. Reopening a project uses its embedded expression matrix.

To regenerate the bundled evidence in its published order, combine the original results in `OUT` with the extension above. The final command reopens the three saved projects with the rebuilt binary.

```sh
python "$S/assemble_evidence.py" "$BANK" "$NEW/t-cell-evidence.tsv" \
  "$OUT/verified/kang" \
  "$OUT/verified/monaco" \
  "$OUT/activation" \
  "$OUT/polarization/kanduri" \
  "$OUT/polarization/capone" \
  "$OUT/polarization/schmidt" \
  "$NEW/programs/memory/validation/patil" \
  "$NEW/programs/memory/validation/monaco" \
  "$NEW/programs/memory/activation/ramesh" \
  "$NEW/programs/memory/activation/zhang" \
  "$NEW/programs/states/schoettler/naive-central-memory" \
  "$NEW/programs/states/weerakoon/resting" \
  "$NEW/programs/states/good/division-history" \
  "$NEW/programs/states/weerakoon/mki67" \
  "$NEW/programs/states/nicolet/cytokine" \
  "$NEW/programs/states/nicolet/cytotoxic-proxy" \
  "$NEW/programs/states/weerakoon/prf1" \
  "$NEW/programs/states/weerakoon/gzmb" \
  "$NEW/gates/evaluation/healthy-polarization" \
  "$NEW/gates/evaluation/yano" \
  "$NEW/gates/evaluation/healthy-sorted"
cmp "$NEW/t-cell-evidence.tsv" crates/seqtometry-studio/assets/t-cell-evidence.tsv
python "$S/check_gate_projects.py" "$STUDIO" "$NEW/gates/evaluation/yano" "$NEW/gates/evaluation/healthy-polarization" "$NEW/gates/evaluation/healthy-sorted"
```
