# Donor-held-out calibration of CD4 gates

## Protocol

Use the four published Cano-Gamez naive-origin programs, Studio's released-R-compatible score, and the frozen bulk thresholds from the earlier transfer benchmark. The healthy blood analysis includes all 512 annotated cells from 17 people across eight published helper and regulatory gates. The induced Treg analysis uses the same 2,048 barcode-hash-selected cells from two donors and two day-14 culture conditions as the original test. Preserve the cell IDs, donor IDs, feature axis and preprocessing from those experiments. [Source definitions](POLARIZATION_SOURCES.md) · [Bulk thresholds](polarization-gates.tsv)

Construct four donor-disjoint folds in the healthy dataset and two in the culture dataset. Sort donors by decreasing eligible cell count, breaking ties by donor ID, and assign each donor to the fold that currently has the fewest cells, breaking ties by fold index. This groups small donors together, including two who contributed one eligible cell each. Neither cell-type labels nor scores enter the split. Test each cell once. Donors from each held-out fold are absent from its training population.

For each fold, score the pooled training cells and pooled test cells as separate Studio root populations. Calculate feature moments and min–max scaling independently in each root using released Seqtometry R 1.2.0. This matches how a new Studio dataset is scored. The held-out cells influence one another's scores within their test root. None influence the training scores or the chosen cutoff. Compare raw and scaled values with Rust at zero numerical tolerance.

Fit one inclusive interval per signature on the training donors. Choose the cutoff between 0.00 and 0.99 in steps of 0.01 that maximizes training F1 across cells. Break ties by higher precision, then by higher cutoff. Keep the upper endpoint at 1. Compare this fitted rule and the unchanged bulk cutoff on exactly the same held-out scores and labels. Export the native memberships from reopened projects and compare the ordered cell IDs with the intervals applied to released R. No genes, transforms or score parameters are fitted.

Sum held-out confusion counts across folds for the primary precision, recall and F1. Also retain fold-level and donor-level results. Undefined precision or recall has no numerical value. The three blood targets are strict source gates, with separate sibling gates for mixed or related phenotypes. The culture target is naive-CD4-derived induced Treg against expanded blood Treg. Culture origin and media differ. These prior cohorts were used to characterize bulk cutoffs, so this is donor-disjoint cross-validation in known cohorts. It does not supply an additional independent study.

After the held-out comparison, fit one deployable cutoff per signature on all labeled cells in its own cohort using the same objective. Clearly label these full-cohort cutoffs separately from the cross-validated performance, which comes from rules fitted in each training fold.

## Held-out results

The precision and recall columns pool each cell's single held-out prediction. The last column is the cutoff fitted afterward on all labeled cells for use in Studio. A project opened on a different population recalculates the scores and their scale for its own root. This explains why applying the bulk rules here produces different counts from the earlier whole-cohort benchmark.

| Target | Positive / tested | Bulk cutoff | Bulk precision | Calibrated precision | Bulk recall | Calibrated recall | Full-cohort cutoff |
|---|---:|---:|---:|---:|---:|---:|---:|
| Th1 | 224 / 512 | .788 | 67.3% | 43.0% | 15.6% | 82.6% | .26 |
| Th2 | 34 / 512 | .573 | 7.1% | 13.6% | 29.4% | 17.6% | .72 |
| Th17 | 39 / 512 | .434 | 9.1% | 12.2% | 76.9% | 43.6% | .68 |
| Induced Treg | 980 / 2,048 | .468 | 49.0% | 48.4% | 51.9% | 97.9% | .05 |

**Th1.** The fold-specific cutoffs were .00, .26, .19 and .00. Calibration recovered 185 target cells and admitted 245 other cells. Two training folds selected a rule that admitted every cell. Its held-out F1 was .566. Admitting every cell throughout this cohort would give F1 .609.

**Th2 and Th17.** The higher fitted cutoffs reduced false positives from 131 to 38 for Th2 and from 298 to 122 for Th17. Recovered targets fell from 10 to 6 and from 30 to 17, respectively. For Th2, one donor contributed 27 of 34 positives. Among the other 16 donors, both methods recovered two of the seven positives. The cohort contains the eight published subsets, and the Th17/Th22 reference split partly used RNA.

**Induced Treg.** Calibration recovered 959 of 980 cells from induced cultures and admitted 1,021 of 1,068 expanded blood Tregs. Held-out donor recall was 100% and 95.7%, with precision of 50.2% and 46.7%, respectively. Its F1 was .648, compared with .647 for admitting every cell. The two-donor result offers little discrimination of culture origin.

## Using the cutoffs

Select the corresponding naive-origin signature in Studio and expand **Donor-calibrated gate** to inspect the full-cohort cutoff and the precision and recall of both methods. Agents can inspect `t_cell_calibration` via `list_signatures` and apply the fitted cutoff using `apply_calibrated_gate` with a signature and unique gate name. The interval applies to the project's root and requires the exact shipped signature definition. [Agent API](../../crates/seqtometry-studio/AGENT_API.md)

## Reproduction

Use the prepared healthy CITE-seq and Yano count matrices described in the [source notes](POLARIZATION_SOURCES.md). Set `INPUT` to their parent directory and `OUT` to a new results directory. Use the same released R source and dependencies as in the [signature benchmark](README.md).

```sh
S=scripts/t_cell_signatures
BANK=crates/seqtometry-studio/assets/t-cell-programs.tsv
python "$S/score_gate_folds.py" healthy "$INPUT/healthy-cite" "$BANK" "$STUDIO" "$RELEASE" "$OUT/healthy" --workers 2
python "$S/score_gate_folds.py" yano "$INPUT/yano" "$BANK" "$STUDIO" "$RELEASE" "$OUT/yano" --workers 2
python "$S/calibrate_gate_folds.py" "$OUT" "$STUDIO" "$OUT/evaluation"
Rscript "$S/check_donor_calibration.R" "$OUT" "$OUT/evaluation/calibrated-gates.tsv" "$OUT/independent-check"
cmp "$OUT/evaluation/calibrated-gates.tsv" crates/seqtometry-studio/assets/calibrated-gates.tsv
python "$S/calibrate_gate_folds.py" "$OUT" "$STUDIO" "$OUT/evaluation" --replay
python "$S/check_calibrated_presets.py" "$STUDIO" "$OUT" "$OUT/presets"
```

There are 14 independent R score runs across training, held-out and full roots. All 27,648 raw and scaled values matched Rust at zero tolerance, including 7,168 held-out comparisons. The six held-out Studio projects contain 28 bulk and training-fitted interval gates in total. The two additional projects use the app's full-cohort presets. The independent R check reproduces each fitted cutoff and pooled confusion matrix, writes the precision/recall figure, and reports how omitting each donor changes the summary using their already-held-out predictions.
