# Mouse trachea validation

The results below use the catalogue and recommendation algorithm at commit `04541b4`. The separate two-tissue comparison evaluates the revised recommendations. [Signature ranking benchmark](RANKING_BENCHMARK.md)

The Tabula Muris Senis droplet trachea release contains raw 10x RNA counts and published cell-type annotations for 7,976 cells from two separate pools of three-month-old male mice. Each pool contained two mice. The split uses the published pool identifier and was chosen before inspecting scores. The discovery pool (`3-M-5/6`) provided 4,342 cells and the evaluation pool (`3-M-7/8`) provided 3,634. The script verifies the source file checksum, integer counts and barcode totals. [Published data](https://doi.org/10.6084/m9.figshare.12654728.v1) · [Tabula Muris Senis paper](https://doi.org/10.1038/s41586-020-2496-1)

## Reproduce

From the Rust workspace root, run the following commands. The preparation script takes a new destination directory. Pass `--source existing.h5ad` to reuse the published download.

```sh
python3 scripts/tissue_validation/prepare_trachea_10x.py trachea-data
python3 scripts/tissue_validation/run_tissue_studio.py dist/seqtometry-studio trachea-data trachea-results --r-source /path/to/Seqtometry-RELEASE_3_24
python3 scripts/tissue_validation/plot_tissue_recovery.py trachea-results
```

The Python data conversion uses h5py, NumPy and SciPy. The charts use Matplotlib. The R comparison requires the released Seqtometry 1.2.0 source, scuttle and the dependencies listed in `reference_tissue_scores.R`. Omitting `--r-source` runs the Studio recovery benchmark alone. Retained cells and signature scoring use the ordinary Studio implementation. The driver runs versioned JSON workflows through the agent CLI.

## Design

- Apply QC, centered library-size normalization and MAGIC independently in each pool, using seed 1. The archived gene panel has no mitochondrial-prefixed symbols, so the mitochondrial filter supplies no discrimination. All 25 discarded cells failed the detected-feature criterion.
- Rank mouse catalog signatures on discovery expression without cell-type labels. Freeze the actual marker lists as GMT, including case-resolved gene symbols. Score the same sets in holdout. Each pool uses its own expression background and score scaling, as in Studio. The gating cutoffs are fixed from discovery.
- To evaluate suggestions without threshold tuning, take the top decile of each of the first ten scores in discovery. Assign its plurality atlas label and carry both label and cutoff to holdout. Report all ten results, including repeated and poorly recovered labels.
- For an analyst-assisted gate, use discovery labels to choose the most discriminating high interval among those ten signatures for each published class, maximizing discovery F1. Derive up to 30 markers from the selected cells versus the rest of discovery using Studio’s **Derive signature** operation. Fit a cutoff for the derived set in discovery and evaluate both locked gates in holdout. The atlas labels guide gate choice and evaluation. Marker ranking itself uses expression and gate membership.
- Compare eight catalog signatures matched to atlas labels by name before inspecting their scores. Keep these controls separate from the top-ten selection. Report each class’s prevalence, average precision, AUROC, precision, recall, F1 and false-positive composition. Primary medians include the ten classes with at least 20 positives in each pool. The generic epithelial class had zero holdout examples and neuroendocrine cells had ten.

## Results

Studio retained 4,324 discovery and 3,627 holdout cells. Released R Seqtometry reproduced every one of **1,510,690 finite scores** at zero tolerance. These comprised 1,415,278 scores from 178 frozen mouse catalog sets and 95,412 scores from 12 gate-derived sets. All QC decisions and the membership and original barcode order of each of the 12 gates agreed on both splits.

| Held-out median across ten classes | Discovery-fitted gate from the top ten | Gate-derived signature |
|---|---:|---:|
| Average precision | 0.533 | 0.758 |
| AUROC | 0.926 | 0.954 |
| F1 at the discovery cutoff | 0.604 | 0.662 |

Average precision improved for all ten classes. Fixed-gate F1 improved for seven. Chondrocyte F1 rose from 0.601 to 0.814 and fibroblast F1 from 0.365 to 0.655. Macrophage F1 fell from 0.830 to 0.669 and tracheal smooth muscle from 0.608 to 0.370. The named endothelial signature, ranked 16th, achieved F1 0.828, above both the best top-ten gate (0.099) and its derived signature (0.290).

Only one of eight prespecified named controls appeared in the first ten recommendations. Their untuned top-decile gates had five distinct discovery plurality labels, four represented in holdout. Label names in the atlas are broad for some populations, and the evaluation covers one held-out pool. These results describe transfer between the two published pools.

The result directory includes both reopenable Studio projects, raw QC tables, the two score tables per split, gene lists, gate memberships, per-class recovery tables and reference comparisons. `population-recovery.png` compares methods by class. `suggestion-recovery.png` shows which atlas labels the blind suggestions actually selected.
