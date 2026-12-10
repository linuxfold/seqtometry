# Donor exclusions for the gamma/PP transfer experiment

Repeat the predeclared selection in [PP_ROUND3.md](PP_ROUND3.md) after correcting shared donor enrollment. Use the same families, selection criteria, study folds, barcode sampling and comparator thresholds. The earlier study-level freeze is superseded for the external decision.

| Training study | Shared source | Training donors to exclude | Training cells removed | PP cells removed |
|---|---|---|---:|---:|
| Camunas–Soler | Tritschler (Alberta IsletCore identifiers) | R229, R237, R239 | 123 | 0 |
| TAPIC | van Gurp (BioSample identifier) | SAMN11633049 | 1,572 | 28 |
| Segerstolpe | Wang (Prodo donor identifiers) | HP1504101T2D, HP1508501T2D | 554 | 81 |
| Xin | Wang (probable matches on age, sex, ethnicity, T2D status, BMI and HbA1c) | T2D 1, T2D 2 | 171 | 45 |
| Xin | Segerstolpe training fold (probable or possible matches on age, sex, diabetes status, BMI and available HbA1c) | T2D 3, Non T2D 5 | 112 | 5 |

Run `disjoint_pp_training.py OUTPUT CAMUNAS TAPIC SEGERSTOLPE XIN --segerstolpe-sdrf SDRF --xin-soft SOFT_GZ` on the prepared input folders. The script checks source hashes, barcode joins and donor counts, then removes the donors before marker discovery and before evaluation splits. Each retained cell preserves its expression values, barcode, label, within-study order and gene panel. Use the resulting four folders with the other three original inputs in `train_pp_round3.py train`. Preserve donor exclusions in a separate output tree from the earlier fit.

For Segerstolpe and Xin the historical four-study consensus procedure also needs fresh marker lists for training comparators. Recompute their original marker-discovery procedure from the retained cells before forming any fold. Frozen external comparisons use the literal prior shipping signature so its performance describes the software users received. That historical comparator includes the overlapping donor material in its original development.

The last row handles possible leakage between training folds. Retaining the Segerstolpe side and excluding the smaller Xin source groups preserves more development cells. Xin T2D 3 and Segerstolpe HP1526901T2D agree on age, sex, T2D status, BMI (29.9 and 29.84) and HbA1c (7.4%). Xin Non T2D 5 and Segerstolpe HP1509101 agree on age, sex, control status and BMI (31.8) with HbA1c unavailable. Some historical studies publish local or anonymous identifiers. Missing identifiers prevent a claim of complete donor independence across every tested study. Age and sex alone do not establish a shared donor.
