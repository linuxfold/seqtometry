# Evaluating label-free signature ranking

Both the baseline and revised Studio binaries rank the same built-in mouse catalogue on the full post-QC discovery population. The matrices contain expression values, gene names and original cell barcodes. Cell annotations, tissue names, saved gates, imported signatures and derived signatures are excluded as ranking inputs. Use independently processed discovery and holdout pools, reuse the same R-checked native scores for both methods, and look at cell labels only after the lists have been produced. Tissue files contain min–max scaled native Seqtometry scores; transfer thresholds use the same scale on the held-out pool.

The primary list has ten slots. Report 20 as a secondary view using the same procedure. For named retrieval, use the one-to-one map from published labels to catalogue names specified for each tissue without inspecting revised outputs. Keep an empty mapping when no equivalent is available. Count named hits across all observed annotated controls, and separately among classes with at least 20 retained cells on each side. Report per-class ranks, including the bottom of the list and missed controls. A biologically related subtype outside the prespecified mapping earns no name-match credit.

**Label-free gates.** Set one inclusive high gate for each suggestion at the discovery 90th percentile (nearest-rank convention). Assign its most frequent discovery label for evaluation only, breaking a tie alphabetically. Transfer its numeric threshold without refitting. Report the number of distinct discovery plurality labels, the number that also predominate in a nonempty holdout gate, and the number that also achieve at least twice their held-out baseline frequency. Report each gate's sizes, precision, recall, F1 and enrichment. Frequency is computed on all retained held-out cells. An uninformative or nonfinite discovery score produces an empty gate.

**Discovery-assisted recovery.** For each author-annotated class with at least 20 cells in each pool, select one signature from the blind list and fit one inclusive high gate on discovery labels, exactly as in the prior trachea benchmark. Choose by discovery F1, then precision, then earlier suggestion rank. For tied thresholds within the same signature use the higher boundary. Transfer that signature and boundary unchanged, and compute held-out average precision and F1 for each class. Report the macro median, paired class-level improvements and regressions and class prevalence (the average precision of a random ranking). This metric evaluates whether the blind candidate list contains an informative axis. It uses discovery annotations to identify and name that axis. Do not select the best match on the held-out annotations.

Run the following for each tissue from the scripts/tissue_validation directory. The baseline and revised TSV files contain a one-based contiguous `rank` column and a `signature` name. The input dataset directory contains `discovery-defaults.csv`, `holdout-defaults.csv`, and `labels.tsv` with the same format as the previous trachea benchmark. The evaluation creates compact JSON and tables for the full ranked catalogue, all annotated controls, blind gates and class-level transfer. The checks reject overlapping donors or cell IDs, unknown signatures, duplicated ranks or names, and missing truth labels. Finite scores must fall in [0, 1].

```sh
python3 compare_signature_rankings.py trachea /path/to/trachea trachea_catalog.tsv /path/to/ranking/trachea
python3 compare_signature_rankings.py pancreas /path/to/pancreas pancreas_catalog.tsv /path/to/ranking/pancreas
Rscript plot_signature_rankings.R /path/to/ranking
```

## Compare the two rankers

Use the Studio executable from commit `04541b4` and the revised executable on the same prepared discovery project. Run these commands from this directory. For trachea, omit `--tissue pancreas` and select `trachea_catalog.tsv`.

```sh
python3 prepare_trachea_10x.py counts --tissue pancreas
python3 run_ranking_scores.py OLD_STUDIO counts data --r-source RELEASED_SEQTOMETRY
python3 record_signature_ranking.py rank OLD_STUDIO data/discovery.seqstudio comparison/baseline.tsv
python3 record_signature_ranking.py rank STUDIO data/discovery.seqstudio comparison/revised.tsv
python3 record_signature_ranking.py parity STUDIO data/holdout.seqstudio data/catalog.gmt data/reference/holdout-defaults.csv comparison/holdout-r-parity.json
python3 compare_signature_rankings.py pancreas data pancreas_catalog.tsv comparison
```

For a comparison that also changes marker definitions, prepare each version's own projects, record its discovery ranking, and pass `--baseline-data OLD_DATA` when evaluating the new data. The evaluator checks exact barcode alignment.

| Frozen mouse catalogue, first ten suggestions | Previous | Revised |
|---|---:|---:|
| Trachea named matches, out of eight | 1 | 4 |
| Trachea held-out median AP / F1 | 0.533 / 0.604 | 0.561 / 0.663 |
| Pancreas named matches, out of eight | 1 | 5 |
| Pancreas held-out median AP / F1 | 0.533 / 0.491 | 0.833 / 0.718 |

The top-twenty comparison gave 0.674 versus 0.561 median AP on trachea and 0.510 versus 0.833 on pancreas. At ten suggestions, the number of distinct discovery plurality labels reproduced in a held-out top-decile gate with at least twofold enrichment was four with each ranking on trachea and two versus one on pancreas. The held-out pancreas sample had 139 acinar cells and 2,008 beta cells, compared with 1,902 and 665 in discovery.

## Shipped catalogue on the same donors

The signed app processed each pool from raw counts through QC, normalization and MAGIC. It ranked the discovery cells without annotations. The marker bank included discovery donors during training. No holdout donor or barcode contributed to marker selection. Discovery labels were used to select each class’s gate from the first ten suggestions for the transfer measurement.

| Tissue | Shipped named matches in first ten | Shipped held-out median AP / F1 | Distinct twofold-enriched blind gate classes, previous → shipped |
|---|---:|---:|---:|
| Trachea | 5/8 | 0.561 / 0.663 | 4 → 3 |
| Pancreas | 5/8 | 0.893 / 0.771 | 2 → 3 |

At twenty suggestions, shipped median AP was 0.561 for trachea and 0.893 for pancreas. All 2,529,180 scaled score entries agreed with released R, including 6,100 mutually undefined pancreas trophoblast stem-cell scores. All 40 saved gates reproduced the R barcodes in the original order. The cross-study evaluation and the external human pancreas test are described in the [signature reference guide](../signature_consensus/README.md).
