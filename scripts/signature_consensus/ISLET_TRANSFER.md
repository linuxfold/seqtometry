# Human gamma/PP transfer protocol

For the subsequent donor-audited seven-study experiment, see [gamma/PP transfer across islet studies](PP_ROUND3_RESULTS.md).

## Freeze before scoring external cohorts

Human marker discovery and procedure selection use Baron, Muraro, Segerstolpe, Xin and healthy TAPIC pancreas samples if they meet the catalogue’s training minimum. Use label-independent natural-prevalence samples of up to 2,048 cells from each held-out training study for scoring. Lawlor and Grün are retained as rare-class sensitivity checks when available. Never train on human Wang or Tritschler samples. The independent mouse Tritschler study matrix is eligible only for the mouse catalogue. Human Enge retains its author labels, which do not distinguish PP cells.

Within each training fold, exclude the entire held-out study when reconstructing markers. Compare the original atlas with the previously released 30-marker procedure (using only its original training studies and withholding the current fold) and two families of compact positive marker sets. The first family takes the strongest recurrent genes by the existing consensus ordering. The second keeps only the recurrent genes also listed in the original atlas. For each family, test at most 5, 10, 15, 20 and 30 genes, requiring at least five in every fold. Rank procedures by their worst fold AP, then median AP, mean AP, fewer requested genes and a deterministic variant name. Require the usual catalogue thresholds against the original atlas for the selected procedure. Refit the selected recipe to all human training studies and write its ordered genes and SHA256 before scoring either external study. All candidate gene sets and comparator scores are evaluated with the native scorer and checked at zero tolerance against released R.

Evaluate the fixed list, the unchanged shipped list and the atlas once on all 457 Wang cells and all primary normal human Tritschler endocrine cells. All cells within each cohort form a single scoring population. Average precision (AP) uses original annotations, tied scores and natural prevalence. Also report per-donor AP within the Tritschler score table when positives and negatives are present. Only ship the candidate when it improves Wang AP by at least 0.02 over the shipped definition and reaches the previous atlas AP (allowing 0.005 for practical equivalence), and its Tritschler AP is at least 0.65 and within 0.02 of or better than both comparators. If the candidate fails these criteria, do not tune against the holdouts. An atlas fallback may be recommended if it exceeds the shipped default on both external cohorts. In either case Wang is a known regression test, and Tritschler is the independently acquired confirmation study.

## Additional islet references

| Data and role | Species | Retained cells | PP cells |
|---|---|---:|---:|
| Enge, marker discovery for the author-annotated pancreatic lineages | Human | 2,544 | Unannotated |
| TAPIC, marker discovery | Human | 30,000 | 458 |
| Sachs controls, marker discovery | Mouse | 7,011 | 68 |
| Tritschler, independent confirmation | Human | 26,474 | 121 |

Enge supplies raw gene counts from eight healthy donors. TAPIC supplies a deterministic, barcode-hash sample of 30,000 of the 88,521 normal primary cells across its 17 non-diabetic donors, including the full range of published islet cell types. Original TAPIC expression comes from the raw count layer. TAPIC and the earlier Lawlor study originated in the same laboratory and have distinct primary sequencing accessions. [Enge GSE81547](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81547) · [TAPIC GSE221156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221156)

Tritschler contributes all five healthy human donors with endocrine cell labels. Its mouse matrix republishes three pooled healthy control mice originally sequenced by Sachs. The mouse training record credits that original study and accession. [Tritschler GSE198623](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198623) · [Sachs GSE128565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128565)

## Transfer results

The strongest procedure in the five training studies used 30 recurrent genes. This also won each inner model selection in the nested study validation. Three genes in the final definition changed after adding TAPIC. Across the five untouched outer folds the median AP was 0.980, versus 0.924 for PanglaoDB.

| Evaluation study | PP cells / total | Shipped consensus AP | TAPIC candidate AP | Original PanglaoDB AP |
|---|---:|---:|---:|---:|
| Wang, known regression | 18 / 457 | 0.819 | 0.859 | 0.895 |
| Tritschler, independent confirmation | 121 / 26,474 | 0.754 | 0.770 | 0.628 |
| Grün, rare-class sensitivity | 18 / 1,004 | 0.970 | 0.987 | 0.955 |
| Lawlor, rare-class sensitivity | 18 / 638 | 0.997 | 0.984 | 0.908 |

The candidate improved recovery in both external cohorts. The remaining Wang gap to PanglaoDB was 0.036 AP, beyond the predeclared tolerance of 0.005. The original atlas also fell below the shipped consensus in Tritschler. The catalogue therefore retains its previously shipped human gamma/PP definition. The candidate and original atlas remain available as separate comparison axes in the exported GMT.

Four of five Tritschler donors improved with the candidate. One donor contributed 82 of the 121 positives. In Wang, one donor contributed nine of 18 across two aliquots. A descriptive split of the pooled Wang scores gave shipped, candidate and PanglaoDB AP of 0.713, 0.807 and 0.683 in controls (six positives), and 0.888, 0.882 and 0.968 in type 2 diabetes (12 positives). There were no author-labeled PP cells in the type 1 diabetes subset. The subgroup scores did not enter selection.

## Reproduce

The commands below run from this script directory. Set STUDIO to a Studio CLI executable, RELEASE to the Bioconductor Seqtometry 1.2.0 source checkout, ORIGINAL to the archived 31-matrix consensus evidence directory, and NEW to a new output directory. The combined source downloads occupy about 7 GB.

```sh
python3 prepare_islet_extension.py "$NEW/sources" enge "$NEW/training/pancreas-enge" --fetch
python3 prepare_islet_extension.py "$NEW/sources" tapic-human "$NEW/training/pancreas-tapic" --fetch
python3 prepare_islet_extension.py "$NEW/sources" tritschler-mouse "$NEW/training/mouse-sachs-pancreas" --fetch
python3 prepare_islet_extension.py "$NEW/sources" tritschler-human "$NEW/external/pancreas-tritschler" --fetch
python3 evaluate_pp_transfer.py train "$STUDIO" "$RELEASE" "$NEW/pp" --inputs "$ORIGINAL/inputs" --extra-inputs "$NEW/training" --saved-markers "$ORIGINAL/release/markers" --previous-bank "$ORIGINAL/release/consensus.tsv"
for input in "$ORIGINAL/external/pancreas-wang" "$NEW/external/pancreas-tritschler" "$ORIGINAL/inputs/pancreas-grun" "$ORIGINAL/inputs/pancreas-lawlor"; do
    python3 evaluate_pp_transfer.py external "$STUDIO" "$RELEASE" "$NEW/pp" --dataset "$input" --reference-workers 6
done
python3 evaluate_pp_transfer.py decide "$STUDIO" "$RELEASE" "$NEW/pp"
```

Each input manifest includes immutable source hashes and author labels. Each training fold stores its gene lists, native and R scores, exact comparison receipt and AP. The additional nested comparison excludes each outer study from gene selection and inner recipe selection. The frozen JSON and checksum are written before external scoring. On a fork-capable system, the optional worker argument uses the released scorer’s native future.apply parallelism on the entire cohort. The reference writes the raw scores and applies the package’s own min–max function for the scaled table. The two Wang tables were byte-identical to separate sequential calls to the released scorer. The default one-worker path calls the released scorer separately for each mode. The final decision also exports an optional two-signature GMT for comparison with the built-in human PP default.
