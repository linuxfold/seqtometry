# Gamma/PP transfer across human islet studies

Studio retains its four-study gamma/PP default. The new 32-gene candidate improved Tritschler and the PP-enriched van Gurp cohort. It missed the Wang regression threshold and performed poorly on the Tosti adult single-nucleus atlas.

| External cohort | PP / profiles | Shipped default AP | New candidate AP | PanglaoDB AP | Earlier TAPIC candidate AP |
|---|---:|---:|---:|---:|---:|
| Wang | 18 / 457 | 0.819 | 0.818 | 0.895 | 0.859 |
| Tritschler | 121 / 26,474 | 0.754 | 0.806 | 0.628 | 0.770 |
| Tosti, adult nuclei | 75 / 79,367 | 0.103 | 0.042 | 0.095 | 0.067 |
| van Gurp, prospective PP-enriched cells | 4,082 / 15,082 | 0.972 | 0.985 | 0.927 | 0.975 |

AP is average precision for the authors’ gamma/PP labels, calculated over each cohort separately. The thresholds fixed before testing were 0.8904 for Wang, 0.7335 for Tritschler and 0.65 for Tosti. The van Gurp experiment deliberately enriched rare endocrine populations, yielding a 27% PP prevalence. Tosti contains two organ donors annotated normal and three people undergoing pancreatic tumor surgery. Sixty-three of the 75 PP nuclei come from one surgical donor. In the two normal donors combined, only ten nuclei were labeled PP. Within that subset of the full-cohort scores, AP was 0.0098 for the candidate, 0.0180 for the shipped default and 0.0425 for the atlas. [Independent source cohorts](GAMMA_COHORTS.md)

## Discovery, donor exclusions and scoring

Two new training sources contributed author-labeled PP cells. Camunas–Soler supplied 2,332 retained cells, including 48 PP, after exclusion of donors shared with Tritschler. The Fasolino HPAP control arm supplied 13,960 cells and 93 PP across six adults, with epsilon cells separately labeled. Baron, Muraro, Segerstolpe, Xin and TAPIC completed the seven-study panel. Each study contributed one vote. Ten fixed recipes were compared using nested, leave-whole-study-out evaluation across full samples and their endocrine subsets. Median nested full-sample AP was 0.970. The fixed recipe scored 0.567 in the held-out Camunas–Soler fold and 0.145 in HPAP. [Selection protocol](PP_ROUND3.md)

The donor audit found shared Prodo donors between Segerstolpe and Wang, shared Alberta IsletCore identifiers between Camunas–Soler and Tritschler, and a shared BioSample between TAPIC and van Gurp. The final fit excluded the shared training donors and probable historical matches inferred from clinical metadata. The exclusions removed 2,532 training profiles including 159 PP across four studies. Filtering preceded discovery, fold selection and reconstruction of the in-training historical comparator. External comparisons retain the literal definition in the shipped application. Two Wang donors shared with the development data for that historical default account for 12 of Wang's 18 PP cells. Local or anonymous identifiers limit the historical cross-study audit. [Donor exclusions](PP_DONOR_EXCLUSIONS.md)

The final freeze is `28c522c65966b357082ce0c01f1564ca23a36cc320def05f9b19adcab7a78fab`. Selection combined 24 recurrent markers with eight additional, training-ranked atlas markers. The scorer is the published Seqtometry 1.2.0 method. Across 13 training evaluations, 85,409 scaled values agreed exactly with R. Across the four cohorts above and the Marquina label audit, 1,003,808 raw and scaled values agreed exactly, including cell order and all four signatures. Large-cohort R runs used direct sparse column extraction with the released scoring function, global gene moments and weighted KS kernel. Whole-study comparisons against standard R sparse extraction verified the optimization. The Wang run also called the public R scorer separately in both modes.

## Marquina annotation diagnostic

The Marquina-Sanchez vehicle-control source provided 35,759 eligible profiles across three donors. In all 2,329 cells deposited as Delta, PPY exceeded SST. In 1,358 of 1,380 cells deposited as Gamma, SST exceeded PPY. The study authors’ assignment code associates high PPY with Gamma and high SST with Delta. Barcode, gene-axis and insulin/glucagon checks confirmed the discrepancy at source. A label-blind sample of 4,096 profiles, including 136 source Gamma calls, gave AP 0.034 for the candidate using the deposited names. The annotations are retained for auditing and excluded from the promotion decision. [Original study](https://doi.org/10.1186/s13059-020-02006-2)

## Reproduce the external decision

Prepare the historical studies using the consensus and previous islet instructions, and the new cohorts using their source adapters. Apply the donor exclusions and verify the final frozen JSON checksum before testing. Use a new output directory. Variables below refer to the native Studio executable, released R source tree, freeze directory, previously frozen TAPIC run, source matrices and output folder. [Historical reference and preparation](ISLET_TRANSFER.md) · [New source adapters](GAMMA_COHORTS.md) · [Training inputs](PP_DONOR_EXCLUSIONS.md)

```sh
python prepare_marquina.py "$SOURCES" "$INPUTS/marquina" --fetch
export SEQTOMETRY_REFERENCE_COLUMNS=indexed
for input in "$WANG" "$TRITSCHLER" "$INPUTS/tosti-adult" "$INPUTS/van-gurp-enriched" "$INPUTS/marquina"; do
    python test_pp_round3.py "$STUDIO" "$RELEASE" "$MODEL" "$input" "$OUT/external" "$TAPIC_RUN" --reference-workers 4
done
python summarize_pp_round3.py "$MODEL" "$OUT/release" "$OUT/external/wang" "$OUT/external/tritschler" "$OUT/external/tosti-adult" "$OUT/external/van-gurp-enriched" "$OUT/external/marquina" --tosti-input "$INPUTS/tosti-adult"
python check_pp_project.py "$STUDIO" "$WANG" "$OUT/external/wang" "$OUT/release" "$OUT/release/Wang"
```

The review project opens with the candidate and published atlas on its axes. Its inclusive top-five-percent candidate gate contains the same 23 ordered Wang barcodes as R. All 2,742 raw and scaled scores for the three comparison axes agree exactly after reopening the saved project. The candidate GMT is available for exploratory scoring.
