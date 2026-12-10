# Human T-cell programs

The Studio catalog contains 32 positive gene sets for human T-cell analysis. Start with a T-cell population and select the program that matches the question. Sorted phenotype programs describe resemblance to a reference population. A cytokine-response program measures transcriptional resemblance to cells exposed to that condition. Cytokine secretion and stimulus concentration require separate measurements.

| Programs | Biological question | Definition |
|---|---|---|
| 8 sorted CD4 phenotypes | Which resting helper subset does this CD4 population resemble? | TFH, Th1, Th1/Th17, Th17, Th2, memory Treg, naive Treg and naive CD4. Up to 30 genes per population, selected from DICE using HPA v24 expression. |
| 8 CD4 polarization programs | Which cytokine-conditioned state does this population resemble? | The complete published Cano-Gamez proteogenomic lists for naive-origin Th1, Th2, Th17, induced Treg and IFN-β responses, and memory-origin Th1, combined Th17/induced Treg and IFN-β responses. |
| 4 activation programs | How closely do these cells resemble an early or late TCR/CD28 response? | Naive- and memory-origin CD4 cells studied after 16 hours or 5 days, each compared to its resting source population. |
| 5 resting CD4 programs | Where do these cells fall along the resting CD4 differentiation series? | Positive single-cell cluster markers for naive, central memory, effector memory, TEMRA and natural Treg cells. |
| 7 tissue T-cell programs | Which functional state is expressed within the gate? | The complete published regulatory, resting CD4 naive/central memory, resting CD4/CD8, interferon response, proliferation, CD8 cytotoxicity and CD8 cytokine expression modules. |

## Source and interpretation

The sorted CD4 programs use the 30 largest positive log ratios to the highest-expressing of the seven other resting CD4 reference groups. The computation uses mean TPM from the HPA distribution of DICE, a one-TPM pseudocount, a two-TPM minimum in the target and unambiguous gene symbols. These are Studio-derived sets. [Schmiedel et al.](https://doi.org/10.1016/j.cell.2018.10.022) · [Human Protein Atlas v24](https://v24.proteinatlas.org/humanproteome/single+cell/immune+cell/data)

The polarization programs retain the authors' Supplementary Data 5 memberships. The memory-origin Th1 program has three genes and the naive-origin Th1 program has five. Check the matched genes before interpreting either score in sparse data. The activation programs use the top 30 positive protein-coding transcripts from Supplementary Data 2 with adjusted P ≤0.01, log2 fold change >1 and mean expression ≥10. The resting CD4 programs use up to 30 markers with increased expression and detection from Supplementary Data 6. [Cano-Gamez et al.](https://doi.org/10.1038/s41467-020-15543-y)

The tissue programs contain the 70 published genes per scHPF module in Supplementary Data 5. The CD8 cytokine program describes expression in cytokine-expressing CD8 cells. The interferon module measures a response to interferon. [Szabo et al.](https://doi.org/10.1038/s41467-019-12464-3)

## Independent checks

**Sorted helper populations.** Monaco profiled seven sorted resting CD4 populations in four donors. Against the other six populations, the sorted Th1, Th17, Th2 and naive CD4 programs each reached pooled average precision (AP) 1.000. TFH reached 0.633 and Th1/Th17 reached 0.622. Both sorted Treg programs reached 1.000 on the same pooled Treg target. This cohort cannot distinguish their naive and memory origins. The natural Treg cluster and tissue Treg module reached 0.261 and 0.263. Prevalence for each target was 4/28. These are sorted bulk profiles. [Monaco reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011)

**Interferon response.** On 2,048 author-identified CD4/CD8 singlets across eight paired donors in Kang, 994 were stimulated. The tissue interferon program reached pooled AP 0.995. The naive- and memory-origin IFN-β response programs reached 0.984 and 0.830. Cell selection used a deterministic barcode hash before scoring. [Kang reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)

**TCR/CD28 activation.** Across four donors and 2,048 CD4 cells sampled by barcode hash in Szabo, 1,060 cells came from 16-hour stimulated samples. The naive- and memory-origin 16-hour Cano-Gamez programs reached AP 0.890 and 0.905. Their 5-day programs reached 0.788 and 0.815 on that same early target. The benchmark tests response to stimulation in mixed-origin CD4 cells. These labels do not resolve precursor origin or 5-day specificity. [Szabo reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126030)

**Cytokine polarization.** The naive-origin Th1, Th2, Th17 and induced Treg programs each achieved AP 1.000 in separate bulk expression tests against donor-matched activated controls. Kanduri contributed three cord-blood pools at 72 hours for Th1 and Th2, including the alternate polarization arm as a second comparator. Capone contributed four complete adult pairs at five days for Th17. Schmidt contributed three adult pairs at six days for induced Treg. Seventeen of the 20 Th17 markers mapped in Capone. These small experiments evaluate treatment-level separation. [Kanduri](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71566) · [Capone](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172317) · [Schmidt](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94396)

All 32 definitions now have an external target comparison. Across 15 reference datasets, all 67,000 raw and scaled values agreed exactly with released R. The ten additional programs include proxy endpoints and mixed outcomes. The four polarization gates have independent single-cell recovery measurements with frozen cutoffs. [Independent results and reproduction](INDEPENDENT_RESULTS.md) Agents can search by name, source, category or gene with `list_signatures`. Each evaluated definition includes its exact target, profile count, positive count and pooled AP in `t_cell_evidence`. Gate evaluations also include the lower bound, confusion counts and assay limitations. An empty array means no matching external target is reported. Saved projects can append the current programs with `add_missing_defaults`.

## Reproduce

Run from the repository root. The bank builder needs Python and openpyxl. The validation environment uses NumPy, pandas, SciPy, scikit-learn and the reference R dependencies listed in the Studio documentation. Use the released Seqtometry 1.2.0 source at commit `34e40dea9d32e368031e7d9961ce49696874dbbe`. Both positive gene membership and scoring follow the input gene nomenclature. Scores use the Studio and released Seqtometry algorithms.

```sh
python scripts/t_cell_signatures/build.py "$SOURCES" "$OUT/t-cell-programs.tsv" --fetch
cmp "$OUT/t-cell-programs.tsv" crates/seqtometry-studio/assets/t-cell-programs.tsv
python scripts/t_cell_signatures/validate.py "$SOURCES" "$OUT/t-cell-programs.tsv" "$STUDIO" "$RELEASE" "$OUT/verified" --fetch --workers 4
python scripts/t_cell_signatures/validate_activation.py "$SOURCES" "$OUT/t-cell-programs.tsv" "$STUDIO" "$RELEASE" "$OUT/activation" --fetch --workers 4
python scripts/t_cell_signatures/validate_polarization.py "$SOURCES" "$OUT/t-cell-programs.tsv" "$STUDIO" "$RELEASE" "$OUT/polarization" --fetch --workers 4
python scripts/t_cell_signatures/assemble_evidence.py "$OUT/t-cell-programs.tsv" "$OUT/t-cell-evidence.tsv" "$OUT/verified/kang" "$OUT/verified/monaco" "$OUT/activation" "$OUT/polarization/kanduri" "$OUT/polarization/capone" "$OUT/polarization/schmidt"
```

The builder verifies source checksums before reading the tables. The validation runner records the sampled barcodes, donor labels, gene coverage, expression scale, per-donor AP, session information and exact raw/scaled R comparisons. The bundled notice identifies the source and license for each family.

The four naive-origin CD4 polarization gates also have opt-in cutoffs fitted on single-cell data. Precision and recall are measured on held-out donors, with separate comparisons to the earlier bulk thresholds. [Donor-held-out calibration](DONOR_CALIBRATION.md)
