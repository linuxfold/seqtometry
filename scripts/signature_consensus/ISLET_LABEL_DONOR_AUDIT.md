# Islet label and donor audit

## Marquina-Sanchez control labels

The deposited human gamma and delta annotations conflict with the authors’ assignment rules. In both human analysis scripts, cells with high SST enter the Delta class and cells with high PPY and low SST enter Gamma. The paper likewise identifies PP cells with pancreatic polypeptide and delta cells with somatostatin. The GEO export writes the processed annotation table and the axes of the corrected expression matrix separately. [Paper and methods](https://doi.org/10.1186/s13059-020-02006-2) · [Donors I–II annotation](https://github.com/epigen/Artemether_scRNA/blob/32ad59d409649bb3b6139fa383c5ff4e3846e5ac/src/11_H_AssignCelltypes.R#L20-L44) · [Donor III annotation](https://github.com/epigen/Artemether_scRNA/blob/32ad59d409649bb3b6139fa383c5ff4e3846e5ac/src/11_H3_AssignCelltypes.R#L20-L44) · [GEO export](https://github.com/epigen/Artemether_scRNA/blob/32ad59d409649bb3b6139fa383c5ff4e3846e5ac/src/FIG_GEO.R#L64-L98)

| Donor | Source Gamma, cells | Median PPY / SST | Source Delta, cells | Median PPY / SST | Source Alpha, median GCG | Source Beta, median INS |
|---|---:|---:|---:|---:|---:|---:|
| I | 82 | 0 / 8.00 | 77 | 7.63 / 0 | 7.36 | 7.26 |
| II | 57 | 0 / 8.09 | 14 | 7.37 / 0 | 7.24 | 7.24 |
| III | 1,241 | 0 / 8.20 | 2,238 | 8.10 / 0 | 7.69 | 7.74 |

The independent read of the two complete deposited coordinate files joined every annotation barcode to its named matrix column. Across 28,797 selected endocrine cells from the three DMSO donors, all barcodes, published labels and donors agreed with the converted study. Renormalizing the corrected expression to 10,000 per cell and taking log1p reproduced the four audited gene values within 3.38 × 10⁻¹⁴. Deposited per-barcode INS and GCG each had Spearman correlation 1.000 with the independently extracted values. All 2,329 source Delta cells had more PPY than SST. Of 1,380 source Gamma cells, 1,358 had more SST than PPY. All four source endocrine labels also agreed with the second annotation field for the included cells. The released classifier inherited labels from the study’s own training annotations. [Original GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142465) · [Classifier training](https://github.com/epigen/Artemether_scRNA/blob/32ad59d409649bb3b6139fa383c5ff4e3846e5ac/src/14_02_Classifier_moreCelltypes_NoEndocrine.R#L31-L64)

Retain the deposited labels and treat Marquina gamma recovery as a sensitivity result with unresolved ground truth. The data locate the inconsistency upstream of Studio conversion. The public release does not identify the step at which the two names or expression assignments diverged.

The comparator releases support the conventional gamma interpretation. All 75 Tosti Gamma nuclei had PPY above SST. Of 4,082 van Gurp Gamma cells, 4,073 had PPY above SST. Of 2,315 van Gurp Delta cells, 2,311 had SST above PPY. Tosti Delta nuclei were sparse, with 138 of 317 above PPY for SST and 159 ties. Van Gurp enriched gamma/epsilon and delta cells before sequencing. [Tosti adult atlas](https://doi.org/10.1053/j.gastro.2020.11.010) · [van Gurp study](https://doi.org/10.1038/s41467-022-29588-8)

## Donor sharing in the original, unfiltered release

| Evidence | Discovery donor | Evaluation donor | Discovery cells / PP | Evaluation cells / PP |
|---|---|---|---:|---:|
| Matching Prodo IDs and donor characteristics | Segerstolpe HP1504101T2D | Wang HP-15041 | 257 / 72 | 64 / 3 |
| Matching Prodo IDs and donor characteristics | Segerstolpe HP1508501T2D | Wang HP-15085-01T2D | 297 / 9 | 109 / 9 |
| Probable match by published donor characteristics | Xin T2D 1 | Wang HP-15041 | 88 / 35 | 64 / 3 |
| Probable match by published donor characteristics | Xin T2D 2 | Wang HP-15085-01T2D | 83 / 10 | 109 / 9 |
| Matching Alberta IsletCore IDs | Camunas-Soler R229 | Tritschler R229 | 29 / 0 | 3,913 / 4 |
| Matching Alberta IsletCore IDs | Camunas-Soler R237 | Tritschler R237 | 54 / 0 | 5,200 / 19 |
| Matching Alberta IsletCore IDs | Camunas-Soler R239 | Tritschler R239 | 40 / 0 | 4,462 / 82 |
| Exact BioSample ID | TAPIC SAMN11633049 | van Gurp SAMN11633049 | 1,572 / 28 | 7,649 / 1,786 |

Every retained Segerstolpe cell joined to the public donor-bearing SDRF using its well ID. The current EBI SDRF calls these donors T2D1 and T2D2. Wang’s Table 1 distinguishes the donors and the cultured aliquot of HP-15085. Xin’s Table S1 and GEO records identify T2D 1 as 57, male, African American, BMI 24 and HbA1c 7.0%, and T2D 2 as 37, female, white, BMI 39.6 and HbA1c 7.3%. Age, sex, diabetes status and BMI corroborate the Wang correspondence, and HbA1c agrees with Segerstolpe for both. Xin supplies study-local IDs. Conservative training exclusions cover both probable matches. [Original SDRF redistributed by Camunas-Soler](https://github.com/jcamunas/patchseq/blob/61e29abdab6d7a22d4c0a5a6e55c83d3dd0a6663/data/Sandberg_E-MTAB-5061.sdrf.txt) · [Current E-MTAB-5061](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-5061) · [Wang Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5033269/) · [Xin Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S155041311630434X-mmc1.pdf)

Camunas-Soler and Tritschler both use Alberta IsletCore identifiers. The three shared donors contribute 105 of 121 Tritschler PP cells and zero PP in the Camunas-Soler training subset. Their negative training cells can still affect marker selection. Van Gurp donor 1 is TAPIC Islet59. IsletCore IDs and TAPIC’s US donor IDs had no direct matches across those two training studies. Fasolino, Elgamal and Patil reuse HPAP donors. TAPIC explicitly describes its donors as independent of HPAP. The HPAP adult controls and van Gurp’s three donors have distinct ages. [Camunas-Soler](https://doi.org/10.1016/j.cmet.2020.04.005) · [Tritschler](https://doi.org/10.1016/j.molmet.2022.101595) · [TAPIC](https://doi.org/10.1038/s44318-026-00744-w) · [Shared van Gurp BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN11633049)

Some training or sensitivity comparisons retain uncertainty. Xin T2D 3 and Segerstolpe T2D4 share age 55, female sex, BMI about 29.9 and HbA1c 7.4%. Lawlor ACIW009 also shares age, sex, disease and BMI. Xin Non T2D 5 and Segerstolpe H5 both report age 27, male sex and BMI 31.8. These are candidate aliases across historical studies. Baron, Muraro, Grün and Xin have study-local identifiers or incomplete donor crosswalks. A shared demographic characteristic alone cannot establish identity. The Marquina primary donor ages, sexes and BMIs distinguish them from the healthy TAPIC donors. Tosti’s adult donor identifiers and exact ages differ from van Gurp’s three BioSamples. The adult atlas includes Stanford and Munich samples. Different naming systems constrain definitive cross-cohort de-duplication. [Lawlor](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86469) · [Baron](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) · [Muraro](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85241) · [Grün](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81076) · [Tosti HCA source](https://explore.data.humancellatlas.org/projects/b3938158-4e8d-4fdb-9e13-9e94270dde16)

## Reproduction

Run the commands below from this directory. The donor script reads the original cohort directories preserved before exclusions. It generates the per-donor counts and exact ID matches. Xin's probable correspondence is documented above separately from exact identifier matches. The label script reads the original coordinate matrices and accession-specific barcode and gene axes, verifies the source hashes in the converted manifest and writes per-donor hormone counts, medians and an alignment receipt.

```sh
python audit_islet_cohort_donors.py "$RESULTS" "$AUDIT/xin-geo.soft.gz" "$AUDIT/segerstolpe-sdrf-author.txt" "$AUDIT"
python audit_marquina_labels.py "$ROUND3/sources" "$ROUND3/reserved/marquina-lognorm" "$AUDIT" --comparators "$ROUND3/extra-inputs"
```
