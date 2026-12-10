# Independent human pancreas inputs

Run the converter in this directory with the benchmark Python environment. The van Gurp converter also uses base R to read the authors’ serialized annotation table. Each output directory contains the sparse cell-by-gene integer count matrix, its two labeled axes, donor IDs and a manifest with SHA256 hashes for all source and output data files.

```sh
python prepare_gamma_cohorts.py "$SOURCES" camunas-soler "$TRAINING/camunas-soler" --fetch
python prepare_gamma_cohorts.py "$SOURCES" hpap-fasolino "$TRAINING/hpap-fasolino" --fetch
python prepare_gamma_cohorts.py "$SOURCES" tosti-adult "$EXTERNAL/tosti-adult" --fetch
python prepare_gamma_cohorts.py "$SOURCES" van-gurp-enriched "$EXTERNAL/van-gurp-enriched" --fetch
```

| Cohort | Assignment | Eligible cells | PP cells | Donors with PP / eligible donors |
|---|---|---:|---:|---:|
| Camunas-Soler | Training | 2,455 | 48 | 9 / 21 |
| HPAP Fasolino | Training | 13,960 | 93 | 6 / 6 |
| Tosti adult | External confirmation | 79,367 | 75 | 3 / 5 |
| van Gurp enriched | Secondary external evaluation | 15,082 | 4,082 | 3 / 3 |

**Camunas-Soler.** The GEO matrix contains FACS and patch-seq samples from the same study. Join its plate/well IDs to the authors’ two published cell-typing tables and donor metadata. Include fresh and cryopreserved healthy donors with resolved cell types. Count the published `alpha_mt` subset as alpha. Exclude failed wells and unresolved `endocrine` and `other` calls. Only the study’s own samples enter training. [GEO counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124742) · [Author annotations](https://github.com/jcamunas/patchseq/tree/61e29abdab6d7a22d4c0a5a6e55c83d3dd0a6663/analysis)

**HPAP Fasolino.** Include primary cells from adult donors annotated as both normal and control. Use the authors’ `pp` and `epsilon` assignments, which distinguish these populations within the released dataset. [Author collection](https://cellxgene.cziscience.com/collections/51544e44-293b-4c2b-8c26-560678423380)

**Tosti.** Use the authors’ adult pancreas single-nucleus count matrix and assigned clusters. Include every cell from the five donors aged 30–77. One donor in that release was 1.5 years old and is excluded. The HCA metadata identifies the two Stanford donors as normal organ donors. It records pancreatic neoplasms in the three living Munich surgical donors, who account for 65 of the 75 PP nuclei. The workbook calls the 53-year-old Stanford donor AFHE365 and the Cell Browser calls her AFES365. The three PP-positive donors contribute 10, 63 and 2 nuclei. This whole-pancreas sample retains the natural abundance of endocrine and exocrine cells in the release. [Author atlas](https://singlecell.charite.de/pancreas/) · [HCA record](https://explore.data.humancellatlas.org/projects/b3938158-4e8d-4fdb-9e13-9e94270dde16)

**van Gurp.** The prospective GEO study contains gamma/epsilon-enriched and delta-enriched 10x libraries from three non-diabetic donors. Extract the authors’ `vangurp` label table. For all 15,487 source columns, check both the library-qualified barcode and the authors’ original matrix column number. Retain the five single endocrine types and the non-endocrine background. Exclude 405 mixed calls. Donors SAMN11633049, SAMN11963659 and SAMN12227196 contribute 1,786, 2,096 and 200 PP cells respectively. Precision reflects the FACS enrichment in this study. [Prospective GEO cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150724) · [Author annotation release](https://gitlab.com/hirn-apps/scpancmeta/-/tree/e164a140593b1d7dc54b6effda1e827d7f53d0d2)
