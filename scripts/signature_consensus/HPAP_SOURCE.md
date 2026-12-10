# HPAP adult control islets

The training reference uses the original cellular annotations from Fasolino et al. The CELLxGENE release contains 65,266 cells. Restricting to primary samples aged 18 or older with both `disease=normal` and author `disease_state=Control` yields 13,960 cells. The author distinguishes 93 `pp` and 39 `epsilon` cells. All eligible lineages and ambiguous backgrounds remain in the matrix. The converter reads integer counts from `/raw/X` and sums the eight repeated gene symbols, retaining 25,621 unique symbols. [Fasolino study](https://doi.org/10.1038/s42255-022-00531-x) · [CELLxGENE release](https://cellxgene.cziscience.com/collections/51544e44-293b-4c2b-8c26-560678423380)

| Donor | Age, years | Cells | PP |
|---|---:|---:|---:|
| HPAP022 | 39 | 3,593 | 17 |
| HPAP026 | 24 | 557 | 20 |
| HPAP035 | 35 | 2,032 | 19 |
| HPAP036 | 23 | 1,893 | 8 |
| HPAP037 | 35 | 3,750 | 11 |
| HPAP040 | 35 | 2,135 | 18 |

All six donor IDs also appear among the nondiabetic controls in the 2026 HPAP reanalysis. Patil's expanded release includes Fasolino's original cohort. Elgamal reprocessed these same six donor IDs and its annotation workflow groups gamma and epsilon together. These releases contribute one study to the analysis. TAPIC explicitly reports independence from HPAP. Wang's data were public by July 2016, before HPAP began receiving donors in September 2016. Remaining cross-study comparisons rely on provenance and published donor IDs. [Control donor inventory](https://doi.org/10.1038/s41418-026-01669-x) · [Patil](https://doi.org/10.1038/s42255-023-00806-x) · [Elgamal annotation code](https://github.com/Gaulton-Lab/HPAP-scRNA-seq/blob/main/HPAP-Post-Processing.R) · [TAPIC](https://doi.org/10.1038/s44318-026-00744-w) · [Wang GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83139) · [HPAP timeline](https://hpap.pmacs.upenn.edu/assets/news/HPAP%20Data%20Repository%20Poster%202018.pdf)

```sh
python3 prepare_gamma_cohorts.py "$SOURCES" hpap-fasolino "$TRAINING/pancreas-hpap-fasolino" --fetch
```
