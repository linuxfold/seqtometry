# Independent single-cell polarization sources

The Yano comparison uses four primary-cell day-14 samples in GSE266541. The two induced Treg cultures started from sorted naive CD4 cells. The two expanded Treg cultures started from sorted CD25-high, CD127-low blood Treg. The GEO sample titles identify donor numbers 1 and 2 in each arm. Both the input population and culture media differ. These labels establish culture provenance, and a cell inside a labeled culture has no separate functional endpoint measurement. The adapter retains every submitted barcode in these four files, checks the axes, and combines duplicate symbols on the count scale. It omits time-zero and iPSC-derived samples. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266541) · [Yano et al.](https://doi.org/10.1016/j.stem.2024.05.004)

```sh
python scripts/t_cell_signatures/prep_gate_yano.py /path/to/geo-inputs /path/to/yano --fetch
```

The Lobato-Moreno SUM-seq experiment includes all four target cultures, Th0 and IFN-β in three donors. Its Git repository distributes cell metadata and published AUCell ranks for these conditions. Those files contain no gene-by-cell measurements for computing Studio scores. The processed Seurat object referenced in the authors' Figure 4 script is absent from the repository at commit `dc77553fbee359f61713e5b900c1be50f6733576`. The human T cell reads are deposited at the controlled-access EGA. [Figure 4 analysis](https://git.embl.de/grp-zaugg/sum-seq_analysis) · [EGA study](https://ega-archive.org/studies/EGAS50000000818)

Lukyanov et al. published barcode lists for eight CD4 subsets gated in the Stephenson et al. CITE-seq cohort. The adapter joins every published barcode to the reference RNA count assay and cell metadata, then keeps all cells labeled healthy. The original E-MTAB-10026 sample-to-donor table independently confirms health status, absence of a recorded stimulus, and donor identifiers. The 512 eligible cells span 17 individuals. All eight sibling gates are represented. Th1, Th2 and Th17 mean the respective strict source gates. The phenotype labels are predominantly surface-protein measurements. CCR10 came from RNA for the Th17/Th22 split, and the authors chose gate thresholds to concentrate cells in RNA clusters. These are ex vivo subsets with cell-specific labels. Frequencies apply to the published gates. [Gate definitions and limitations](https://doi.org/10.3389/fimmu.2025.1536302) · [Public barcode lists](https://github.com/kriukovav/Thelpers/tree/9322defce181539f65772f356dbe8f0535efcb65/data/gating_V2) · [Count reference](https://figshare.com/articles/dataset/23790393) · [Original sample metadata](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10026)

The source reference is a 10.6 GB Seurat file. The extraction step uses R with SeuratObject and Matrix to read its original RNA assay. The adapter writes the same cells-by-genes sparse count format used by the GEO comparison.

```sh
python scripts/t_cell_signatures/prep_gate_cite.py /path/to/cite-inputs /path/to/healthy-cite --fetch
```
