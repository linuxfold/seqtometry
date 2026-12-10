# Cross-study signature defaults

Studio derives a candidate gene set separately for each human or mouse cell type. A candidate becomes a shipped default only after leave-one-study-out scoring meets the criteria below. The four human PBMC vignette signatures stay fixed. Saved projects retain their original ordered gene lists and gates.

The catalogue now ships **36 cross-study defaults**, including eight new human definitions. The expanded benchmark covers **606,954 profiles in 41 datasets from 31 studies**. Ten new training datasets cover human retina, human liver, human islets and mouse islets. Human retina and islet reference studies were reserved for external checks. [Catalogue extension and reproduction](EXTENSION.md) · [Gamma/PP comparison](ISLET_TRANSFER.md)

## Original reference collection

The original reference collection included 310,224 annotated profiles from 31 study or tissue matrices. The 15 human sources cover pancreas, lung and immune samples. The 16 mouse matrices come from seven studies spanning lung, pancreas, trachea, brain, kidney, liver, bladder, spleen, bone marrow and peripheral blood. Baron contributed both species, giving 21 distinct source studies. Human and mouse are trained separately. Different tissues, donors, and protocols from one publication receive one study vote. The two additional adult mouse kidney cohorts came from distinct publications from the same research group.

- Human pancreas and immune studies use full published, unintegrated expression on the shared gene-symbol panel. The converter documents input scale for each study and preserves its original cell labels. [scIB reference datasets](https://doi.org/10.6084/m9.figshare.12420968.v8)
- The four human lung references use original author labels. The healthy core of the Human Lung Cell Atlas supplies raw counts for Travaglini, Reyfman and Morse. The Vieira Braga dataset uses its published expression. The overlapping Meyer/Vieira Braga cohorts were excluded from the core extraction. [Human Lung Cell Atlas](https://doi.org/10.1038/s41591-023-02327-2)
- Mouse sources use original counts and published cell labels. The Tabula Muris Senis contribution contains only trachea and pancreas discovery donors. [Mouse study accessions, exclusions and conversion commands](MOUSE_STUDIES.md)
- Wang human islets are reserved for external evaluation. They contribute no markers, thresholds or promotion decisions. [Wang et al.](https://doi.org/10.2337/db16-0405)

Every input directory contains a cells-by-genes CSR matrix, native symbols, cell IDs and both harmonized and source annotations. Its manifest records provenance. Unresolved author labels remain in the comparison population as `OTHER`.

## Derivation and validation

1. Use the published log expression where supplied. Normalize raw counts to 10,000 per cell and take the natural logarithm of one plus expression. Each dataset supplies its own background. Only cell types with at least 20 positives and 40 other cells contribute a marker list.
2. Rank positive marker effects using the expression difference from the rest of the dataset, stabilized by gene dispersion and weighted by within-type detection. Downweight genes also highly expressed by another annotated group. Exclude mitochondrial and cytosolic ribosomal housekeeping genes and require detection in at least 10% of target cells. Retain up to 150 genes per cell type and dataset.
3. Average inverse-square-root marker ranks within each study. Across training studies, keep genes appearing in at least 60% and at least two studies when two or more are available. Select the top 30. A reciprocal two-study test derives each held-out candidate from the single remaining study. The published final set still requires marker recurrence.
4. For each held-out study remove every one of its datasets before deriving its candidate. Score it and the original PanglaoDB set on up to 2,048 barcodes per held-out dataset, sampled by a deterministic hash independent of the labels. Compute average precision against the author annotations at natural prevalence. Average results from multiple datasets within a held-out study. An undefined or unavailable score receives prevalence AP. The comparator for a new cell type without a PanglaoDB definition is also prevalence.
5. Require at least five recurrent genes and two evaluable held-out studies. Median candidate AP must reach 0.65, median paired AP improvement must reach 0.02, and at least 60% of studies must match or improve. Each study must beat its own prevalence by at least 0.10 and lose no more than 0.10 AP relative to the comparator. An eligible held-out fold with too few training markers blocks promotion.
6. Refit passing definitions using all eligible source studies. The held-out measurements describe the derivation procedure. The Wang evaluation tests the final human defaults after selection. Reference tables record original expression values in a binary sparse R matrix so decimal parsing cannot perturb tied gene ranks. Seqtometry Studio reads the same values through its normal 10x Matrix Market entry point.

## Original 28 defaults

Of 104 observed species-specific cell types, 97 had enough cells for a marker list, 63 had evidence from multiple studies, and 61 qualified for held-out scoring. The release promotes **28 defaults**, 14 human and 14 mouse. Twenty-six replace the corresponding PanglaoDB definitions in new projects. Mouse type A and type B intercalated cells are new entries. Candidate and comparator scores agreed with released R on all 849,244 comparisons across the 31 validation datasets.

Human dendritic-cell median held-out AP was 0.744 versus 0.133 with PanglaoDB across seven studies. Human monocyte AP was 0.912 versus 0.805 across eight. Mouse loop of Henle cell AP was 0.809 versus 0.338 across three. The two new kidney signatures transferred between two independently collected cohorts from the same laboratory. The completed bank contains the measured study counts and precision values per signature. The acceptance test uses the median of paired improvements, which can differ from subtracting the two reported medians.

In the untouched human islet study, the packaged app and released R agreed on all 10,968 raw and scaled values. Ductal-cell AP increased from 0.967 to 0.981 among 96 positives. Delta-cell AP increased from 0.577 to 0.953 among nine, and gamma/PP-cell AP decreased from 0.895 to 0.819 among 18. The same four named cell types appeared in each library’s blind top ten. Alpha, beta and acinar retained their existing definitions. [Wang results for all six cell types](wang-results.tsv) · [Promotion decisions for all catalogue and observed types](validation-decisions.tsv)

## Reproduce

Use Python 3.11 or later with NumPy, SciPy, pandas, h5py and scikit-learn. The reference requires R and the packages in `../tissue_validation/reference_tissue_scores.R`. Define `STUDIO` as the path to the compiled Studio launcher, `RELEASE` as the released Bioconductor Seqtometry 1.2.0 source tree, and choose new output directories. The human lung converter provides its source URLs and checksums. Run the mouse extraction commands in the linked study guide.

```sh
python3 prepare_scib_inputs.py pancreas inputs
python3 prepare_scib_inputs.py immune inputs
python3 prepare_lung.py scib lung.h5ad inputs
python3 prepare_lung.py hlca hlca.h5ad inputs
python3 build.py inputs release "$STUDIO" --r-source "$RELEASE" --jobs 4
python3 prepare_wang_external.py source-cache external/pancreas-wang
python3 audit_external.py "$STUDIO" external/pancreas-wang external-validation --r-source "$RELEASE" --bank release/consensus.tsv
Rscript plot_transfer.R release
```

The build writes the promoted definitions to `consensus.tsv`, decisions for the whole catalogue to `decisions.tsv`, and per-fold measurements to `heldout-performance.tsv`. The `markers` directory contains each dataset's ranked lists. The `folds` directory contains the gene lists actually used on each held-out study and its Studio and R scores. To ship newly evaluated defaults, copy the resulting `consensus.tsv` to `crates/seqtometry-studio/assets/` and rebuild Studio. The app returns the study counts and performance measurements alongside the promoted definitions.
