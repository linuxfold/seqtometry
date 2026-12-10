# Seqtometry Studio

Run `cargo run --release -p seqtometry-studio` or open the macOS app built by `scripts/package_seqtometry_macos.sh`.

Use **Help → Agent access…** to copy the local executable path, an MCP client configuration, or a scoring request for the current saved population. The same analysis functions power the desktop UI and the versioned JSON workflow API. [Agent interface guide](AGENT_API.md)

## Expression matrices

- Open a cell-by-gene CSV or TSV with cell IDs in the first column and gene symbols in the header. IDs are preserved as text, including leading zeros. Duplicate gene symbols represent distinct input features, as in the R scorer.
- For 10x data, choose the folder containing `matrix.mtx`, `barcodes.tsv` and either `features.tsv` or `genes.tsv`. Gzipped files are supported. For multimodal matrices, Studio selects the Gene Expression features.
- Choose **Open as supplied** for an already-prepared 10x matrix. CSV and TSV imports always score the supplied values. Each population supplies the reference for its own gene means, standard deviations, ranks and final score scaling.
- A `.seqstudio` project embeds the analyzed expression matrix, cell IDs, gene sets, gate geometry and membership, and population-specific axes. A prepared project also includes the original per-barcode QC measurements, cutoffs and pipeline settings. It can be reopened without the 10x files.

## Prepare raw 10x counts

Choose **File → Open 10x folder…**, select the directory containing the Matrix Market files, then choose **Prepare counts**. The published PBMC example starts with raw RNA counts for Cell Ranger–called barcodes. Droplet calling precedes this workflow.

1. **QC** checks low total counts, low detected genes and high mitochondrial percentage using three median absolute deviations. It fits the first two cutoffs on log₂ measurements and mitochondrial percentage on its original scale. Empty barcodes are excluded before fitting thresholds. Studio looks for human `MT-` genes and uses `mt-` if the input supplies mouse symbols. **QC report…** shows counts and cutoffs, and exports all input barcodes with flags and effective size factors.
2. **Normalization** computes library size factors on retained cells, recenters them to mean one and applies log₂(1 + count / size factor) to the RNA matrix. QC and count normalization expect nonnegative integer counts.
3. **MAGIC** uses Seqtometry’s gene-space diffusion with scaled PCA, an adaptive nearest-neighbor graph and automatic diffusion time. The macOS bundle includes the R interpreter and numerical packages needed for this step. The Rust app runs it in a background worker and records the seed, graph parameters and diffusion time. For small matrices Studio lowers the component and neighbor counts to the dimensions available. With fewer than three retained cells or variable genes, turn off MAGIC.

Select **Run the PBMC vignette** in the import dialog to apply all three steps, plot the published T-cell and B-cell signatures, and save the population satisfying **T < 0.5 and B < 0.5**. Opening that population in the tree shows monocyte versus NK-cell scores recalculated among its own cells. The vignette defines no numerical split between monocytes and NK cells. The default seed is 1 for repeatability.

## Sample workspace

Use **File → Open samples…** or **Add sample…** in the workspace to select multiple expression matrices or Studio projects. Dropping files into the window also adds samples. Each sample retains its own populations, signatures, active axes and edits while you switch. **Save sample** writes the active sample to a self-contained `.seqstudio` file. **Save all changed samples** saves each changed sample to its own project. Reopen several files together to restore the sample tree.

Click a sample name to show all its cells, or a gate name to score that population. The disclosure arrows collapse branches without changing the selection. The tree shows the cell count and percentage of the immediate parent. Use **View** to hide or restore either sidebar.

In **2D**, click the vertical Y selector beside the ticks or the horizontal X selector below the graph. The signature picker opens next to the selected axis. The same controls are also available above the graph. Search by signature name, source or gene. **Swap** exchanges the axes. Choosing **Cell count** for Y displays a histogram. Draw a rectangle, ellipse or polygon on a two-axis graph, drag an **X range** on either plot type, or use **Below both** to select cells below both score thresholds. Name and save the result to add it under the selected population. Selecting that gate before drawing another creates a nested gate. The **Population** menu lets you rename the selected gate or delete its branch. The confirmation shows how many descendants will be removed.

### Draw a 3D gate

1. Select a sample or parent gate in the tree. Choose **3D** beside the population name and set **X**, **Y** and **Z** to the three signatures you want to compare.
2. Choose **Orbit** and drag to find a useful view. Scroll or pinch to zoom. Choose **Rectangle** and drag opposite corners, or choose **Polygon** and click its vertices. Click the starting point or press Enter to close the polygon. Escape cancels a drawing.
3. A gate extends through the cloud by default. To restrict it to a slice, turn on **Limit depth** before drawing. Adjust **Far** and **Near** along the viewing direction. The plotted cells update to show the slice.
4. Name the gate and choose **Save gate**. It appears under its parent with a count and percentage. Its outline rotates with the cloud. Select the gate to analyze its cells or draw a child gate. Saving the project preserves the gate geometry and member IDs.

The preview draws up to 12,000 cells. Studio evaluates a gate against **every cell in its parent** with finite scores on all three axes. **Population → Export cells…** exports the selected population. **View → Export plot…** saves the current projection. Switching between **2D** and **3D** animates the same cells between views and preserves each view’s signature choices.

## Signature workflow

1. Inspect **Signatures**. Studio groups a deterministic sample of up to 512 cells by their expression. It prioritizes signatures whose markers are enriched in one of those groups and discounts suggestions with overlapping genes or similar enrichment patterns. Click a suggestion to inspect the supporting markers. New datasets open with the top signature and a second signature weighted toward different variable markers. A single supported signature opens as a histogram. Use **Suggest axes** inside a gate to repeat the selection, or choose X and Y yourself. For the vignette's T/B plot, choose **PBMC · T cell** for X and **PBMC · B cell** for Y above the graph. The initial species filter uses the capitalization of reference gene symbols and can be changed. Scores use exact gene symbols.
2. Choose a rectangle, ellipse or polygon on a biaxial plot, or drag an interval on a histogram. Save the population and open it in the tree to rescore its cells. A saved gate retains the original cells selected in its parent's score space.
3. **Derive signature** compares the selected gate with the remaining cells of its immediate parent. If the parent has multiple gates, use **Compare with** to select a sibling. Shared cells count toward the target only. Expand **Marker evidence** to inspect each group's nonzero expression fraction, the mean difference, and the ranking effect. Studio ranks the positive mean difference divided by the standard deviation across both groups, weighted by the square root of detection in the target. The initial list contains up to 30 genes detected in at least 10% of target cells. Edit the list, name it, and save it. The signature records the comparison and cell counts. Evaluate its ability to identify the same population on independent cells.
4. Export the selected cells and axis scores as CSV, the displayed figure as PNG, or a reusable signature as GMT. Import custom GMT libraries or a TSV with `name` and comma-separated `value` columns. The cell tree and the saved signatures travel with the project.

To compare a promoted signature against its original atlas markers, select it in the library and click **Use original PanglaoDB reference**. The library selects the separate comparison signature. Use it for either plot axis, or save the project to retain both definitions.

## Scoring and verification

Studio follows Seqtometry 1.2.0, source commit `34e40dea9d32e368031e7d9961ce49696874dbbe`. It computes gene means and standard deviations separately for dense and sparse inputs, then applies the reference weighted rank walk. [Bioconductor Seqtometry](https://bioconductor.org/packages/Seqtometry/)

Tied genes can change a score or move a cell across a gate cutoff. The reference Windows binary for Bioconductor 3.24 preserves input gene order on ties. The macOS R 4.4.1 reference with RcppArmadillo 14.0.2.1 and the Ubuntu 24.04 reference with RcppArmadillo 0.12.8.1.0 use their C++ library’s sorting order. Studio follows the corresponding reference for each platform. To reproduce an analysis involving ties, record the operating system and Studio revision alongside the matrix and gene sets.

The score can be negative before scaling. A constant score range gives `NaN` after min–max scaling. Without scaling, an unmatched gene set scores −1 and a set containing all variable genes scores +1.

Cells are ranked in parallel. Studio reuses ranks across signatures within a population and keeps the previous population available for navigation. Each population's rank cache has a 128 MiB budget. Above the budget Studio computes ranks per cell for a batch of requested signatures. Raw counts and normalization use sparse expression. MAGIC diffuses blocks of genes and produces dense expression. Opening a dataset, preprocessing and scoring axes run off the interface thread.

```sh
cargo test --release -p seqtometry-studio
seqtometry-studio --score matrix.csv gene-sets.gmt scaled.csv
seqtometry-studio --score path/to/10x gene-sets.gmt raw.csv --raw
Rscript scripts/check_seqtometry_reference.R target/release/seqtometry-studio
```

The verification script accepts an optional released Seqtometry source directory and a PBMC3k 10x directory. It executes the released R score function and Rcpp kernel, compares numeric values and undefined entries, and exercises population rescoring. Dense CSV should be compared with an R numeric matrix and 10x input with an R `dgCMatrix`. Last-bit differences in these representations can affect the ordering of tied genes. Recheck parity when changing the C++ toolchain or target platform.

### Reproduce the PBMC comparison

```sh
seqtometry-studio --pbmc-vignette path/to/hg19 studio-results --seed 1
Rscript scripts/reference_seqtometry_pbmc.R path/to/hg19 r-results path/to/Seqtometry-release 1
python3 scripts/compare_seqtometry_pbmc.py r-results studio-results --score-atol 0 --qc-atol 0 --report comparison.json
Rscript scripts/plot_seqtometry_pbmc.R path/to/Seqtometry-release r-results studio-results comparison.png
```

The Studio command writes a reopenable project, per-barcode QC, all-cell T/B scores and gated NK/monocyte scores into a new directory. The independent R runner loads the released Seqtometry functions and kernel and calls scuttle for QC and normalization. The comparator checks barcode identity and order, strict gate membership, numeric scores and QC fields. The plotting script applies the published contour settings to both sets of exported values. For a general run without PBMC gates, use `seqtometry-studio --preprocess path/to/10x analysis.seqstudio`. The `--help` command lists optional stages.

On the PBMC3k hg19 archive (MD5 `f76d73bf7a582aaf32b798bcae9574d3`), the packaged macOS app and the independent reference using Seqtometry 1.2.0, R 4.4.1 and scuttle 1.16.0 retained the same 2,526 of 2,700 barcodes. With seed 1, all 41,817,930 imputed values matched across 16,555 genes after seven diffusion steps. All 5,052 T/B scores, the 824 gated barcodes in their original order, and all 1,648 within-gate monocyte/NK scores were identical. This comparison used zero numeric tolerance.

The macOS packaging script requires a CRAN R framework with Matrix, MatrixGenerics, sparseMatrixStats, RSpectra and RcppHNSW on its library path. It copies their runtime dependencies and licenses into the app and verifies that the shipped interpreter can run offline. Source builds use local R for MAGIC.

## Included gene sets

The human T-cell bank has 32 programs for sorted helper phenotypes, cytokine polarization, TCR/CD28 activation, memory differentiation and tissue T-cell states. Search by phenotype (for example `Th17`), source, or gene. Choose a T-cell gate first when interpreting a within-T-cell program. The source identifies the starting population and assay. Where an external study measured a matching target, the signature detail and agent API include its average precision and sample counts. [T-cell bank and validation](../../scripts/t_cell_signatures/README.md)

New analyses use 36 cross-study defaults, 22 human and 14 mouse. The expanded benchmark includes 606,954 profiles across 31 studies. Human beta cells, plasma cells and six retinal cell types qualified as new defaults. Studio shows the source studies and held-out average precision for each definition. Earlier projects retain their gene lists and gates. [Study results and reproduction](../../scripts/signature_consensus/EXTENSION.md)

The separate trachea benchmark compares all mouse catalog scores with R and tests how well discovery gates transfer to a held-out mouse pool. [Results and reproduction commands](../../scripts/tissue_validation/README.md)

- Four human PBMC signatures come from the [Seqtometry vignette](https://bioconductor.org/packages/Seqtometry/).
- The [PanglaoDB marker compendium](https://doi.org/10.1093/database/baz046) supplies 356 human and mouse sets covering 178 named cell types in 30 tissue or organ categories. They are grouped by the published species, cell type and organ, using the distinct official markers for that group. The March 27, 2020 release was obtained from the [MACA data mirror](https://github.com/ImXman/MACA/blob/master/MarkerDatabase/PanglaoDB_markers_27_Mar_2020.tsv). Source TSV SHA-256 is `a8246bd9036dd0aa169b0d0ab45b0b9129890232f0e50055c38abee6c735e0b9`. For mouse sets the catalog resolves an unambiguous input symbol's capitalization before passing the explicit set to the scorer. Exported GMT files preserve those resolved symbols.
