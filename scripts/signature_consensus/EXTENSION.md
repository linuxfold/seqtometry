# Extending the reference catalogue

Studio ships **36 cross-study defaults**, including new human beta cells, plasma cells, rod and cone photoreceptors, Müller cells, and retinal amacrine, bipolar and horizontal cells. The bank contains 22 human and 14 mouse definitions. The [study-held-out decisions](extension-candidates.tsv) cover all 120 observed species and cell-type combinations. The promotion column in that table records the expanded refit. The shipped bank also retains the original 28 definitions.

On the fifth retinal study, AP for the six new retinal signatures ranged from 0.909 to 0.988. The previous broad photoreceptor axis had AP of 0.581 for rods and 0.029 for cones. The subtype defaults reached 0.931 and 0.985, respectively. Expected cell types in the first ten label-free suggestions rose from one of nine to five of nine. The human beta candidate increased AP from 0.990 to 0.993 on Wang and from 0.959 to 0.988 on Tritschler. [Retina benchmark](RETINA_STUDIES.md) · [Beta-cell benchmark](BETA_TRANSFER.md)

The experimental gamma/PP candidate improved on the current default in both external studies. Its Wang AP of 0.859 fell below the prespecified minimum of 0.890. Selecting the original PanglaoDB reference in Studio reproduces Wang AP of 0.895. On Tritschler its AP was 0.628, compared with 0.754 for the current default and 0.770 for the experimental candidate. [Gamma/PP transfer and decision](ISLET_TRANSFER.md)

## Release rules

Start from the definitions shipped at `aa600aa`. Apply the existing study-level discovery and leave-one-publication-out criteria to the pooled reference collection. Add passing cell types that lacked a validated definition. Preserve existing definitions and indices, with the human gamma/PP exception evaluated under its separately frozen protocol. Append new cell types after existing additions to preserve numeric IDs.

The human gamma/PP comparison uses the Wang islet cohort as the known regression test and Tritschler islets as independent confirmation. The training and release criteria were fixed before either external score was read. The mouse data published alongside Tritschler are a reanalysis of the original Sachs study and count once, for mouse only.

Use a fifth independent human retina study (Wang 2022, GSE196235) for external confirmation. On the first 8,192 barcodes by SHA-256, keep a new retina-specific default with at least 20 annotated positives and 40 negatives only if its average precision is at least 0.65, exceeds prevalence by at least 0.10, and loses at most 0.10 relative to the prior exact-type definition. If too few positives are observed, report the external result as inconclusive and rely on the qualifying study-held-out evidence. Record failed candidates. Genes and thresholds are frozen through external testing. Human islet Wang and human retina Wang are different studies and both are excluded from training.

The new human beta-cell definition was checked separately on all 457 Wang islet cells and a barcode-selected sample of 2,048 Tritschler cells. It must clear the same thresholds on both external datasets before release. The candidate, comparator and ordered barcodes were frozen before reading external beta scores. [Beta-cell confirmation](BETA_TRANSFER.md)

## Cohort provenance

The expanded reference includes MacParland donor liver profiles in their published log2CPM, and raw 10x liver RNA from Tabula Sapiens and Guilliams. The Tabula Sapiens tissue-specific archive is a copy of that atlas’s liver cells. It contributes one study vote. Guilliams cells were restricted to donors designated lean, tissue annotated normal and the scRNA-seq assay. Several donors had reported comorbidities. The converter checks the Guilliams annotations and donor IDs against the authors’ independently distributed table. [MacParland](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115469) · [Tabula Sapiens](https://doi.org/10.1126/science.abl4896) · [Guilliams](https://doi.org/10.1016/j.cell.2021.12.018)

Human retinal studies and their original cell annotations are listed in the [retina source guide](RETINA_STUDIES.md).

## Study-held-out results

The ten additional training matrices contribute 296,730 cells. The combined collection contains 606,954 cells from 31 publications or distinct reference studies, including 498,462 human and 108,492 mouse profiles. Across the 41 matrices, 74 species-specific cell types had sufficient data for held-out testing. All 1,107,292 candidate and comparison scores matched released R at zero tolerance. An external study contributes no marker or threshold to that test’s candidate.

Eight previously unvalidated human types qualified in the study-held-out benchmark. The beta-cell candidate had median held-out average precision (AP) of 0.981 versus 0.957 for the previous atlas across eight studies. Plasma cells reached 0.945 versus 0.921 across three studies. Hepatocyte and cholangiocyte candidates had median AP near 0.99 and 0.98, respectively. Both fell short of the required improvement over their original definitions. Sampled hepatic stellate cells had sufficient positives for only one transfer test.

The catalogue preserves published definitions when evaluating potential additions. Four newly refitted human candidates for previously promoted classes failed the expanded criteria. They cover dendritic cells, fibroblasts, natural killer T cells and pancreatic stellate cells. The embedded metrics on their retained gene lists describe the earlier study bank. The expanded fold metrics describe the refits.

## Reproducing the expansion

Use the versioned source converters and a dedicated output directory for each run. To prepare the three liver datasets from their pinned public archives.

```sh
for cohort in macparland tabula guilliams; do
  python3 scripts/signature_consensus/prepare_liver.py "$cohort" source-cache/liver new-inputs
done
```

Place the 31 original inputs and 10 added training inputs under one directory (symlinks are supported). Keep the Wang islet, Tritschler human islet and Wang retina external matrices outside it. From the repository root, use a release build of Studio and a checkout of Bioconductor Seqtometry 1.2.0 at `34e40dea9d32e368031e7d9961ce49696874dbbe`.

```sh
git show aa600aa:crates/seqtometry-studio/assets/consensus.tsv > previous-defaults.tsv
python3 scripts/signature_consensus/build.py training-inputs combined-release "$STUDIO" --r-source "$RELEASE" --jobs 4
python3 scripts/signature_consensus/assemble_extension.py previous-defaults.tsv combined-release preview-defaults.tsv --preview
```

Build a Studio executable with the preview TSV as its consensus asset. Use the [retina procedure](RETINA_STUDIES.md) and [beta procedure](BETA_TRANSFER.md) with the previous and preview executables. For gamma/PP, follow the five-study nested validation and the [separately frozen external test](ISLET_TRANSFER.md). To assemble the accepted catalogue after the two external confirmations.

```sh
python3 scripts/signature_consensus/assemble_extension.py previous-defaults.tsv combined-release final-defaults.tsv --retina-performance retina-confirmation/performance.tsv --beta-confirmation beta-confirmation/summary.json
```
