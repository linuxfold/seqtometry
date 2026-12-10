# Human pancreatic gamma/PP transfer, third round

## Prespecified training experiment

Use independent, author-labelled human islet studies with at least 20 PP cells and 40 other cells. The four original studies (Baron, Muraro, Segerstolpe and Xin), TAPIC and new training studies each contribute one vote. Wang, Tritschler and the new designated confirmation study are external to all fitting, recipe selection and training verification. Prior results on Wang and Tritschler motivated this experiment. The confirmation study tests performance on a new source.

For each training study contrast PP against all remaining cells and separately against each annotated alpha, beta and delta population containing at least five cells. Standardize the smallest mean contrast by the study gene SD plus one quarter of the 90th percentile of positive SDs. Multiply by the square root of PP detection and by (1 + max(0, smallest detection difference))/2. Take the 250 highest positive markers with PP detection ≥10%, excluding mitochondrial and cytosolic ribosomal housekeeping genes. Rank recurrent markers by summed inverse square root of rank (absent markers contribute zero), breaking ties by number of supporting studies then gene symbol. Require support in at least half of training studies, rounded up and at least two. Rank atlas anchors by the same accumulated evidence over all studies, with ties broken the same way. Genes outside the 250 contribute zero.

Test exactly these ten unweighted, positive-marker recipes:

| Family | Composition, in order |
|---|---|
| specific16, specific32 | First 16 or 32 recurrent markers |
| anchor8plus12, anchor12plus16, anchor16plus16 | First 8, 12 or 16 ranked atlas markers, followed by the first 12, 16 or 16 recurrent non-atlas markers |
| atlasplus6, atlasplus12, atlasplus24 | All published atlas genes, followed by 6, 12 or 24 recurrent non-atlas markers |
| recurrent16plus8, recurrent24plus8 | First 16 or 24 recurrent markers, followed by the first 8 ranked atlas genes outside this list |

Evaluate natural-prevalence barcode-hash samples of at most 2,048 cells, increasing the cap to 4,096 then 8,192 if necessary to obtain ten PP cells. Use all cells if fewer exist. Re-score in both the full sample and its annotated alpha/beta/delta/PP subset. A single-context study uses its full sample if these coincide. Require at least ten positives and ten negatives per evaluation context. Training marker discovery uses the full study.

For every left-out study, compute candidate AP and the two baseline APs in each context. The atlas is fixed. Refit the historic four-study consensus using only available original studies whenever training folds are withheld. For each recipe use each study's *worse* context difference from its better comparator. Order recipes by higher lower quartile of those differences (linear interpolation), higher mean difference, higher median full-sample AP, smaller median realized marker count, then family name. Recipes need at least five genes in each fold. Apply the same selection in an inner leave-one-study-out loop for every outer test study. Inner recipes and baseline reconstruction exclude both the outer and inner test studies.

Freeze exactly one winner and its markers using training studies only. Both nested-selection and selected-recipe left-study-out full-sample results must satisfy the existing transfer criteria: median AP ≥0.65, median gain over the atlas ≥0.02, at least 60% of studies match or beat the atlas, worst loss ≤0.10, every study beats prevalence by ≥0.10. Verify native scaled scores for the selected recipes and both comparators against released R in every training fold and context.

## External decision

Score all cells on both Wang and Tritschler, and on a new independent confirmation study. Use the unchanged published R scoring method and require identical scaled and raw native output on all three. For Wang, require AP ≥0.65, ≥shipped +0.02 and ≥atlas −0.005. For Tritschler and the new confirmation study, require AP ≥0.65 and ≥max(atlas, shipped) −0.02. Also require confirmation AP ≥prevalence +0.10. Promotion requires all training and external conditions. Preserve the existing default if any condition fails.
