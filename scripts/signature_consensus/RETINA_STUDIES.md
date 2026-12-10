# Independent adult human retinal references

The four training studies come from different publications and investigative groups. Each contributes one marker vote and is held out as an entire study during cross-validation. The fifth study is reserved for a final test. Only primary human cells annotated as normal enter either collection. Each converted matrix contains original integer gene counts, the cell identifiers and donor labels from the deposited expression matrix, the supplied author cluster or class, and its corresponding ontology label.

| Study | Reference tissue and assay | Sampling decision |
|---|---|---|
| [Menon et al., 2019](https://doi.org/10.1038/s41467-019-12780-8) | Adult neural retina, macula and periphery | 20,091 cells from the three normal donors in the published H5AD. Broad macroglia remain in the background. |
| [Cowan et al., 2020](https://doi.org/10.1016/j.cell.2020.08.013) | Adult human fovea | All 19,768 primary cells from three donors in the fovea dataset. |
| [Lukowski et al., 2019](https://doi.org/10.15252/embj.2018100811) | Adult retina | The two donors annotated as normal contribute 17,884 cells. The cataract donor was excluded. |
| [Orozco et al., 2020](https://doi.org/10.1016/j.celrep.2019.12.082) | Adult retina, single-nucleus RNA | All 100,055 nuclei from the four normal donors represented in the released annotated matrix. Both the original numeric cluster and its mapped class are retained. |
| [Wang et al., 2022](https://doi.org/10.1016/j.xgen.2022.100164) | Adult retina, gene-expression component of a single-nucleus multiome | Reserved external validation cohort of 51,645 nuclei from four donors (GSE196235). This retinal study is independent of the Wang human **islet** dataset (GSE83139). |

The converter uses raw counts from the H5AD `raw/X` slot or, for Menon, the raw count-only `X` matrix. It verifies whole-number counts, collapses features with duplicate symbols by summing their counts, and saves a checksum for the original H5AD and each converted file. Published fine-grained bipolar types map to one retinal bipolar class; rod and cone photoreceptors remain distinguishable. Unclassified cells remain in the denominator. An author assignment of broad macroglia alone does not establish Müller-cell identity.

## Results on the held-out multiome study

All six proposed retinal defaults passed on the 8,192 sampled nuclei. For five new subtypes the previous exact-type comparator is cell prevalence. Müller cells had an existing PanglaoDB definition. The released R scorer and the Studio candidate agreed on all 229,376 raw and scaled score values across 14 axes, with identical barcodes and order.

| Cell type | Positive nuclei | Previous exact-type AP or prevalence | Candidate AP |
|---|---:|---:|---:|
| Cone photoreceptors | 329 | 0.040 | 0.985 |
| Müller cells | 569 | 0.929 | 0.967 |
| Retinal amacrine cells | 444 | 0.054 | 0.909 |
| Retinal bipolar cells | 1432 | 0.175 | 0.950 |
| Retinal horizontal cells | 160 | 0.020 | 0.988 |
| Rod photoreceptors | 5095 | 0.622 | 0.931 |

The previous broad photoreceptor signature scored 0.581 AP for rods and 0.029 for cones. Five of nine observed class names appeared in the first ten suggestions with the updated library, compared with one using the previous library. The unchanged retinal ganglion signature scored 0.922 AP. Existing astrocyte and microglial signatures scored 0.097 and 0.627, respectively.

## Reproduce

Use the Python environment described in the [consensus guide](README.md). The converter downloads the checksummed public H5AD if the local cache is empty. Supply separate input directories for training and external evaluation.

```sh
for study in cowan lukowski menon orozco; do
    python3 prepare_retina.py "$study" "$cache" "$inputs"
done
python3 prepare_retina.py wang-2022 "$cache" "$external"
python3 audit_retina_sources.py "$inputs" "$external/retina-wang-2022" "$cache" retina-provenance.json
```

The source audit compares 97 deterministic expression rows and donor IDs per converted cohort with the source H5AD. It also screens all pairs of cohorts for identical raw count profiles over their common genes, using cells with at least 100 detected common genes. Donor identifiers are study-local. A donor’s biological identity cannot be reconstructed from these identifiers across repositories.

When the final defaults have been frozen and packaged, run the signed app on the external cohort. Supply the previous release's consensus TSV as `previous_bank`. The external test selects 8,192 barcodes by SHA-256 without using annotations. Both scaled and raw scores must agree with released Bioconductor Seqtometry at zero tolerance. For a cell type absent from a catalogue, the comparison average precision is its prevalence in the sample. The broad previous photoreceptor axis is also scored for rods and cones, separately from the exact-type comparison. The two binaries rank the same cells before importing any comparator or exposing cell annotations. Before examining external scores, we specified that a new retinal default with at least 20 positives and 40 other cells must achieve external AP ≥0.65, beat prevalence by ≥0.10 and lose no more than 0.10 against the previous exact-type definition. This is a release check on fixed gene lists; its results can affect retention.

```sh
python3 audit_retina.py "$studio" "$released_R_source" "$final_bank" "$previous_bank" \
    "$external/retina-wang-2022" "$results/retina-external" --previous-studio "$previous_studio"
```
