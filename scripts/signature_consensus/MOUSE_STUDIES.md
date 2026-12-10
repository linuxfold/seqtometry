# Independent mouse counts for consensus signatures

Run `prepare_mouse_consensus.py STUDY CACHE RESULTS INPUTS` with Python 3.11 or newer, NumPy, pandas, h5py and SciPy. Angelidis also uses R and Matrix. Set `RESULTS` to the directory containing the trachea and pancreas benchmark outputs, including their previously prepared 10x source folders. Choose a new `INPUTS` directory for a full reproduction. The other studies download checksummed public files to `CACHE`.

```sh
for study in tms-trachea tms-pancreas baron angelidis han zeisel wu kirita
do
  python3 prepare_mouse_consensus.py "$study" "$cache" "$results" "$inputs"
done
```

Each dataset contains integer molecule counts in a cells-by-genes CSR matrix, native gene symbols, author cell IDs, the original author label, the corresponding catalogue class, a sample or platform identifier where available, and a provenance manifest with SHA-256 checksums. The explicit `mouse_consensus_labels.tsv` maps every observed source label. `OTHER` retains ambiguous, unclassifiable or low-quality annotations as background. Broad renal transitions and unmapped states retain their original wording in the table. Closely matched kidney classes absent from the existing catalogue have consistent names in both renal studies, including connecting tubule cells and type A and type B intercalated cells.

* The Tabula Muris Senis contributions use raw trachea and pancreas counts from the preassigned discovery donors. Both tissues have the same study identifier. Cell IDs and donor membership are checked against their locked fold manifests. [Source counts](https://doi.org/10.6084/m9.figshare.12654728.v1)
* Baron contains the two mouse islet preparations from one publication. Its study identifier and accession are shared with the human pancreas study. [Baron](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133)
* Han provides nine adult organs from one study. Independent organ files are formed with the union of native genes across their source batches. The uncorrected raw digital count files are joined to the author's per-cell assignments on exact cell IDs. Eight organs recover all supplied labels. Bone marrow has 510 exact matches out of 9,049 author-assigned cells, and only those 510 enter the input. The raw and annotated cell name prefixes differ for two marrow batches. Each manifest reports the contributing files. [Han](https://doi.org/10.6084/m9.figshare.5435866.v8)
* The Angelidis lung matrix contains young and aged mice. The count headers and author CSV use different sample names. Conversion verifies identical ordered barcode sequences, with a one-to-one mapping between the sample identifiers before pairing the labels. [Angelidis](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124872)
* Zeisel cortex and hippocampus counts match all 3,005 published cell IDs in the Bioconductor annotation snapshot. The converter omits ambiguous date-like feature names in the GEO text. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361) · [Author annotation](https://linnarssonlab.org/cortex/)
* The Wu adult kidney material uses only the published healthy count and annotation matrices. These combine single-cell and single-nucleus protocols. One technology prefix has a punctuation difference between the author files. The join verifies uniqueness and exact barcode equivalence after normalizing that prefix. [Wu](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119531)
* Kirita supplies a separate sham-operated adult mouse kidney cohort collected for a time-course study. Only the four sham libraries contribute. Wu and Kirita are different published cohorts from the same investigative group. Their manifests use different source accessions. [Kirita](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139107)
