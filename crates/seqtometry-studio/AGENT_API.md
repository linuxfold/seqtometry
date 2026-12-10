# Use Seqtometry Studio from an agent

Use the executable printed by **Agent access… → Copy executable path**, or the `dist/seqtometry-studio` launcher produced by the macOS packaging script. Both the shell interface and the MCP server run headlessly on local files.

## Run a workflow

```sh
studio=dist/seqtometry-studio
"$studio" agent schema
"$studio" agent example /path/to/analysis.seqstudio /path/to/new-scores.csv > workflow.json
"$studio" agent run workflow.json
```

The example opens a dataset, returns the first ten signatures in the expression-based ranking for the selected population, and scores those suggestions. Supplying a 10x directory to `agent example` generates a request with QC, normalization and MAGIC enabled. An existing CSV or TSV expression matrix opens as supplied. To send JSON directly, use `agent run -`.

A request contains `api_version: 1` and ordered `steps`. Begin with `open` or `prepare_counts`. Studio loads one dataset per request and reuses computed score columns for the current population. Within a request, steps can reference signatures and gates they just created. Gates can be selected by name or by the zero-based ID returned in a receipt. `root` denotes all retained cells. Use an ID when the same gate name appears under multiple parents.

This example opens a prepared PBMC project, draws the published double-negative gate, exports its barcodes and enriched markers, then saves a new project.

```json
{
  "api_version": 1,
  "steps": [
    {"op": "open", "path": "analysis.seqstudio"},
    {"op": "gate", "name": "Double-negative", "parent": "root",
     "x": "PBMC · T cell", "y": "PBMC · B cell",
     "region": {"shape": "below_both", "bounds": [0.5, 0.5]}},
    {"op": "members", "population": "Double-negative", "csv": "double-negative.csv"},
    {"op": "derive", "population": "Double-negative", "name": "Double-negative markers", "gmt": "double-negative.gmt"},
    {"op": "save", "path": "gated.seqstudio"}
  ]
}
```

| Operation | Use |
|---|---|
| `inspect`, `select` | Read dataset dimensions, saved populations and preprocessing metadata, or change the active population. |
| `list_signatures`, `suggest` | Search or page through the library, examine marker support and co-expression, or export gene sets as GMT. Score the most recent suggestions with `"signatures": "last_suggestions"`. |
| `import_signatures`, `define_signature`, `add_atlas_reference` | Load GMT/TSV gene sets, define a set directly, or add the original PanglaoDB markers for a promoted signature. |
| `add_missing_defaults` | Append current defaults with names missing from the project. The receipt lists the new signature IDs and names. |
| `score`, `members`, `qc_export` | Write score, barcode, or per-barcode QC tables. Scaled scores use the selected population as the reference. |
| `apply_calibrated_gate` | Apply the named signature’s single-cell cutoff to all cells. The receipt includes held-out precision and recall. |
| `gate`, `derive`, `save` | Create interval, biaxial, polygon, or 3D prism gates under any parent, rank markers against sibling gates or the rest of the parent, and persist the project. |

Relative paths resolve against the working directory of the process. Use absolute paths when launching from an MCP client. Output parents must already exist. Choose new output names for each run. Studio stages outputs until all steps succeed and rejects existing destinations. Changes to gates and signatures stay in memory until a `save` step. Large cell tables go to files. The JSON receipt contains IDs, counts, ranking evidence and output paths.

`agent run` writes one JSON response to stdout. A successful response has `ok: true`. A workflow error has `ok: false`, an error code and a message, with exit status 1. An unreadable request, malformed JSON or invalid command uses exit status 2. `agent schema` emits the machine-readable JSON Schema. A saved project’s **Agent access…** window can copy a request for the active population.

Each `list_signatures` entry includes a `t_cell_evidence` array. Each record identifies the evaluation study and target, the number of positive and total profiles, and average precision. The array is empty for signatures without a matching evaluation.

The four published naive-origin polarization signatures also have a `t_cell_calibration` record. Its `threshold` was fitted on all calibration donors. Its `fold_thresholds` were fitted on the training donors in each fold. The `single_cell` and `bulk` records report pooled predictions on the same held-out cells. Precision and recall are fractions, with `null` for undefined denominators. Read the cohort and assay note alongside these estimates.

To apply the final cutoff to the root, include a step like the following. A saved gate retains the applied interval and original cell membership.

```json
{"op":"apply_calibrated_gate","signature":"T cell · CD4 naive-origin · Th17","name":"Calibrated Th17"}
```

## Add new defaults to a saved project

Opening a saved project loads its saved signature definitions. Choose **Signatures → Add missing defaults** in Studio, or include this step after `open`.

```json
{"op":"add_missing_defaults"}
```

Studio appends signatures in catalog order and skips every exact name already present, including custom definitions using a default name. Existing signature IDs, plot axes and saved gate memberships stay intact. The receipt contains `added_count` and an `added` array of names and IDs. Repeating the step returns zero additions. Use `save` to persist the expanded library.

## Score a promoted signature alongside its original atlas markers

When a validated signature has `"comparator":"panglaodb"`, add its original atlas definition to the open project.

```json
{"op":"add_atlas_reference","signature":"Human · Gamma (PP) cells"}
```

Use the returned ID or the name `PanglaoDB reference · Human · Gamma (PP) cells` in a subsequent `score` or `gate` step. The promoted signature keeps its own project ID. Repeating the step reuses the comparison ID and reports `"created":false`. A `save` step persists both axes. The comparison copy is excluded from `catalog_only` suggestions.

## Derive markers against a sibling gate

Use an explicit `reference` to find genes that distinguish two gates under the same parent. For example, add this step after creating two islet gates.

```json
{"op":"derive","population":"PP-high","reference":"Beta-high","name":"PP versus beta markers","limit":30}
```

All target cells contribute to the selected group. The comparison contains the reference cells outside the target. The receipt reports `selected_cells`, `comparison_cells`, and the number of shared cells in `excluded_overlap`. Omitting `reference` uses the rest of the immediate parent. The source description travels with the signature in saved projects and GMT exports.

For each ranked gene, `selected_mean` and `comparison_mean` use the expression scale of the open matrix. The two `*_detected_fraction` fields give the fraction with nonzero expression in their respective groups. For MAGIC-prepared data they describe the imputed values. The `effect` is Studio’s descriptive ranking statistic, the difference in means divided by the pooled cells’ sample standard deviation, multiplied by the square root of the selected detection fraction. The paired population selection and detection summaries draw on Seurat’s marker interface. [Seurat FindMarkers](https://satijalab.org/seurat/reference/findmarkers)

## Interpret a suggestion

Set `"catalog_only": true` on `suggest` to compare predefined signatures even when a saved project contains additional imported or gate-derived sets. Set `species` to `Human` or `Mouse` to choose the candidate catalogue. The default species comes from the gene symbols. A following `score` step can use `"signatures": "last_suggestions"` to export the shortlisted sets in order.

The `neighborhood_enrichment_v1` method groups cells with similar expression in a deterministic sample of up to 512 barcodes. `position` gives the one-based order. `enrichment` describes how strongly the markers distinguish a group from the other sampled cells, and `supporting_markers` identifies its strongest markers. `redundancy` ranges from zero to one and records the greatest similarity to an earlier suggestion. `rank` is the final priority after that discount. `neighborhood_fraction` reports the share of the sample in the supporting group. Cell-type abundance requires a gate or an independently validated assignment.

The `source` field identifies the studies used to derive a cross-study default. Its `cross_study_validation` object reports how many studies were evaluated, median held-out average precision for the learned set and its comparator, and the worst paired change. The comparator is the original PanglaoDB signature when one exists and observed class prevalence for a new catalogue entry. Each study has equal weight. A null object means that the supplied definition has no matching cross-study validation record. A saved project's original signatures and gate IDs are preserved when reopened.

## Connect an MCP client

Choose **Agent access… → Copy MCP configuration** or run `dist/seqtometry-studio agent mcp-config` to print a configuration containing the actual local executable path. For clients that use an `mcpServers` configuration, the entry has this form.

```json
{
  "mcpServers": {
    "seqtometry-studio": {
      "command": "/absolute/path/to/dist/seqtometry-studio",
      "args": ["agent", "mcp"]
    }
  }
}
```

`seqtometry_inspect` takes a local path and returns a dataset summary. `seqtometry_workflow` accepts the same workflow object as the CLI. Results include structured JSON and text. Each connection runs one analysis at a time and accepts cancellation between steps. Studio supports the metadata-based 2026-07-28 protocol and initialization-based 2025 clients. [MCP stdio transport](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio)


## Reproduce a gate drawn in 3D

Run `inspect` on the saved project to get the gate's X, Y and Z signature names, parent and region. Pass those fields to a `gate` step to reproduce the geometry. Use `members` to export the ordered cell IDs. This example step selects cells in a rectangular projection and restricts their depth.

```json
{
  "op": "gate", "name": "Helper-cell volume", "parent": "root",
  "x": "T cell · CD4 sorted Th1", "y": "T cell · CD4 sorted Th2",
  "z": "T cell · CD4 sorted Th17",
  "region": {
    "shape": "prism",
    "right": [1, 0, 0], "up": [0, 1, 0],
    "footprint": [[-0.4, -0.3], [0.1, -0.3], [0.1, 0.2], [-0.4, 0.2]],
    "depth": [-0.25, 0.35]
  }
}
```

Coordinates are scaled signature scores centered on `[0.5, 0.5, 0.5]`. The footprint uses the saved orthonormal right and up vectors. Their cross product points toward the camera and defines the optional inclusive depth interval. Omit `depth` to include the full depth. Membership is calculated in the named parent population's score space.
