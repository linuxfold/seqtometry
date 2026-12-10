# Independent human beta-cell confirmation

Freeze the previous and candidate Studio executables together with their matching catalogue TSVs. This check uses all 457 Wang cells and up to 2,048 Tritschler cells, selected by barcode hash before scoring. Each candidate must recover beta cells with average precision of at least 0.65, exceed cohort prevalence by at least 0.10, and fall at most 0.10 below the previous result in each cohort. Evaluation requires at least 20 positive and 40 other cells. Both executables must match released Seqtometry 1.2.0 for every raw and scaled score in original barcode order.

Run this command from the repository root with the converted external study directories and a new output directory. The conversion scripts and R package requirements are documented in the [islet protocol](ISLET_TRANSFER.md) and the [cross-study reference guide](README.md).

```sh
python3 scripts/signature_consensus/audit_beta.py \
  --previous-studio "$PREVIOUS_STUDIO" --candidate-studio "$CANDIDATE_STUDIO" \
  --previous-bank "$PREVIOUS_BANK" --candidate-bank "$PREVIEW_BANK" \
  --wang "$WANG_DATASET" --tritschler "$TRITSCHLER_DATASET" \
  --r-source "$RELEASED_SEQTOMETRY" --output "$NEW_BETA_RESULTS"
```

The run records the bank and executable hashes before scoring. It exports original barcodes, both marker lists, Studio and R scores, cohort average precision, and Tritschler donor measurements. Pass `"$NEW_BETA_RESULTS/summary.json"` to `assemble_extension.py --beta-confirmation`. The check accepts an alternate original PanglaoDB TSV via `--atlas` when reproducing an older release.
