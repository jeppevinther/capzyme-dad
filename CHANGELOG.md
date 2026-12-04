# Changelog

## 0.3.1

- Applied supplementary and alternate QC-failure handling consistently across fusion BAM inputs.
- Distinguished incomplete ordinary-alignment evidence from a negative comparison and reconciled donor qualities across eligible records for the same read.
- Validated aligned-only ledger omissions, trimmed-read denominators and candidate rejection totals during fusion counting.
- Documented the fusion input and output contracts and added an executable artificial-data example.

## 0.3.0

- Added standalone IGV Web App session export from saved BigWigs, with read-only
  reference preparation, archive URL templates and optional saved enrichment regions.
- Included a standard-library URL resolver and an upload allowlist in every export.
- Added descriptive BigWig filenames from sample metadata and a legacy naming option.

## 0.2.0

- Added standalone fusion commands for acceptor site preparation, local alignment, extension extraction, exact sequence counting, reference annotation and QC reporting.
- Added selectable donor-quality policies and an optional full placement audit for exact and prefix annotation.
- Preserved alternative-only mapped rows with `--aligned-only` and tightened reconciliation between the extraction ledger and QC totals.
- Made fusion gzip headers reproducible and recorded checksums for shared runtime modules.
- Made wheel source manifests derive the distribution name and version from package metadata.
- Added cellular 5′ reference building and validation, with configurable replicate support and representative priorities, complete membership and abundance-key conservation.
- Added Linux regression and clean wheel checks in GitHub Actions.
