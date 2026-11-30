# Changelog

## Unreleased

- Added standalone fusion commands for acceptor site preparation, local alignment, extension extraction, exact sequence counting, reference annotation and QC reporting.
- Added selectable donor-quality policies and an optional full placement audit for exact and prefix annotation.
- Preserved alternative-only mapped rows with `--aligned-only` and tightened reconciliation between the extraction ledger and QC totals.
- Made fusion gzip headers reproducible and recorded checksums for shared runtime modules.
- Made wheel source manifests derive the distribution name and version from package metadata.
- Added cellular 5′ reference building and validation, with configurable replicate support and representative priorities, complete membership and abundance-key conservation.
- Added Linux regression and clean wheel checks in GitHub Actions.
