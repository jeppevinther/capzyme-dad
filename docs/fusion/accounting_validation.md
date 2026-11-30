# Alternative-only alignment accounting

A read can be unmapped in the primary local BAM and have a mapped record in
the alternative BAM. The extractor has always evaluated both streams for
placement, anchor and donor decisions. Before the correction it set the
`aligned` flag from the primary BAM alone. With `--aligned-only`, that flag
also decided whether the row was written.

## Synthetic before and after

The mixed fixture has four reads. A mapped primary serves as a control. An
alternative-only single placement is rejected for primary disagreement. Two
other alternative-only reads have tied approved acceptor sites. The configured
same-donor tie policy accepts one with an extension and one without an extension.

| Fixture | Version | Aligned-only | Trimmed | Aligned | Rejected in extraction QC | Qualified anchors | High confidence in QC | Ledger rows | Count result |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Mixed | Before | Off | 4 | 1 | 1 | 3 | 2 | 4 | 3 candidates, 2 high confidence |
| Mixed | Before | On | 4 | 1 | 1 | 3 | 2 | 1 | Failed ledger/QC reconciliation |
| Mixed | After | Off or on | 4 | 4 | 1 | 3 | 2 | 4 | 3 candidates, 2 high confidence |
| Isolated high-confidence tie | Before | Off | 1 | 0 | 0 | 1 | 1 | 1 | 1 candidate, 1 high confidence |
| Isolated high-confidence tie | Before | On | 1 | 0 | 0 | 1 | 1 | 0 | Succeeded with empty matrices |
| Isolated high-confidence tie | After | Off or on | 1 | 1 | 0 | 1 | 1 | 1 | 1 candidate, 1 high confidence |

The old counter checked metrics that appeared in the ledger. An empty ledger
could therefore bypass its agreement check. The current counter checks all
reconcilable fields, including zero-observation fields. The integration
regressions cover alternative-only single and tied placements, both ledger
modes and a deliberately inconsistent QC total.

## Interpretation

- Total rejected reads, approval and anchor qualification, high-confidence
  flags and the trimmed-read denominator are computed in the full extraction
  scan. They are unchanged by this flag correction. An omitted rejected row
  can still reduce the rejection details available in a filtered ledger.
- The aligned-read counter previously underreported the union of the two
  local BAMs. Rates using it as a denominator can change. Trimmed-read and
  qualified-anchor denominators in extraction QC are stable for the same inputs.
- Complete ledgers retained candidate and accepted observations. Affected
  aligned-only ledgers could fail counting or undercount accepted and
  all-candidate observations. Any downstream numerator or denominator
  reconstructed from those ledgers can inherit the omission. Existing
  completed count outputs alone provide incomplete evidence about a run.
- The corrected flag records any mapped local record from either BAM.
  The usual primary-placement, MAPQ, ambiguity, contiguous evidence and
  donor-quality rules still govern acceptance.
