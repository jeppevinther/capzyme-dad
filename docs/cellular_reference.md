# Build and validate a cellular 5′ reference

Combine an existing 5′-oriented RNA FASTA with independently supported
cellular RNA ends from conventional CapZyme-DAD count matrices. The standalone
commands use Python 3.12 and the packaged collapse implementation. They accept
an existing FASTA index. SAMtools can generate the index when needed.

## Worked example

From a source checkout with the installed `capzyme` command on PATH, choose
a new external directory for the artificial inputs and outputs.

```bash
work=$(mktemp -d)
python examples/cellular_reference/generate.py "$work/inputs"
i="$work/inputs"
capzyme reference cellular-build \
  --rna-fasta "$i/rna.fa" --rna-members "$i/rna_members.tsv" \
  --rna-counts "$i/rna_counts.tsv" \
  --genome-fasta "$i/genome.fa" --genome-counts "$i/genome_counts.tsv" \
  --genome-members "$i/genome_members.tsv" --genome-windows "$i/genome_windows.fa" \
  --samples "$i/samples.tsv" --prefix-length 4 --window-length 8 \
  --min-total-count 6 --min-sample-count 2 --min-replicate-blocks 2 \
  --representative-priority curated,annotated_rna,annotated_start,observed_start \
  --output-dir "$work/reference"
capzyme reference cellular-validate --reference-dir "$work/reference" --check-inputs
```

The validator reports three groups, six included members and eight count keys
over samples A, B and C. The `ACGT` group selects `R:curated` under the
specified priority. It selects the longest member, `R:long`, when the policy
is omitted. The conventional count key shared across the `ACGT` and `CCGG`
groups remains one count unit and contributes to the shared pool.

## Inputs

| Option | Contract |
| --- | --- |
| `--rna-fasta` | RNA records already in biological 5′ to 3′ orientation, with unique IDs. Plain or gzip. RNA U is normalized to T. |
| `--rna-members` | Optional TSV keyed by `member_id` from the RNA FASTA. Optional annotation columns are `source_class, gene_symbol, biotype`. Optional placement columns are `chromosome, strand, position_5p`. Supply `count_reference, count_strand, count_position` together to link to a conventional key. Otherwise the key is the RNA FASTA ID on the plus strand at position 1. |
| `--rna-counts`, `--genome-counts` | Separate conventional matrices with `chromosome, strand, start, end` and sample columns. Require single-base, one-based inclusive rows and nonnegative integer counts for included samples. Both strands are supported and duplicate keys fail validation. Absent RNA count rows for linked keys count as zero. |
| `--samples` | TSV with `sample_id, replicate_block, included`, with inclusion encoded as 0 or 1. Rows define the included sample order. |
| `--genome-fasta`, `--genome-fai` | Uncompressed genome FASTA and matching FAI. The index defaults to the FASTA path plus `.fai`. |
| `--genome-members` | Optional TSV with a unique `member_id` plus `chromosome, strand, position_5p`. Optional annotation columns match the RNA table. Multiple members at one site share its conventional count key. Unannotated genomic starts receive class `observed_start`. |
| `--genome-windows` | Optional supplied 5′-oriented sequences keyed by IDs in `--genome-members`, up to the window length. These can represent transcript-aware alternatives prepared upstream. The builder verifies IDs, site eligibility, sequence and length and records their source. Transcript splicing is an upstream responsibility. |

Pool only included libraries. Each genomic end must meet `--min-total-count`
and `--min-replicate-blocks`. A block supports an end when at least one
included library in that block reaches `--min-sample-count`. Set all
three thresholds and both lengths explicitly. Thresholds are positive integers.
For example, counts 4, 0, 3 in samples from blocks A, A, B give seven pooled
reads and two supporting blocks when the per-sample cutoff is two.

A plus-strand window starts at the reported coordinate and proceeds toward
increasing positions. A minus-strand window is the reverse complement of
the interval ending at that coordinate. The builder records boundary
truncation and excludes short or ambiguous prefixes. When an annotated site
contains only supplied alternatives, the builder also generates its contiguous
genomic member.

## Groups, priorities and abundance

The builder sorts prepared members by ID and uses the existing hash-verified
prefix collapse code. Group IDs are the exact unambiguous prefixes of length
`--prefix-length`. Every included member appears in one group. The existing
[`capzyme collapse`](tools/reference_collapse.md) interface continues to
use its historical input order and representative naming.

By default the cellular builder chooses the longest sequence and breaks
ties by stable member ID. `--representative-priority` accepts ordered
comma-separated source classes. Within a tier the builder sorts by pooled
count, length and member ID. Full annotations stay in membership even when a
different member is selected to represent the group.

A sequence match establishes compatibility with a group. The representative
provides a descriptive label. Assigning a particular biological origin
requires independent evidence.

| Output | Content |
| --- | --- |
| `cellular_starts.fa` | One selected representative sequence per prefix. |
| `members.fa.gz`, `membership.tsv` | Included sequences and one row per member with original ID, route, positions, annotation, source, boundary status and count key. |
| `representatives.tsv` | Selected member, annotation and membership size per group. |
| `count_units.tsv` | One row per route and conventional count key with group links and the original selected-sample counts. |
| `group_abundance.tsv` | Exclusive counts per group, route and sample. Shared counts remain in `count_units.tsv` and the joint QC total. |
| `exclusions.tsv` | RNA or supported genomic members removed for short or ambiguous prefixes. Genomic count keys that fail support are recorded as excluded in `count_units.tsv`. |
| `samples.tsv`, `qc.json`, `methods.json` | Original inclusion design, totals per route and sample, parameter values, collapse statistics, hashes and status. |

Each sample and route reconcile to exclusive + shared + excluded + unlinked
counts. An exclusive key is counted once in its group even if it links several
members. A shared key is counted once across the catalogue. Files can be
revalidated anywhere with `cellular-validate`; `--check-inputs` additionally
verifies the original file paths and hashes. The validator checks output hashes,
FASTA and membership consistency, representative ranking, count-unit attribution
and group and QC sums. Scientific artifacts are deterministic at a fixed sample
order. Provenance retains the actual input and output paths and input digests.

Genomic windows use indexed reads, while count rows, members and groups are
kept in memory. For large inputs, budget for both matrices and full membership.
FASTA dictionaries are checked against the input before window extraction.
Study-specific threshold discovery, annotation extraction and figure
generation can be performed upstream or downstream of these commands.
