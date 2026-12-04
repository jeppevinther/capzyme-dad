# CapZyme-DAD fusion analysis

The fusion tools recover the sequence preceding a selected RNA 5′ alignment start in trimmed single-end reads. In CapZyme-seq that sequence can come from RNA double ligation. The same observation can arise from an ordinary transcript, an RNA precursor or an alignment-boundary error. In unfragmented libraries the donor can preserve both original RNA endpoints when the recovered junction is correct and the RNA survived sample handling intact. Exact sequence compatibility is scoped to a search reference. A representative annotation describes a selected reference entry. Establishing a biological source requires independent evidence.

The tools use the DNA alphabet. T corresponds to U in RNA. Ambiguous read bases remain visible in the extraction audit and are excluded from high-confidence counting and exact mapping. Counts are integer sequencing-read counts. No PCR duplicate removal or molecule estimation is applied.

## Installation and worked example

Use the [standard CapZyme-DAD installation](../installation.md), which provides Python 3.12, Bowtie2 and SAMtools. Fusion adds no Python packages. The alignment stage uses Bowtie2, its index inspector and SAMtools. Extraction needs SAMtools with lexicographical name sorting (`sort -N`). Sites, count, map and report use Python alone. The tested local versions were Bowtie2 2.5.4 and SAMtools 1.22.

From the source checkout, with the standard environment active:

```bash
python examples/fusion/benchmark.py /tmp/capzyme-fusion-example
```

This generates deterministic artificial references, a FASTQ, a separate ordinary BAM and labeled truth, then runs each stage. Use `--full` for the scoring and extraction threshold sweep or `--generate-only` to prepare just the inputs. Choose a fresh path for each run. The self-contained example below uses two artificial reads. One starts at the acceptor and the other has a synthetic 5′ extension.

```bash
work=$(mktemp -d "${TMPDIR:-/tmp}/capzyme-fusion-manual.XXXXXX")
python - "$work" <<'PY'
from pathlib import Path
import sys

work = Path(sys.argv[1])
acceptor = 'AGCATGTCAGTTCACGTCAGCAATGTCCTAGCGGTACGTGCTAATCGTACGAAGTTCGACCGT'
donor = 'GGTTACCCATGGAACGTC'
(work/'source.fa').write_text(f'>artificial_acceptor\n{acceptor}\n')
(work/'donors.fa').write_text(f'>artificial_donor\n{donor}\n')
reads = {'anchor_only': acceptor[:36], 'with_extension': donor + acceptor[:36]}
(work/'reads.fq').write_text(''.join(f'@{name}\n{seq}\n+\n{"I"*len(seq)}\n' for name, seq in reads.items()))
PY

capzyme fusion sites --reference "$work/source.fa" --all-references -o "$work/prepared"
bowtie2-build "$work/prepared/acceptors.fa" "$work/idx"
capzyme fusion align --sample-id fixture --fastq "$work/reads.fq" \
  --reference "$work/prepared/acceptors.fa" --index "$work/idx" -o "$work/aligned"
capzyme fusion extract --sample-id fixture --bam "$work/aligned/alignments.bam" \
  --reference "$work/prepared/acceptors.fa" --sites "$work/prepared/acceptor_sites.tsv" \
  -o "$work/extracted"
capzyme fusion count --extraction "fixture=$work/extracted" -o "$work/counts"
cat "$work/counts/donor_counts.tsv"  # one read for GGTTACCCATGGAACGTC
capzyme fusion map --counts "$work/counts/donor_counts.tsv" \
  --reference "$work/donors.fa" --search-id example -o "$work/mapped"
capzyme fusion report --count-dir "$work/counts" --map-dir "$work/mapped" -o "$work/report"
```

Each command has its own `--help`. Supply a fresh output directory outside the checkout. Every completed stage writes `methods.json` with its parameters, file hashes, software versions where relevant, elapsed time and exit status. Native commands and their statuses are logged. Record the command and version for external tools such as `bowtie2-build`. A failed stage retains its logs and reports failure in `methods.json`. Resume from the last completed stage using a fresh directory for the retry.

| Command | Required inputs in addition to `-o` | Optional or mode-specific inputs |
| --- | --- | --- |
| `sites` | `--reference` source RNA FASTA and either `--ids` or `--all-references` | `--mode user` requires `--site-table`. `--mode counts` requires `--matrix` and accepts sample and support settings. Unrestricted mode can include both strands. |
| `align` | `--fastq` complete trimmed single-end reads, `--reference` prepared FASTA, `--index` Bowtie2 prefix, `--sample-id` | Alignment score and seed settings, alternative-hit limit, both-strand search, CPU and sorting settings. |
| `extract` | `--bam` local single-end alignments, `--reference` prepared FASTA, `--sites` approved sites TSV, `--sample-id` | Alternatives BAM, labeled ordinary BAMs, sample aliases, independent input count or complete-BAM assertion, ledger and filter settings. |
| `count` | At least one `--extraction SAMPLE=DIR` containing `fusion_reads.tsv.gz`, `qc.json` and `methods.json` | Repeat `--extraction` to add samples in matrix-column order. |
| `map` | `--counts` exact-sequence matrix, `--reference` donor search FASTA, `--search-id` | Population, exact or prefix mode, length and hit limits, strands, and placement export. `--start-mode user` requires `--donor-sites`. |
| `report` | `--count-dir` from `count` | Repeat `--map-dir` for completed `map` outputs from those counts. |

## Prepare acceptor sites

Supply an RNA FASTA and an exact identifier list, one per line. Use `--all-references` to select the entire FASTA explicitly. The prepared FASTA preserves identifiers. Exact identical sequences share a group in `acceptor_membership.tsv` but remain separate records in the FASTA. Partially redundant sequences stay separate. This permits the read to be treated as ambiguous when joint alignment cannot distinguish references.

| Policy | Options and behavior |
| --- | --- |
| Annotated, default | Select plus-strand position 1 for each RNA record. |
| User-defined | Use `--mode user --site-table sites.tsv`. Provide `reference_id`, `strand` (`+` or `-`) and `position_5p`. |
| Count-derived | Use `--mode counts --matrix 5ends.raw.tsv`, repeat `--site-sample SAMPLE` and set `--min-total-count`, `--min-sample-count` and `--min-replicates`. The thresholds apply to the sum over selected columns and the number of selected columns reaching the per-library threshold. |
| Unrestricted | Use `--mode unrestricted` to allow every expected plus-strand position. Add `--both-strands` for both orientations. Reports mark this policy as exploratory. |

Coordinates are one-based, inclusive and relative to the input FASTA. For reverse alignments the 5′ coordinate is the right edge of the aligned reference span. Provide the same prepared FASTA and site table for each library in the cohort. Count-derived selection expects the standard CapZyme-DAD matrix header `chromosome, strand, start, end, SAMPLE…`, with `start = end`. To discover naturally ligation-competent endpoints, for example, explicitly select untreated libraries for discovery and reuse the resulting site table across all treatments.

## Align and extract

Start from the complete trimmed FASTQ. The local alignment can recover reads that received either a mapped or an unmapped classification in the ordinary workflow. `sites` writes `acceptors.fa` and `acceptor_sites.tsv`. Build the Bowtie2 index from that exact FASTA. The index searches the full sequences and does not encode approved sites. Give `extract` the same prepared FASTA and its companion TSV to enforce the allowed coordinates after local alignment. Fusion validates the index by reconstructing the indexed sequences and comparing them with the prepared FASTA, masking ambiguous reference symbols as Bowtie2 does. The default search uses `--local --very-sensitive-local --norc` with `--score-min C,32,0` and a 15 nt seed. Score function, match bonus, mismatch and gap penalties, seed length, seed and thread budget are configurable. A second pass searches for up to eight reported alternative placements per read by default. The primary pass retains ordinary Bowtie2 MAPQ values. [Bowtie2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)

Extraction also accepts an external single-end local BAM, including coordinate-sorted BAMs. The BAM dictionary must agree with the acceptor FASTA. The extraction thread budget applies to each sequential sort. The name join uses one BAM decoder per stream. Any sequence MD5 present in the dictionary is checked. External BAMs should include primary records and the best available secondary evidence. Use `--complete-bam` when the file includes every trimmed read, or `--input-read-count N` for an independently known denominator. For a partial BAM, aligned and assigned counts describe the observations in that BAM. An unstated total input count stays blank.

For local BAMs, keep integer `AS` and `XS` tags when available. They rank placements and flag unresolved ties. Without `AS`, an unscored placement can remain a possible tie. Local `NM` is recorded for audit. The anchor mismatch check uses the read, CIGAR and prepared FASTA directly.

| Quantity | Default and definition |
| --- | --- |
| Donor | Biological 5′ terminal soft clip, minimum one nucleotide. Reverse SAM sequence is reverse-complemented and Phred+33 quality is reversed. The biological 3′ soft clip has its own length field. |
| Acceptor start | Exactly an approved coordinate. |
| Anchor length | At least 20 read bases paired with reference bases by `M`, `=` or `X`. Clipped, inserted and deleted bases contribute zero to length. |
| Junction | The first eight reference positions from the biological 5′ edge form the strict window. Compare actual read and FASTA bases. An insertion before or inside this window, a deletion intersecting the window, or a mismatch or ambiguity in it fails the junction check. |
| Junction exact length | Consecutive unambiguous identical base pairs at the beginning of the anchor before the first substitution, ambiguity or gap. |
| Acceptor mismatch fraction | Number of unequal paired bases divided by anchor length, at most 0.05. Ambiguous anchor bases have their own rejection reason. Indel bases are tracked separately. |
| Acceptor MAPQ | At least 20, using the primary pass for an unambiguous placement. SAM MAPQ 255 means unavailable. |
| Donor quality | The default requires every donor base to have Phred ≥20. Extraction also supports expected errors and no donor-specific quality filter. |
| Other structural filters | Hard clipping, missing primary sequence, supplementary/chimeric records, reference-span errors, unsupported CIGAR operations such as splicing, and internal soft clips are handled explicitly. |

The highest observed alignment score is considered before approved-site filtering. An equally scored alignment that implies another donor sequence, or an unreconciled tie indicated by the primary alignment, leaves the junction ambiguous. Such reads retain an audit of the observed placements and have no assigned donor count. Ties at distinct approved sites that imply the same donor can enter global all-candidate counts once. They have no acceptor-resolved count. Their high-confidence use requires `--allow-ambiguous-acceptor`; this permits MAPQ to reflect the observed acceptor tie. A best-score set containing unapproved sites along with approved sites is excluded from counting. Bounded reporting and heuristic alignment limit which alternatives are visible even when a placement passes all checks.

Both local BAM inputs exclude supplementary records (`0x800`) from placement selection. A supplementary record in either input disqualifies an otherwise eligible anchor. QC-failed alternate records (`0x200`) do not compete for placement. A QC-failed main primary can still contribute its candidate audit but cannot pass anchor qualification. Secondary alignments (`0x100`) can otherwise inform placement ambiguity. Duplicate marks (`0x400`) do not trigger deduplication.

### Ordinary BAMs

Supply `--ordinary-bam RNA=PATH` or `--ordinary-bam genome=PATH` as available. Prefer the all-record **end-to-end** `alignments.bam` from the same trimmed library. It preserves unmapped primaries and records filtered out by conventional counting, so extraction can apply its own evidence criteria. This also means a qualifying primary on a decoy can supply positive evidence. An `accepted.bam` can supply positive evidence, but an absent read may have been filtered out. A sequential genome BAM from the RNA-unmapped subset can only assess the reads it includes. The extractor joins by read name, checks original read sequences when available and verifies compatible provenance hashes when present. If `@RG SM` is present, it must match the sample ID or an explicit `--ordinary-sample-alias`. Ordinary BAMs can use a different reference coordinate space from the acceptor BAM.

A convincing alignment is a QC-passing mapped primary with available MAPQ ≥20, 100% read coverage and up to 5% mismatches by default. An ordinary CIGAR with `M` needs an integer `NM:i` tag for mismatch evidence. Fully explicit `=`/`X` operations can supply the mismatch count when `NM` is absent. `AS`, `XS` and `MD` are not required and cannot substitute for `NM` with `M`. The policy excludes gaps, splicing and hard clipping. Use the three `--contiguous-*` thresholds to adjust it.

| `contiguous_alignment_status` | Meaning |
| --- | --- |
| `contiguous_match` | At least one supplied BAM has a qualifying alignment. Such reads stay in all candidates and are excluded from high confidence unless `--keep-contiguous` is set. |
| `no_contiguous_match` | Every supplied source has a primary that can be ruled out under the criteria, for example an explicitly unmapped primary or a mapped primary below the coverage threshold. |
| `insufficient_evidence` | No source has a qualifying match and at least one source is inconclusive, for example because the primary is absent, MAPQ is unavailable or mismatch evidence is missing. This status adds no rejection filter. |
| `not_assessed` | No ordinary BAM was supplied. |

### Verify reference boundaries for very short donors

A reference missing its first templated base can turn a contiguous ordinary RNA into an apparent one-base donor. That call can pass every alignment-level quality check when the ordinary evidence lacks the correct boundary. The artificial reference-boundary regression holds the read fixed. It recovers the apparent base against the truncated reference, observes a contiguous read against the restored reference, and flags the truncated result when the restored alignment is supplied as ordinary evidence.

Distal insertions and deletions remain possible outside the exact junction window. Their bases are reported in `anchor_indels` and contribute neither to anchor length nor to its paired-base mismatch fraction. There is no separate distal gap threshold.

### Select a donor-quality policy

`fusion extract` accepts `--donor-quality-mode minimum_per_base` with `--min-donor-phred Q` (default Q20), `--donor-quality-mode expected_errors` with an explicit `--max-donor-expected-errors LIMIT`, and `--donor-quality-mode none`. Eligible records from either local BAM can supply the donor qualities for the same read. Extraction compares the donor portions in original read orientation, ignoring missing copies and excluding QC-failed, supplementary and hard-clipped records as quality sources. If available valid donor strings agree, the shared qualities are used. With no valid source or conflicting qualities, the quality fields are blank and `donor_quality_status` distinguishes `missing` and `conflicting`. Conflicts are rejected as `conflicting_donor_quality` when quality filtering is active. Mode `none` skips the quality gate while retaining the quality audit and the other extraction checks.

The `donor_expected_errors` audit field sums `10**(-Q/10)` over the donor bases when valid qualities are available. Extraction and count provenance record the selected mode and active threshold. Count matrices combine extractions with matching policies and recognize earlier per-base outputs. On a one-base donor, an expected-error limit of 0.5 accepts a Q4 base. Keep individual Phred evidence visible when interpreting a diagnostic nucleotide or an unmatched suffix.

Inspect the nucleotide immediately upstream of heavily used starts in independently annotated mature and precursor references. A strong one-base signal matching this context warrants a reference audit before interpretation. A future validator could compare selected starts, recorded upstream sequence and ordinary alignment coverage without editing the source FASTA or treating a corrected start as a new biochemical result.

## Count, annotate and report

Use `fusion count --extraction SAMPLE=DIR` once for each library in the desired column order. Counts across libraries use the exact observed strings. A combined matrix requires the same acceptor reference, approved sites and QC thresholds across libraries. There is no abundance threshold or annotation length cutoff for counting. Each library's QC separates anchor qualification from donor quality and contiguous filtering. Qualified anchor totals are the sum of qualifying reads with and without extensions. High-confidence candidates are a subset of qualifying reads with an extension. `high_confidence` describes the alignment and filtering outcome. A read can pass those checks when its 5′ boundary reflects an unrepresented mature RNA start, a contiguous precursor or a reference annotation difference. This distinction matters especially for single-nucleotide extensions. Per-reason counts can overlap. In a complete BAM, the QC read statuses sum to the number of trimmed reads. `--aligned-only` omits audit rows without a mapped record in either local input. Count reconciles them as unaligned rejections, checks the recorded `omitted_unaligned_reads` when available, and validates declared input totals. It can count valid earlier ledgers without the new fields. In an older aligned-only ledger, the number of omitted reads is inferred from its recorded BAM total. Without an independent input count, the original trimmed input total remains unknown for partial BAMs.

Supply an uncollapsed donor search FASTA and choose a distinct `--search-id` for each search. Use the original count matrix again to run a different search.

- `--mode exact` enumerates full-length matches beginning at the donor 5′ end, with a configurable minimum of 15 nt.
- `--mode prefix` gives full-length matches priority, then assigns the longest qualifying exact prefix and records the unmatched suffix. The default minimum templated length is 15 nt and the maximum unmatched suffix is 15 nt. Internal substitutions and gaps are excluded. An unmatched suffix is a candidate addition relative to that search reference. An added base that also matches the template is indistinguishable here.
- The default search uses the forward orientation at any position. `--both-strands` adds the reverse orientation. `--start-mode first` uses position 1 in each searched orientation (FASTA position length for the reverse orientation). `--start-mode user --donor-sites FILE` uses independent, explicitly approved donor starts in FASTA coordinates.
- Mapping statuses distinguish unique within the search, multiple, too many hits, unmapped, below threshold, and ambiguous input bases. The cap limits stored coordinates; the summary retains the total number of hits at the best length. Multimappers retain their sequence-level counts. Coordinate tables aggregate only sequences that are unique within that particular search. Repeat the search with a restricted reference to test a candidate suffix even if a broader reference contains a full-length match.

The report is a standalone HTML view plus the complete summary TSVs. Give it one count output and optional mapping outputs based on its count matrices. Multiple searches or populations can be reported together with their names preserved. For all-candidate mapping use `--counts donor_counts_all.tsv --population all_candidates`.

## Output contracts

All tables have a header. A blank field denotes missing or inapplicable data. TSV positions are one-based and inclusive; a minus-strand donor can have its 5′ coordinate greater than its 3′ coordinate. Files ending in `.gz` are gzip-compressed TSVs with a fixed header timestamp and no source filename. Matching inputs and software produce stable compressed tables. Timing, absolute paths and native command logs can vary between runs.

| Stage | Filename | Fields and scope |
| --- | --- | --- |
| Sites | `acceptors.fa` | Selected FASTA with original identifiers; input U is represented by T. |
| Sites | `acceptor_sites.tsv` | `reference_id, strand, position_5p, policy, total_count, supporting_libraries`. Unrestricted rows use `*` as their coordinate. |
| Sites | `acceptor_membership.tsv` | `sequence_group, reference_id, group_size`. Group identifier is the lexically first exact member. |
| Align | `alignments.bam`, `alternatives.bam` | Lexically name-sorted primary-pass BAM including unmapped reads and optional mapped alternative-pass BAM. |
| Extract | `fusion_reads.tsv.gz` | One row per read name. Includes sample and read IDs, alignment and assignment flags, exact donor and quality, anchor metrics, CIGAR/MAPQ/AS/NM, independent 3′ clip length, junction and contiguous evidence, QC and alternative placements. |
| Extract/count/report | `qc.json` | Extraction accounting and ordinary-BAM compatibility. Count/report carry the corresponding QC for every library. |
| Count | `donor_counts.tsv`, `donor_counts_all.tsv` | `sequence, length, SAMPLE…`, with high-confidence and all-candidate counts respectively. Rows are lexicographic by sequence. |
| Count | `donor_acceptor_counts.tsv.gz` | `sample_id, acceptor_id, acceptor_strand, acceptor_5p, sequence, length, all_candidates, high_confidence`. Unassigned acceptors are excluded. |
| Count/report | `sample_counts.tsv`, `acceptor_counts.tsv`, `acceptor_totals.tsv` | Sample denominators, observed site denominators, and totals per acceptor across sites. Site and acceptor extension fractions use qualified anchored reads. Junction rates use reads with assessed junctions. A blank acceptor identifies the unassigned bucket. |
| Count/report | `qc_rejections.tsv`, `length_distribution.tsv`, `terminal_bases.tsv` | Candidate rejection counts, read and distinct sequence length histograms, and observed 5′/3′ nucleotide composition by sample and observed acceptor site. |
| Map | `donor_mapping.tsv.gz` | Search ID, original sequence, total length, reference/strand, 5′ and templated 3′ coordinates, templated prefix and length, unmatched suffix and length, mapping type and multiplicity. |
| Map | `donor_mapping_summary.tsv` | Search ID, sequence, length, status, type, templated and extension length, total best hits and enumerated hits. |
| Map with `--all-placements` | `all_donor_placements.tsv.gz` | The longest qualifying prefix at each matching coordinate, including coordinates with shorter prefixes than the overall best. Contains a reference-boundary flag for suffixes beyond the searched reference. Summary and coordinate count tables still use the best placements. |
| Map | `donor_5ends.tsv`, `donor_3ends.tsv`, `donor_intervals.tsv` | Search, sample, reference, strand, endpoint or interval, and integer reads. Intervals retain both total sequence length and templated length. |
| Map/report | `mapping_by_length.tsv`, `extension_lengths.tsv` | Search, population, sample, length, status, measure and count. |
| Report | `report.html` | Summaries and links to the complete companion TSVs. |
| All | `methods.json`, `commands.log` | Recorded parameters, provenance, output hashes and native command logs. |

### Extraction ledger columns

| Columns | Definition |
| --- | --- |
| `sample_id`, `read_id` | Sample and SAM query name. |
| `aligned`, `approved`, `candidate`, `anchor_qualified` | 0/1 flags for any mapped local record, at least one approved top placement, a countable nonempty extension before QC and passage of anchor-level filters, respectively. |
| `extracted_seq`, `extracted_length`, `extracted_quality` | Observed 5′ soft clip in original read orientation, its length and Phred+33 qualities. The quality field can be blank. For a qualified anchor without an extension the length is zero. |
| `donor_min_phred`, `donor_expected_errors`, `donor_quality_status` | Minimum donor Phred, summed expected errors and `available`, `missing` or `conflicting`. Blank status means no donor-quality decision was made. |
| `acceptor_id`, `acceptor_5p`, `acceptor_strand` | Reference ID, biological 5′ start and strand of the assigned placement. Ambiguous assignments leave these blank. |
| `anchor_length`, `anchor_mismatches`, `anchor_indels`, `anchor_ambiguous_bases` | Paired bases, unequal paired bases, inserted and deleted bases, and paired positions with an ambiguous base. |
| `junction_exact_length`, `junction_mismatches`, `junction_indels` | Exact prefix length, count of unequal or ambiguous paired bases in the strict junction window, and gap bases affecting that window. |
| `cigar`, `mapq`, `alignment_score`, `edit_distance`, `clip_3p_length` | Alignment operations, SAM MAPQ, `AS` and `NM` when present, and the opposite soft-clip length. |
| `acceptor_assignment_status`, `junction_status` | Placement outcome (`unique`, `unapproved`, `unmapped`, `ambiguous_acceptor`, `ambiguous_junction`) and junction evidence (`exact`, `imperfect`, `too_short`, `ambiguous`, `not_assessed`). |
| `contiguous_alignment_status`, `contiguous_sources` | Ordinary evidence category and comma-delimited labels of positive sources. |
| `qc_status`, `qc_reason` | `high_confidence`, `no_extension` or `rejected`, with comma-delimited filter reasons when applicable. |
| `alternative_placements` | JSON array of `[reference_id, strand, position_5p, cigar, extracted_seq, alignment_score, error]` rows. The primary metrics can describe just one representative placement in an ambiguous call. |

### Count table columns

- `donor_counts.tsv` and `donor_counts_all.tsv` contain `sequence`, `length` and one integer read-count column per sample. `donor_acceptor_counts.tsv.gz` includes `sample_id`, `acceptor_id`, `acceptor_strand`, `acceptor_5p`, `sequence`, `length`, `all_candidates` and `high_confidence`. Reads with ambiguous acceptors can contribute to a sample matrix without a resolved site count.
- `sample_counts.tsv`, `acceptor_counts.tsv` and `acceptor_totals.tsv` summarize counts by sample, by sample and site, and by sample and acceptor. `input_trimmed_reads` is the known pre-alignment denominator and `bam_reads` counts read names in the local primary stream. `aligned`, `approved`, `candidate`, `high_confidence` and `rejected` summarize the ledger. `anchored_without_extension` and `anchored_with_extension` partition qualified anchors. The sample field `ambiguous_acceptor` includes both acceptor and junction ambiguity. `distinct_all_candidates` and `distinct_high_confidence` count unique observed sequences in the applicable group.
- `high_confidence_before_contiguous` counts reads that pass all filters other than the ordinary alignment filter. `contiguous_candidates` counts candidates with a positive match. `contiguous_assessed` counts candidates with positive or negative evidence and `contiguous_insufficient_evidence` counts candidates with an inconclusive comparison. `candidate_fraction` is `anchored_with_extension` divided by all qualified anchors. `high_confidence_fraction` uses the same denominator. `junction_assessed` counts reads with an approved placement and an exact, imperfect or too-short junction. `junction_mismatch` and `junction_indel` count reads with an approved placement and the corresponding event in the representative junction. The two junction rates divide those counts by `junction_assessed`. Fractions with zero denominators are blank.
- `qc_rejections.tsv` gives `sample_id`, site fields, `reason` and `candidates`. `length_distribution.tsv` and `terminal_bases.tsv` have `scope`, `sample_id`, site fields, `population` and `length`. Length distributions add `measure` (`reads` or `distinct_sequences`) and `count`. Terminal composition adds `end`, `base` and `reads`. A sample-scope row has no assigned site.

### Classification compatibility

Classification policy version 2 appears in extraction QC and is carried into count QC. Reading an earlier extraction preserves its saved classifications. New extractions can differ when a supplementary or QC-failed record was present only in an alternate placement, when only some records provided qualities, or when valid donor qualities disagree. An inconclusive ordinary BAM comparison is now labeled separately and by itself leaves read acceptance unchanged. The legacy `no_contiguous_match` category included inconclusive reads, so compare `contiguous_assessed` across runs only when their evidence handling and source coverage are comparable.

### Example rows from the artificial benchmark

The one-nucleotide sequence appears in the primary matrix even when it cannot be mapped at the default threshold. The mapping example below comes from a separate restricted search.

```tsv
sequence	length	fixture
A	1	10
```

```tsv
search_id	extracted_seq	total_length	reference_id	strand	start_5p	end_3p_templated	templated_seq	templated_length	extension_3p	extension_length	mapping_type	mapping_multiplicity
restricted	ACATCAGATAGTAATCGCCATTTTTT	26	template	+	1	19	ACATCAGATAGTAATCGCC	19	ATTTTTT	7	prefix_extension	1
```

## Computational resources

Run each stage in a fresh external directory. Alignment allocates the requested
thread budget between Bowtie2 and SAMtools when streaming. At one thread it
writes an intermediate SAM in the output filesystem. Extraction sorts inputs
serially under the requested budget and then opens one decoder per BAM.
Sort memory is per worker. Count uses a temporary SQLite database in the output
filesystem. Map holds reference sequences, queries, capped best placements and
aggregate keys in memory. The optional all-placements export is streamed and
can be large. Use an external scheduler or supervisor for hard memory, disk and
wall-time limits. The fusion commands are standalone and can be chained by
consuming completed stage outputs.

## Validation and limitations

The [technical report](technical_report.md) records the benchmark, regression tests, trade-offs and remaining limitations. Local alignment with a strict coordinate filter can miss valid junctions when an error or shared sequence shifts the boundary. Untrimmed sequence in either soft clip and contiguous alignments missing from the optional evidence can survive some filters. Temporal or organism-specific reference assumptions belong in the supplied references and site table. Observations can be reannotated from count matrices as better donor references become available.

See the [alternative-only alignment accounting validation](accounting_validation.md).
