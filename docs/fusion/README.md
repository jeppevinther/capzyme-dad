# CapZyme-DAD fusion analysis

The fusion tools recover the sequence preceding a selected RNA 5′ alignment start in trimmed single-end reads. In CapZyme-seq that sequence can come from RNA double ligation. The same observation can arise from an ordinary transcript, an RNA precursor or an alignment-boundary error. In unfragmented libraries the donor can preserve both original RNA endpoints when the recovered junction is correct and the RNA survived sample handling intact. Exact sequence compatibility is scoped to a search reference. A representative annotation describes a selected reference entry. Establishing a biological source requires independent evidence.

The tools use the DNA alphabet. T corresponds to U in RNA. Ambiguous read bases remain visible in the extraction audit and are excluded from high-confidence counting and exact mapping. Counts are integer sequencing-read counts. No PCR duplicate removal or molecule estimation is applied.

## Installation and worked example

Use the [standard CapZyme-DAD installation](../installation.md), which provides Python 3.12, Bowtie2 and SAMtools. Fusion adds no Python packages. The alignment stage uses Bowtie2, its index inspector and SAMtools. Extraction needs SAMtools with lexicographical name sorting (`sort -N`). Sites, count, map and report use Python alone. The tested local versions were Bowtie2 2.5.4 and SAMtools 1.22.

From the source checkout, with the standard environment active:

```bash
python examples/fusion/benchmark.py /tmp/capzyme-fusion-example
```

This generates deterministic artificial references, a FASTQ, a separate ordinary BAM and labeled truth, then runs each stage. Use `--full` for the scoring and extraction threshold sweep or `--generate-only` to prepare just the inputs. Choose a fresh path for each run. The example below uses the files from `--generate-only`.

```bash
work=/tmp/capzyme-fusion-manual
python examples/fusion/benchmark.py "$work" --generate-only

capzyme fusion sites --reference "$work/acceptors.fa" --ids "$work/acceptors.ids" \
  --mode user --site-table "$work/sites.tsv" -o "$work/prepared"
bowtie2-build "$work/prepared/acceptors.fa" "$work/idx"
capzyme fusion align --sample-id fixture --fastq "$work/reads.fq" \
  --reference "$work/prepared/acceptors.fa" --index "$work/idx" \
  --threads 2 --both-strands -o "$work/aligned"
samtools view -bo "$work/ordinary.bam" "$work/ordinary.sam"
capzyme fusion extract --sample-id fixture --bam "$work/aligned/alignments.bam" \
  --reference "$work/prepared/acceptors.fa" --sites "$work/prepared/acceptor_sites.tsv" \
  --ordinary-bam "RNA=$work/ordinary.bam" -o "$work/extracted"
capzyme fusion count --extraction "fixture=$work/extracted" -o "$work/counts"
capzyme fusion map --counts "$work/counts/donor_counts.tsv" \
  --reference "$work/donors.fa" --search-id example -o "$work/mapped"
capzyme fusion report --count-dir "$work/counts" --map-dir "$work/mapped" -o "$work/report"
```

Each command has its own `--help`. Supply a fresh output directory outside the checkout. Every completed stage writes `methods.json` with its parameters, file hashes, software versions where relevant, elapsed time and exit status. Native commands and their statuses are logged. Record the command and version for external tools such as `bowtie2-build`. A failed stage retains its logs and reports failure in `methods.json`. Resume from the last completed stage using a fresh directory for the retry.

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

Start from the complete trimmed FASTQ. The local alignment can recover reads that received either a mapped or an unmapped classification in the ordinary workflow. Build a Bowtie2 index on the prepared FASTA. Fusion validates the index by reconstructing the indexed sequences and comparing them with the input reference, masking ambiguous reference symbols for this check as Bowtie2 does. The default search uses `--local --very-sensitive-local --norc` with `--score-min C,32,0` and a 15 nt seed. Score function, match bonus, mismatch and gap penalties, seed length, seed and thread budget are configurable. A second pass searches for up to eight reported alternative placements per read by default. The primary pass retains ordinary Bowtie2 MAPQ values. [Bowtie2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)

Extraction also accepts an external single-end local BAM, including coordinate-sorted BAMs. The BAM dictionary must agree with the acceptor FASTA. The extraction thread budget applies to each sequential sort. The name join uses one BAM decoder per stream. Any sequence MD5 present in the dictionary is checked. External BAMs should include primary records and the best available secondary evidence. Use `--complete-bam` when the file includes every trimmed read, or `--input-read-count N` for an independently known denominator. For a partial BAM, aligned and assigned counts describe the observations in that BAM. An unstated total input count stays blank.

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

### Ordinary BAMs

Supply `--ordinary-bam RNA=PATH` or `--ordinary-bam genome=PATH` as available. The extractor uses a lexical read-name join with external SAMtools sorting as needed. Where sample metadata is present it must match the sample ID or an explicitly supplied `--ordinary-sample-alias`. Matching original read sequences are compared when present. Matching file and FASTQ hashes are checked when compatible provenance is available. A sequenced subset, such as a genome BAM aligned from ordinary RNA-unmapped reads, can provide evidence for only the reads it includes.

A convincing alignment is a primary mapped record with available MAPQ ≥20, 100% read coverage by aligned bases and up to 5% mismatches, supported by the `NM` tag or explicit `=`/`X` operations. The policy excludes gaps, splicing and hard clipping. Use the three `--contiguous-*` thresholds to adjust it. Such candidates stay in all-candidate counts and are filtered from high confidence by default. Use `--keep-contiguous` to include them in high confidence when appropriate. `no_contiguous_match` means no qualifying record was found in the supplied sources. `not_assessed` indicates that the comparison was absent. Sample and acceptor summaries include the number that would pass before the contiguous filter, so its effect can be measured independently of anchor and donor thresholds.

### Verify reference boundaries for very short donors

A reference missing its first templated base can turn a contiguous ordinary RNA into an apparent one-base donor. That call can pass every alignment-level quality check when the ordinary evidence lacks the correct boundary. The artificial reference-boundary regression holds the read fixed. It recovers the apparent base against the truncated reference, observes a contiguous read against the restored reference, and flags the truncated result when the restored alignment is supplied as ordinary evidence.

### Select a donor-quality policy

`fusion extract` accepts `--donor-quality-mode minimum_per_base` with `--min-donor-phred Q` (default Q20), `--donor-quality-mode expected_errors` with an explicit `--max-donor-expected-errors LIMIT`, and `--donor-quality-mode none`. The first two policies require valid Phred+33 qualities. The `none` policy accepts missing donor qualities and still applies the existing anchor, junction, donor sequence and ordinary-alignment checks. The observed donor strings and qualities are unchanged in every mode.

The `donor_expected_errors` audit field sums `10**(-Q/10)` over the donor bases when valid qualities are available. Extraction and count provenance record the selected mode and active threshold. Count matrices combine extractions with matching policies and recognize earlier per-base outputs. On a one-base donor, an expected-error limit of 0.5 accepts a Q4 base. Keep individual Phred evidence visible when interpreting a diagnostic nucleotide or an unmatched suffix.

Inspect the nucleotide immediately upstream of heavily used starts in independently annotated mature and precursor references. A strong one-base signal matching this context warrants a reference audit before interpretation. A future validator could compare selected starts, recorded upstream sequence and ordinary alignment coverage without editing the source FASTA or treating a corrected start as a new biochemical result.

## Count, annotate and report

Use `fusion count --extraction SAMPLE=DIR` once for each library in the desired column order. Counts across libraries use the exact observed strings. A combined matrix requires the same acceptor reference, approved sites and QC thresholds across libraries. There is no abundance threshold or annotation length cutoff for counting. Each library's QC separates anchor qualification from donor quality and contiguous filtering. Qualified anchor totals are the sum of qualifying reads with and without extensions. High-confidence candidates are a subset of qualifying reads with an extension. `high_confidence` describes the alignment and filtering outcome. A read can pass those checks when its 5′ boundary reflects an unrepresented mature RNA start, a contiguous precursor or a reference annotation difference. This distinction matters especially for single-nucleotide extensions. Per-reason counts can overlap. In a complete BAM, the QC read statuses sum to the number of trimmed reads. The `--aligned-only` option omits audit rows with no mapped record in either local alignment input while retaining the complete QC denominators. An alternative-only placement can contribute to the all-candidate matrix, and the existing placement filters still determine high confidence. Count reconciles ledger totals with extraction QC, including zero-observation statuses.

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

Read-level booleans `aligned`, `approved`, `candidate` and `anchor_qualified` are 0/1. The read audit uses `high_confidence`, `no_extension` and `rejected` in `qc_status`. `qc_reason` lists comma-delimited filters. `alternative_placements` is a JSON array of `[reference_id, strand, position_5p, cigar, extracted_seq, alignment_score, error]` rows. Diagnostic metrics on ambiguous reads describe a representative placement; the accompanying array is the evidence for ambiguity.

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
