# Fusion implementation and validation

## Implementation

The feature adds six standalone operations behind the installed `capzyme` dispatcher. The source and wheel both load the same scripts under `workflow/scripts`. The command namespace is independent of the Snakemake workflows. The implementation reuses the repository’s FASTA reader, fixed Bowtie2 index verification, native command logger, sample name validation, external output-directory policy and SHA-256 checks. It adds no Python dependency and uses the existing SAMtools executable for BAM decoding and external sorting.

| Stage | Implementation decision |
| --- | --- |
| Sites | Keep original identifiers and group exact duplicates in a membership table. Approved starts are modelled independently of the reference sequences. Count-derived thresholds operate on explicitly selected libraries. |
| Align | Preserve unaligned and primary mapped records from the standard Bowtie2 pass. Run an optional, separate bounded `-k` search for alternative placements and preserve the primary pass’s MAPQ semantics. |
| Extract | Merge lexically name-sorted input streams and adjudicate each read once. Parse CIGAR in the biological 5′ direction and compare actual bases to the acceptor FASTA. The ordinary RNA and genome evidence can be joined without holding their names or BAM records in memory. |
| Count | Aggregate sample, exact sequence and acceptor coordinates in a disk-backed SQLite table, then write QC-separated results. Unresolved acceptors can contribute global sequence counts under the documented policy. |
| Map | Index donor queries by their eligible seed and scan the search space once per distinct seed length. Compare each candidate to the full query to enumerate the best exact or exact-prefix placements. Store at most the enumeration limit per query and count all placements at the best length. |
| Report | Validate upstream output hashes and collect compact tables into a portable HTML and TSV report. Mapping summaries retain their reference search and count population labels. |

See the [command reference and output contracts](README.md) for CLI arguments and schemas. Fusion outputs have their own schema and provenance. The primary count matrix preserves all qualifying lengths, including one nucleotide, and does not depend on donor mapping. Coordinate counts include only results unique in the named donor reference search.

## Synthetic benchmark

Run `python examples/fusion/benchmark.py /tmp/capzyme-fusion-benchmark --full` from the checkout. The values below use Bowtie2 2.5.4, SAMtools 1.22 and Python 3.12 on macOS ARM64. Every synthetic input is generated from fixed seeds, including the truth TSVs. The benchmark writes the full stratified results, challenge cases, mapping truth comparison, resource measurements and commands to its output directory. [Score and threshold results](benchmark_metrics.tsv) · [Challenge cases](benchmark_challenges.tsv) · [Donor annotation checks](benchmark_mapping.tsv) · [Resource measurements](benchmark_resources.tsv)

The fixture contains 2,600 reads. The primary sensitivity denominator is the 2,527 labeled detectable fusions, including 720 variable-donor reads held to total lengths of 75 or 76 nt. The other reads exercise ordinary transcription, disallowed starts, junction errors, low Phred scores, duplicate acceptors, contiguous alternatives and residual adapter. The strict extraction thresholds below were held at a 20 nt anchor, an 8 nt strict junction, 5% maximum paired-base mismatch and primary MAPQ ≥20.

| Bowtie2 minimum score, seed | Correct calls / 2,527 | Exact donor calls / 720 at 75–76 nt | Longest recovered donor at 75 / 76 nt |
| --- | ---: | ---: | ---: |
| `C,32,0`, 15 nt | 2,112 (83.6%) | 666 (92.5%) | 55 / 56 nt |
| `G,20,8`, 20 nt | 1,440 (57.0%) | 582 (80.8%) | 48 / 49 nt |
| `G,20,8`, 15 nt | 1,440 (57.0%) | 582 (80.8%) | 48 / 49 nt |
| `C,24,0`, 12 nt | 2,110 (83.5%) | 666 (92.5%) | 55 / 56 nt |
| `C,40,0`, 15 nt | 2,094 (82.9%) | 666 (92.5%) | 55 / 56 nt |

With `C,32,0`, the 2,112 true positive calls recovered the exact donor, junction and acceptor site. All had zero inferred donor-length error. One residual-adapter challenge passed the high-confidence filters with its 3′ clip preserved, giving 2,112/2,113 precision under the fixture’s labels. There were zero high-confidence extensions for 62 ordinary no-donor controls. The convincing contiguous and precursor controls remained in the audit and all-candidate counts and were filtered from high confidence.

The extra seven recoverable donor nucleotides are consistent with the default local score depending on the length of the entire read, while a perfect 20 nt anchor scores 40 with the default match bonus. Changing only the seed length gave the same recovery as Bowtie2’s default setting in this fixture. The 55 and 56 nt ceilings with the constant score follow directly from imposing a 20 nt anchor on 75 and 76 nt reads. [Bowtie2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)

At the constant score and MAPQ 20, sweeps at minimum anchors 15, 20, 25 and 30 nt yielded 2,160, 2,112, 1,692 and 1,272 true positives. The 15 nt extraction threshold does not override the 32-point alignment requirement, which by itself needs at least 16 perfect matches. Strict windows of 5, 8 and 10 nt gave identical totals in this fixture, while 15 nt lost two gapped anchors. Mismatch limits of 0%, 2.5%, 5% and 10% yielded 2,110, 2,111, 2,112 and 2,113 true positives. MAPQ 0 and 10 admitted another known ambiguous-control interpretation with no gain in true positives. MAPQ 30 retained 665 true positives.

The approved internal site and the reverse-strand junction were recovered. Equal reported placements in redundant references triggered ambiguity rules. The overlap control instead received a lower-MAPQ unique alignment to the upstream context, with a shifted biological boundary; MAPQ 20 excluded it. Junction substitutions and indels often moved the local start inward, so the corresponding reads failed approved-site filtering before a strict-junction check could identify the original boundary. Direct CIGAR tests independently cover indels inside and outside the strict region. The benchmark establishes a boundary-related false-negative mechanism. It does not estimate prevalence in experimental reads.

### Audit of the 54 fixed-length synthetic misses

The 75–76 nt fixture recovered every donor through length 55 for 75-nt reads and through length 56 for 76-nt reads, six out of six in every stratum. The 54 remaining products all had true anchors shorter than 20 nt. Forty-eight alignments presented the exact expected donor and approved start, with true 16–19 nt anchors. They failed only the extraction anchor cutoff. Six 75-nt reads had 15-nt anchors and were unmapped. A perfect 15-nt anchor scores 30, below the configured floor of 32. Re-extracting at a 15-nt minimum rescued the 48 mapped reads. With score floor 24, a 12-nt seed, a 15-nt extraction cutoff and MAPQ 20, all 54 were recovered exactly. This isolates the synthetic scoring and length effects without estimating specificity in experimental libraries.

In the independent grid spanning donor lengths 1–60 nt, the 15-nt anchor stratum recovered 0/360 and each of the 20-, 25-, 30- and 40-nt strata recovered 360/360. Both dimensions are retained in the [stratified sensitivity table](benchmark_sensitivity.tsv). The [per-read miss audit](benchmark_missed.tsv) records the observed CIGAR, filter and both counterfactual results. Run `python examples/fusion/audit_sensitivity.py BENCHMARK_DIR OUTPUT_DIR` to reproduce the default-stratum audit. Repeatable `--comparison LABEL EXTRACTION_DIR` arguments attach counterfactuals. For comparison with the stored table, pass the full benchmark’s `extract_constant32_a15_j8_m0.05_q20` and a new 15-nt extraction of `align_constant24/alignments.bam` using its original fixture and site table.

### Mapping validation

The restricted fixture recovered the intended exact prefixes with 1–15 unmatched 3′ bases and did not assign the artificial 16-base unmatched suffix against that reference. A broader search produced a full-length match for one sequence with a 7-nt unmatched suffix in the restricted search. Another sequence had a shorter inferred suffix in the broad search because the alternative record accounted for more of its sequence. The test suite checks multiple and excessive-hit cases, thresholds, endpoint restrictions, orientations and an independent exhaustive reference search. In a separate comparison over 411 queries and 4,172 reference bases, indexed and exhaustive results agreed on every best prefix, multiplicity and enumerated coordinate. The measured search times were about 2 ms and 0.54 s respectively on that fixture. [Matcher benchmark](benchmark_matcher.tsv)

### Runtime and memory

On the synthetic fixture, the regular two-pass local alignment took under 1 second and extraction under 0.4 seconds. Counting and each annotation run took under 0.3 seconds. Peak single-process RSS remained below about 35 MiB in the measured stages. The entire full sweep occupied approximately 11 MiB including the BAMs, compressed read tables, logs and summaries. These small-input measurements include command-startup costs. The alignment stage uses a temporary SAM with a one-thread budget; with two or more threads it streams into a sorter. Name sorting coordinate-ordered external BAMs may need substantial temporary disk for a library. Mapping memory scales with reference bases and distinct donor queries, their retained hits and coordinate summary keys.

## Regression tests

The existing `python -m unittest discover -s tests -v` suite returned 105 tests, 92 passed and 13 skipped. The skips covered unavailable optional R/DESeq2, modern-Bash legacy checks, Linux-only process monitoring and the separately configured installed-command suite. The first sandboxed run could not write Snakemake’s user cache. A rerun with cache access passed all enabled existing tests. The combined run returned 112 tests, with 99 passed and 13 skipped. The seven fusion tests cover strand, quality, coordinates, CIGAR operations and junctions, site selection, native short-anchor alignment, BAM ambiguity, count conservation, mapping multiplicity, report generation and indexing against exhaustive traversal. A fresh local wheel also ran all six fusion commands from outside the checkout and generated the same sequence matrix and mapping summary as the source run.

## Recommended defaults and next development phase

Use `C,32,0` with 15 nt Bowtie2 seeds, a 20 nt anchor, an 8 nt strict junction, 5% maximum mismatch, MAPQ 20 and Phred 20 for the minimum donor base. Keep exact approved start coordinates. Repeat annotation when evaluating a different transcript reference, retaining the unmodified recovered sequence and reference-scoped ambiguity in every output.

Evaluate endpoint-constrained alignment on a subset of reads that move inward after a junction mismatch or compete with another start. Compare recovery and false positives with the local approach using realistic sequencing errors and decoy transcripts. The initial implementation does not contain a second alignment algorithm. A better placement score can still favor a biologically wrong boundary if donor and acceptor share sequence. Incomplete, repetitive or redundant references and bounded search reporting also limit assignment certainty.

Measure name-sort temporary storage and the second Bowtie2 pass on complete libraries before scaling. Evaluate whether assembly-specific transcript and precursor references improve the ordinary alignment audit. Preserve matching provenance and avoid making a biological conclusion solely from a soft clip, a restricted-reference unique result or a reference-relative unmatched 3′ suffix. A confirmed extension requires independent evidence that the suffix originates in the original RNA and is incompatible with the plausible templates and library artifacts.
