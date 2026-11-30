#!/usr/bin/env python3
"""Standalone analysis of 5′ extensions in trimmed single-end reads."""

import argparse
import subprocess

import fusion_align
import fusion_count
import fusion_extract
import fusion_map
import fusion_report
import fusion_sites
from fusion_common import POPULATIONS, fraction, integer, named_path


positive = integer(1)
nonnegative = integer(0)
mapq = integer(0, 254)


def alignment_io(parser, thread_help):
    parser.add_argument('--reference', required=True, help='Prepared acceptor FASTA')
    parser.add_argument('--sample-id', required=True)
    parser.add_argument('--threads', type=integer(1, 1024), default=1, help=thread_help)
    parser.add_argument('--sort-memory', default='256M', help='SAMtools sort memory per worker')


def parser():
    root = argparse.ArgumentParser(prog='capzyme fusion', description=__doc__)
    operations = root.add_subparsers(dest='operation', required=True)
    fmt = argparse.ArgumentDefaultsHelpFormatter

    p = operations.add_parser('sites', help='Prepare acceptor FASTA and approved starts', formatter_class=fmt)
    p.set_defaults(handler=fusion_sites.run)
    p.add_argument('--reference', required=True, help='Source RNA FASTA, optionally gzip')
    ids = p.add_mutually_exclusive_group(required=True)
    ids.add_argument('--ids', help='Selected exact FASTA IDs, one per line')
    ids.add_argument('--all-references', action='store_true', help='Select every FASTA record')
    p.add_argument('--mode', choices=('annotated', 'user', 'counts', 'unrestricted'), default='annotated')
    p.add_argument('--site-table', help='Explicit positions for user mode')
    p.add_argument('--matrix', help='Conventional capzyme count matrix for counts mode')
    p.add_argument('--site-sample', action='append', default=[], help='Matrix sample column; repeat to select libraries')
    p.add_argument('--min-total-count', type=positive, default=1)
    p.add_argument('--min-sample-count', type=positive, default=1)
    p.add_argument('--min-replicates', type=positive, default=1)
    p.add_argument('--both-strands', action='store_true', help='Enable minus strand in unrestricted mode')

    p = operations.add_parser('align', help='Run Bowtie2 local alignment on complete trimmed FASTQ',
                              formatter_class=fmt)
    p.set_defaults(handler=fusion_align.run)
    alignment_io(p, 'Bowtie2 and sort CPU budget')
    p.add_argument('--fastq', required=True, help='Complete trimmed single-end FASTQ, optionally gzip')
    p.add_argument('--index', required=True, help='Read-only Bowtie2 index prefix built from the prepared FASTA')
    p.add_argument('--score-min', default='C,32,0', help='Bowtie2 minimum local score function')
    p.add_argument('--seed-length', type=integer(4, 32), default=15, help='Bowtie2 seed length')
    p.add_argument('--match-bonus', type=positive, default=2)
    p.add_argument('--mismatch-penalties', default='6,2')
    p.add_argument('--read-gap-penalties', default='5,3')
    p.add_argument('--reference-gap-penalties', default='5,3')
    p.add_argument('--seed', type=nonnegative, default=0, help='Bowtie2 random seed')
    p.add_argument('--both-strands', action='store_true', help='Search both orientations of the prepared FASTA')
    p.add_argument('--alternative-hits', type=integer(0, 100), default=8,
                   help='Maximum hits per read in a second -k pass; 0 disables it')

    p = operations.add_parser('extract', help='Extract and audit 5′ soft-clipped observations', formatter_class=fmt)
    p.set_defaults(handler=fusion_extract.run)
    alignment_io(p, 'CPU budget for each sequential BAM sort')
    p.add_argument('--bam', required=True, help='Fusion local BAM or external single-end local BAM')
    p.add_argument('--sites', required=True, help='Approved acceptor 5′ site TSV')
    p.add_argument('--alternatives', help='Additional name-compatible local alignment BAM')
    p.add_argument('--complete-bam', action='store_true', help='Assert external BAM has every primary trimmed read')
    p.add_argument('--input-read-count', type=nonnegative, help='Independent trimmed FASTQ read count')
    p.add_argument('--aligned-only', action='store_true', help='Omit unaligned read rows; retain their QC totals')
    p.add_argument('--min-donor-length', type=positive, default=1)
    p.add_argument('--min-anchor-length', type=positive, default=20)
    p.add_argument('--min-mapq', type=mapq, default=20)
    p.add_argument('--junction-length', type=positive, default=8)
    p.add_argument('--max-mismatch-fraction', type=fraction, default=0.05)
    p.add_argument('--donor-quality-mode', choices=fusion_extract.DONOR_QUALITY_MODES, default='minimum_per_base')
    p.add_argument('--min-donor-phred', type=integer(0, 93), metavar='Q', default=argparse.SUPPRESS,
                   help='Minimum Phred in minimum_per_base mode (default: 20)')
    p.add_argument('--max-donor-expected-errors', type=float, metavar='ERRORS', default=argparse.SUPPRESS,
                   help='Required nonnegative error limit in expected_errors mode')
    p.add_argument('--allow-ambiguous-acceptor', action='store_true',
                   help='Allow high confidence with same donor and tied approved acceptor sites')
    p.add_argument('--ordinary-bam', type=named_path, action='append', default=[],
                   help='Optional NAME=PATH contiguous-alignment evidence; repeat for multiple BAMs')
    p.add_argument('--ordinary-sample-alias', action='append', default=[],
                   help='Explicit allowed @RG SM alias for ordinary BAMs')
    p.add_argument('--contiguous-mapq', type=mapq, default=20)
    p.add_argument('--contiguous-coverage', type=fraction, default=1.0)
    p.add_argument('--contiguous-mismatch-fraction', type=fraction, default=0.05)
    p.add_argument('--keep-contiguous', action='store_true', help='Retain convincing alternatives in high confidence')

    p = operations.add_parser('count', help='Count exact sequences and audit read accounting', formatter_class=fmt)
    p.set_defaults(handler=fusion_count.run)
    p.add_argument('--extraction', type=named_path, action='append', required=True,
                   help='SAMPLE=DIR from fusion extract; repeat in sample-column order')

    p = operations.add_parser('map', help='Annotate exact sequences within a named reference search',
                              formatter_class=fmt)
    p.set_defaults(handler=fusion_map.run)
    p.add_argument('--counts', required=True, help='Exact-sequence count matrix')
    p.add_argument('--reference', required=True, help='One uncollapsed search FASTA, optionally gzip')
    p.add_argument('--search-id', required=True, help='Stable name identifying the reference search')
    p.add_argument('--population', choices=POPULATIONS, default='high_confidence')
    p.add_argument('--mode', choices=('exact', 'prefix'), default='prefix',
                   help='Prefix mode searches full-length exact first, then the longest exact 5′ prefix')
    p.add_argument('--min-mapping-length', type=positive, default=15)
    p.add_argument('--min-templated-length', type=positive, default=15)
    p.add_argument('--max-extension-length', type=nonnegative, default=15)
    p.add_argument('--max-hits', type=positive, default=100, help='Maximum coordinates listed per donor')
    p.add_argument('--all-placements', action='store_true',
                   help='Also export every qualifying placement, including shorter prefixes')
    p.add_argument('--both-strands', action='store_true', help='Search both orientations of the donor FASTA')
    p.add_argument('--start-mode', choices=('any', 'first', 'user'), default='any')
    p.add_argument('--donor-sites', help='Approved donor starts for user mode')

    p = operations.add_parser('report', help='Produce QC TSVs and a static HTML report', formatter_class=fmt)
    p.set_defaults(handler=fusion_report.run)
    p.add_argument('--count-dir', required=True, help='Completed fusion count directory')
    p.add_argument('--map-dir', action='append', default=[], help='Completed fusion map directory; repeat as needed')

    for child in operations.choices.values():
        child.add_argument('-o', '--output-dir', required=True, help='New directory outside the source checkout')
    return root


def main():
    root = parser()
    args = root.parse_args()
    try:
        args.handler(args)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        root.exit(1, f'capzyme fusion: {exc}\n')
    except KeyboardInterrupt:
        root.exit(130, '\nInterrupted. Use a new output directory to retry.\n')


if __name__ == '__main__':
    main()
