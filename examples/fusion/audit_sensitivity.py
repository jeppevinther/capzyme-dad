#!/usr/bin/env python3
"""Audit missed fixed-length synthetic reads and stratify sensitivity by known dimensions."""

import argparse
from collections import Counter
from pathlib import Path

from benchmark import rows, tsv


DEFAULT_EXTRACTION = 'extract_constant32_a20_j8_m0.05_q20'
FIXED = {'l75': '75', 'l76': '76'}


def observations(directory):
    return {row['read_id']: row for row in rows(directory/'fusion_reads.tsv.gz')}


def recovered(truth, observation):
    return (observation['qc_status'] == 'high_confidence'
            and observation['extracted_seq'] == truth['donor']
            and (observation['acceptor_id'], observation['acceptor_strand'], observation['acceptor_5p'])
            == (truth['reference_id'], truth['strand'], truth['position_5p']))


def audit(benchmark, output, comparison):
    obs = observations(benchmark/DEFAULT_EXTRACTION)
    comparisons = [(name, observations(path)) for name, path in comparison]
    strata = Counter()
    misses = []
    for truth in rows(benchmark/'fixture/truth.tsv'):
        name = truth['read_id']
        design = name.split('_', 1)[0]
        if design not in {*FIXED, 'grid'}:
            continue
        row = obs[name]
        good = recovered(truth, row)
        cohort = f'fixed_{FIXED[design]}' if design in FIXED else 'anchor_grid'
        key = (cohort, int(truth['donor_length']), int(truth['anchor_length']))
        strata[*key, 'n'] += 1
        strata[*key, 'recovered'] += good
        if design in FIXED and not good:
            comparison_calls = [int(recovered(truth, comp[name])) for _, comp in comparisons]
            misses.append((name, *key, truth['read_length'], row['cigar'], row['anchor_length'],
                           row['mapq'], row['alignment_score'], row['qc_reason'],
                           int(row['extracted_seq'] == truth['donor']), *comparison_calls))
    output.mkdir(parents=True, exist_ok=False)
    tsv(output/'benchmark_missed.tsv',
        ('read_id', 'cohort', 'true_donor_length', 'true_anchor_length', 'read_length',
         'reported_cigar', 'observed_anchor_length', 'mapq', 'alignment_score', 'qc_reason',
         'donor_extracted_exactly', *(name for name, _ in comparisons)), misses)
    dimensions = sorted({key[:3] for key in strata})
    tsv(output/'benchmark_sensitivity.tsv',
        ('cohort', 'donor_length', 'anchor_length', 'tested', 'recovered', 'sensitivity'),
        ((*key, strata[*key, 'n'], strata[*key, 'recovered'],
          strata[*key, 'recovered']/strata[*key, 'n']) for key in dimensions))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('benchmark_dir', type=Path)
    parser.add_argument('output_dir', type=Path)
    parser.add_argument('--comparison', action='append', nargs=2, metavar=('LABEL', 'EXTRACTION_DIR'),
                        default=[], help='Record exact recovery for an additional extraction')
    args = parser.parse_args()
    audit(args.benchmark_dir, args.output_dir,
          [(name, Path(path)) for name, path in args.comparison])
