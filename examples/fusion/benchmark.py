#!/usr/bin/env python3
"""Generate and benchmark artificial CapZyme fusion reads. Requires no research data."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
import sys
import time
from types import SimpleNamespace


ROOT = Path(__file__).resolve().parents[2]
BASES = 'ACGT'


def rc(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def altered(base):
    return BASES[(BASES.index(base)+1) % 4]


def tsv(path, header, rows):
    with path.open('w', newline='') as file:
        writer = csv.writer(file, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def generate(directory):
    directory.mkdir(parents=True, exist_ok=False)
    rng = random.Random(906123)

    def dna(size):
        return ''.join(rng.choices(BASES, k=size))

    alpha, beta, reverse, overlap = (dna(180) for _ in range(4))
    wt = dna(48)
    paralog = beta[:27]+dna(153)
    refs = {'alpha': alpha, 'beta': beta, 'beta_partial': paralog, 'reverse': reverse,
            'overlap': overlap, 'exact_copy': overlap, 'overlap_context': 'A'+overlap}
    (directory/'acceptors.fa').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in refs.items()))
    (directory/'acceptors.ids').write_text('\n'.join(refs)+'\n')
    sites = [('alpha', '+', 1), ('alpha', '+', 91), ('beta', '+', 1), ('beta_partial', '+', 1),
             ('reverse', '-', 180), ('overlap', '+', 1), ('exact_copy', '+', 1),
             ('overlap_context', '+', 1)]
    tsv(directory/'sites.tsv', ('reference_id', 'strand', 'position_5p'), sites)
    truth, fastq, ordinary = [], [], []

    def read(name, donor, anchor, ref='alpha', pos=1, sign='+', kind='fusion', tail='', low=False):
        seq = donor+anchor+tail
        quality = ('!' if low else 'I')+'I'*(len(seq)-1)
        truth.append((name, kind, donor, len(donor), len(anchor), len(seq), ref, sign, pos))
        fastq.append(f'@{name}\n{seq}\n+\n{quality}\n')
        if kind in ('contiguous', 'precursor'):
            ordinary.append(f'{name}\t0\tbackground\t1\t60\t{len(seq)}M\t*\t0\t0\t{seq}\t{quality}\tNM:i:0\n')

    for donor_length in range(1, 61):
        for anchor_length in (15, 20, 25, 30, 40):
            for rep in range(6):
                sequence = dna(donor_length)
                read(f'grid_{donor_length:02d}_{anchor_length:02d}_{rep}', sequence, alpha[:anchor_length])
    for read_length in (75, 76):
        for donor_length in range(1, 61):
            for rep in range(6):
                read(f'l{read_length}_{donor_length:02d}_{rep}', dna(donor_length), alpha[:read_length-donor_length])
    for size in range(15, 77):
        read(f'ordinary_{size}', '', alpha[:size], kind='ordinary')
    read('unapproved', dna(23), alpha[70:115], pos=71, kind='unapproved')
    read('internal', dna(23), alpha[90:134], pos=91)
    read('reverse', dna(23), rc(reverse)[:52], ref='reverse', pos=180, sign='-')
    read('junction_mm', dna(23), alpha[:2]+altered(alpha[2])+alpha[3:52], kind='junction_error')
    read('anchor_mm', dna(23), alpha[:21]+altered(alpha[21])+alpha[22:52])
    read('anchor_mm2', dna(23), alpha[:17]+altered(alpha[17])+alpha[18:23]+altered(alpha[23])+alpha[24:52])
    read('anchor_mm3', dna(23), alpha[:14]+altered(alpha[14])+alpha[15:22]+altered(alpha[22])
         +alpha[23:32]+altered(alpha[32])+alpha[33:52])
    read('junction_ins', dna(23), alpha[:3]+altered(alpha[3])+alpha[3:52], kind='junction_error')
    read('junction_del', dna(23), alpha[:3]+alpha[4:53], kind='junction_error')
    read('anchor_ins', dna(23), alpha[:13]+altered(alpha[13])+alpha[13:52])
    read('anchor_del', dna(23), alpha[:16]+alpha[17:53])
    read('low_quality', dna(23), alpha[:52], kind='low_quality', low=True)
    read('ambiguous_same_clip', dna(23)+'C', overlap[:50], ref='overlap', kind='ambiguous')
    read('junction_overlap', dna(22)+'A', overlap[:50], ref='overlap', kind='ambiguous')
    read('partial_tie', dna(23), beta[:24], ref='beta', kind='ambiguous')
    read('contiguous', dna(23), alpha[:52], kind='contiguous')
    read('precursor', dna(23), alpha[:52], kind='precursor')
    read('residual_adapter', wt, alpha[:25], tail='AGATCGGAAG', kind='adapter')
    with (directory/'reads.fq').open('w') as file:
        file.writelines(fastq)
    with (directory/'ordinary.sam').open('w') as file:
        file.write('@HD\tVN:1.6\n@SQ\tSN:background\tLN:180\n@RG\tID:fixture\tSM:fixture\n')
        file.writelines(ordinary)
    tsv(directory/'truth.tsv', ('read_id', 'kind', 'donor', 'donor_length', 'anchor_length', 'read_length',
                               'reference_id', 'strand', 'position_5p'), truth)

    prefix = wt[:19]
    extension_sequences = [prefix+altered(wt[19])+('T'*(i-1)) for i in range(1, 17)]
    exact_elsewhere = extension_sequences[6]
    donor_refs = {'template': wt, 'duplicated': 'GATTACAGATTACAGATCC',
                  'duplicated_2': 'GATTACAGATTACAGATCC', 'many': 'A'*60}
    (directory/'donors_restricted.fa').write_text(''.join(f'>{n}\n{s}\n' for n, s in donor_refs.items()))
    donor_refs['exact_elsewhere'] = exact_elsewhere
    (directory/'donors.fa').write_text(''.join(f'>{n}\n{s}\n' for n, s in donor_refs.items()))
    queries = set([wt[:22], 'GATTACAGATTACAGATCC', 'A', 'A'*15, dna(28), *extension_sequences])
    tsv(directory/'annotation_input.tsv', ('sequence', 'length', 'fixture'),
        ((q, len(q), i) for i, q in enumerate(sorted(queries), 1)))
    annotation = [(wt[:22], 'exact', 22), ('GATTACAGATTACAGATCC', 'exact', 19),
                  ('A', 'below_min_length', ''), ('A'*15, 'exact', 15)]
    annotation.extend((q, 'prefix_extension' if i <= 15 else 'unmapped', 19 if i <= 15 else '')
                      for i, q in enumerate(extension_sequences, 1))
    tsv(directory/'annotation_truth.tsv', ('sequence', 'restricted_result', 'templated_length'), annotation)


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as file:
        return list(csv.DictReader(file, delimiter='\t'))


def scores(truth, observations, output):
    by_name = {row['read_id']: row for row in observations}
    labels = [(rule, [row for row in truth if predicate(row)]) for rule, predicate in (
        ('all', lambda row: True),
        ('75_76nt', lambda row: row['read_id'].startswith(('l75_', 'l76_'))),
        ('grid', lambda row: row['read_id'].startswith('grid_')),
    )]
    groups = {}
    for label, records in labels:
        groups[label, '', ''] = records
    for row in truth:
        if row['read_id'].startswith(('l75_', 'l76_')):
            groups.setdefault((row['read_length'], row['donor_length'], row['anchor_length']), []).append(row)
    for (name, donor_size, anchor_size), records in groups.items():
        observed = [(record, by_name[record['read_id']]) for record in records]
        expected = sum(t['kind'] == 'fusion' for t, _ in observed)
        called = sum(r['qc_status'] == 'high_confidence' for _, r in observed)
        tp = sum(t['kind'] == 'fusion' and r['qc_status'] == 'high_confidence' for t, r in observed)
        exact = sum(t['kind'] == 'fusion' and r['qc_status'] == 'high_confidence'
                    and r['extracted_seq'] == t['donor'] for t, r in observed)
        junction = sum(t['kind'] == 'fusion' and r['qc_status'] == 'high_confidence'
                       and r['extracted_length'] == t['donor_length']
                       and r['acceptor_5p'] == t['position_5p'] for t, r in observed)
        assignment = sum(t['kind'] == 'fusion' and r['qc_status'] == 'high_confidence'
                         and (r['acceptor_id'], r['acceptor_strand'], r['acceptor_5p']) ==
                         (t['reference_id'], t['strand'], t['position_5p']) for t, r in observed)
        errors = [int(r['extracted_length']) - int(t['donor_length']) for t, r in observed
                  if t['kind'] == 'fusion' and r['qc_status'] == 'high_confidence']
        ordinary = sum(t['kind'] == 'ordinary' for t, _ in observed)
        false_ordinary = sum(t['kind'] == 'ordinary' and r['qc_status'] == 'high_confidence' for t, r in observed)
        ambiguous = sum(t['kind'] == 'ambiguous' and r['acceptor_assignment_status'].startswith('ambiguous')
                        for t, r in observed)
        # Yield counts as well as rates so small strata remain interpretable.
        output.append((name, donor_size, anchor_size, expected, called, tp, exact, junction, assignment,
                       sum(map(abs, errors)), min(errors, default=''), max(errors, default=''),
                       ordinary, false_ordinary, ambiguous, tp/expected if expected else '',
                       tp/called if called else '', exact/expected if expected else '',
                       false_ordinary/ordinary if ordinary else ''))


def benchmark_matchers(fixture, directory):
    # Check the seed index against direct reference traversal and measure both.
    sys.path.insert(0, str(ROOT/'workflow/scripts'))
    from fusion_common import fasta
    from fusion_map import Matches, search

    refs = fasta(fixture/'donors.fa')
    rng = random.Random(43791)
    refs.update({f'artificial{i}': ''.join(rng.choices(BASES, k=500)) for i in range(8)})
    sequences = {row['sequence'] for row in rows(fixture/'annotation_input.tsv')}
    for ref in refs.values():
        for start in range(0, len(ref)-23, 20):
            sequences.add(ref[start:start+22])
            sequences.add(ref[start:start+20]+altered(ref[start+20])+'T')
    sequences = sorted(sequences)
    args = SimpleNamespace(mode='prefix', start_mode='any', min_mapping_length=15,
                           min_templated_length=15, max_extension_length=15,
                           both_strands=False, max_hits=5)
    indexed = {seq: Matches() for seq in sequences}
    start = time.monotonic()
    search(indexed, refs, args, set())
    indexed_seconds = time.monotonic() - start
    start = time.monotonic()
    errors = 0
    for query in sequences:
        best, hits = 0, []
        for name, ref in sorted(refs.items()):
            for offset in range(len(ref)):
                length = 0
                for observed, expected in zip(query, ref[offset:offset+len(query)]):
                    if observed != expected:
                        break
                    length += 1
                if length < 15 or len(query)-length > 15 or length < best:
                    continue
                if length > best:
                    best, hits = length, []
                hits.append((name, '+', offset+1, offset+length))
        actual = indexed[query]
        errors += (best, len(hits), hits[:5]) != (actual.best, actual.count, actual.hits)
    exhaustive_seconds = time.monotonic() - start
    tsv(directory/'matcher_benchmark.tsv',
        ('queries', 'reference_bases', 'indexed_seconds', 'exhaustive_seconds', 'disagreements'),
        [(len(sequences), sum(map(len, refs.values())), indexed_seconds, exhaustive_seconds, errors)])
    if errors:
        raise RuntimeError('Indexed and exhaustive mapping disagree')


def benchmark(directory, full):
    directory.mkdir(parents=True, exist_ok=False)
    fixture = directory/'fixture'
    generate(fixture)
    runner = [sys.executable, '-m', 'capzyme_cli', 'fusion']
    timing, commands = [], []

    def call(label, base, *args):
        command = [*base, *map(str, args)]
        measure = (
            'import resource, subprocess, sys; '
            'code = subprocess.call(sys.argv[1:]); '
            'rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss; '
            'print("peak_rss_bytes", rss * (1 if sys.platform == "darwin" else 1024)); '
            'sys.exit(code)'
        )
        start = time.monotonic()
        log = directory/f'{label}.log'
        with log.open('w') as file:
            code = subprocess.run([sys.executable, '-c', measure, *command], cwd=ROOT,
                                  stdout=file, stderr=subprocess.STDOUT).returncode
        commands.append({'id': label, 'argv': command, 'exit_status': code})
        (directory/'commands.json').write_text(json.dumps(commands, indent=2)+'\n')
        if code:
            raise RuntimeError(f'Benchmark command failed; see {log}')
        peak = None
        for line in log.read_text().splitlines():
            if line.startswith('peak_rss_bytes '):
                peak = int(line.split()[1])
        timing.append((label, time.monotonic()-start, peak))

    sites = directory/'sites'
    call('sites', runner, 'sites', '--reference', fixture/'acceptors.fa', '--ids', fixture/'acceptors.ids',
         '--mode', 'user', '--site-table', fixture/'sites.tsv', '-o', sites)
    reference = sites/'acceptors.fa'
    index = directory/'acceptors'
    call('index', ['bowtie2-build'], reference, index)
    bam = directory/'ordinary.bam'
    call('ordinary', ['samtools', 'view', '-bo'], bam, fixture/'ordinary.sam')
    scoring = [('constant32', 'C,32,0', 15), ('bowtie_default', 'G,20,8', 20),
               ('constant24', 'C,24,0', 12), ('constant40', 'C,40,0', 15),
               ('bowtie_score_seed15', 'G,20,8', 15)] if full else [('constant32', 'C,32,0', 15)]
    conditions = [(20, 8, 0.05, 20)]
    if full:
        conditions += [(n, 8, 0.05, 20) for n in (15, 25, 30)]
        conditions += [(20, n, 0.05, 20) for n in (5, 10, 15)]
        conditions += [(20, 8, m, 20) for m in (0, 0.025, 0.10)]
        conditions += [(20, 8, 0.05, q) for q in (0, 10, 30)]
    result = []
    truth = rows(fixture/'truth.tsv')
    challenge = {row['read_id']: row for row in truth
                 if not row['read_id'].startswith(('grid_', 'l75_', 'l76_', 'ordinary_'))}
    for label, score, seed in scoring:
        align = directory/f'align_{label}'
        call(f'align_{label}', runner, 'align', '--fastq', fixture/'reads.fq', '--reference', reference,
             '--index', index, '--sample-id', 'fixture', '--score-min', score, '--seed-length', seed,
             '--both-strands', '--threads', '2', '-o', align)
        for anchor, junction, mismatch, mapq in conditions if label == 'constant32' else conditions[:1]:
            stem = f'{label}_a{anchor}_j{junction}_m{mismatch}_q{mapq}'
            extract = directory/f'extract_{stem}'
            call(f'extract_{stem}', runner, 'extract', '--bam', align/'alignments.bam', '--reference', reference,
                 '--sites', sites/'acceptor_sites.tsv', '--sample-id', 'fixture', '--ordinary-bam', f'RNA={bam}',
                 '--min-anchor-length', anchor, '--junction-length', junction, '--max-mismatch-fraction',
                 mismatch, '--min-mapq', mapq, '-o', extract)
            observations = rows(extract/'fusion_reads.tsv.gz')
            metrics = []
            scores(truth, observations, metrics)
            result.extend((label, score, seed, anchor, junction, mismatch, mapq, *row) for row in metrics)
            if label == 'constant32' and (anchor, junction, mismatch, mapq) == conditions[0]:
                benchmark_count, nominal = directory/'counts', extract
                fields = ('read_id', 'kind', 'donor', 'extracted_seq', 'acceptor_id',
                          'acceptor_5p', 'cigar', 'mapq', 'qc_status', 'qc_reason')
                case_rows = (challenge[row['read_id']] | row for row in observations if row['read_id'] in challenge)
                tsv(directory/'challenge_cases.tsv', fields, ([row[key] for key in fields] for row in case_rows))
    call('count', runner, 'count', '--extraction', f'fixture={nominal}', '-o', benchmark_count)
    for label, counts, population, reference in (
        ('example', benchmark_count/'donor_counts.tsv', 'high_confidence', fixture/'donors.fa'),
        ('restricted', fixture/'annotation_input.tsv', 'high_confidence', fixture/'donors_restricted.fa'),
        ('broad', fixture/'annotation_input.tsv', 'high_confidence', fixture/'donors.fa'),
    ):
        call(f'map_{label}', runner, 'map', '--counts', counts, '--population', population,
             '--reference', reference, '--search-id', label, '--max-hits', '5', '-o', directory/f'map_{label}')
    call('report', runner, 'report', '--count-dir', benchmark_count, '--map-dir', directory/'map_example',
         '-o', directory/'report')
    restricted = {r['sequence']: r for r in rows(directory/'map_restricted/donor_mapping_summary.tsv')}
    broad = {r['sequence']: r for r in rows(directory/'map_broad/donor_mapping_summary.tsv')}
    checks = []
    for item in rows(fixture/'annotation_truth.tsv'):
        seq = item['sequence']
        expected = item['restricted_result']
        actual = restricted[seq]['mapping_type'] or restricted[seq]['status']
        checks.append((seq, expected, actual, item['templated_length'], restricted[seq]['templated_length'],
                       broad[seq]['mapping_type'] or broad[seq]['status']))
        if actual != expected or item['templated_length'] != restricted[seq]['templated_length']:
            raise RuntimeError(f'Mapping truth disagreement for {seq}')
    tsv(directory/'mapping_checks.tsv', ('sequence', 'expected', 'restricted', 'expected_templated_length',
                                         'templated_length', 'broad'), checks)
    tsv(directory/'metrics.tsv', ('score_id', 'score_min', 'seed_length', 'min_anchor', 'strict_junction',
                                 'max_mismatch_fraction', 'min_mapq', 'stratum', 'donor_length',
                                 'true_anchor_length', 'expected_fusions', 'called_high_confidence',
                                 'true_positives', 'exact_donors', 'exact_junctions', 'exact_assignments',
                                 'donor_length_absolute_error_sum', 'min_donor_length_error',
                                 'max_donor_length_error', 'ordinary_reads', 'ordinary_false_positives',
                                 'ambiguous_cases_flagged', 'sensitivity', 'precision',
                                 'exact_donor_sensitivity', 'ordinary_false_positive_rate'), result)
    tsv(directory/'resources.tsv', ('stage', 'wall_seconds', 'peak_rss_bytes'), timing)
    benchmark_matchers(fixture, directory)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output_dir', type=Path)
    parser.add_argument('--generate-only', action='store_true')
    parser.add_argument('--full', action='store_true', help='Run scoring and threshold sweeps')
    args = parser.parse_args()
    out = args.output_dir.resolve()
    if out == ROOT or ROOT in out.parents:
        parser.error('Choose a new directory outside the checkout')
    if args.generate_only:
        generate(out)
    else:
        benchmark(out, args.full)
