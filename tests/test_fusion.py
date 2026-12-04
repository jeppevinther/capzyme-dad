"""Regression and integration tests for the standalone fusion namespace."""

import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'workflow/scripts'))

from fusion_bam import Record, cigar_ops
from fusion_common import reverse_complement
from fusion_extract import donor_quality_policy, inspect
from fusion_map import Matches, search


def tsv(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as file:
        return list(csv.DictReader(file, delimiter='\t'))


class CigarTests(unittest.TestCase):
    def test_legacy_quality_policy_matches_implicit_and_explicit_default(self):
        self.assertEqual(donor_quality_policy({'min_donor_phred': 20}), donor_quality_policy({}))
        self.assertEqual(donor_quality_policy({}), donor_quality_policy({'donor_quality_mode': 'minimum_per_base'}))
        with self.assertRaisesRegex(ValueError, 'finite nonnegative'):
            donor_quality_policy({'donor_quality_mode': 'expected_errors', 'max_donor_expected_errors': float('nan')})

    def test_biological_coordinates_and_junction_quality(self):
        reference = 'ACGTCATGCCATGAGAACCGTTCAATGG'
        seq = 'TG'+reference[4:24]+'ACG'
        record = Record('r', 16, 'r', 5, 60, '2S20M3S', seq, 'H'*22+'ABC', {})
        hit = inspect(record, record, {'r': reference}, 8)
        self.assertEqual(hit.site, ('r', '-', 24))
        self.assertEqual(hit.extracted_seq, 'CGT')
        self.assertEqual(hit.extracted_quality, 'CBA')
        self.assertEqual((hit.clip_3p_length, hit.junction_exact_length), (2, 20))

    def test_insertions_deletions_and_ambiguous_bases(self):
        ref = 'AGCATGTCAGTTCACGTCAGCAATGTCC'
        for cigar, expected_junction, expected_indels, anchor in (
            ('2S4M1I20M', 1, 1, ref[:4]+'G'+ref[4:24]),
            ('2S12M1I12M', 0, 1, ref[:12]+'G'+ref[12:24]),
            ('2S3M2D20M', 2, 2, ref[:3]+ref[5:25]),
            ('2S8M2D14M', 0, 2, ref[:8]+ref[10:24]),
            ('2S24M', 0, 0, 'N'+ref[1:24]),
        ):
            record = Record('r', 0, 'r', 1, 60, cigar, 'AC'+anchor, 'I'*(2+len(anchor)), {})
            hit = inspect(record, record, {'r': ref}, 8)
            self.assertEqual((hit.junction_indels, hit.anchor_indels), (expected_junction, expected_indels))
            self.assertEqual(hit.anchor_ambiguous_bases, anchor.startswith('N'))
            self.assertEqual(hit.extracted_seq, 'AC')
        with self.assertRaisesRegex(ValueError, 'invalid_cigar'):
            cigar_ops('2S0M')
        for cigar, seq, reason in [('1H24M', ref[:24], 'hard_clipping'),
                                   ('24M', '*', 'missing_sequence'),
                                   ('4M5N10M', ref[:14], 'unsupported_cigar')]:
            record = Record('r', 0, 'r', 1, 60, cigar, seq, '*', {})
            self.assertEqual(inspect(record, record, {'r': ref}, 8).error, reason)

    def test_missing_secondary_sequence_uses_the_primary_orientation(self):
        ref = 'AGCATGTCAGTTCACGTCAGCAATGTCC'
        seq = 'AC'+reverse_complement(ref[-24:])
        primary = Record('r', 0, 'original', 1, 30, '2S24M', seq, 'IJ'+'H'*24, {})
        other = Record('r', 272, 'reverse', len(ref)-23, 255, '24M2S', '*', '*', {})
        hit = inspect(other, primary, {'reverse': ref}, 8)
        self.assertEqual((hit.extracted_seq, hit.extracted_quality, hit.acceptor_5p), ('AC', 'IJ', len(ref)))


class MapTests(unittest.TestCase):
    def test_all_placements_preserves_shorter_prefixes_and_best_coordinate_counts(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            donor = 'ACAGCGGCCTTAAGCCG'
            reference = root/'targets.fa'
            reference.write_text(f'>a_exact\n{donor}\n>b_short\n{donor[:-2]}\n')
            counts = root/'counts.tsv'
            counts.write_text(f'sequence\tlength\tsample\n{donor}\t{len(donor)}\t4\n')
            out = root/'mapping'
            result = subprocess.run([sys.executable, '-m', 'capzyme_cli', 'fusion', 'map',
                '--counts', str(counts), '--reference', str(reference), '--search-id', 'search',
                '--all-placements', '--max-hits', '1', '-o', str(out)], cwd=ROOT, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            placements = tsv(out/'all_donor_placements.tsv.gz')
            self.assertEqual((out/'all_donor_placements.tsv.gz').read_bytes()[4:8], b'\0'*4)
            self.assertEqual([(r['reference_id'],r['mapping_type'],r['reference_boundary_limited']) for r in placements],
                             [('a_exact','exact','0'),('b_short','prefix_extension','1')])
            rows = tsv(out/'donor_intervals.tsv')
            self.assertEqual([(r['reference_id'],r['reads']) for r in rows], [('a_exact','4')])

    def test_index_agrees_with_exhaustive_reference_search(self):
        rng = random.Random(9746)
        refs = {'a': ''.join(rng.choices('ACGT', k=151)),
                'b': 'AC'*33+'ACCATGCA'*5, 'c': 'ACATGNNAGG'}
        sequences = {'AC', 'ACAC', 'ACACT', 'GTGTG', 'ACGTN', 'T'}
        for reference in refs.values():
            for i in range(len(reference) - 8):
                sequences.add(reference[i:i+7])
                sequences.add(reference[i:i+6]+'C')
        approved = {(name, sign, p) for name, seq in refs.items()
                    for p in (1, 3, 4, len(seq)) for sign in ('+', '-')}
        for mode in ('exact', 'prefix'):
            for start_mode in ('any', 'first', 'user'):
                args = SimpleNamespace(mode=mode, start_mode=start_mode, min_mapping_length=4,
                                       min_templated_length=3, max_extension_length=3,
                                       both_strands=True, max_hits=3)
                result = {seq: Matches() for seq in sorted(sequences)}
                search(result, refs, args, approved)
                for seq, actual in result.items():
                    valid = []
                    if set(seq) <= set('ACGT'):
                        for ref, full in refs.items():
                            for sign, template in (('+', full), ('-', reverse_complement(full))):
                                for offset in range(len(template)):
                                    start = offset+1 if sign == '+' else len(full)-offset
                                    if start_mode == 'first' and offset or start_mode == 'user' and (ref, sign, start) not in approved:
                                        continue
                                    exact = 0
                                    for a, b in zip(seq, template[offset:]):
                                        if a != b:
                                            break
                                        exact += 1
                                    if exact == len(seq):
                                        include = exact >= args.min_mapping_length
                                    else:
                                        include = (mode == 'prefix' and exact >= args.min_templated_length
                                                   and len(seq)-exact <= args.max_extension_length)
                                    if include:
                                        end = start + (exact - 1) * (1 if sign == '+' else -1)
                                        valid.append((exact, (ref, sign, start, end)))
                    best = max((match[0] for match in valid), default=0)
                    hits = [hit for size, hit in valid if size == best]
                    self.assertEqual((actual.best, actual.count, actual.hits),
                                     (best, len(hits), hits[:args.max_hits]), (mode, start_mode, seq))


@unittest.skipUnless(shutil.which('samtools'), 'SAMtools required')
class FusionIntegration(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        rng = random.Random(743)
        self.seq = ''.join(rng.choices('ACGT', k=64))
        self.reference = self.path/'source.fa'
        self.reference.write_text(f'>rna\n{self.seq}\n>identical\n{self.seq}\n>different\n'+'A'*64+'\n')

    def call(self, *args, ok=True):
        process = subprocess.run([sys.executable, '-m', 'capzyme_cli', 'fusion', *map(str, args)],
                                 cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(process.returncode == 0, ok, process.stdout+process.stderr)
        return process

    def bam(self, name, rows, dictionary, reference_length=64):
        sam = self.path/f'{name}.sam'
        output = self.path/f'{name}.bam'
        sam.write_text('@HD\tVN:1.6\n'+''.join(f'@SQ\tSN:{entry}\tLN:{reference_length}\n' for entry in dictionary)
                       +'@RG\tID:g\tSM:sample\n'
                       +''.join('\t'.join(map(str, row))+'\n' for row in rows))
        subprocess.run(['samtools', 'view', '-b', '-o', str(output), str(sam)], check=True)
        return output

    def test_flag_handling_is_consistent_across_local_inputs(self):
        sites = self.path/'approved.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\nidentical\t+\t1\n')
        dictionary = ('rna', 'identical', 'different')
        read = 'GT'+self.seq[:24]
        for location in ('main', 'extra'):
            primaries, others = [], []
            for name, flag in (('supplementary', 2048), ('qc_failed', 256 | 512), ('duplicate', 256 | 1024)):
                primaries.append((name, 0, 'rna', 1, 60, '2S24M', '*', 0, 0, read, 'I'*26, 'AS:i:48'))
                others.append((name, flag, 'identical', 1, 60, '2S24M', '*', 0, 0, read, 'I'*26, 'AS:i:48'))
            main = self.bam(location+'-main', primaries + (others if location == 'main' else []), dictionary)
            extra = self.bam(location+'-extra', others if location == 'extra' else [], dictionary)
            out = self.path/location
            self.call('extract', '--sample-id', 'sample', '--bam', main, '--alternatives', extra,
                      '--reference', self.reference, '--sites', sites, '--allow-ambiguous-acceptor', '-o', out)
            rows = {r['read_id']: r for r in tsv(out/'fusion_reads.tsv.gz')}
            self.assertEqual(rows['supplementary']['qc_reason'], 'supplementary_alignment')
            self.assertEqual((rows['qc_failed']['qc_status'], rows['qc_failed']['acceptor_id']),
                             ('high_confidence', 'rna'))
            self.assertEqual(rows['duplicate']['acceptor_assignment_status'], 'ambiguous_acceptor')

    def test_ordinary_missing_evidence_and_negative_evidence_are_distinct(self):
        sites = self.path/'approved.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\n')
        read = 'GT'+self.seq[:24]
        cases = ('absent', 'no_nm', 'no_mapq', 'explicit', 'nm', 'clipped', 'unmapped', 'secondary_only')
        main = self.bam('local', [
            (name, 0, 'rna', 1, 60, '2S24M', '*', 0, 0, read, 'I'*26) for name in cases
        ], ('rna', 'identical', 'different'))
        ordinary = self.bam('ordinary', [
            (name, flag, target, 1 if target != '*' else 0, mq, cigar, '*', 0, 0, read, 'I'*26, *tags)
            for name, flag, target, mq, cigar, tags in (
                ('no_nm', 0, 'rna', 60, '26M', ()),
                ('no_mapq', 0, 'rna', 255, '26=', ()),
                ('explicit', 0, 'rna', 60, '26=', ()),
                ('nm', 0, 'rna', 60, '26M', ('NM:i:0',)),
                ('clipped', 0, 'rna', 60, '2S24M', ()),
                ('unmapped', 4, '*', 0, '*', ()),
                ('secondary_only', 256, 'rna', 60, '26=', ()),
            )
        ], ('rna',))
        # A match wins even if a second BAM lacks the same read. A negative in one
        # BAM does not resolve missing evidence in the other.
        second = self.bam('second', [
            (name, 4, '*', 0, 0, '*', '*', 0, 0, read, 'I'*26)
            for name in ('no_nm', 'clipped', 'unmapped')
        ], ('rna',))
        out = self.path/'extracted'
        self.call('extract', '--sample-id', 'sample', '--bam', main, '--reference', self.reference,
                  '--sites', sites, '--ordinary-bam', f'ONE={ordinary}', '--ordinary-bam', f'TWO={second}', '-o', out)
        rows = {r['read_id']: r for r in tsv(out/'fusion_reads.tsv.gz')}
        for name in ('absent', 'no_nm', 'no_mapq', 'secondary_only'):
            self.assertEqual(rows[name]['contiguous_alignment_status'], 'insufficient_evidence', name)
            self.assertEqual(rows[name]['qc_status'], 'high_confidence', name)
        for name in ('clipped', 'unmapped'):
            self.assertEqual(rows[name]['contiguous_alignment_status'], 'no_contiguous_match', name)
        for name in ('explicit', 'nm'):
            self.assertEqual(rows[name]['contiguous_alignment_status'], 'contiguous_match', name)
            self.assertEqual(rows[name]['qc_reason'], 'contiguous_alternative', name)
        counted = self.path/'counted'
        self.call('count', '--extraction', f'sample={out}', '-o', counted)
        [summary] = tsv(counted/'acceptor_counts.tsv')
        self.assertEqual((summary['contiguous_assessed'], summary['contiguous_insufficient_evidence']), ('4', '4'))

    def test_quality_resolution_uses_available_agreeing_read_evidence(self):
        sites = self.path/'approved.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\nidentical\t+\t1\n')
        dictionary = ('rna', 'identical', 'different')
        read = 'GT'+self.seq[:24]
        high, low = 'IJ'+'I'*24, '!J'+'I'*24
        cases = {'primary_only': (high, '*'), 'alternative_only': ('*', high),
                 'agreement': (high, high), 'none_available': ('*', '*'), 'conflict': (high, low)}
        main = self.bam('main', [(name, 0, 'rna', 1, 60, '2S24M', '*', 0, 0, read, q[0], 'AS:i:48')
                                 for name, q in cases.items()], dictionary)
        extra = self.bam('extra', [(name, 256, 'identical', 1, 60, '2S24M', '*', 0, 0, read, q[1], 'AS:i:48')
                                   for name, q in cases.items()], dictionary)
        for label, options in (('default', ()), ('disabled', ('--donor-quality-mode', 'none'))):
            out = self.path/label
            self.call('extract', '--sample-id', 'sample', '--bam', main, '--alternatives', extra,
                      '--reference', self.reference, '--sites', sites, '--allow-ambiguous-acceptor', *options, '-o', out)
            rows = {r['read_id']: r for r in tsv(out/'fusion_reads.tsv.gz')}
            for name in ('primary_only', 'alternative_only', 'agreement'):
                self.assertEqual((rows[name]['qc_status'], rows[name]['donor_quality_status'],
                                  rows[name]['extracted_quality']), ('high_confidence', 'available', 'IJ'))
            for name, status in (('none_available', 'missing'), ('conflict', 'conflicting')):
                self.assertEqual((rows[name]['donor_quality_status'], rows[name]['extracted_quality']), (status, ''))
                self.assertEqual(rows[name]['qc_status'], 'rejected' if label == 'default' else 'high_confidence')
            if label == 'default':
                self.assertEqual(rows['conflict']['qc_reason'], 'conflicting_donor_quality')

    def test_aligned_only_reconciles_omitted_rows_and_input_denominators(self):
        sites = self.path/'approved.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\n')
        read = 'GT'+self.seq[:24]
        main = self.bam('main', [
            ('mapped', 0, 'rna', 1, 60, '2S24M', '*', 0, 0, read, 'I'*26),
            ('unmapped', 4, '*', 0, 0, '*', '*', 0, 0, read, 'I'*26),
        ], ('rna', 'identical', 'different'))
        out = self.path/'extracted'
        self.call('extract', '--sample-id', 'sample', '--bam', main, '--reference', self.reference,
                  '--sites', sites, '--complete-bam', '--aligned-only', '-o', out)
        qc_path, methods_path = out/'qc.json', out/'methods.json'
        original_qc = qc_path.read_text()
        methods = json.loads(methods_path.read_text())
        self.assertEqual(json.loads(original_qc)['omitted_unaligned_reads'], 1)
        self.call('count', '--extraction', f'sample={out}', '-o', self.path/'valid')
        for label, changes, message in (
            ('input', {'counts': {'bam_reads': 3, 'rejected': 2}}, 'Trimmed-input denominator'),
            ('rejected', {'counts': {'rejected': 2}}, '/rejected'),
            ('omitted', {'omitted_unaligned_reads': 0}, 'Invalid omitted unaligned read count'),
            ('reasons', {'candidate_rejections': {'short_donor': 1}}, 'candidate rejection reasons'),
            ('legacy', {}, None),
        ):
            qc = json.loads(original_qc)
            qc['counts'].update(changes.get('counts', {}))
            qc.update({key: value for key, value in changes.items() if key != 'counts'})
            if label == 'legacy':
                del qc['omitted_unaligned_reads']
            qc_path.write_text(json.dumps(qc))
            methods['outputs_sha256']['qc.json'] = hashlib.sha256(qc_path.read_bytes()).hexdigest()
            methods_path.write_text(json.dumps(methods))
            result = self.call('count', '--extraction', f'sample={out}', '-o', self.path/label, ok=message is None)
            if message:
                self.assertIn(message, result.stderr)

    def test_alternative_only_alignment_survives_aligned_only_and_counts(self):
        reference = self.path/'rna.fa'
        reference.write_text(f'>rna\n{self.seq}\n')
        sites = self.path/'approved.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\n')
        read = 'GT'+self.seq[:24]
        primary = self.bam('primary', [
            ('r', 4, '*', 0, 0, '*', '*', 0, 0, read, 'I'*len(read)),
        ], ('rna',))
        alternate = self.bam('alternate', [
            ('r', 0, 'rna', 1, 60, '2S24M', '*', 0, 0, read, 'I'*len(read), 'AS:i:48'),
        ], ('rna',))
        extracted = self.path/'extracted'
        self.call('extract', '--sample-id', 'sample', '--reference', reference,
                  '--sites', sites, '--bam', primary, '--alternatives', alternate,
                  '--complete-bam', '--aligned-only', '-o', extracted)
        [row] = tsv(extracted/'fusion_reads.tsv.gz')
        self.assertEqual((row['aligned'], row['candidate'], row['qc_reason']), ('1', '1', 'primary_disagreement'))
        qc = json.loads((extracted/'qc.json').read_text())
        self.assertEqual((qc['input_trimmed_reads'], qc['counts']['aligned']), (1, 1))
        counted = self.path/'counted'
        self.call('count', '--extraction', f'sample={extracted}', '-o', counted)
        self.assertEqual(tsv(counted/'donor_counts.tsv'), [])
        self.assertEqual(tsv(counted/'donor_counts_all.tsv'), [{'sequence': 'GT', 'length': '2', 'sample': '1'}])

        # An asserted positive total must be checked even if the ledger has no such rows.
        qc['counts']['high_confidence'] = 1
        qc_path = extracted/'qc.json'
        qc_path.write_text(json.dumps(qc))
        methods_path = extracted/'methods.json'
        methods = json.loads(methods_path.read_text())
        methods['outputs_sha256']['qc.json'] = hashlib.sha256(qc_path.read_bytes()).hexdigest()
        methods_path.write_text(json.dumps(methods))
        result = self.call('count', '--extraction', f'sample={extracted}',
                           '-o', self.path/'bad-count', ok=False)
        self.assertIn('high_confidence: ledger 0, QC 1', result.stderr)

    def test_alternative_only_ties_preserve_high_confidence_and_no_extension(self):
        reference = self.path/'ties.fa'
        reference.write_text(f'>one\n{self.seq}\n>two\n{self.seq}\n')
        sites = self.path/'ties.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\none\t+\t1\ntwo\t+\t1\n')
        cases = [('donor', 'GT'+self.seq[:24], '2S24M'),
                 ('reference', self.seq[:24], '24M')]
        primary = self.bam('primary', [
            (name, 4, '*', 0, 0, '*', '*', 0, 0, seq, 'I'*len(seq))
            for name, seq, _ in cases
        ], ('one', 'two'))
        alternate = self.bam('alternative', [
            (name, flag, target, 1, 60, cigar, '*', 0, 0, seq, 'I'*len(seq), 'AS:i:48')
            for name, seq, cigar in cases for flag, target in ((0, 'one'), (256, 'two'))
        ], ('one', 'two'))
        outputs = []
        for label, extra in (('full', ()), ('aligned', ('--aligned-only',))):
            output = self.path/label
            self.call('extract', '--sample-id', 'sample', '--bam', primary,
                      '--alternatives', alternate, '--reference', reference, '--sites', sites,
                      '--allow-ambiguous-acceptor', '--complete-bam', *extra, '-o', output)
            ledger = tsv(output/'fusion_reads.tsv.gz')
            self.assertEqual([r['qc_status'] for r in ledger], ['high_confidence', 'no_extension'])
            qc = json.loads((output/'qc.json').read_text())
            self.assertEqual(qc['input_trimmed_reads'], 2)
            self.assertEqual([qc['counts'][k] for k in ('aligned', 'anchor_qualified', 'high_confidence', 'no_extension')],
                             [2, 2, 1, 1])
            counted = self.path/f'count-{label}'
            self.call('count', '--extraction', f'sample={output}', '-o', counted)
            outputs.append(tsv(counted/'donor_counts.tsv'))
        self.assertEqual(outputs, [[{'sequence': 'GT', 'length': '2', 'sample': '1'}]]*2)

    def test_single_base_extension_can_be_a_reference_boundary(self):
        # Keep the physical read fixed and move only the annotated reference start.
        read = 'G'+self.seq[:39]
        truncated = self.path/'truncated.fa'
        truncated.write_text(f'>rna\n{self.seq}\n')
        restored = self.path/'restored.fa'
        restored.write_text(f'>rna\nG{self.seq}\n')
        sites = self.path/'sites.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\n')
        for label, reference, cigar in (
            ('truncated', truncated, '1S39M'),
            ('restored', restored, '40M'),
        ):
            bam = self.bam(label, [
                ('read', 0, 'rna', 1, 60, cigar, '*', 0, 0, read, 'I'*len(read), 'NM:i:0'),
            ], ('rna',), reference_length=64 if label == 'truncated' else 65)
            output = self.path/f'out-{label}'
            self.call('extract', '--sample-id', 'sample', '--reference', reference,
                      '--sites', sites, '--bam', bam, '-o', output)
            [row] = tsv(output/'fusion_reads.tsv.gz')
            self.assertEqual(row['anchor_qualified'], '1')
            if label == 'truncated':
                self.assertEqual((row['extracted_seq'], row['qc_status']), ('G', 'high_confidence'))
                self.assertEqual(row['contiguous_alignment_status'], 'not_assessed')
            else:
                self.assertEqual((row['extracted_seq'], row['qc_status']), ('', 'no_extension'))
        output = self.path/'out-truncated-with-ordinary'
        self.call('extract', '--sample-id', 'sample', '--reference', truncated,
                  '--sites', sites, '--bam', self.path/'truncated.bam',
                  '--ordinary-bam', f'RNA={self.path}/restored.bam', '-o', output)
        [row] = tsv(output/'fusion_reads.tsv.gz')
        self.assertEqual((row['extracted_seq'], row['contiguous_alignment_status'], row['qc_reason']),
                         ('G', 'contiguous_match', 'contiguous_alternative'))

    def test_donor_quality_modes_preserve_observed_sequence_and_record_policy(self):
        anchor = self.seq[:24]
        bam = self.bam('quality', [
            ('above_limit', 0, 'rna', 1, 60, '1S24M', '*', 0, 0, 'A'+anchor, '$'+'I'*24),
            ('at_limit', 0, 'rna', 1, 60, '50S24M', '*', 0, 0, 'T'*50+anchor, '5'*50+'I'*24),
            ('below_limit', 0, 'rna', 1, 60, '1S24M', '*', 0, 0, 'C'+anchor, '%'+'I'*24),
            ('missing', 0, 'rna', 1, 60, '1S24M', '*', 0, 0, 'G'+anchor, '*'),
        ], ('rna',))
        sites = self.path/'quality-sites.tsv'
        sites.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\n')
        reference = self.path/'quality.fa'
        reference.write_text(f'>rna\n{self.seq}\n')
        args = ('extract', '--sample-id', 'sample', '--bam', bam, '--reference', reference, '--sites', sites)
        donor_data = {}
        for mode, extra, retained in (
            ('minimum_per_base', [], ['at_limit']),
            ('expected_errors', ['--donor-quality-mode', 'expected_errors', '--max-donor-expected-errors', '0.5'],
             ['at_limit', 'below_limit']),
            ('none', ['--donor-quality-mode', 'none'], ['above_limit', 'at_limit', 'below_limit', 'missing']),
        ):
            out = self.path/mode
            self.call(*args, *extra, '-o', out)
            reads = {row['read_id']: row for row in tsv(out/'fusion_reads.tsv.gz')}
            donor_data[mode] = [(row['extracted_seq'], row['extracted_quality']) for row in reads.values()]
            self.assertEqual([name for name, row in reads.items() if row['qc_status']=='high_confidence'], retained)
            self.assertEqual(float(reads['at_limit']['donor_expected_errors']), 0.5)
            if mode=='expected_errors':
                self.assertEqual(reads['above_limit']['qc_reason'], 'high_donor_expected_errors')
                self.assertEqual(reads['missing']['qc_reason'], 'missing_donor_quality')
            count = self.path/f'count-{mode}'
            self.call('count', '--extraction', f'sample={out}', '-o', count)
            methods = json.loads((count/'methods.json').read_text())['extraction_policy']
            self.assertEqual(methods['donor_quality_mode'], mode)
            self.assertEqual(methods['max_donor_expected_errors'], 0.5 if mode=='expected_errors' else None)
        self.assertTrue(all(data==donor_data['minimum_per_base'] for data in donor_data.values()))
        self.call(*args, '--donor-quality-mode', 'expected_errors', '-o', self.path/'missing-threshold', ok=False)
        self.call(*args, '--donor-quality-mode', 'none', '--min-donor-phred', '20', '-o', self.path/'mixed-mode', ok=False)

    def test_count_derived_sites_and_joint_read_accounting(self):
        matrix = self.path/'matrix.tsv'
        matrix.write_text('chromosome\tstrand\tstart\tend\tA\tB\tC\n'
                          'rna\t+\t1\t1\t8\t0\t999\n'
                          'rna\t+\t3\t3\t8\t7\t0\n'
                          'rna\t-\t64\t64\t4\t8\t0\n'
                          'different\t+\t1\t1\t0\t0\t999\n')
        counts = self.path/'count-sites'
        self.call('sites', '--reference', self.reference, '--all-references', '--mode', 'counts',
                  '--matrix', matrix, '--site-sample', 'A', '--site-sample', 'B',
                  '--min-total-count', '12', '--min-sample-count', '4', '--min-replicates', '2', '-o', counts)
        self.assertEqual({(x['strand'], x['position_5p']) for x in tsv(counts/'acceptor_sites.tsv')},
                         {('+', '3'), ('-', '64')})
        membership = {row['reference_id']: row['group_size'] for row in tsv(counts/'acceptor_membership.tsv')}
        self.assertEqual(membership, {'rna': '2', 'identical': '2', 'different': '1'})

    @unittest.skipUnless(shutil.which('bowtie2') and shutil.which('bowtie2-build')
                         and shutil.which('bowtie2-inspect'), 'Bowtie2 required')
    def test_native_local_score_recovers_a_twenty_base_anchor(self):
        ids = self.path/'ids.txt'
        ids.write_text('rna\n')
        sites = self.path/'sites'
        self.call('sites', '--reference', self.reference, '--ids', ids, '-o', sites)
        ref = sites/'acceptors.fa'
        index = self.path/'index'
        subprocess.run(['bowtie2-build', str(ref), str(index)], capture_output=True, check=True)
        rng = random.Random(7251)
        donor = ''.join(rng.choices('ACGT', k=55))
        fastq = self.path/'reads.fq'
        fastq.write_text(f'@read\n{donor + self.seq[:20]}\n+\n'+('I'*75)+'\n')
        align = self.path/'align'
        self.call('align', '--reference', ref, '--index', index, '--fastq', fastq,
                  '--threads', 2, '--sample-id', 'sample', '-o', align)
        extract = self.path/'extract'
        self.call('extract', '--bam', align/'alignments.bam', '--reference', ref,
                  '--sites', sites/'acceptor_sites.tsv', '--sample-id', 'sample', '-o', extract)
        row, = tsv(extract/'fusion_reads.tsv.gz')
        self.assertEqual((row['extracted_seq'], row['cigar'], row['qc_status']),
                         (donor, '55S20M', 'high_confidence'))

    def test_external_bams_ambiguity_and_counts(self):
        user = self.path/'user.tsv'
        user.write_text('reference_id\tstrand\tposition_5p\nrna\t+\t1\nidentical\t+\t1\n'
                        'different\t+\t1\ndifferent\t+\t2\nrna\t-\t64\n')
        sites = self.path/'sites'
        self.call('sites', '--reference', self.reference, '--all-references',
                  '--mode', 'user', '--site-table', user, '-o', sites)
        reference = sites/'acceptors.fa'

        def alignment(name, sign, ref, pos, cigar, seq, score=48, quality=None, *tags):
            return (name, sign, ref, pos, 60, cigar, '*', 0, 0, seq, quality or 'I'*len(seq),
                    f'AS:i:{score}', 'NM:i:0', *tags)

        a = self.seq[:24]
        b = self.seq[-24:]
        local = self.bam('local', [
            alignment('good', 0, 'rna', 1, '1S24M2S', 'T'+a+'CA'),
            alignment('reverse', 16, 'rna', 41, '24M3S', b+'GCT'),
            alignment('ordinary', 0, 'rna', 1, '24M', a),
            alignment('low', 0, 'rna', 1, '1S24M', 'T'+a, 48, '!'+'I'*24),
            alignment('contiguous', 0, 'rna', 1, '2S24M', 'GG'+a),
            alignment('same', 0, 'rna', 1, '2S24M', 'GG'+a, 48, None, 'XS:i:48'),
            alignment('same', 256, 'identical', 1, '2S24M', '*', 48, '*'),
            alignment('different', 0, 'different', 1, '2S24M', 'A'*26, 48, None, 'XS:i:48'),
            alignment('different', 256, 'different', 2, '3S23M', '*', 48, '*'),
            ('unmapped', 4, '*', 0, 0, '*', '*', 0, 0, 'ACGT', 'IIII'),
        ], ('rna', 'identical', 'different'))
        alternative = self.bam('ordinary', [
            alignment('contiguous', 0, 'normal', 1, '26M', 'GG'+a),
            alignment('good', 0, 'normal', 1, '1S26M', 'T'+a+'CA'),
        ], ('normal',))
        extract = self.path/'extract'
        self.call('extract', '--sample-id', 'sample', '--bam', local, '--reference', reference,
                  '--sites', sites/'acceptor_sites.tsv', '--ordinary-bam', f'RNA={alternative}',
                  '--allow-ambiguous-acceptor', '--complete-bam', '--aligned-only', '-o', extract)
        reads = {row['read_id']: row for row in tsv(extract/'fusion_reads.tsv.gz')}
        self.assertEqual(len(reads), 7)
        self.assertEqual((reads['good']['extracted_seq'], reads['good']['clip_3p_length']), ('T', '2'))
        self.assertEqual((reads['reverse']['extracted_seq'], reads['reverse']['acceptor_5p']), ('AGC', '64'))
        self.assertEqual(reads['low']['qc_reason'], 'low_or_missing_donor_quality')
        self.assertEqual(reads['contiguous']['qc_reason'], 'contiguous_alternative')
        self.assertEqual(reads['same']['acceptor_assignment_status'], 'ambiguous_acceptor')
        self.assertEqual(reads['same']['acceptor_id'], '')
        self.assertEqual(reads['different']['qc_reason'], 'ambiguous_junction')
        self.assertEqual(reads['different']['extracted_seq'], '')
        self.assertEqual(reads['ordinary']['qc_status'], 'no_extension')

        count = self.path/'count'
        self.call('count', '--extraction', f'sample={extract}', '-o', count)
        self.assertEqual({r['sequence']: int(r['sample']) for r in tsv(count/'donor_counts.tsv')},
                         {'T': 1, 'GG': 1, 'AGC': 1})
        self.assertEqual({r['sequence']: int(r['sample']) for r in tsv(count/'donor_counts_all.tsv')},
                         {'T': 2, 'GG': 2, 'AGC': 1})
        qc = json.loads((count/'qc.json').read_text())['sample_counts']['sample']
        self.assertEqual((qc['input_trimmed_reads'], qc['aligned'], qc['high_confidence']), (8, 7, 3))

        mapping = self.path/'map'
        self.call('map', '--counts', count/'donor_counts.tsv', '--reference', self.reference,
                  '--search-id', 'search', '--min-mapping-length', '2', '--mode', 'exact', '--max-hits', '1',
                  '-o', mapping)
        statuses = {r['sequence']: r['status'] for r in tsv(mapping/'donor_mapping_summary.tsv')}
        self.assertEqual(statuses, {'T': 'below_min_length', 'GG': 'too_many_hits', 'AGC': 'too_many_hits'})
        self.assertEqual(tsv(mapping/'donor_intervals.tsv'), [])
        report = self.path/'report'
        self.call('report', '--count-dir', count, '--map-dir', mapping, '-o', report)
        self.assertIn('Unmatched 3′ lengths', (report/'report.html').read_text())
        self.call('report', '--count-dir', count, '-o', report, ok=False)
