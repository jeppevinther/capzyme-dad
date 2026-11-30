"""Synthetic end-to-end coverage for the standalone cellular reference tools."""

import csv
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
GENERATE = runpy.run_path(str(ROOT/'examples/cellular_reference/generate.py'))['generate']


def table(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class CellularReferenceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.data = self.root/'inputs'
        GENERATE(self.data)

    def call(self, command, *arguments, ok=True):
        installed = os.environ.get('CAPZYME_INSTALLED_BASE')
        cli = [installed] if installed else [sys.executable, '-m', 'capzyme_cli']
        result = subprocess.run([*cli, 'reference', command, *map(str, arguments)],
                                cwd=self.root if installed else ROOT, text=True, capture_output=True)
        self.assertEqual(result.returncode == 0, ok, result.stdout+result.stderr)
        return result

    def build(self, out, *extra, ok=True):
        files = (('rna-fasta', 'rna.fa'), ('rna-members', 'rna_members.tsv'), ('rna-counts', 'rna_counts.tsv'),
                 ('genome-fasta', 'genome.fa'), ('genome-counts', 'genome_counts.tsv'),
                 ('genome-members', 'genome_members.tsv'), ('genome-windows', 'genome_windows.fa'),
                 ('samples', 'samples.tsv'))
        args = [argument for flag, name in files for argument in ('--'+flag, self.data/name)]
        return self.call('cellular-build', *args, '--prefix-length', 4, '--window-length', 8,
                         '--min-total-count', 6, '--min-sample-count', 2, '--min-replicate-blocks', 2, '-o', out,
                         *extra, ok=ok)

    def test_default_priority_membership_strands_and_count_conservation(self):
        out = self.root/'out'
        self.build(out)
        summary = json.loads(self.call('cellular-validate', '--reference-dir', out, '--check-inputs').stdout)
        self.assertEqual(summary, dict(status='valid', groups=3, members=6, count_units=8, samples=['A', 'B', 'C']))
        qc = json.loads((out/'qc.json').read_text())
        self.assertEqual(qc['counts']['rna'], {'input': [14,4,7], 'exclusive': [6,0,2],
                                              'shared': [4,2,3], 'excluded': [3,1,1], 'unlinked': [1,1,1]})
        self.assertEqual(qc['counts']['genome'], {'input': [13,2,9], 'exclusive': [2,0,4],
                                                 'shared': [4,0,2], 'excluded': [7,2,3], 'unlinked': [0,0,0]})
        reps = {r['group_id']:r['representative'] for r in table(out/'representatives.tsv')}
        self.assertEqual(reps, {'ACGT': 'R:long', 'CCGG': 'A:supplied', 'ACGG': 'G:demo:-:8'})
        units = {(r['route'],r['count_position']):r for r in table(out/'count_units.tsv') if r['route']=='genome'}
        self.assertEqual(units['genome','1']['group_ids'], 'ACGT;CCGG')
        self.assertEqual(units['genome','5']['attribution'], 'excluded')
        self.assertEqual({(r['original_id'],r['reason']) for r in table(out/'exclusions.tsv')},
                         {('uncertain','ambiguous_prefix'),('demo:+:18','short_prefix')})
        self.assertEqual(sum(int(r['A']) for r in table(out/'group_abundance.tsv')), 8)

    def test_priority_and_determinism_on_permuted_input_rows(self):
        paths = [self.root/'first', self.root/'second']
        priority = ('--representative-priority','curated,annotated_rna,annotated_start,observed_start')
        self.build(paths[0], *priority)
        for name in ('rna_counts.tsv','genome_counts.tsv','rna_members.tsv'):
            path = self.data/name
            headers, *rows = path.read_text().splitlines()
            path.write_text('\n'.join([headers,*reversed(rows)])+'\n')
        self.build(paths[1], *priority)
        for file in paths[0].iterdir():
            if file.name != 'methods.json':
                self.assertEqual(file.read_bytes(), (paths[1]/file.name).read_bytes(), file.name)
        self.assertEqual(table(paths[1]/'representatives.tsv')[1]['representative'], 'R:curated')
        methods = json.loads((paths[0]/'methods.json').read_text())
        self.assertEqual(methods['collapse']['groups'], 3)
        self.assertIn('legacy_sha256', methods['collapse'])

    def test_bad_index_and_semantic_corruption(self):
        index = self.data/'genome.fa.fai'
        correct = index.read_text()
        index.write_text(correct.replace('\t6\t','\t7\t'))
        result = self.build(self.root/'bad', ok=False)
        self.assertIn('disagree with its FAI', result.stderr)
        self.assertEqual(json.loads((self.root/'bad/methods.json').read_text())['status'], 'failed')
        index.write_text(correct)
        out = self.root/'out'
        self.build(out)
        matrix = out/'group_abundance.tsv'
        matrix.write_text(matrix.read_text().replace('ACGT\trna\t6','ACGT\trna\t7'))
        result = self.call('cellular-validate','--reference-dir',out,ok=False)
        self.assertIn('checksum mismatch', result.stderr)
        provenance = out/'methods.json'
        methods = json.loads(provenance.read_text())
        methods['outputs_sha256'][matrix.name] = hashlib.sha256(matrix.read_bytes()).hexdigest()
        provenance.write_text(json.dumps(methods))
        result = self.call('cellular-validate','--reference-dir',out,ok=False)
        self.assertIn('Group abundance does not reconcile', result.stderr)

    def test_aliases_in_one_group_consume_one_count_key(self):
        with (self.data/'rna.fa').open('a') as handle:
            handle.write('>alias\nACGTTTA\n')
        with (self.data/'rna_members.tsv').open('a') as handle:
            handle.write('alias\tannotated_rna\tDemoE\tRNA\tcurated\t+\t1\n')
        out = self.root/'out'
        self.build(out)
        summary = json.loads(self.call('cellular-validate','--reference-dir',out).stdout)
        self.assertEqual((summary['members'],summary['count_units']), (7,8))
        [row] = [r for r in table(out/'group_abundance.tsv')
                 if (r['group_id'],r['route']) == ('ACGT','rna')]
        self.assertEqual([row[s] for s in ('A','B','C')], ['6','0','2'])

    def test_invalid_support_and_duplicate_matrix_sites(self):
        result = self.build(self.root/'bad-blocks','--min-replicate-blocks',3,ok=False)
        self.assertIn('exceeds the number of included blocks', result.stderr)
        path = self.data/'genome_counts.tsv'
        data = path.read_text()
        path.write_text(data+data.splitlines()[1]+'\n')
        result = self.build(self.root/'bad-counts',ok=False)
        self.assertIn('duplicate or non-single-base', result.stderr)
