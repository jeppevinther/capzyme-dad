"""Portable session exports, legacy tracks and reference identity checks."""
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'workflow/scripts'))
from bigwig2 import digest
from core import sha256
from track_metadata import read_sample_metadata, track_filenames
from workflow_bigwig import plans


class MetadataTests(unittest.TestCase):
    def test_explicit_replicate_column_and_name_collision(self):
        with tempfile.TemporaryDirectory() as work:
            metadata = Path(work) / 'samples.tsv'
            metadata.write_text('sample_id\ttreatment\texperiment\n02\tMDE\t1\n')
            labels = read_sample_metadata(metadata, 'experiment')
            self.assertEqual(track_filenames(['02', '03'], labels),
                             {'02': '02_MDE_rep1', '03': '03'})
            self.assertEqual(track_filenames(['02'], {}), {'02': '02'})
            with self.assertRaisesRegex(ValueError, 'colliding'):
                track_filenames(['02', '02_MDE_rep1'], labels)

    def test_workflow_declares_descriptive_names_only_with_metadata(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            metadata = root / 'samples.tsv'
            metadata.write_text('sample_id\ttreatment\treplicate\n02\tMDE\t1\n')
            settings = {'samples': {'02': None}, 'strand': 'both',
                        'reference_mode': 'fixed', 'output': str(root / 'analysis')}
            block = {'rna': {'methods': {'raw': {}}, 'sample_metadata': str(metadata)}}
            plan = plans(block, settings, ROOT, dependencies=False)['rna/raw']
            self.assertIn(str(metadata.resolve()), plan['external'])
            self.assertTrue(any(f.endswith('/02_MDE_rep1.plus.bw') for f in plan['files']))
            block['rna']['legacy_track_names'] = True
            plan = plans(block, settings, ROOT, dependencies=False)['rna/raw']
            self.assertIn('--legacy-track-names', plan['args'])
            self.assertTrue(any(f.endswith('/02.plus.bw') for f in plan['files']))
            del block['rna']['legacy_track_names']
            del block['rna']['sample_metadata']
            plan = plans(block, settings, ROOT, dependencies=False)['rna/raw']
            self.assertTrue(any(f.endswith('/02.plus.bw') for f in plan['files']))


@unittest.skipUnless(shutil.which('samtools'), 'samtools is required for FASTA indexing')
class SessionTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.fasta = self.root / 'reference example.fa'
        self.fasta.write_text('>rna\nACGTACGT\n')
        self.samples = self.root / 'samples.tsv'
        self.samples.write_text('sample_id\ttreatment\tbiological_replicate\n'
                                'A\tMDE\t10\nB\tMDE\t2\n')
        self.matrix = self.root / 'counts.tsv'
        self.matrix.write_text('chromosome\tstrand\tstart\tend\tA\tB\n'
                               'rna\t+\t1\t1\t4\t8\nrna\t-\t8\t8\t1\t2\n')
        self.roi = self.root / 'enrichment.tsv'
        self.roi.write_text('chromosome\tstrand\tstart\tend\tsite_id\trna_name\ttreatment\t'
                            'log2FoldChange\tpadj\tbaseMean\thit\nrna\t+\t1\t1\tfirst\tExample\tMDE\t'
                            '3\t0.001\t40\tTRUE\nrna\t-\t8\t8\tlast\tExample\tMDE\t-2\t'
                            '0.002\t30\tTRUE\nrna\t+\t2\t2\tother\tExample\tRpp\t2\t0.001\t99\tTRUE\n'
                            'rna\t+\t3\t3\tlow\tExample\tMDE\t8\t0.001\t4\tTRUE\n'
                            'rna\t+\t4\t4\tsaved_nonhit\tExample\tMDE\t8\t0.001\t40\tFALSE\n')

    def cli(self, *args, failure=None):
        result = subprocess.run([sys.executable, '-m', 'capzyme_cli', *map(str, args)],
                                cwd=ROOT, capture_output=True, text=True)
        if failure is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(failure, result.stderr)
        return result

    def export(self, location, *args, output='IGV outputs', space='ncrna', failure=None):
        self.cli('igv-session', '--space', space, '--asset-root', self.root,
                 '--reference', self.fasta, '--output-dir', self.root / output,
                 '--tracks-dir', location, *args, failure=failure)
        path = self.root / output / (space + '.session.json')
        return json.loads(path.read_text()) if failure is None else None

    def recorded_tracks(self, *, reference_hash=True):
        """Stand in for an old verified output; byte/header integration is tested separately."""
        location = self.root / 'run #1'
        files = location / 'tracks'
        files.mkdir(parents=True)
        provenance = dict(status='complete', normalization='rpm', emitted_samples=['A','B'],
                          reference_dictionary_sha256=digest([['rna',8]]),
                          parameters={'strands':'both'}, outputs_sha256={})
        if reference_hash:
            provenance['parameters']['reference'] = str(self.fasta)
            provenance['inputs_sha256'] = {str(self.fasta): sha256(self.fasta)}
        (location / 'reference.sizes.tsv').write_text('rna\t8\n')
        for sample in ['A','B']:
            for strand in ['plus','minus']:
                path = files / f'{sample}.{strand}.bw'
                path.write_bytes(b'Fixture exercising only the recorded checksum route')
                provenance['outputs_sha256'][path.relative_to(location).as_posix()] = sha256(path)
        (location / 'provenance.json').write_text(json.dumps(provenance))
        return location

    def test_old_output_bundle_roi_order_and_hosting(self):
        saved = self.recorded_tracks()
        before = sha256(self.fasta), self.fasta.stat().st_mtime_ns
        doc = self.export(saved, '--bundle-reference', '--sample-metadata', self.samples,
                          '--locus', 'rna:1-8', '--roi', self.roi,
                          '--roi-significant', '--roi-max-padj', '0.01', '--roi-min-abs-lfc', '2',
                          '--roi-min-base-mean', '20', '--roi-treatment', 'MDE', '--track-height', '70')
        self.assertEqual((self.root / 'IGV outputs/reference/chrom.sizes').read_text(), 'rna\t8\n')
        self.assertEqual(sha256(self.root / 'IGV outputs/reference' / self.fasta.name), before[0])
        self.assertEqual((sha256(self.fasta), self.fasta.stat().st_mtime_ns), before)
        self.assertFalse(Path(str(self.fasta) + '.fai').exists())
        self.assertEqual(doc['locus'], 'rna:1-8')
        self.assertEqual([t['name'] for t in doc['tracks']],
                         ['B MDE rep 2 (+, rpm)', 'A MDE rep 10 (+, rpm)',
                          'B MDE rep 2 (-, rpm)', 'A MDE rep 10 (-, rpm)'])
        self.assertTrue(all(t['height']==70 and t['windowFunction']=='max' and t['type']=='wig'
                            and t['format']=='bigwig' for t in doc['tracks']))
        self.assertEqual(len({t['autoscaleGroup'] for t in doc['tracks']}), 1)
        self.assertEqual(len({t['color'] for t in doc['tracks']}), 1)
        features = doc['roi'][0]['features']
        self.assertEqual([(t['chr'],t['start'],t['end'],t['strand']) for t in features],
                         [('rna',0,1,'+'),('rna',7,8,'-')])
        self.assertEqual(features[1]['log2FoldChange'], -2)
        self.assertEqual(features[0]['rna_name'], 'Example')
        output = self.root / 'resolved.json'
        self.cli('igv-session', 'resolve', '--template', self.root / 'IGV outputs/ncrna.session.json',
                 '--base-url', 'https://archive.example/root/', '--output', output)
        standalone = self.root / 'IGV outputs' / 'resolve_igv_url.py'
        standalone_output = self.root / 'standalone.json'
        result = subprocess.run(
            [sys.executable, '-I', str(standalone), '--template',
             str(self.root / 'IGV outputs/ncrna.session.json'), '--base-url',
             'https://archive.example/root/', '--output', str(standalone_output)],
            cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(standalone_output.read_bytes(), output.read_bytes())
        upload_readme = (standalone.parent / 'README.md').read_text()
        self.assertIn('python3 resolve_igv_url.py', upload_readme)
        self.assertIn('run #1/tracks/B.plus.bw', upload_readme)
        self.assertNotIn(str(self.root), upload_readme)
        hosted = json.loads(output.read_text())
        self.assertEqual(hosted['reference']['fastaURL'],
                         'https://archive.example/root/IGV%20outputs/reference/reference%20example.fa')
        self.assertEqual(hosted['tracks'][0]['url'],
                         'https://archive.example/root/run%20%231/tracks/B.plus.bw')
        self.assertEqual(hosted['roi'], doc['roi'])

    def test_external_reference_selection_and_failures(self):
        saved = self.recorded_tracks(reference_hash=False)
        self.export(saved, failure='supply --reference-sha256')
        check = ('--reference-sha256', sha256(self.fasta))
        shared_index = Path(str(self.fasta) + '.fai')
        shared_index.write_text('rna\t8\t5\t8\t9\n')
        shared_before = (shared_index.read_bytes(), shared_index.stat().st_mtime_ns)
        self.export(saved, *check, '--locus', 'rna:9', failure='Initial locus')
        outside_roi = self.root / 'outside.tsv'
        outside_roi.write_text('chr\tposition\nrna\t9\n')
        self.export(saved, *check, '--roi', outside_roi, failure='outside the selected reference')
        self.export(saved, *check, '--sample', 'absent', failure='No matching')
        doc = self.export(saved, *check, '--sample', 'A', '--strand', 'minus',
                          '--fasta-url', 'https://source.example/fixed%20ref.fa',
                          '--index-url', 'https://source.example/fixed%20ref.fa.fai', space='genome')
        self.assertEqual(len(doc['tracks']), 1)
        self.assertEqual((shared_index.read_bytes(), shared_index.stat().st_mtime_ns), shared_before)
        template = self.root / 'IGV outputs/genome.session.json'
        output = self.root / 'resolved.json'
        self.cli('igv-session', 'resolve', '--template', template,
                 '--base-url', 'https://archive.example', '--output', output)
        self.assertEqual(json.loads(output.read_text())['reference']['fastaURL'],
                         'https://source.example/fixed%20ref.fa')
        (saved / 'tracks/A.minus.bw').write_bytes(b'changed')
        self.export(saved, *check, output='tampered', failure='recorded checksum')
        self.fasta.write_text('>rna\nACGTACGA\n')
        self.export(saved, *check, output='wrong', failure='does not match --reference-sha256')

    def test_genomic_fasta_alias_keeps_the_staged_url_and_target_index_readonly(self):
        saved = self.recorded_tracks()
        original = self.fasta
        self.fasta = self.root / 'archive reference.fa'
        self.fasta.symlink_to(original)
        doc = self.export(saved, space='genome')
        self.assertTrue(doc['reference']['fastaURL'].endswith('/archive%20reference.fa'))
        self.assertTrue((self.root / 'IGV outputs/reference/reference example.fa.fai').is_file())
        self.assertTrue(self.fasta.is_symlink())
        self.assertFalse(Path(str(original) + '.fai').exists())

    @unittest.skipUnless(shutil.which('bgzip'), 'bgzip required for compressed-reference case')
    def test_bgzf_indexes_are_written_only_to_export(self):
        compress = Path(str(self.fasta) + '.gz')
        with compress.open('wb') as fh:
            subprocess.run(['bgzip', '-c', self.fasta], stdout=fh, check=True)
        self.fasta = compress
        doc = self.export(self.recorded_tracks(), '--bundle-reference')
        self.assertTrue(doc['reference']['compressedIndexURL'].endswith('.fa.gz.gzi'))
        self.assertTrue((self.root / 'IGV outputs/reference' / (compress.name+'.gzi')).is_file())
        self.assertFalse(Path(str(compress) + '.gzi').exists())

    @unittest.skipUnless(importlib.util.find_spec('pyBigWig'), 'pyBigWig required for track writing')
    def test_new_bigwig_metadata_and_manifest_header_verification(self):
        out = self.root / 'new'
        self.cli('bigwig', '--matrix', self.matrix, '--assert-unthresholded',
                 '--reference', self.fasta, '--normalization', 'rpm',
                 '--matrix-complete-both-strands', '--cohort', 'A', 'B',
                 '--sample-metadata', self.samples, '--output-dir', out)
        track = out / 'tracks/B_MDE_rep2.plus.bw'
        self.assertTrue(track.is_file())
        old = track.read_bytes()
        doc = self.export(out, '--base-url', 'https://archive.example')
        self.assertEqual(doc['tracks'][0]['url'],
                         'https://archive.example/new/tracks/B_MDE_rep2.plus.bw')
        historical_track = self.root / 'old signal name.bw'
        shutil.copyfile(track, historical_track)
        manifest = self.root / 'track_manifest.tsv'
        manifest.write_text('sample_id\tstrand\tbigwig\tnormalization\tautoscale_group\n'
                            f'B\t+\t{historical_track.name}\trpm\tone\n')
        self.cli('igv-session', '--space', 'ncrna', '--asset-root', self.root, '--reference', self.fasta,
                 '--reference-sha256', sha256(self.fasta), '--track-manifest', manifest,
                 '--sample-metadata', self.samples, '--output-dir', self.root / 'legacy')
        imported = json.loads((self.root / 'legacy/ncrna.session.json').read_text())
        self.assertEqual(imported['tracks'][0]['name'], 'B MDE rep 2 (+, rpm)')
        self.assertTrue(imported['tracks'][0]['url'].endswith('/old%20signal%20name.bw'))
        self.fasta.write_text('>rna\nACGTACGT\n>uncovered\nACGT\n')
        self.cli('igv-session', '--space', 'ncrna', '--asset-root', self.root, '--reference', self.fasta,
                 '--reference-sha256', sha256(self.fasta), '--track-manifest', manifest,
                 '--output-dir', self.root / 'sparse-header')
        self.fasta.write_text('>rna\nACGTACGT\n')
        self.assertEqual(track.read_bytes(), old)
        legacy = self.root / 'legacy names'
        self.cli('bigwig', '--matrix', self.matrix, '--assert-unthresholded',
                 '--reference', self.fasta, '--normalization', 'raw', '--cohort', 'A', 'B',
                 '--sample-metadata', self.samples, '--legacy-track-names', '--output-dir', legacy)
        self.assertTrue((legacy / 'tracks/B.plus.bw').is_file())
        legacy_json = self.export(legacy, output='legacy session')
        self.assertEqual(legacy_json['tracks'][0]['name'], 'B MDE rep 2 (+, raw)')
        self.assertNotIn('autoscaleGroup', legacy_json['tracks'][0])
        self.fasta.write_text('>different\nACGTACGT\n')
        self.cli('igv-session', '--space', 'ncrna', '--asset-root', self.root, '--reference', self.fasta,
                 '--reference-sha256', sha256(self.fasta), '--track-manifest', manifest,
                 '--output-dir', self.root / 'mismatch', failure='BigWig header and FASTA dictionary')


if __name__ == '__main__':
    unittest.main()
