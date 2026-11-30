"""Bowtie2 local alignment with a primary MAPQ pass and bounded alternatives."""

import json
from pathlib import Path
import subprocess
import tempfile
import time

from bam_count import command
from fusion_common import analysis, valid_sample
from genome_common import index_files
from fixed_reference import fixed_inputs, verify_fixed


def alignment_pass(argv, destination, args, tmp, log):
    sort = ['samtools', 'sort', '-N', '-m', args.sort_memory, '-T', str(tmp/'sort'),
            '-o', str(destination)]
    if args.threads == 1:
        sam = tmp/'alignments.sam'
        log.write(json.dumps({'bowtie2_cwd': str(tmp)})+'\n')
        command([*argv, '-p', '1', '-S', str(sam)], log, cwd=tmp)
        command([*sort, str(sam)], log)
        sam.unlink()
    else:
        align = [*argv, '-p', str(args.threads - 1)]
        log.write(json.dumps({'pipeline': [align, [*sort, '-']], 'cwd': str(tmp)})+'\n')
        log.flush()
        start = time.monotonic()
        with subprocess.Popen(align, cwd=tmp, stdout=subprocess.PIPE, stderr=log) as producer:
            try:
                result = subprocess.run([*sort, '-'], stdin=producer.stdout, stderr=log)
            finally:
                producer.stdout.close()
                status = producer.wait()
                log.write(json.dumps({'bowtie2_exit_status': status,
                                      'wall_seconds': time.monotonic() - start})+'\n')
            log.write(json.dumps({'samtools_exit_status': result.returncode})+'\n')
            result.check_returncode()
            if status:
                raise subprocess.CalledProcessError(status, align)
    command(['samtools', 'quickcheck', '-v', str(destination)], log)


def run(args):
    valid_sample(args.sample_id)
    index = Path(args.index).resolve()
    reference = Path(args.reference).resolve()
    parts = index_files(index, 'bowtie2')
    with analysis(args, [args.fastq, reference, *parts],
                  ('bowtie2', 'bowtie2-inspect', 'samtools')) as (out, log, methods):
        index_spec = {'fasta': str(reference), 'index_prefix': str(index),
                      'index_format': parts[0].suffix[1:]}
        verify_fixed(index_spec, out/'reference.sizes.tsv', out/'index_verification.json')
        with tempfile.TemporaryDirectory(dir=out) as directory:
            tmp = Path(directory)
            suffixes, _ = fixed_inputs(index_spec)
            for suffix, part in zip(suffixes, parts):
                (tmp/('acceptors'+suffix)).symlink_to(part)
            read_alias = 'reads.fq.gz' if args.fastq.endswith('.gz') else 'reads.fq'
            (tmp/read_alias).symlink_to(Path(args.fastq).resolve())
            argv = ['bowtie2', '--local', '--very-sensitive-local', '--seed', str(args.seed),
                    '--score-min', args.score_min, '-L', str(args.seed_length),
                    '--ma', str(args.match_bonus), '--mp', args.mismatch_penalties,
                    '--rdg', args.read_gap_penalties, '--rfg', args.reference_gap_penalties,
                    '--rg-id', args.sample_id, '--rg', 'SM:'+args.sample_id,
                    '-x', 'acceptors', '-U', read_alias]
            if not args.both_strands:
                argv.append('--norc')
            alignment_pass(argv, out/'alignments.bam', args, tmp, log)
            if args.alternative_hits:
                alignment_pass([*argv, '-k', str(args.alternative_hits), '--no-unal'],
                               out/'alternatives.bam', args, tmp, log)
        methods.update(sample_id=args.sample_id, complete_read_set=True,
                       trimmed_fastq_sha256=methods['inputs_sha256'][str(Path(args.fastq).resolve())],
                       reference_sha256=methods['inputs_sha256'][str(reference)])
