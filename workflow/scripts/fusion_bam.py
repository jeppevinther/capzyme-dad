"""Read name-grouped single-end SAM records through the existing SAMtools dependency."""

from dataclasses import dataclass
from hashlib import md5
from itertools import groupby
import json
from pathlib import Path
import re
import subprocess
import time

from bam_count import command
from fusion_common import reverse_complement


CIGAR = re.compile(r'([1-9][0-9]*)([MIDNSHP=X])')
PAIRED_BASES = frozenset('M=X')


def cigar_ops(cigar):
    parts = CIGAR.findall(cigar)
    if not parts or ''.join(n + op for n, op in parts) != cigar:
        raise ValueError('invalid_cigar')
    return [(int(n), op) for n, op in parts]


@dataclass(frozen=True)
class Record:
    name: str
    flag: int
    ref: str
    pos: int
    mapq: int
    cigar: str
    seq: str
    qual: str
    tags: dict

    @classmethod
    def parse(cls, line):
        row = line.rstrip('\r\n').split('\t')
        if len(row) < 11:
            raise ValueError('Malformed alignment record')
        flag, pos, mapq = int(row[1]), int(row[3]), int(row[4])
        if flag & 1 or not 0 <= mapq <= 255:
            raise ValueError('Require single-end alignment records with valid MAPQ')
        tags = {tag[:2]: int(tag[5:]) for tag in row[11:]
                if tag.startswith(('AS:i:', 'XS:i:', 'NM:i:'))}
        return cls(row[0], flag, row[2], pos, mapq, row[5], row[9].upper(), row[10], tags)

    @property
    def primary(self):
        return not self.flag & (256 | 2048)

    @property
    def mapped(self):
        return not self.flag & 4

    @property
    def reverse(self):
        return bool(self.flag & 16)

    @property
    def original_sequence(self):
        return reverse_complement(self.seq) if self.reverse else self.seq

    @property
    def placement(self):
        return self.ref, self.pos, self.reverse, self.cigar


def prepare_bam(path, index, tmp, args, log, refs=None, allowed_samples=None):
    path = Path(path).resolve()
    argv = ['samtools', 'view', '-H', str(path)]
    header = command(argv, log, stdout=subprocess.PIPE, text=True).stdout
    sizes, samples = {}, set()
    lex_sorted = False
    for line in header.splitlines():
        values = dict(field.split(':', 1) for field in line.split('\t')[1:] if ':' in field)
        if line.startswith('@HD\t'):
            lex_sorted = values.get('SS') == 'queryname:lexicographical' and values.get('SO') == 'queryname'
        elif line.startswith('@SQ\t'):
            if 'SN' not in values or 'LN' not in values or values['SN'] in sizes:
                raise ValueError(f'Invalid BAM dictionary in {path}')
            name = values['SN']
            sizes[name] = int(values['LN'])
            if refs is not None and 'M5' in values and name in refs:
                if md5(refs[name].encode('ascii'), usedforsecurity=False).hexdigest() != values['M5'].lower():
                    raise ValueError(f'BAM @SQ M5 differs from acceptor FASTA for {name}: {path}')
        elif line.startswith('@RG\t') and values.get('SM'):
            samples.add(values['SM'])
    if refs is not None and sizes != {name: len(seq) for name, seq in refs.items()}:
        raise ValueError(f'BAM dictionary differs from acceptor FASTA: {path}')
    if samples and (len(samples) != 1 or not samples <= allowed_samples):
        raise ValueError(f'BAM sample metadata disagrees with expected sample in {path}: {sorted(samples)}')
    if lex_sorted:
        return path, sorted(samples)
    sorted_bam = tmp/f'{index}.bam'
    command(['samtools', 'sort', '-N', '-@', str(args.threads-1), '-m', args.sort_memory,
             '-T', str(tmp/f'sort-{index}'), '-o', str(sorted_bam), str(path)], log)
    return sorted_bam, sorted(samples)


def groups(path, log):
    argv = ['samtools', 'view', str(path)]
    log.write(json.dumps({'command': argv})+'\n')
    log.flush()
    start = time.monotonic()
    with subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=log,
                          text=True, encoding='ascii') as process:
        try:
            previous = ''
            records = (Record.parse(line) for line in process.stdout)
            for name, records_for_name in groupby(records, key=lambda record: record.name):
                if name <= previous:
                    raise ValueError(f'Non-monotonic query-name sort in {path}')
                previous = name
                yield name, list(records_for_name)
        finally:
            process.stdout.close()
            status = process.wait()
            log.write(json.dumps({'command': argv, 'exit_status': status,
                                  'wall_seconds': time.monotonic()-start})+'\n')
            log.flush()
        if status:
            raise subprocess.CalledProcessError(status, argv)


class NameJoin:
    def __init__(self, stream):
        self.stream = stream
        self.next = next(stream, None)
        self.unmatched = 0
        self.matched = 0

    def lookup(self, name):
        while self.next is not None and self.next[0] < name:
            self.unmatched += 1
            self.next = next(self.stream, None)
        if self.next is not None and self.next[0] == name:
            records = self.next[1]
            self.next = next(self.stream, None)
            self.matched += 1
            return records
        return []

    def finish(self):
        if self.next is not None:
            self.unmatched += 1 + sum(1 for _ in self.stream)
            self.next = None
