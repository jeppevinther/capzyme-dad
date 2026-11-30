"""File contracts, input validation, and provenance for the fusion tools."""

import argparse
import csv
from contextlib import contextmanager
import gzip
from io import TextIOWrapper
import json
from pathlib import Path
import re
import sys
import time

from core import records, sha256
from bam_count import sample_names
from genome_common import check_pins, executable, new_output, pin


BASES = frozenset('ACGT')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
SITE_FIELDS = ('reference_id', 'strand', 'position_5p')
POPULATIONS = ('all_candidates', 'high_confidence')


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def fasta(path, selected=None):
    result = {}
    seen = set()
    for header, seq in records(path):
        name = header.split()[0] if header else ''
        if not name or name in seen or not re.fullmatch('[ACGTRYSWKMBDHVNU]+', seq):
            raise ValueError(f'Invalid or duplicate FASTA record {name!r} in {path}')
        seen.add(name)
        if selected is None or name in selected:
            result[name] = seq.replace('U', 'T')
    if not result:
        raise ValueError(f'No selected FASTA records in {path}')
    if selected is not None and selected - seen:
        raise ValueError('IDs absent from FASTA: '+', '.join(sorted(selected - seen)))
    return result


def open_table(path, mode='rt'):
    opener = gzip.open if str(path).endswith('.gz') else open
    return opener(path, mode, encoding='utf-8', newline='')


@contextmanager
def read_table(path, required=()):
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not fields or not set(required) <= set(fields):
            raise ValueError(f'Invalid header in {path}; expected {", ".join(required)}')
        yield reader


def checked_rows(reader):
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f'Wrong field count on TSV line {reader.line_num}')
        yield row


@contextmanager
def table_writer(path, fields):
    with table_output(path) as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(fields)
        yield writer


@contextmanager
def table_output(path):
    if str(path).endswith('.gz'):
        # The gzip name and timestamp are unrelated to the observations.
        with open(path, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as compressed:
            with TextIOWrapper(compressed, encoding='utf-8', newline='') as handle:
                yield handle
    else:
        with open_table(path, 'wt') as handle:
            yield handle


def write_table(path, fields, rows):
    with table_writer(path, fields) as writer:
        writer.writerows(rows)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True)+'\n')


def read_json(path):
    return json.loads(Path(path).read_text())


def site_key(row, refs):
    name, sign, pos = row['reference_id'], row['strand'], int(row['position_5p'])
    if sign not in ('+', '-') or name not in refs or not 1 <= pos <= len(refs[name]):
        raise ValueError(f'Invalid one-based site {name}:{pos}:{sign}')
    return name, sign, pos


def load_sites(path, refs):
    sites = set()
    unrestricted = set()
    with read_table(path, SITE_FIELDS) as reader:
        for row in checked_rows(reader):
            name, sign, pos = (row[key] for key in SITE_FIELDS)
            if pos == '*':
                if name not in refs or sign not in ('+', '-'):
                    raise ValueError(f'Invalid unrestricted site {name}:{sign}')
                unrestricted.add((name, sign))
            else:
                sites.add(site_key(row, refs))
    return sites, unrestricted


def valid_sample(name):
    sample_names([name], ['placeholder'])
    if name in ('sequence', 'length'):
        raise ValueError(f'Reserved sample name: {name}')


def named_path(value):
    name, sep, path = value.partition('=')
    if not sep or not name or not path:
        raise argparse.ArgumentTypeError('Use NAME=PATH')
    return name, path


def integer(minimum, maximum=None):
    def parse(value):
        value = int(value)
        if value < minimum or (maximum is not None and value > maximum):
            raise argparse.ArgumentTypeError(f'Expected an integer in [{minimum}, {maximum or "unbounded"}]')
        return value
    return parse


def fraction(value):
    value = float(value)
    if not 0 <= value <= 1:
        raise argparse.ArgumentTypeError('Expected a fraction between 0 and 1')
    return value


@contextmanager
def analysis(args, paths=(), tools=()):
    """Use fresh external output directories and identify inputs and shipped code."""
    args.threads = getattr(args, 'threads', 1)
    args.decoys = None
    args.no_decoys = False
    out = new_output(args)
    internal = {'decoys', 'no_decoys', 'operation', 'handler'}
    methods = {'schema_version': 1, 'command': args.operation, 'python': sys.version.split()[0],
               'argv': sys.argv[1:], 'parameters': {k: v for k, v in vars(args).items() if k not in internal},
               'status': 'running'}
    start = time.monotonic()
    try:
        methods['inputs_sha256'] = pin(paths)
        scripts = Path(__file__).parent
        methods['code_sha256'] = {p.name: sha256(p) for p in sorted(scripts.glob('fusion*.py'))}
        methods['support_code_sha256'] = {name: sha256(scripts/name) for name in
                                          ('bam_count.py', 'core.py', 'fixed_reference.py', 'genome_common.py')}
        methods['software'] = {tool: executable(tool) for tool in tools}
        with (out/'commands.log').open('w') as log:
            yield out, log, methods
        check_pins(methods['inputs_sha256'])
        methods['outputs_sha256'] = {str(p.relative_to(out)): sha256(p)
                                     for p in sorted(out.rglob('*')) if p.is_file()}
        methods.update(status='complete', exit_status=0)
    except (Exception, KeyboardInterrupt) as exc:
        methods.update(status='failed', exit_status=130 if isinstance(exc, KeyboardInterrupt) else 1,
                       error=str(exc))
        raise
    finally:
        methods['wall_seconds'] = time.monotonic() - start
        write_json(out/'methods.json', methods)
