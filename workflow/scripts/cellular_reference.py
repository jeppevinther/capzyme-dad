"""Build and validate a cellular 5′ reference from conventional count matrices."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from io import TextIOWrapper
from itertools import chain
import json
from pathlib import Path
import re
import sys
import tempfile

from core import collapse, records, sha256
from genome_common import check_pins, new_output, pin

LEGACY = Path(__file__).resolve().parents[2] / 'legacy_scripts/merge_by_prefix_v2.py'
BASES = frozenset('ACGT')
DNA = re.compile('[ACGTRYSWKMBDHVN]+')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
MATRIX = ('chromosome', 'strand', 'start', 'end')
PLACEMENT = ('chromosome', 'strand', 'position_5p')
ANNOTATION = ('source_class', 'gene_symbol', 'biotype')
LINK = ('count_reference', 'count_strand', 'count_position')
SAMPLE_FIELDS = ('sample_id', 'replicate_block', 'included')
MEMBER_FIELDS = ('member_id', 'route', 'original_id', *PLACEMENT, *ANNOTATION,
                 *LINK, 'sequence_source', 'boundary_truncated')
UNIT_FIELDS = ('route', *LINK, 'attribution', 'group_ids')
PARTITIONS = ('exclusive', 'shared', 'excluded', 'unlinked')
ROUTES = ('rna', 'genome')
IDENTIFIER = re.compile(r'[^\s,;]+')
ARTIFACTS = {'cellular_starts.fa', 'members.fa.gz', 'membership.tsv', 'representatives.tsv',
             'count_units.tsv', 'group_abundance.tsv', 'exclusions.tsv', 'samples.tsv', 'qc.json'}


@dataclass(frozen=True)
class Member:
    member_id: str
    route: str
    original_id: str
    location: tuple
    annotation: tuple
    count_key: tuple
    sequence_source: str
    boundary_truncated: bool

    def values(self):
        return (self.member_id, self.route, self.original_id, *self.location, *self.annotation,
                *self.count_key[1:], self.sequence_source, int(self.boundary_truncated))


def rows(path, required):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if not set(required) <= set(fields) or len(fields) != len(set(fields)) or not all(fields):
            raise ValueError(f'{path}: expected unique columns including {", ".join(required)}')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'{path}:{reader.line_num}: wrong number of fields')
            yield row


def write_table(path, fields, data):
    with path.open('w', encoding='utf8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(data)


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2) + '\n', encoding='utf8')


def identifier(value):
    if not IDENTIFIER.fullmatch(value):
        raise ValueError(f'Invalid identifier {value!r}')
    return value


def integer(value, label, minimum=0):
    if not re.fullmatch('[0-9]+', str(value)) or int(value) < minimum:
        raise ValueError(f'{label} must be an integer ≥ {minimum}: {value!r}')
    return int(value)


def coordinate(name, strand, position):
    if strand not in ('+', '-'):
        raise ValueError(f'Invalid strand {strand!r} for {name}')
    return identifier(name), strand, integer(position, '5′ position', 1)


def optional_coordinate(values):
    return coordinate(*values) if any(values) else ('', '', '')


def values(row, keys):
    return tuple(row.get(k, '') for k in keys)


def fasta(path):
    sequences = {}
    for header, seq in records(path):
        if not header:
            raise ValueError(f'{path}: empty FASTA header')
        name = identifier(header.split()[0])
        seq = seq.replace('U', 'T')
        if name in sequences or not DNA.fullmatch(seq):
            raise ValueError(f'{path}: duplicate ID or invalid FASTA sequence for {name}')
        sequences[name] = seq
    return sequences


def write_fasta(handle, sequences):
    for name, seq in sorted(sequences.items()):
        handle.write(f'>{name}\n')
        for offset in range(0, len(seq), 60):
            handle.write(seq[offset:offset+60] + '\n')


class IndexedGenome:
    """Read bounded windows directly from an uncompressed FASTA and its FAI."""

    def __init__(self, handle, index):
        self.handle = handle
        self.index = {}
        for line in index.read_text(encoding='utf8').splitlines():
            fields = line.split('\t')
            if len(fields) != 5:
                raise ValueError(f'{index}: expected five fields per FASTA index row')
            name, size, offset, width, stride = fields
            entry = (integer(size, 'contig length', 1), integer(offset, 'FASTA offset'),
                     integer(width, 'line bases', 1), integer(stride, 'line width', 1))
            if name in self.index or entry[3] < entry[2]:
                raise ValueError(f'{index}: duplicate or malformed index entry {name}')
            self.index[identifier(name)] = entry
        if not self.index:
            raise ValueError(f'{index}: empty FASTA index')
        self.check_index()

    def check_index(self):
        """Confirm identifiers, sequence lengths and line geometry before seeking."""
        discovered = {}
        name = None
        size = width = stride = last_width = last_stride = 0
        offset = byte_position = 0
        for line in self.handle:
            if line.startswith(b'>'):
                if name is not None:
                    discovered[name] = size, offset, width, stride
                header = line[1:].decode('utf8').split()
                if not header or header[0] in discovered:
                    raise ValueError('Empty or duplicate genome FASTA identifier')
                name = header[0]
                size = width = stride = last_width = last_stride = 0
                # Track bytes separately since tell() is disabled during iteration.
                offset = byte_position
            else:
                bases = len(line.rstrip(b'\r\n'))
                if name is None or not bases or (size and (last_width, last_stride) != (width, stride)):
                    raise ValueError('Genome FASTA does not have consistent indexed line geometry')
                if not size:
                    width, stride = bases, len(line)
                    offset = byte_position
                if bases > width or len(line) > stride:
                    raise ValueError('Genome FASTA contains a line longer than its indexed width')
                size += bases
                last_width, last_stride = bases, len(line)
            byte_position += len(line)
        if name is not None:
            discovered[name] = size, offset, width, stride
        if discovered != self.index:
            raise ValueError('Genome FASTA headers, lengths or line offsets disagree with its FAI')

    def window(self, key, length):
        name, strand, position = key
        if name not in self.index or position > self.index[name][0]:
            raise ValueError(f'Genomic count site outside the FASTA index: {key}')
        size, offset, width, stride = self.index[name]
        start, end = ((position-1, min(size, position-1+length)) if strand == '+'
                      else (max(0, position-length), position))
        first = offset + (start//width)*stride + start % width
        last = end-1
        stop = offset + (last//width)*stride + last % width + 1
        self.handle.seek(first)
        seq = b''.join(self.handle.read(stop-first).splitlines()).decode('ascii').upper()
        if len(seq) != end-start or not DNA.fullmatch(seq):
            raise ValueError(f'FASTA and index disagree at {key}')
        if strand == '-':
            seq = seq.translate(COMPLEMENT)[::-1]
        return seq


def sample_design(path):
    design = {}
    for row in rows(path, SAMPLE_FIELDS):
        sample, block = (identifier(row[key]) for key in SAMPLE_FIELDS[:2])
        included = row['included']
        if sample in design or included not in ('0', '1') or sample in set(MATRIX) | set(UNIT_FIELDS) | {'group_id'}:
            raise ValueError(f'{path}: duplicate or reserved sample ID or invalid inclusion flag for {sample}')
        design[sample] = (block, int(included))
    selected = tuple(s for s, (_, included) in design.items() if included)
    if not selected:
        raise ValueError('Choose at least one included sample')
    return design, selected


def counts(path, samples, route):
    result = {}
    for row in rows(path, (*MATRIX, *samples)):
        name, strand, pos = coordinate(*values(row, MATRIX[:3]))
        key = (route, name, strand, pos)
        if pos != integer(row['end'], 'count row end', 1) or key in result:
            raise ValueError(f'{path}: duplicate or non-single-base count row {key}')
        result[key] = tuple(integer(row[s], f'{path}: count for {s}') for s in samples)
    return result


def rna_members(args):
    reference = fasta(args.rna_fasta)
    annotations = {}
    if args.rna_members:
        for row in rows(args.rna_members, ('member_id',)):
            name = row['member_id']
            if name in annotations or name not in reference:
                raise ValueError(f'Unknown or duplicate RNA member annotation: {name}')
            annotations[name] = row
    if not reference:
        raise ValueError('RNA FASTA is empty')
    for name, seq in reference.items():
        row = annotations.get(name, {})
        annotation = values(row, ANNOTATION)
        link = optional_coordinate(values(row, LINK)) if any(values(row, LINK)) else (name, '+', 1)
        yield (Member(f'R:{name}', 'rna', name, optional_coordinate(values(row, PLACEMENT)),
                      (annotation[0] or 'annotated_rna', *annotation[1:]), ('rna', *link),
                      'rna_fasta', False), seq)


def genomic_metadata(args, genome):
    annotations = defaultdict(list)
    windows = fasta(args.genome_windows) if args.genome_windows else {}
    seen = set()
    if args.genome_members:
        for row in rows(args.genome_members, ('member_id', *PLACEMENT)):
            name = identifier(row['member_id'])
            site = coordinate(*values(row, PLACEMENT))
            if name in seen or site[0] not in genome.index or site[2] > genome.index[site[0]][0]:
                raise ValueError(f'Duplicate genomic member ID or invalid site: {name} {site}')
            seen.add(name)
            annotations[('genome', *site)].append((name, values(row, ANNOTATION)))
    if set(windows) - seen:
        raise ValueError('Every supplied genomic window requires a matching genomic member annotation')
    if any(len(seq) > args.window_length for seq in windows.values()):
        raise ValueError('A supplied genomic window exceeds --window-length')
    return annotations, windows


def selected_site(scoped, design, samples, opts):
    blocks = {design[s][0] for s, n in zip(samples, scoped) if n >= opts['min_sample_count']}
    return sum(scoped) >= opts['min_total_count'] and len(blocks) >= opts['min_replicate_blocks']


def genomic_members(args, genome, units, design, samples):
    annotations, windows = genomic_metadata(args, genome)
    for key, vector in units.items():
        if key[0] != 'genome':
            continue
        site = key[1:]
        if site[0] not in genome.index or site[2] > genome.index[site[0]][0]:
            raise ValueError(f'Genomic count site outside the FASTA index: {site}')
        if not selected_site(vector, design, samples, vars(args)):
            continue
        seq = genome.window(site, args.window_length)
        annotated = annotations.get(key)
        if not annotated or all(name in windows for name, _ in annotated):
            name = ':'.join(map(str, site))
            yield (Member(f'G:{name}', 'genome', name, site, ('observed_start', '', ''),
                          key, 'genome_contiguous', len(seq) < args.window_length), seq)
        for name, annotation in annotated or ():
            supplied = name in windows
            window = windows[name] if supplied else seq
            yield (Member(f'A:{name}', 'genome', name, site,
                          (annotation[0] or 'annotated_start', *annotation[1:]), key,
                          'supplied_oriented' if supplied else 'genome_contiguous',
                          not supplied and len(seq) < args.window_length), window)


def exclusion(seq, length):
    if len(seq) < length:
        return 'short_prefix'
    if not BASES.issuperset(seq[:length]):
        return 'ambiguous_prefix'
    return ''


def collapse_members(sequences, out, length):
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        source = Path(tmp)/'input.fa'
        prefix = Path(tmp)/'collapsed'
        with source.open('w', encoding='utf8') as handle:
            write_fasta(handle, sequences)
        details = collapse(source, prefix, length, (), LEGACY)
        groups = {}
        for row in rows(prefix.with_suffix('.tsv'), ('member_ids',)):
            names = row['member_ids'].split(',')
            keys = {sequences[name][:length] for name in names}
            if len(keys) != 1 or len(names) != len(set(names)):
                raise ValueError('Native collapse produced inconsistent membership')
            key, = keys
            if key in groups:
                raise ValueError(f'Native collapse produced duplicate prefix {key}')
            groups[key] = tuple(sorted(names))
    if Counter(n for group in groups.values() for n in group) != Counter(sequences.keys()):
        raise ValueError('Native collapse omitted or repeated a prepared member')
    return groups, details


def ranking(member, seq, count, priority):
    if not priority:
        return -len(seq), member.member_id
    source_class = member.annotation[0]
    tier = priority.index(source_class) if source_class in priority else len(priority)
    return tier, -sum(count), -len(seq), member.member_id


def summaries(units, linked, excluded, design, samples, opts):
    """Assign each original key to exactly one accounting partition."""
    totals = {route: {name: [0]*len(samples) for name in (*PARTITIONS, 'input')} for route in ROUTES}
    group_counts = defaultdict(lambda: [0]*len(samples))
    classifications = {}
    for key, vector in units.items():
        route = key[0]
        groups = tuple(sorted(linked.get(key, ())))
        selected = route == 'rna' or selected_site(vector, design, samples, opts)
        if not selected and (groups or key in excluded):
            raise ValueError(f'Genomic member links to a site below the selection thresholds: {key}')
        if route == 'genome' and selected and not (groups or key in excluded):
            raise ValueError(f'Supported genomic start has no member or exclusion: {key}')
        category = ('shared' if len(groups) > 1 else 'exclusive' if groups else
                    'excluded' if key in excluded or not selected else 'unlinked')
        classifications[key] = category, groups
        for i, count in enumerate(vector):
            totals[route]['input'][i] += count
            totals[route][category][i] += count
            # Shared units remain in count_units.tsv and the single joint pool.
            if category == 'exclusive':
                group_counts[groups[0], route][i] += count
    for route, partition in totals.items():
        for i in range(len(samples)):
            if partition['input'][i] != sum(partition[category][i] for category in PARTITIONS):
                raise ValueError(f'{route} abundance is not conserved for {samples[i]}')
    return classifications, totals, group_counts


def save_reference(out, sequences, members, omitted, groups, units, design, samples, opts):
    reps = {}
    linked = defaultdict(set)
    for prefix, names in groups.items():
        for name in names:
            linked[members[name].count_key].add(prefix)
        reps[prefix] = min(names, key=lambda n: ranking(members[n], sequences[n],
                           units.get(members[n].count_key, ()), opts['representative_priority']))
    classified, totals, abundance = summaries(
        units, linked, {member.count_key for member, _ in omitted}, design, samples, opts)
    with (out/'cellular_starts.fa').open('w', encoding='utf8') as handle:
        write_fasta(handle, {group: sequences[n] for group, n in reps.items()})
    with (out/'members.fa.gz').open('wb') as handle:
        with TextIOWrapper(gzip.GzipFile(filename='', fileobj=handle, mode='wb', mtime=0),
                           encoding='utf8', newline='') as compressed:
            write_fasta(compressed, sequences)
    write_table(out/'membership.tsv', ('group_id', 'prefix', *MEMBER_FIELDS),
                ((group, group, *members[n].values()) for group, names in sorted(groups.items()) for n in names))
    write_table(out/'exclusions.tsv', (*MEMBER_FIELDS, 'reason'),
                ((*m.values(), reason) for m, reason in sorted(omitted, key=lambda x: x[0].member_id)))
    write_table(out/'representatives.tsv', ('group_id', 'representative', *ANNOTATION, 'member_count'),
                ((group, n, *members[n].annotation, len(groups[group])) for group, n in sorted(reps.items())))
    write_table(out/'count_units.tsv', (*UNIT_FIELDS, *samples),
                ((*key, category, ';'.join(groups), *units[key])
                 for key, (category, groups) in sorted(classified.items())))
    write_table(out/'group_abundance.tsv', ('group_id', 'route', *samples),
                ((group, route, *abundance[group, route]) for group in sorted(groups) for route in ROUTES))
    write_table(out/'samples.tsv', SAMPLE_FIELDS, ((s, *value) for s, value in design.items()))
    write_json(out/'qc.json', dict(samples=samples, groups=len(groups), members=len(members),
                                  excluded_members=len(omitted), count_units=len(units), counts=totals,
                                  rna_membership_scope=('supplied_annotations' if opts['rna_members']
                                                        else 'fasta_records_only')))


def build(args):
    if args.window_length < args.prefix_length:
        raise ValueError('--window-length must be at least --prefix-length')
    if args.genome_windows and not args.genome_members:
        raise ValueError('--genome-windows requires --genome-members')
    if str(args.genome_fasta).endswith('.gz'):
        raise ValueError('Use an uncompressed genome FASTA with a matching FAI')
    index = Path(args.genome_fai or args.genome_fasta + '.fai')
    design, samples = sample_design(args.samples)
    if args.min_replicate_blocks > len({design[s][0] for s in samples}):
        raise ValueError('--min-replicate-blocks exceeds the number of included blocks')
    paths = [args.rna_fasta, args.rna_counts, args.rna_members, args.genome_fasta, index, args.genome_counts,
             args.genome_members, args.genome_windows, args.samples]
    opts = {k: v for k, v in vars(args).items() if k not in ('handler', 'operation')}
    out = new_output(argparse.Namespace(output_dir=args.output_dir, threads=1, decoys=None, no_decoys=False))
    methods = dict(schema_version=1, command='cellular-build', parameters=opts,
                   python=sys.version.split()[0], status='failed')
    try:
        methods['inputs_sha256'] = pin(paths)
        methods['code_sha256'] = {p.name: sha256(p) for p in
                                  (Path(__file__), Path(__file__).with_name('core.py'), LEGACY)}
        units = counts(args.rna_counts, samples, 'rna')
        units.update(counts(args.genome_counts, samples, 'genome'))
        members, sequences, omitted = {}, {}, []
        with Path(args.genome_fasta).open('rb') as handle:
            genome = IndexedGenome(handle, index)
            for member, seq in chain(rna_members(args), genomic_members(args, genome, units, design, samples)):
                reason = exclusion(seq, args.prefix_length)
                if reason:
                    omitted.append((member, reason))
                else:
                    members[member.member_id] = member
                    sequences[member.member_id] = seq
        for member in chain(members.values(), (member for member, _ in omitted)):
            units.setdefault(member.count_key, (0,)*len(samples))
        groups, details = collapse_members(sequences, out, args.prefix_length)
        methods['collapse'] = details
        save_reference(out, sequences, members, omitted, groups, units, design, samples, opts)
        check_pins(methods['inputs_sha256'])
        methods.update(status='complete', exit_status=0,
                       outputs_sha256={name: sha256(out/name) for name in sorted(ARTIFACTS)})
    except (Exception, KeyboardInterrupt) as exc:
        methods.update(error=str(exc), exit_status=130 if isinstance(exc, KeyboardInterrupt) else 1)
        raise
    finally:
        write_json(out/'methods.json', methods)


def parse_member(row):
    route = row['route']
    source = row['sequence_source']
    key = coordinate(*values(row, LINK))
    location = optional_coordinate(values(row, PLACEMENT))
    boundary = integer(row['boundary_truncated'], 'boundary flag')
    original = identifier(row['original_id'])
    annotation = values(row, ANNOTATION)
    if not annotation[0] or boundary not in (0, 1):
        raise ValueError(f'Invalid member metadata: {row["member_id"]}')
    name = row['member_id']
    if route == 'rna' and source == 'rna_fasta' and not boundary:
        ids = {'R:' + original}
    elif route == 'genome' and key == location and source in ('genome_contiguous', 'supplied_oriented'):
        ids = {'A:' + original}
        if source == 'genome_contiguous' and original == ':'.join(map(str, location)):
            ids.add('G:' + original)
    else:
        raise ValueError(f'Invalid member source and coordinates: {name}')
    if name not in ids:
        raise ValueError(f'Invalid member ID: {name}')
    return Member(name, route, original, location, annotation, (route, *key), source, bool(boundary))


def validate_directory(root, check_inputs=False):
    methods = json.loads((root/'methods.json').read_text(encoding='utf8'))
    if (methods.get('command') != 'cellular-build' or methods.get('schema_version') != 1
            or methods.get('status') != 'complete' or methods.get('exit_status') != 0):
        raise ValueError('Expected a completed cellular reference build')
    pins = methods['outputs_sha256']
    if set(pins) != ARTIFACTS or any(sha256(root/name) != digest for name, digest in pins.items()):
        raise ValueError('Cellular reference output checksum mismatch')
    if check_inputs:
        check_pins(methods['inputs_sha256'])
    opts = methods['parameters']
    length = integer(opts['prefix_length'], 'prefix length', 1)
    design, samples = sample_design(root/'samples.tsv')
    sequences = fasta(root/'members.fa.gz')
    representative_fasta = fasta(root/'cellular_starts.fa')
    members = {}
    groups = defaultdict(list)
    linked = defaultdict(set)
    for row in rows(root/'membership.tsv', ('group_id', 'prefix', *MEMBER_FIELDS)):
        member = parse_member(row)
        name = member.member_id
        group = row['group_id']
        if (name in members or name not in sequences or row['prefix'] != group
                or exclusion(sequences[name], length) or sequences[name][:length] != group):
            raise ValueError(f'Inconsistent member sequence, group or duplicate ID: {name}')
        members[name] = member
        groups[group].append(name)
        linked[member.count_key].add(group)
    if not groups or set(members) != set(sequences) or set(groups) != set(representative_fasta):
        raise ValueError('FASTA and membership IDs disagree')
    omitted = {}
    for row in rows(root/'exclusions.tsv', (*MEMBER_FIELDS, 'reason')):
        member = parse_member(row)
        if member.member_id in members or member.member_id in omitted or row['reason'] not in ('short_prefix', 'ambiguous_prefix'):
            raise ValueError(f'Invalid exclusion: {member.member_id}')
        omitted[member.member_id] = member.count_key

    units, declared = {}, {}
    for row in rows(root/'count_units.tsv', (*UNIT_FIELDS, *samples)):
        route = row['route']
        key = (route, *coordinate(*values(row, LINK)))
        if route not in ROUTES or key in units:
            raise ValueError(f'Invalid or duplicate conventional count key: {key}')
        units[key] = tuple(integer(row[s], f'unit count for {s}') for s in samples)
        declared[key] = (row['attribution'], tuple(row['group_ids'].split(';')) if row['group_ids'] else ())
    if set(linked).union(omitted.values()) - set(units):
        raise ValueError('Member links to an absent conventional count key')
    expected, totals, abundance = summaries(units, linked, set(omitted.values()), design, samples, opts)
    if declared != expected:
        raise ValueError('Conventional count-key attribution disagrees with membership')
    seen = set()
    for row in rows(root/'representatives.tsv', ('group_id', 'representative', *ANNOTATION, 'member_count')):
        group, name = values(row, ('group_id', 'representative'))
        if group in seen or group not in groups or name not in groups[group]:
            raise ValueError(f'Invalid representative or group: {group}, {name}')
        best = min(groups[group], key=lambda n: ranking(members[n], sequences[n],
                         units[members[n].count_key], opts['representative_priority']))
        if (best != name or representative_fasta[group] != sequences[name]
                or values(row, ANNOTATION) != members[name].annotation
                or integer(row['member_count'], 'member count', 1) != len(groups[group])):
            raise ValueError(f'Representative sequence or ranking disagrees for group {group}')
        seen.add(group)
    if seen != set(groups):
        raise ValueError('A group has no representative annotation')
    seen = set()
    for row in rows(root/'group_abundance.tsv', ('group_id', 'route', *samples)):
        key = values(row, ('group_id', 'route'))
        if (key[0] not in groups or key[1] not in ROUTES or key in seen
                or [integer(row[s], f'group count for {s}') for s in samples] != abundance[key]):
            raise ValueError(f'Group abundance does not reconcile for {key}')
        seen.add(key)
    if len(seen) != len(groups)*len(ROUTES):
        raise ValueError('Incomplete group abundance table')
    qc = json.loads((root/'qc.json').read_text(encoding='utf8'))
    expected_qc = dict(samples=list(samples), groups=len(groups), members=len(members),
                       excluded_members=len(omitted), count_units=len(units), counts=totals,
                       rna_membership_scope=('supplied_annotations' if opts['rna_members'] else 'fasta_records_only'))
    if qc != expected_qc:
        raise ValueError('QC totals do not reconcile with membership and conventional counts')
    return dict(status='valid', groups=len(groups), members=len(members), count_units=len(units), samples=samples)


def validate(args):
    print(json.dumps(validate_directory(Path(args.reference_dir), args.check_inputs), sort_keys=True))


def priorities(value):
    labels = value.split(',')
    if any(not IDENTIFIER.fullmatch(label) for label in labels) or len(labels) != len(set(labels)):
        raise argparse.ArgumentTypeError('Use unique comma-separated source classes')
    return labels


def positive(value):
    try:
        return integer(value, 'threshold or length', 1)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def parser():
    root = argparse.ArgumentParser(prog='capzyme reference', description=__doc__)
    commands = root.add_subparsers(dest='operation', required=True)
    fmt = argparse.ArgumentDefaultsHelpFormatter
    p = commands.add_parser('cellular-build', help='Build a collapsed cellular 5′ reference', formatter_class=fmt)
    p.set_defaults(handler=build)
    p.add_argument('--rna-fasta', required=True, help='Existing oriented RNA FASTA, optionally gzip')
    p.add_argument('--rna-members', help='Optional RNA member annotations and conventional count keys')
    p.add_argument('--rna-counts', required=True, help='Conventional RNA count matrix')
    p.add_argument('--genome-fasta', required=True, help='Uncompressed genomic FASTA')
    p.add_argument('--genome-fai', help='FASTA index (default: append .fai to the genome FASTA path)')
    p.add_argument('--genome-counts', required=True, help='Conventional genomic count matrix')
    p.add_argument('--genome-members', help='Optional annotations and coordinates for genomic members')
    p.add_argument('--genome-windows', help='Optional supplied, oriented FASTA windows keyed by genomic member ID')
    p.add_argument('--samples', required=True, help='Inclusion TSV with biological replicate blocks')
    p.add_argument('--prefix-length', type=positive, required=True, help='Exact collapse prefix length')
    p.add_argument('--window-length', type=positive, required=True, help='Maximum contiguous genomic window length')
    p.add_argument('--min-total-count', type=positive, required=True, help='Pooled genomic count cutoff')
    p.add_argument('--min-sample-count', type=positive, required=True, help='Count required in a sample for block support')
    p.add_argument('--min-replicate-blocks', type=positive, required=True, help='Required distinct supporting blocks')
    p.add_argument('--representative-priority', type=priorities, default=[], help='Comma-separated source classes in order')
    p.add_argument('-o', '--output-dir', required=True, help='New output directory outside the checkout')
    p = commands.add_parser('cellular-validate', help='Check a completed cellular reference', formatter_class=fmt)
    p.set_defaults(handler=validate)
    p.add_argument('--reference-dir', required=True, help='Completed output directory from cellular-build')
    p.add_argument('--check-inputs', action='store_true', help='Also verify original inputs at their recorded paths')
    return root


def main():
    root = parser()
    args = root.parse_args()
    try:
        args.handler(args)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        root.exit(1, f'capzyme reference: {exc}\n')
    except KeyboardInterrupt:
        root.exit(130, '\nInterrupted. Use a new output directory to retry.\n')


if __name__ == '__main__':
    main()
