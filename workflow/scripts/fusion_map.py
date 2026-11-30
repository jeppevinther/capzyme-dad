"""Annotate distinct donors by indexed exact seeds and longest templated prefixes."""

from collections import Counter, defaultdict
from contextlib import nullcontext
from pathlib import Path
from dataclasses import dataclass, field

from fusion_common import (BASES, analysis, checked_rows, fasta, load_sites, read_table,
                           reverse_complement, table_writer, valid_sample, write_table)


MAP_FIELDS = ('search_id', 'extracted_seq', 'total_length', 'reference_id', 'strand',
              'start_5p', 'end_3p_templated', 'templated_seq', 'templated_length',
              'extension_3p', 'extension_length', 'mapping_type', 'mapping_multiplicity')
SUMMARY_FIELDS = ('search_id', 'sequence', 'length', 'status', 'mapping_type',
                  'templated_length', 'extension_length', 'hit_count', 'reported_hits')
PLACEMENT_FIELDS = (*MAP_FIELDS[:-1], 'reference_boundary_limited')


@dataclass
class Matches:
    best: int = 0
    hits: list = field(default_factory=list)
    count: int = 0

    def add(self, length, hit, limit):
        if length > self.best:
            self.best, self.hits, self.count = length, [], 0
        if length == self.best:
            self.count += 1
            if len(self.hits) < limit:
                self.hits.append(hit)


def donor_rows(path):
    with read_table(path, ('sequence', 'length')) as reader:
        if reader.fieldnames[:2] != ['sequence', 'length']:
            raise ValueError('Count matrix must start with sequence and length')
        samples = reader.fieldnames[2:]
        if not samples:
            raise ValueError('Count matrix needs at least one sample column')
        for sample in samples:
            valid_sample(sample)
        yield samples
        for row in checked_rows(reader):
            sequence = row['sequence']
            if not sequence or sequence != sequence.upper() or int(row['length']) != len(sequence):
                raise ValueError(f'Invalid sequence or length in matrix: {sequence}')
            counts = [int(row[sample]) for sample in samples]
            if min(counts) < 0 or not any(counts):
                raise ValueError(f'Expected nonnegative counts and at least one observation: {sequence}')
            yield sequence, counts


def start_positions(name, sign, length, starts_mode, starts, minimum):
    if starts_mode == 'any':
        return range(length-minimum+1)
    if starts_mode == 'first':
        # Position 1 is in the searched RNA orientation. Minus strand 5′ is FASTA length.
        return (0,)
    return sorted(pos-1 if sign == '+' else length-pos for pos in starts.get((name, sign), ()))


def seed_length(seq, mode, min_exact, min_templated, max_extension):
    thresholds = []
    if len(seq) >= min_exact:
        thresholds.append(min_exact)
    if mode == 'prefix' and max_extension and len(seq) > min_templated:
        thresholds.append(max(min_templated, len(seq)-max_extension))
    return min(thresholds, default=0)


def match_length(reference, offset, seq, seed, args):
    length = len(seq)
    if reference.startswith(seq, offset):
        return length if length >= args.min_mapping_length else 0
    required = max(args.min_templated_length, length-args.max_extension_length)
    if args.mode == 'exact' or required >= length or not reference.startswith(seq[seed:required], offset+seed):
        return 0
    end = min(len(reference)-offset, length-1)
    if end < required:
        return 0
    for i in range(required, end):
        if reference[offset+i] != seq[i]:
            return i
    return end


def search(queries, refs, args, approved, placements=None):
    # Scan once per distinct seed length, not once per donor. Most queries share one length.
    buckets = defaultdict(lambda: defaultdict(list))
    for seq in queries:
        minimum = seed_length(seq, args.mode, args.min_mapping_length,
                              args.min_templated_length, args.max_extension_length)
        if minimum and BASES.issuperset(seq):
            buckets[minimum][seq[:minimum]].append(seq)
    starts = defaultdict(set)
    for name, sign, pos in approved:
        starts[name, sign].add(pos)
    for name, sequence in sorted(refs.items()):
        orientations = [('+', sequence)]
        if args.both_strands:
            orientations.append(('-', reverse_complement(sequence)))
        for sign, oriented in orientations:
            for minimum, seeds in sorted(buckets.items()):
                for pos in start_positions(name, sign, len(oriented), args.start_mode, starts, minimum):
                    seed = oriented[pos:pos+minimum]
                    for seq in seeds.get(seed, ()):
                        found = queries[seq]
                        if placements is None and found.best == len(seq):
                            length = len(seq) if oriented.startswith(seq, pos) else 0
                        else:
                            length = match_length(oriented, pos, seq, minimum, args)
                        if length:
                            start = pos+1 if sign == '+' else len(oriented)-pos
                            end = start+length-1 if sign == '+' else start-length+1
                            found.add(length, (name, sign, start, end), args.max_hits)
                            if placements is not None:
                                suffix = seq[length:]
                                placements.writerow([args.search_id, seq, len(seq), name, sign, start, end,
                                    seq[:length], length, suffix, len(suffix),
                                    'prefix_extension' if suffix else 'exact',
                                    int(bool(suffix) and pos+length == len(oriented))])


def mapping_status(seq, result, args):
    minimum = seed_length(seq, args.mode, args.min_mapping_length,
                          args.min_templated_length, args.max_extension_length)
    if not minimum:
        return 'below_min_length'
    if not BASES.issuperset(seq):
        return 'ambiguous_sequence'
    if result.count > args.max_hits:
        return 'too_many_hits'
    if result.count == 0:
        return 'unmapped'
    return 'unique_within_search' if result.count == 1 else 'multiple'


def run(args):
    valid_sample(args.search_id)
    if bool(args.donor_sites) != (args.start_mode == 'user'):
        raise ValueError('Supply --donor-sites with --start-mode user only')
    with analysis(args, [args.counts, args.reference, args.donor_sites]) as (out, _, methods):
        refs = fasta(args.reference)
        approved = set()
        if args.donor_sites:
            approved, wildcards = load_sites(args.donor_sites, refs)
            if (not approved or wildcards or
                    not args.both_strands and any(sign == '-' for _, sign, _ in approved)):
                raise ValueError('Provide explicit donor start positions on enabled strands')
        donor_data = donor_rows(args.counts)
        samples = next(donor_data)
        queries = {}
        for seq, _ in donor_data:
            if seq in queries:
                raise ValueError(f'Duplicate donor sequence in count matrix: {seq}')
            queries[seq] = Matches()
        placement_file = (table_writer(out/'all_donor_placements.tsv.gz', PLACEMENT_FIELDS)
                          if args.all_placements else nullcontext())
        with placement_file as placements:
            search(queries, refs, args, approved, placements)
        endpoints = {axis: Counter() for axis in ('5ends', '3ends', 'intervals')}
        mapping_qc, extension_qc = Counter(), Counter()
        donor_data = donor_rows(args.counts)
        next(donor_data)
        files = (out/'donor_mapping_summary.tsv', out/'donor_mapping.tsv.gz')
        with table_writer(files[0], SUMMARY_FIELDS) as summary, table_writer(files[1], MAP_FIELDS) as details:
            for seq, counts in donor_data:
                result = queries[seq]
                status = mapping_status(seq, result, args)
                length, best = len(seq), result.best
                extension = length-best if best else None
                kind = ('prefix_extension' if extension else 'exact') if best else ''
                summary.writerow([args.search_id, seq, length, status, kind, best or None,
                                  extension, result.count, len(result.hits)])
                for name, sign, start, end in result.hits:
                    details.writerow([args.search_id, seq, length, name, sign, start, end,
                                      seq[:best], best, seq[best:], extension, kind, result.count])
                for sample, count in zip(samples, counts):
                    if not count:
                        continue
                    mapping_qc[sample, length, status, 'reads'] += count
                    mapping_qc[sample, length, status, 'distinct_sequences'] += 1
                    if extension:
                        extension_qc[sample, status, extension, 'reads'] += count
                        extension_qc[sample, status, extension, 'distinct_sequences'] += 1
                    if status == 'unique_within_search':
                        name, sign, start, end = result.hits[0]
                        endpoints['5ends'][sample, name, sign, start] += count
                        endpoints['3ends'][sample, name, sign, end] += count
                        endpoints['intervals'][sample, name, sign, start, end, best, length] += count
        coord = {'5ends': ('start_5p',), '3ends': ('end_3p_templated',),
                 'intervals': ('start_5p', 'end_3p_templated', 'templated_length', 'total_length')}
        for axis, fields in coord.items():
            write_table(out/f'donor_{axis}.tsv',
                        ('search_id', 'sample_id', 'reference_id', 'strand', *fields, 'reads'),
                        ((args.search_id, *key, value) for key, value in sorted(endpoints[axis].items())))
        for name, fields, data in (
            ('mapping_by_length', ('length', 'status'), mapping_qc),
            ('extension_lengths', ('status', 'extension_length'), extension_qc),
        ):
            write_table(out/f'{name}.tsv',
                        ('search_id', 'population', 'sample_id', *fields, 'measure', 'count'),
                        ((args.search_id, args.population, *key, value) for key, value in sorted(data.items())))
        methods.update(reference_records=len(refs), distinct_queries=len(queries),
                       count_matrix_sha256=methods['inputs_sha256'][str(Path(args.counts).resolve())],
                       algorithm='query-prefix index; reference scanned once per distinct seed length')
