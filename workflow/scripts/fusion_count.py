"""Count exact 5′ extensions with disk-backed aggregation and separate QC populations."""

from collections import Counter
from contextlib import closing
from itertools import groupby
from pathlib import Path
import sqlite3
import tempfile

from fusion_common import (POPULATIONS, analysis, checked_rows, read_json, read_table,
                           table_writer, valid_sample, write_json, write_table)
from fusion_extract import (CONTIGUOUS_MATCH, INSUFFICIENT_EVIDENCE, NO_CONTIGUOUS_MATCH,
                            NOT_ASSESSED, QC_OPTIONS, READ_FIELDS, donor_quality_policy)


ACCEPTOR = ('acceptor_id', 'acceptor_strand', 'acceptor_5p')
SAMPLE_FIELDS = ('input_trimmed_reads', 'bam_reads', 'aligned', 'approved',
                 'anchored_without_extension', 'anchored_with_extension', 'candidate',
                 'high_confidence_before_contiguous', 'high_confidence', 'contiguous_candidates',
                 'ambiguous_acceptor', 'rejected',
                 'distinct_all_candidates', 'distinct_high_confidence')
SITE_TOTALS = ('aligned', 'approved', 'anchored_without_extension', 'anchored_with_extension',
               'candidate', 'high_confidence_before_contiguous', 'high_confidence',
               'contiguous_candidates', 'contiguous_assessed',
               'junction_assessed', 'junction_mismatch', 'junction_indel')
RATE_FIELDS = ('candidate_fraction', 'high_confidence_fraction',
               'junction_mismatch_rate', 'junction_indel_rate')
DISTINCT_FIELDS = ('distinct_all_candidates', 'distinct_high_confidence')
SITE_FIELDS = (*SITE_TOTALS, *RATE_FIELDS, *DISTINCT_FIELDS, 'contiguous_insufficient_evidence')
LEDGER_COUNTS = ('bam_reads', 'aligned', 'approved', 'candidate', 'anchor_qualified',
                 'anchored_with_extension', 'anchored_without_extension', 'ambiguous_acceptor',
                 'contiguous_candidates', 'high_confidence_before_contiguous',
                 'high_confidence', 'no_extension', 'rejected')
DB_INSERT = """INSERT INTO counts VALUES (?, ?, ?, ?, ?, 1, ?)
               ON CONFLICT DO UPDATE SET total=total+1, high=high+excluded.high"""


def read_path(directory):
    return Path(directory)/'fusion_reads.tsv.gz'


def acceptor_key(row):
    return row['acceptor_id'], row['acceptor_strand'], int(row['acceptor_5p'] or 0)


def reconcile(sample, qc, observed, metrics):
    counts = qc['counts']
    if any(type(value) is not int or value < 0 for value in counts.values()):
        raise ValueError(f'QC counts must be nonnegative integers for {sample}')
    bam_reads = counts.get('bam_reads', 0)
    trimmed = qc['input_trimmed_reads']
    if ((trimmed is not None and (type(trimmed) is not int or trimmed < bam_reads))
            or (qc.get('complete_bam') and trimmed != bam_reads)):
        raise ValueError(f'Trimmed-input denominator conflicts with BAM read count for {sample}')
    omitted = bam_reads - observed['bam_reads'] if qc.get('aligned_only') else 0
    recorded_omitted = qc.get('omitted_unaligned_reads', omitted)
    if type(recorded_omitted) is not int or omitted < 0 or recorded_omitted != omitted:
        raise ValueError(f'Invalid omitted unaligned read count for {sample}')
    # Omitted rows can only be unaligned rejects. Historical receipts lack the explicit
    # omission count, so for those the difference is bounded by the recorded input total.
    observed['bam_reads'] += omitted
    observed['rejected'] += omitted
    for name in LEDGER_COUNTS:
        expected = counts.get(name, 0)
        if expected != observed[name]:
            raise ValueError(f'Read table and QC disagree for {sample}/{name}: '
                             f'ledger {observed[name]}, QC {expected}')
    rejections = Counter()
    for (_, _, _, reason), count in metrics.items():
        rejections[reason] += count
    if dict(rejections) != qc['candidate_rejections']:
        raise ValueError(f'Read table and QC disagree on candidate rejection reasons for {sample}')


def ingest(db, sample, path, qc):
    denominators, metrics, observed = {}, Counter(), Counter()
    with read_table(path, READ_FIELDS) as reader, db:
        pending = []
        last = ''
        for row in checked_rows(reader):
            if row['sample_id'] != sample or row['read_id'] <= last:
                raise ValueError(f'Expected unique lexicographically sorted reads for {sample} in {path}')
            last = row['read_id']
            fields = ('aligned', 'approved', 'candidate', 'anchor_qualified')
            if any(row[field] not in ('0', '1') for field in fields):
                raise ValueError(f'Invalid read flags for {sample}/{last}')
            aligned, approved, candidate, anchored = (int(row[field]) for field in fields)
            outcome = row['qc_status']
            high = int(outcome == 'high_confidence')
            if (outcome not in ('high_confidence', 'no_extension', 'rejected')
                    or (qc.get('aligned_only') and not aligned)
                    or not (anchored <= approved <= aligned and candidate <= approved)
                    or (not aligned and outcome != 'rejected')
                    or (high and not (approved and candidate and anchored))
                    or (outcome == 'no_extension' and (candidate or not anchored))):
                raise ValueError(f'Inconsistent read status for {sample}/{last}: {outcome}')
            key = acceptor_key(row)
            stats = denominators.setdefault(key, Counter())
            evidence = row['contiguous_alignment_status']
            if evidence not in (CONTIGUOUS_MATCH, NO_CONTIGUOUS_MATCH, INSUFFICIENT_EVIDENCE, NOT_ASSESSED):
                raise ValueError(f'Invalid ordinary-alignment status for {sample}/{last}: {evidence}')
            contiguous = evidence == CONTIGUOUS_MATCH
            stats['aligned'] += aligned
            stats['approved'] += approved
            stats['candidate'] += candidate
            stats['high_confidence'] += high
            before_contiguous = high or row['qc_reason'] == 'contiguous_alternative'
            stats['high_confidence_before_contiguous'] += before_contiguous
            observed['high_confidence_before_contiguous'] += before_contiguous
            stats['anchored_with_extension'] += anchored and candidate
            stats['anchored_without_extension'] += anchored and not candidate
            stats['contiguous_candidates'] += candidate and contiguous
            stats['contiguous_assessed'] += candidate and evidence in (CONTIGUOUS_MATCH, NO_CONTIGUOUS_MATCH)
            stats['contiguous_insufficient_evidence'] += candidate and evidence == INSUFFICIENT_EVIDENCE
            stats['junction_assessed'] += bool(approved and row['junction_status'] in ('exact', 'imperfect', 'too_short'))
            stats['junction_mismatch'] += bool(approved and int(row['junction_mismatches'] or 0))
            stats['junction_indel'] += bool(approved and int(row['junction_indels'] or 0))
            observed.update(['bam_reads', outcome])
            for name, value in zip(fields, (aligned, approved, candidate, anchored)):
                observed[name] += value
            observed['anchored_with_extension'] += anchored and candidate
            observed['anchored_without_extension'] += anchored and not candidate
            observed['ambiguous_acceptor'] += row['acceptor_assignment_status'].startswith('ambiguous')
            observed['contiguous_candidates'] += candidate and contiguous
            if not candidate:
                continue
            sequence = row['extracted_seq']
            if not sequence or len(sequence) != int(row['extracted_length']):
                raise ValueError(f'Invalid counted sequence for {sample}/{last}')
            pending.append((sample, sequence, *key, high))
            for reason in set(filter(None, row['qc_reason'].split(','))):
                metrics[(*key, reason)] += 1
            if len(pending) >= 10000:
                db.executemany(DB_INSERT, pending)
                pending.clear()
        db.executemany(DB_INSERT, pending)
    reconcile(sample, qc, observed, metrics)
    return denominators, metrics


def matrix(db, out, samples):
    fields = ('sequence', 'length', *samples)
    distinct = Counter()
    query = ('SELECT seq, sample, SUM(total), SUM(high) FROM counts '
             'GROUP BY seq, sample ORDER BY seq, sample')
    with table_writer(out/'donor_counts_all.tsv', fields) as all_rows, \
            table_writer(out/'donor_counts.tsv', fields) as high_rows:
        for seq, rows in groupby(db.execute(query), lambda row: row[0]):
            totals, high = {}, {}
            for _, sample, count, passed in rows:
                totals[sample], high[sample] = count, passed
                distinct[sample, 'distinct_all_candidates'] += 1
                distinct[sample, 'distinct_high_confidence'] += bool(passed)
            all_rows.writerow([seq, len(seq), *(totals.get(sample, 0) for sample in samples)])
            if any(high.values()):
                high_rows.writerow([seq, len(seq), *(high.get(sample, 0) for sample in samples)])
    return distinct


def donor_summaries(db, out):
    with table_writer(out/'donor_acceptor_counts.tsv.gz',
                      ('sample_id', *ACCEPTOR, 'sequence', 'length', *POPULATIONS)) as writer:
        for sample, seq, name, strand, pos, total, high in db.execute(
                "SELECT * FROM counts WHERE acceptor != '' ORDER BY sample, acceptor, strand, pos, seq"):
            writer.writerow([sample, name, strand, pos, seq, len(seq), total, high])
    lengths, terminal = Counter(), Counter()
    query = ('SELECT sample, seq, SUM(total), SUM(high) FROM counts GROUP BY sample, seq '
             'ORDER BY sample, seq')
    site_query = 'SELECT sample, seq, acceptor, strand, pos, total, high FROM counts ORDER BY sample, seq'
    for scope, rows in (
        ('sample', ((s, q, '', '', 0, a, h) for s, q, a, h in db.execute(query))),
        ('acceptor_site', db.execute(site_query)),
    ):
        for sample, seq, name, strand, pos, total, high in rows:
            if scope == 'acceptor_site' and not name:
                continue
            for population, count in zip(POPULATIONS, (total, high)):
                if count:
                    key = scope, sample, name, strand, pos, population, len(seq)
                    lengths[(*key, 'reads')] += count
                    lengths[(*key, 'distinct_sequences')] += 1
                    terminal[(*key, '5p', seq[0])] += count
                    terminal[(*key, '3p', seq[-1])] += count
    fields = ('scope', 'sample_id', *ACCEPTOR, 'population', 'length')
    write_table(out/'length_distribution.tsv', (*fields, 'measure', 'count'),
                ((*key, v) for key, v in sorted(lengths.items())))
    write_table(out/'terminal_bases.tsv', (*fields, 'end', 'base', 'reads'),
                ((*key, v) for key, v in sorted(terminal.items())))


def rates(stats):
    anchored = stats['anchored_without_extension'] + stats['anchored_with_extension']
    junctions = stats['junction_assessed']
    return (stats['anchored_with_extension']/anchored if anchored else '',
            stats['high_confidence']/anchored if anchored else '',
            stats['junction_mismatch']/junctions if junctions else '',
            stats['junction_indel']/junctions if junctions else '')


def acceptor_totals(db, out, samples, all_totals):
    fields = ('sample_id', 'acceptor_id', *SITE_FIELDS)
    query = ('SELECT acceptor, COUNT(*), SUM(high>0) FROM '
             '(SELECT acceptor, seq, SUM(high) AS high FROM counts WHERE sample=? '
             'GROUP BY acceptor, seq) GROUP BY acceptor')
    with table_writer(out/'acceptor_totals.tsv', fields) as writer:
        for sample in samples:
            distinct = {name: (total, high) for name, total, high in db.execute(query, (sample,))}
            for name, stats in sorted(all_totals[sample].items()):
                writer.writerow([sample, name, *(stats[k] for k in SITE_TOTALS), *rates(stats),
                                 *distinct.get(name, (0, 0)), stats['contiguous_insufficient_evidence']])


def run(args):
    samples = [sample for sample, _ in args.extraction]
    roots = [Path(directory).resolve() for _, directory in args.extraction]
    for sample in samples:
        valid_sample(sample)
    if len(samples) != len(set(samples)) or len(roots) != len(set(roots)):
        raise ValueError('Use unique sample IDs and extraction directories')
    paths = [path for root in roots for path in (read_path(root), root/'qc.json', root/'methods.json')]
    with analysis(args, paths) as (out, _, methods):
        qcs, accepted, totals_by_sample = {}, set(), {}
        policy = None
        with tempfile.TemporaryDirectory(dir=out) as tmp, closing(sqlite3.connect(Path(tmp)/'counts.sqlite')) as db:
            db.execute('''CREATE TABLE counts (sample TEXT, seq TEXT, acceptor TEXT, strand TEXT,
                          pos INTEGER, total INTEGER, high INTEGER,
                          PRIMARY KEY(sample, seq, acceptor, strand, pos)) WITHOUT ROWID''')
            fields = ('sample_id', *ACCEPTOR, *SITE_FIELDS)
            with table_writer(out/'acceptor_counts.tsv', fields) as acc, \
                    table_writer(out/'qc_rejections.tsv', ('sample_id', *ACCEPTOR, 'reason', 'candidates')) as reject:
                for sample, root in zip(samples, roots):
                    qc = read_json(root/'qc.json')
                    source = read_json(root/'methods.json')
                    if source.get('status') != 'complete' or source.get('sample_id') != sample or qc['sample_id'] != sample:
                        raise ValueError(f'Incomplete or wrong extraction for sample {sample}')
                    for path in (read_path(root), root/'qc.json'):
                        if source['outputs_sha256'].get(path.name) != methods['inputs_sha256'][str(path)]:
                            raise ValueError(f'Extraction checksum mismatch for {path}')
                    sample_policy = {key: source['parameters'][key] for key in QC_OPTIONS}
                    sample_policy.update(donor_quality_policy(source['parameters']))
                    if policy is not None and policy != sample_policy:
                        raise ValueError('Combine only extractions using one shared QC policy')
                    policy = sample_policy
                    qcs[sample] = qc
                    accepted.add((source['acceptor_reference_sha256'], source['acceptor_sites_sha256']))
                    counts, reasons = ingest(db, sample, read_path(root), qc)
                    site_distinct = {(n, s, p): (a, h) for n, s, p, a, h in db.execute(
                        'SELECT acceptor, strand, pos, COUNT(*), SUM(high>0) FROM counts '
                        'WHERE sample=? GROUP BY acceptor, strand, pos', (sample,))}
                    by_acceptor = totals_by_sample[sample] = {}
                    for key, values in sorted(counts.items()):
                        by_acceptor.setdefault(key[0], Counter()).update(values)
                        acc.writerow([sample, *key, *(values[k] for k in SITE_TOTALS), *rates(values),
                                      *site_distinct.get(key, (0, 0)), values['contiguous_insufficient_evidence']])
                    reject.writerows([sample, *key, n] for key, n in sorted(reasons.items()))
            if len(accepted) != 1:
                raise ValueError('Combine only extractions using one shared acceptor FASTA and site table')
            acceptor_totals(db, out, samples, totals_by_sample)
            distinct = matrix(db, out, samples)
            donor_summaries(db, out)
        summaries = {}
        for sample, qc in qcs.items():
            values = {k: qc['counts'].get(k, 0) for k in SAMPLE_FIELDS}
            values['input_trimmed_reads'] = qc['input_trimmed_reads']
            for key in ('distinct_all_candidates', 'distinct_high_confidence'):
                values[key] = distinct[sample, key]
            summaries[sample] = values
        write_table(out/'sample_counts.tsv', ('sample_id', *SAMPLE_FIELDS),
                    ([sample, *(summaries[sample][k] for k in SAMPLE_FIELDS)] for sample in samples))
        write_json(out/'qc.json', {'samples': qcs, 'sample_counts': summaries,
                                   'unrestricted_sites': any(qc['unrestricted_sites'] for qc in qcs.values())})
        methods.update(samples=samples, extraction_policy=policy)
        methods['acceptor_reference_sha256'], methods['acceptor_sites_sha256'] = accepted.pop()
