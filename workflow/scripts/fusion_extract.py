"""Extract and audit one biological 5′ extension observation per read name."""

from collections import Counter
from contextlib import closing, ExitStack
from dataclasses import asdict, dataclass
from itertools import chain
import json
import math
from pathlib import Path
import tempfile

from fusion_bam import NameJoin, PAIRED_BASES, cigar_ops, groups, prepare_bam
from fusion_common import (BASES, analysis, fasta, load_sites, read_json,
                           reverse_complement, table_writer, valid_sample, write_json)


QC_OPTIONS = (
    'min_donor_length', 'min_anchor_length', 'min_mapq', 'junction_length',
    'max_mismatch_fraction', 'allow_ambiguous_acceptor',
    'contiguous_mapq', 'contiguous_coverage', 'contiguous_mismatch_fraction', 'keep_contiguous',
)
DONOR_QUALITY_MODES = ('minimum_per_base', 'expected_errors', 'none')
CONTIGUOUS_MATCH = 'contiguous_match'
NO_CONTIGUOUS_MATCH = 'no_contiguous_match'
INSUFFICIENT_EVIDENCE = 'insufficient_evidence'
NOT_ASSESSED = 'not_assessed'
DEFAULT_DONOR_PHRED = 20
PHRED_ERROR_PROBABILITIES = tuple(10 ** (-q / 10) for q in range(94))
READ_FIELDS = (
    'sample_id', 'read_id', 'aligned', 'approved', 'candidate', 'anchor_qualified',
    'extracted_seq', 'extracted_length', 'extracted_quality', 'acceptor_id', 'acceptor_5p',
    'acceptor_strand', 'anchor_length', 'anchor_mismatches', 'anchor_indels',
    'anchor_ambiguous_bases', 'junction_exact_length', 'junction_mismatches', 'junction_indels',
    'cigar', 'mapq', 'alignment_score', 'edit_distance', 'clip_3p_length',
    'donor_min_phred', 'acceptor_assignment_status', 'junction_status',
    'contiguous_alignment_status', 'contiguous_sources', 'qc_status', 'qc_reason',
    'alternative_placements',
)
READ_OUTPUT_FIELDS = (*READ_FIELDS, 'donor_expected_errors', 'donor_quality_status')


def donor_quality_policy(parameters):
    mode = parameters.get('donor_quality_mode', 'minimum_per_base')
    phred = parameters.get('min_donor_phred')
    errors = parameters.get('max_donor_expected_errors')
    if mode not in DONOR_QUALITY_MODES:
        raise ValueError(f'Invalid donor quality mode: {mode}')
    if mode == 'minimum_per_base':
        phred = DEFAULT_DONOR_PHRED if phred is None else phred
        if not isinstance(phred, int) or not 0 <= phred <= 93:
            raise ValueError('Minimum donor Phred must be an integer between 0 and 93')
    elif phred is not None:
        raise ValueError('--min-donor-phred requires minimum_per_base donor quality mode')
    if mode == 'expected_errors':
        if not isinstance(errors, (int, float)) or not math.isfinite(errors) or errors < 0:
            raise ValueError('expected_errors mode requires a finite nonnegative --max-donor-expected-errors')
    elif errors is not None:
        raise ValueError('--max-donor-expected-errors requires expected_errors donor quality mode')
    return dict(donor_quality_mode=mode, min_donor_phred=phred, max_donor_expected_errors=errors)


@dataclass
class Anchor:
    acceptor_id: str
    acceptor_strand: str
    cigar: str
    mapq: int
    alignment_score: int | None
    edit_distance: int | None
    acceptor_5p: int | None = None
    extracted_seq: str | None = None
    extracted_quality: str | None = None
    clip_3p_length: int | None = None
    anchor_length: int = 0
    anchor_mismatches: int = 0
    anchor_indels: int = 0
    anchor_ambiguous_bases: int = 0
    junction_exact_length: int = 0
    junction_mismatches: int = 0
    junction_indels: int = 0
    error: str = ''

    @property
    def site(self):
        return self.acceptor_id, self.acceptor_strand, self.acceptor_5p

    def junction(self, minimum):
        if self.error:
            return 'not_assessed'
        if self.junction_mismatches or self.junction_indels:
            return 'imperfect'
        if self.junction_exact_length < minimum:
            return 'too_short'
        return 'exact'


def inspect(record, primary, refs, strict):
    sign = '-' if record.reverse else '+'
    hit = Anchor(record.ref, sign, record.cigar, record.mapq,
                 record.tags.get('AS'), record.tags.get('NM'))
    try:
        ops = cigar_ops(record.cigar)
    except ValueError as exc:
        hit.error = str(exc)
        return hit
    if any(op == 'H' for _, op in ops):
        hit.error = 'hard_clipping'
        return hit
    left = ops[0][0] if ops[0][1] == 'S' else 0
    right = ops[-1][0] if ops[-1][1] == 'S' else 0
    ops = ops[bool(left):len(ops)-bool(right)]
    if not ops or any(op not in PAIRED_BASES and op not in 'ID' for _, op in ops):
        hit.error = 'unsupported_cigar'
        return hit
    ref = refs.get(record.ref)
    start = record.pos - 1
    stop = start + sum(n for n, op in ops if op in 'MD=X')
    if ref is None or start < 0 or stop > len(ref) or stop <= start:
        hit.error = 'invalid_reference_span'
        return hit
    hit.acceptor_5p = stop if record.reverse else start+1
    donor, hit.clip_3p_length = (right, left) if record.reverse else (left, right)
    seq, qual = record.seq, record.qual
    # Secondary records often omit SEQ and QUAL. Reorient the full primary read.
    if seq == '*' and not record.primary and primary.seq != '*' and 'H' not in primary.cigar:
        seq, qual = primary.seq, primary.qual
        if primary.reverse != record.reverse:
            seq, qual = reverse_complement(seq), qual[::-1]
    if seq == '*':
        hit.error = 'missing_sequence'
        return hit
    expected = left + right + sum(n for n, op in ops if op in 'MI=X')
    if len(seq) != expected or (qual != '*' and len(qual) != expected):
        hit.error = 'invalid_query_span'
        return hit
    if record.reverse:
        hit.extracted_seq = reverse_complement(seq[len(seq)-donor:])
        hit.extracted_quality = qual[len(qual)-donor:][::-1] if qual != '*' else None
        seq, ref_chunk = seq[::-1], ref[start:stop][::-1]
        ops = reversed(ops)
    else:
        hit.extracted_seq = seq[:donor]
        hit.extracted_quality = qual[:donor] if qual != '*' else None
        ref_chunk = ref[start:stop]
    q, r = donor, 0
    exact_prefix = True
    for length, op in ops:
        if op in PAIRED_BASES:
            hit.anchor_length += length
            query, template = seq[q:q+length], ref_chunk[r:r+length]
            if query == template and BASES.issuperset(query):
                if exact_prefix:
                    hit.junction_exact_length += length
            else:
                for i, (a, b) in enumerate(zip(query, template)):
                    ambiguous = a not in BASES or b not in BASES
                    hit.anchor_ambiguous_bases += ambiguous
                    hit.anchor_mismatches += a != b
                    exact = not ambiguous and a == b
                    hit.junction_mismatches += (r+i < strict and not exact)
                    if exact_prefix and exact:
                        hit.junction_exact_length += 1
                    else:
                        exact_prefix = False
            q += length
            r += length
        else:
            hit.anchor_indels += length
            if r < strict:
                hit.junction_indels += length if op == 'I' else min(length, strict-r)
            if op == 'I':
                q += length
            else:
                r += length
            exact_prefix = False
    return hit


def contiguous(record, read_length, args):
    if not record.primary or record.flag & 512:
        return INSUFFICIENT_EVIDENCE
    if not record.mapped:
        return NO_CONTIGUOUS_MATCH
    try:
        ops = cigar_ops(record.cigar)
    except ValueError:
        return INSUFFICIENT_EVIDENCE
    aligned = sum(n for n, op in ops if op in PAIRED_BASES)
    if not aligned or any(op not in 'M=XS' for _, op in ops) or any(op == 'S' for _, op in ops[1:-1]):
        return NO_CONTIGUOUS_MATCH
    if not read_length or sum(n for n, _ in ops) != read_length:
        return INSUFFICIENT_EVIDENCE
    if aligned < args.contiguous_coverage * read_length:
        return NO_CONTIGUOUS_MATCH
    if record.mapq != 255 and record.mapq < args.contiguous_mapq:
        return NO_CONTIGUOUS_MATCH
    nm = record.tags.get('NM')
    if nm is None and all(op in '=XS' for _, op in ops):
        nm = sum(n for n, op in ops if op == 'X')
    if nm is not None and 0 <= nm <= aligned and nm > args.contiguous_mismatch_fraction * aligned:
        return NO_CONTIGUOUS_MATCH
    if record.mapq == 255 or nm is None or not 0 <= nm <= aligned:
        return INSUFFICIENT_EVIDENCE
    return CONTIGUOUS_MATCH


def donor_quality(records, sequence):
    qualities = set()
    for record in records:
        if (record.flag & (512 | 2048) or 'H' in record.cigar or record.seq == '*'
                or record.qual == '*' or len(record.qual) != len(record.seq)):
            continue
        if record.original_sequence.startswith(sequence):
            qual = record.qual[::-1] if record.reverse else record.qual
            donor_qual = qual[:len(sequence)]
            if all(33 <= ord(base) <= 126 for base in donor_qual):
                qualities.add(donor_qual)
    if len(qualities) == 1:
        return qualities.pop(), 'available'
    return None, 'conflicting' if qualities else 'missing'


def base_failures(hit, args):
    if hit.error:
        return [hit.error]
    failures = []
    if hit.anchor_length < args.min_anchor_length:
        failures.append('short_anchor')
    if hit.junction(args.junction_length) != 'exact':
        if hit.junction_mismatches:
            failures.append('junction_mismatch')
        if hit.junction_indels:
            failures.append('junction_indel')
        if not hit.junction_mismatches and not hit.junction_indels:
            failures.append('short_junction')
    if hit.anchor_mismatches > args.max_mismatch_fraction * hit.anchor_length:
        failures.append('anchor_mismatch_fraction')
    if hit.anchor_ambiguous_bases:
        failures.append('ambiguous_anchor_bases')
    return failures


def select_placements(records, primary, extras):
    # Keep the QC-failed primary for the candidate audit, while preventing QC-failed
    # alternate records in either stream from affecting placement selection.
    mapped = [record for record in chain(records, extras) if record.mapped
              and not record.flag & 2048 and (record is primary or not record.flag & 512)]
    if not mapped:
        return [], False
    if len(mapped) == 1 and mapped[0] is primary:
        score, other = primary.tags.get('AS'), primary.tags.get('XS')
        return mapped, other is not None and (score is None or other >= score)
    scores = [record.tags.get('AS') for record in mapped]
    best = max(score for score in scores if score is not None) if any(s is not None for s in scores) else None
    top = {}
    for record in mapped:
        if record.tags.get('AS') in (best, None):
            top.setdefault(record.placement, record)
    unknown = 'XS' in primary.tags and (best is None or primary.tags['XS'] > best
                                        or primary.tags['XS'] == best and len(top) < 2)
    return list(top.values()), unknown


def evaluate(records, primary, extras, refs, approved_sites, args):
    row = dict(aligned=int(any(r.mapped for r in chain(records, extras))), approved=0, candidate=0,
               anchor_qualified=0, acceptor_assignment_status='unmapped', junction_status='not_assessed')
    placements, unknown = select_placements(records, primary, extras)
    if not placements:
        return row, ['unmapped']
    hits = [inspect(record, primary, refs, args.junction_length) for record in placements]
    sites, wildcards = approved_sites
    approved = [hit for hit in hits if hit.site in sites or
                (hit.acceptor_5p is not None and hit.site[:2] in wildcards)]
    row['approved'] = int(bool(approved))
    # Keep the primary's descriptive alignment for unapproved reads.
    representative = (approved or hits)[0]
    row.update({k: v for k, v in asdict(representative).items() if k != 'error'})
    row['junction_status'] = representative.junction(args.junction_length)
    seqs = {hit.extracted_seq for hit in hits}
    distinct_sites = {hit.site for hit in hits}
    status = 'unique' if approved else 'unapproved'
    if unknown or len(seqs) > 1:
        status = 'ambiguous_junction'
    elif len(distinct_sites) > 1:
        status = 'ambiguous_acceptor'
    row['acceptor_assignment_status'] = status
    if len(hits) > 1 or unknown:
        row['alternative_placements'] = json.dumps([
            [*hit.site, hit.cigar, hit.extracted_seq, hit.alignment_score, hit.error or None]
            for hit in sorted(hits, key=lambda hit: (hit.acceptor_id, hit.acceptor_strand,
                                                     hit.acceptor_5p or 0, hit.cigar))],
            separators=(',', ':'))
    if status.startswith('ambiguous'):
        row.update(acceptor_id=None, acceptor_5p=None, acceptor_strand=None)
    if status == 'ambiguous_junction':
        row.update(extracted_seq=None, extracted_quality=None, junction_status='ambiguous')
        return row, ['ambiguous_junction']
    if not approved:
        return row, [representative.error or 'unapproved_site']
    if status == 'ambiguous_acceptor' and len(approved) != len(hits):
        return row, ['mixed_approved_sites']
    seq = representative.extracted_seq
    row['candidate'] = int(bool(seq))
    failures = sorted({reason for hit in approved for reason in base_failures(hit, args)})
    if failures:
        row['junction_status'] = ('imperfect' if any(h.junction(args.junction_length) == 'imperfect' for h in approved)
                                  else representative.junction(args.junction_length))
    if any(r.flag & 2048 for r in chain(records, extras)):
        failures.append('supplementary_alignment')
    if primary.flag & 512:
        failures.append('alignment_qc_failed')
    if len(placements) == 1 and placements[0] is primary:
        row['mapq'] = primary.mapq
        if primary.mapq == 255 or primary.mapq < args.min_mapq:
            failures.append('low_or_unavailable_mapq')
    elif status == 'ambiguous_acceptor':
        # The primary's MAPQ can be low because these observed alternatives tie.
        # Retain one global observation only if the user explicitly accepts this.
        if not args.allow_ambiguous_acceptor:
            failures.append('ambiguous_acceptor')
    elif placements[0].placement != primary.placement:
        failures.append('primary_disagreement')
    else:
        row['mapq'] = primary.mapq
        if primary.mapq == 255 or primary.mapq < args.min_mapq:
            failures.append('low_or_unavailable_mapq')
    row['anchor_qualified'] = int(not failures)
    if seq:
        qual, quality_status = donor_quality(chain(records, extras), seq)
        quality = tuple(ord(base)-33 for base in qual or '')
        if quality:
            phred = min(quality)
            errors = math.fsum(PHRED_ERROR_PROBABILITIES[q] for q in quality)
        else:
            phred = errors = None
        row.update(extracted_quality=qual, donor_quality_status=quality_status,
                   donor_min_phred=phred, donor_expected_errors=errors)
        if len(seq) < args.min_donor_length:
            failures.append('short_donor')
        if not BASES.issuperset(seq):
            failures.append('ambiguous_donor_bases')
        mode = getattr(args, 'donor_quality_mode', 'minimum_per_base')
        if mode != 'none' and quality_status == 'conflicting':
            failures.append('conflicting_donor_quality')
        elif mode == 'minimum_per_base' and (phred is None or phred < args.min_donor_phred):
            failures.append('low_or_missing_donor_quality')
        elif mode == 'expected_errors':
            if errors is None:
                failures.append('missing_donor_quality')
            elif errors > args.max_donor_expected_errors:
                failures.append('high_donor_expected_errors')
    return row, failures


def provenance(args):
    bam = Path(args.bam).resolve()
    meta_path = bam.with_name('methods.json')
    if bam.name != 'alignments.bam' or not meta_path.is_file():
        return None, None
    meta = read_json(meta_path)
    if meta.get('command') != 'align':
        return None, None
    if meta.get('status') != 'complete' or meta.get('sample_id') != args.sample_id:
        raise ValueError('Fusion alignment provenance is incomplete or belongs to a different sample')
    if not args.alternatives and 'alternatives.bam' in meta['outputs_sha256']:
        args.alternatives = str(bam.with_name('alternatives.bam'))
    return meta_path, meta


def ordinary_metadata(paths):
    return [path.with_name('provenance.json') if path.with_name('provenance.json').is_file() else None
            for path in paths]


def validate_sources(args, alignment, ordinary_paths, ordinary_metas, pins):
    if alignment:
        for source in (args.bam, args.alternatives):
            if source:
                path = Path(source).resolve()
                if Path(args.bam).resolve().parent != path.parent and source == args.alternatives:
                    continue
                if alignment['outputs_sha256'].get(path.name) != pins[str(path)]:
                    raise ValueError(f'Fusion alignment checksum differs from methods.json: {path}')
        if alignment['reference_sha256'] != pins[str(Path(args.reference).resolve())]:
            raise ValueError('Acceptor FASTA checksum differs from fusion alignment reference')
    descriptions = {}
    for (label, _), path, meta_path in zip(args.ordinary_bam, ordinary_paths, ordinary_metas):
        status = 'read_identity_check'
        if meta_path:
            meta = read_json(meta_path)
            expected = (meta.get('outputs_sha256') or {}).get(path.name)
            if expected and expected != pins[str(path)]:
                raise ValueError(f'Ordinary BAM checksum differs from provenance: {path}')
            params = meta.get('parameters') or {}
            fastq = params.get('fastq')
            source_hash = (meta.get('inputs_sha256') or {}).get(fastq)
            if not source_hash and fastq:
                source_hash = (meta.get('inputs_sha256') or {}).get(str(Path(fastq).resolve()))
            if source_hash and alignment:
                if source_hash == alignment['trimmed_fastq_sha256']:
                    status = 'matching_trimmed_fastq_hash'
                elif not Path(fastq).name.startswith('unmapped'):
                    raise ValueError(f'Ordinary BAM FASTQ provenance disagrees for {label}')
                else:
                    status = 'declared_unmapped_subset;read_identity_check'
        descriptions[label] = status
    return descriptions


def scan(args, refs, approved_sites, sources, writer, qc):
    counts, reasons = Counter(), Counter()
    main, alternatives, *ordinary = sources
    for read_id, records in main:
        primary_records = [record for record in records if record.primary]
        if len(primary_records) != 1:
            raise ValueError(f'Require one primary record per local read name: {read_id}')
        primary = primary_records[0]
        extras = alternatives.lookup(read_id) if alternatives else []
        full_sequence = '*' if 'H' in primary.cigar else primary.original_sequence
        for record in chain(records, extras):
            if record.seq != '*' and 'H' not in record.cigar:
                original_sequence = record.original_sequence
                if full_sequence != '*' and original_sequence != full_sequence:
                    raise ValueError(f'Alignments disagree on original read sequence: {read_id}')
                full_sequence = original_sequence
        row, failures = evaluate(records, primary, extras, refs, approved_sites, args)
        matches, ordinary_statuses = [], []
        for (label, _), source in zip(args.ordinary_bam, ordinary):
            others = source.lookup(read_id)
            other_primary = [record for record in others if record.primary]
            if len(other_primary) > 1:
                raise ValueError(f'Duplicate ordinary primary read: {label}/{read_id}')
            status = INSUFFICIENT_EVIDENCE
            for record in other_primary:
                if (full_sequence != '*' and record.seq != '*' and 'H' not in record.cigar
                        and full_sequence != record.original_sequence):
                    raise ValueError(f'Ordinary BAM sequence disagrees with local read: {label}/{read_id}')
                read_length = len(full_sequence) if full_sequence != '*' else 0
                if not read_length and record.seq != '*' and 'H' not in record.cigar:
                    read_length = len(record.seq)
                status = contiguous(record, read_length, args)
            ordinary_statuses.append(status)
            if status == CONTIGUOUS_MATCH:
                matches.append(label)
        if matches:
            status = CONTIGUOUS_MATCH
        elif INSUFFICIENT_EVIDENCE in ordinary_statuses:
            status = INSUFFICIENT_EVIDENCE
        else:
            status = NO_CONTIGUOUS_MATCH if ordinary else NOT_ASSESSED
        counts['high_confidence_before_contiguous'] += row['candidate'] and not failures
        if matches and row['candidate']:
            counts['contiguous_candidates'] += 1
            if not args.keep_contiguous:
                failures.append('contiguous_alternative')
        seq = row.get('extracted_seq')
        if failures:
            outcome = 'rejected'
        else:
            outcome = 'high_confidence' if row['candidate'] else 'no_extension'
        row.update(sample_id=args.sample_id, read_id=read_id, extracted_length=None if seq is None else len(seq),
                   contiguous_alignment_status=status, contiguous_sources=','.join(matches),
                   qc_status=outcome, qc_reason=','.join(sorted(set(failures))))
        counts.update(['bam_reads', outcome])
        for key in ('aligned', 'approved', 'candidate', 'anchor_qualified'):
            counts[key] += row[key]
        counts['anchored_with_extension'] += row['anchor_qualified'] and row['candidate']
        counts['anchored_without_extension'] += row['anchor_qualified'] and seq == ''
        counts['ambiguous_acceptor'] += row['acceptor_assignment_status'].startswith('ambiguous')
        if row['candidate']:
            reasons.update(set(failures))
        if not args.aligned_only or row['aligned']:
            writer.writerow([row.get(key) for key in READ_OUTPUT_FIELDS])
    if alternatives:
        alternatives.finish()
        if alternatives.unmatched:
            raise ValueError('Alternative BAM has read names absent from the local primary BAM')
    for (label, _), source in zip(args.ordinary_bam, ordinary):
        source.finish()
        if counts['bam_reads'] and source.unmatched and not source.matched:
            raise ValueError(f'Ordinary BAM has no matching read names: {label}')
        if qc['complete_bam'] and source.unmatched:
            raise ValueError(f'Ordinary BAM has read names absent from complete local BAM: {label}')
        qc['ordinary_bams'][label].update(shared_names=source.matched, ordinary_only_names=source.unmatched)
    qc['counts'] = dict(counts)
    qc['omitted_unaligned_reads'] = counts['bam_reads'] - counts['aligned'] if args.aligned_only else 0
    qc['candidate_rejections'] = dict(reasons)


def run(args):
    valid_sample(args.sample_id)
    quality_policy = donor_quality_policy(vars(args))
    vars(args).update(quality_policy)
    labels = [label for label, _ in args.ordinary_bam]
    for label in labels:
        valid_sample(label)
    if len(labels) != len(set(labels)):
        raise ValueError('Ordinary BAM labels must be unique')
    meta_path, metadata = provenance(args)
    ordinary_paths = [Path(path).resolve() for _, path in args.ordinary_bam]
    ordinary_metas = ordinary_metadata(ordinary_paths)
    all_bams = [Path(p).resolve() for p in (args.bam, args.alternatives) if p] + ordinary_paths
    if len(all_bams) != len(set(all_bams)):
        raise ValueError('Use distinct BAM paths')
    paths = [*all_bams, args.reference, args.sites, meta_path, *ordinary_metas]
    with analysis(args, paths, ('samtools',)) as (out, log, methods):
        pins = methods['inputs_sha256']
        compatibility = validate_sources(args, metadata, ordinary_paths, ordinary_metas, pins)
        refs = fasta(args.reference)
        approved = load_sites(args.sites, refs)
        if not any(approved):
            raise ValueError('No approved acceptor sites')
        qc = {'sample_id': args.sample_id, 'complete_bam': bool(metadata or args.complete_bam),
              'unrestricted_sites': bool(approved[1]), 'aligned_only': args.aligned_only,
              'classification_policy_version': 2,
              'donor_quality_policy': quality_policy,
              'ordinary_bams': {label: {'compatibility': value} for label, value in compatibility.items()}}
        with tempfile.TemporaryDirectory(dir=out) as directory, ExitStack() as stack:
            tmp = Path(directory)
            sample_aliases = {args.sample_id, *args.ordinary_sample_alias}
            streams = []
            for i, path in enumerate(all_bams):
                is_local = i < 1 + bool(args.alternatives)
                prepared, samples = prepare_bam(path, i, tmp, args, log, refs if is_local else None,
                                                {args.sample_id} if is_local else sample_aliases)
                if not is_local:
                    qc['ordinary_bams'][labels[i-1-bool(args.alternatives)]]['header_samples'] = samples
                streams.append(stack.enter_context(closing(groups(prepared, log))))
            main = streams.pop(0)
            alternatives = NameJoin(streams.pop(0)) if args.alternatives else None
            writer = stack.enter_context(table_writer(out/'fusion_reads.tsv.gz', READ_OUTPUT_FIELDS))
            scan(args, refs, approved, [main, alternatives, *(NameJoin(s) for s in streams)], writer, qc)
        observed = qc['counts'].get('bam_reads', 0)
        input_count = args.input_read_count
        if input_count is None and qc['complete_bam']:
            input_count = observed
        if input_count is not None and (input_count < observed or qc['complete_bam'] and input_count != observed):
            raise ValueError('Declared trimmed-read count conflicts with local BAM')
        qc['input_trimmed_reads'] = input_count
        qc['aligned_reads_are_lower_bound'] = not qc['complete_bam']
        write_json(out/'qc.json', qc)
        methods.update(sample_id=args.sample_id, unrestricted_sites=bool(approved[1]),
                       acceptor_reference_sha256=pins[str(Path(args.reference).resolve())],
                       acceptor_sites_sha256=pins[str(Path(args.sites).resolve())])
