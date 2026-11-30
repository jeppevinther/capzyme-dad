"""Prepare explicit acceptor 5′ sites from FASTA records or ordinary counts."""

from pathlib import Path

from fusion_common import (SITE_FIELDS, analysis, checked_rows, fasta, load_sites,
                           read_table, site_key, write_table)


def count_sites(args, refs):
    passing = {}
    columns = ('chromosome', 'strand', 'start', 'end')
    samples = args.site_sample
    if not samples or len(set(samples)) != len(samples) or set(columns) & set(samples):
        raise ValueError('Choose unique --site-sample columns for count-derived sites')
    if args.min_replicates > len(samples):
        raise ValueError('--min-replicates exceeds the number of selected libraries')
    seen = set()
    with read_table(args.matrix, (*columns, *samples)) as reader:
        for row in checked_rows(reader):
            if row['chromosome'] not in refs:
                continue
            key = site_key(dict(reference_id=row['chromosome'], strand=row['strand'],
                                position_5p=row['start']), refs)
            if key[2] != int(row['end']) or key in seen:
                raise ValueError(f'Require single-base, nonduplicate matrix positions: {key}')
            seen.add(key)
            values = [int(row[sample]) for sample in samples]
            if min(values) < 0:
                raise ValueError('Site discovery requires nonnegative integer counts')
            total = sum(values)
            support = sum(count >= args.min_sample_count for count in values)
            if total >= args.min_total_count and support >= args.min_replicates:
                passing[key] = total, support
    return passing


def run(args):
    if not args.ids and not args.all_references:
        raise ValueError('Specify --ids or explicitly select --all-references')
    if args.mode == 'user' and not args.site_table or args.mode == 'counts' and not args.matrix:
        raise ValueError('User mode needs --site-table; counts mode needs --matrix')
    if (args.site_table and args.mode != 'user' or args.matrix and args.mode != 'counts'
            or args.site_sample and args.mode != 'counts'):
        raise ValueError('Site input flags must match --mode')
    with analysis(args, [args.reference, args.ids, args.site_table, args.matrix]) as (out, _, methods):
        names = None
        if args.ids:
            names = Path(args.ids).read_text().splitlines()
            if not names or any(not name or name != name.strip() for name in names) or len(set(names)) != len(names):
                raise ValueError('--ids must contain one unique exact identifier per line')
        refs = fasta(args.reference, None if names is None else set(names))
        if args.mode == 'user':
            keys, wildcards = load_sites(args.site_table, refs)
            if wildcards:
                raise ValueError('Use --mode unrestricted for wildcard sites')
            sites = dict.fromkeys(keys, ('', ''))
        elif args.mode == 'counts':
            sites = count_sites(args, refs)
        elif args.mode == 'unrestricted':
            signs = ('+', '-') if args.both_strands else ('+',)
            sites = {(name, sign, '*'): ('', '') for name in refs for sign in signs}
        else:
            sites = {(name, '+', 1): ('', '') for name in refs}
        if not sites:
            raise ValueError('No acceptor sites passed selection')
        groups = {}
        with (out/'acceptors.fa').open('w') as handle:
            for name, seq in refs.items():
                handle.write(f'>{name}\n')
                for i in range(0, len(seq), 80):
                    handle.write(seq[i:i+80]+'\n')
                groups.setdefault(seq, []).append(name)
        write_table(out/'acceptor_sites.tsv', (*SITE_FIELDS, 'policy', 'total_count', 'supporting_libraries'),
                    ((*key, args.mode, *evidence) for key, evidence in sorted(sites.items())))
        write_table(out/'acceptor_membership.tsv', ('sequence_group', 'reference_id', 'group_size'),
                    ((min(group), name, len(group)) for group in sorted(groups.values())
                     for name in sorted(group)))
        methods.update(reference_records=len(refs), exact_sequence_groups=len(groups), site_rows=len(sites))
