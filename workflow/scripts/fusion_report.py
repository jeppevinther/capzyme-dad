"""Assemble compact, static QC tables and a browser-readable summary."""

from html import escape
from itertools import islice
from pathlib import Path
import shutil

from fusion_common import (analysis, checked_rows, read_json, read_table, table_writer, write_json)


COUNT_TABLES = ('sample_counts.tsv', 'acceptor_totals.tsv', 'acceptor_counts.tsv', 'qc_rejections.tsv',
                'length_distribution.tsv', 'terminal_bases.tsv')
MAP_TABLES = ('mapping_by_length.tsv', 'extension_lengths.tsv')


def stage_files(root, tables):
    return [root/name for name in (*tables, 'methods.json')]


def check_stage(root, command, files, methods):
    source = read_json(root/'methods.json')
    if source.get('status') != 'complete' or source.get('command') != command:
        raise ValueError(f'Expected completed fusion {command} output in {root}')
    for path in files:
        if source['outputs_sha256'].get(path.name) != methods['inputs_sha256'][str(path)]:
            raise ValueError(f'Checksum mismatch for {path}')
    return source


def preview(path, title):
    tag = escape(path.name)
    with read_table(path) as reader:
        fields = reader.fieldnames
        rows = list(islice(checked_rows(reader), 16))
    header = ''.join(f'<th>{escape(field)}</th>' for field in fields)
    items = ''.join('<tr>'+''.join(f'<td>{escape(row[field])}</td>' for field in fields)+'</tr>'
                    for row in rows[:15])
    if not rows:
        items = f'<tr><td colspan="{len(fields)}">No observations</td></tr>'
    caption = 'Preview, first 15 rows. ' if len(rows) > 15 else ''
    return (f'<h2>{escape(title)}</h2><p>{caption}<a href="{tag}">Download TSV</a></p>'
            f'<div class="table"><table><thead><tr>{header}</tr></thead><tbody>{items}</tbody></table></div>')


def run(args):
    counts = Path(args.count_dir).resolve()
    mappings = [Path(path).resolve() for path in args.map_dir]
    if len(mappings) != len(set(mappings)):
        raise ValueError('Each mapping directory may be reported once')
    sources = stage_files(counts, (*COUNT_TABLES, 'qc.json'))
    sources += [path for root in mappings for path in stage_files(root, MAP_TABLES)]
    with analysis(args, sources) as (out, _, methods):
        stage = check_stage(counts, 'count', [counts/name for name in (*COUNT_TABLES, 'qc.json')], methods)
        qc = read_json(counts/'qc.json')
        write_json(out/'qc.json', qc)
        for name in COUNT_TABLES:
            shutil.copyfile(counts/name, out/name)
        searches = set()
        for root in mappings:
            meta = check_stage(root, 'map', [root/name for name in MAP_TABLES], methods)
            params = meta['parameters']
            key = params['search_id'], params['population']
            if key in searches:
                raise ValueError(f'Duplicate mapping search and population: {key}')
            searches.add(key)
            source_name = 'donor_counts.tsv' if key[1] == 'high_confidence' else 'donor_counts_all.tsv'
            if meta['count_matrix_sha256'] != stage['outputs_sha256'].get(source_name):
                raise ValueError(f'Mapping input does not match count population for {root}')
        if mappings:
            for name in MAP_TABLES:
                with read_table(mappings[0]/name) as reader, table_writer(out/name, reader.fieldnames) as writer:
                    writer.writerows([row[col] for col in reader.fieldnames] for row in checked_rows(reader))
                    for root in mappings[1:]:
                        with read_table(root/name, reader.fieldnames) as extra:
                            writer.writerows([row[col] for col in reader.fieldnames] for row in checked_rows(extra))
        titles = ('Read accounting by sample', 'Acceptor abundance and extension fractions',
                  'Acceptor positions and extension fractions', 'Candidate rejections',
                  'Sequence length and diversity', 'Terminal bases', 'Donor mapping by length', 'Unmatched 3′ lengths')
        policy = ('Unrestricted acceptor starts (exploratory)' if qc['unrestricted_sites']
                  else 'Explicit approved acceptor starts')
        sections = ''.join(preview(out/name, title) for name, title in zip((*COUNT_TABLES, *MAP_TABLES), titles)
                           if (out/name).exists())
        missing = '<p>No donor mapping supplied.</p>' if not mappings else ''
        (out/'report.html').write_text(f'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>CapZyme fusion QC</title>
<style>
body {{font: 1rem system-ui; margin: 2rem auto; padding: 0 1rem; max-width: 100rem; color: #152630}}
h2 {{margin-top: 2rem}} .table {{overflow: auto}}
table {{border-collapse: collapse; font-size: .9rem}} td, th {{padding: .5rem; border: 1px solid #bdcbd1}}
th {{background: #e9f0f2; text-align: left}} tbody tr:nth-child(even) {{background: #f5f8f9}}
</style><h1>CapZyme fusion QC</h1><p>{policy}</p>
<p>Counts are reads. Fractions use qualified anchored reads. Mapping uniqueness is scoped to each search.</p>
{missing}{sections}</html>
''', encoding='utf-8')
        methods['acceptor_reference_sha256'] = stage['acceptor_reference_sha256']
