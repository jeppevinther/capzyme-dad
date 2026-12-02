"""Sample labels and portable filenames shared by BigWig writing and export."""
import re

from bigwig_normalization import table


def read_sample_metadata(path, replicate_column=None):
    if path is None:
        if replicate_column:
            raise ValueError('--replicate-column requires --sample-metadata')
        return {}
    rows = table(path, ['sample_id', *([replicate_column] if replicate_column else [])])
    labels = {}
    for row in rows:
        sample = row['sample_id'].strip()
        if not sample or sample in labels:
            raise ValueError('Sample metadata requires unique nonempty sample_id values')
        replicate = (row[replicate_column] if replicate_column else
                     row.get('biological_replicate', '') or row.get('replicate', ''))
        labels[sample] = {'treatment': row.get('treatment', '').strip(),
                          'replicate': replicate.strip()}
    if not labels:
        raise ValueError('Empty sample metadata TSV')
    return labels


def track_filenames(samples, metadata):
    """Keep the original basename unless descriptive metadata was supplied."""
    names = {}
    for sample in samples:
        label = metadata.get(sample, {})
        parts = [sample]
        for field in ('treatment', 'replicate'):
            value = re.sub(r'[^A-Za-z0-9._-]+', '_', label.get(field, '')).strip('._-')
            if value:
                parts.append(value if field == 'treatment' else
                             ('rep' + re.sub(r'^rep(?:licate)?[._-]*', '', value, flags=re.I)
                              if re.match(r'^rep(?:licate)?[._-]*[0-9]', value, re.I)
                              else 'rep' + value))
        names[sample] = '_'.join(parts)
    if len(set(names.values())) != len(names):
        raise ValueError('Sample metadata produces colliding BigWig filenames')
    return names


def recorded_track_paths(provenance, strands):
    """Read new manifests, with the original name convention as a fallback."""
    expected = {(sample, strand) for sample in provenance['emitted_samples'] for strand in strands}
    if 'tracks' not in provenance:
        return {(sample, strand): f'tracks/{sample}.{strand}.bw' for sample, strand in expected}
    paths = {}
    for entry in provenance['tracks']:
        key = entry['sample_id'], entry['strand']
        path = entry['path']
        if (key in paths or not re.fullmatch(r'tracks/[A-Za-z0-9][A-Za-z0-9._-]*\.bw', path)
                or not path.endswith('.' + key[1] + '.bw')):
            raise ValueError(f'Invalid BigWig track entry: {entry}')
        paths[key] = path
    if paths.keys() != expected or len(set(paths.values())) != len(paths):
        raise ValueError('BigWig track list does not match the recorded samples and strands')
    return paths
