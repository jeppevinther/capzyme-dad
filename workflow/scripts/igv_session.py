"""Export IGV Web App sessions from saved strand-specific 5-prime BigWigs."""
import argparse
import csv
from dataclasses import dataclass
from html import escape
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import quote, unquote

from bigwig2 import digest, sizes_file
from bigwig_normalization import table
from core import natural_key, sha256
from reference_hashes import expected_digest
from track_metadata import read_sample_metadata, recorded_track_paths

from resolve_igv_url import PLACEHOLDER, http_url, main as resolve_main, resolve_urls, write_json
STRANDS = {'plus': '+', 'minus': '-'}
PALETTE = ('#000000', '#E69F00', '#56B4E9', '#009E73',
           '#F0E442', '#0072B2', '#D55E00', '#CC79A7')
TREATMENT_COLORS = {'untreated': '#777777', 'nudc': '#0072B2', 'mde': '#E69F00',
                    'rpp': '#D55E00', 'sprai': '#009E73'}


@dataclass(frozen=True)
class Track:
    sample: str
    strand: str
    path: Path
    normalization: str
    group: tuple | None


def asset_url(path, root, base):
    try:
        relative = path.relative_to(root)
    except ValueError as exc:
        raise ValueError(f'Asset is outside --asset-root: {path}') from exc
    return base + '/' + quote(relative.as_posix(), safe='/')


def saved_fasta_hash(provenance):
    parameters = provenance.get('parameters', {})
    fasta = parameters.get('reference')
    checksum = provenance.get('reference_fasta_sha256') or parameters.get('reference_sha256')
    if checksum or not fasta:
        return expected_digest(checksum, 'Recorded FASTA SHA-256')
    # Historical records store original arguments and checksums keyed by
    # absolute paths. Relative arguments can be recovered by a unique suffix.
    fasta = Path(fasta)
    candidates = [checksum for path, checksum in provenance.get('inputs_sha256', {}).items()
                  if (Path(path) == fasta if fasta.is_absolute()
                      else Path(path).parts[-len(fasta.parts):] == fasta.parts)]
    return expected_digest(candidates[0], 'Recorded FASTA SHA-256') if len(candidates) == 1 else None


def saved_tracks(directory, sizes, reference_hash, pin, samples, strand):
    meta = json.loads((directory / 'provenance.json').read_text(encoding='utf-8'))
    if not isinstance(meta, dict) or meta.get('status') != 'complete':
        raise ValueError(f'BigWig provenance is incomplete: {directory}')
    recorded = saved_fasta_hash(meta)
    if not (recorded or pin):
        raise ValueError(f'No FASTA checksum in {directory}; supply --reference-sha256 from the mapping run')
    if recorded and recorded != reference_hash:
        raise ValueError(f'FASTA checksum disagrees with BigWig provenance: {directory}')
    size_path = directory / 'reference.sizes.tsv'
    recorded_sizes = sizes_file(size_path)
    if sizes != recorded_sizes or digest(list(recorded_sizes.items())) != meta.get('reference_dictionary_sha256'):
        raise ValueError(f'FASTA and BigWig reference dictionaries disagree: {directory}')
    normalization = meta['normalization']
    comparable = normalization in ('rpm', 'deseq2', 'controls') or (
        normalization == 'supplied' and meta.get('factor_context_verified'))
    group = ('saved', str(directory)) if comparable else None
    outputs = meta['outputs_sha256']
    selection = meta.get('parameters', {}).get('strands', 'both')
    if selection not in (*STRANDS, 'both'):
        raise ValueError(f'Invalid saved strand selection: {directory}')
    entries = recorded_track_paths(meta, STRANDS if selection == 'both' else [selection])
    tracks = []
    for (sample, sign), relative in entries.items():
        if (samples and sample not in samples) or (strand != 'both' and strand != sign):
            continue
        path = (directory / relative).resolve()
        if (not path.is_relative_to(directory) or relative not in outputs or not path.is_file()
                or sha256(path) != outputs[relative]):
            raise ValueError(f'BigWig file is missing or differs from its recorded checksum: {path}')
        tracks.append(Track(sample, sign, path, normalization, group))
    return tracks, meta.get('sample_metadata', {})


def manifest_tracks(path, sizes, pin, samples, strand):
    if not pin:
        raise ValueError('--track-manifest requires --reference-sha256 from the mapping run')
    rows = table(path, ['sample_id', 'strand', 'bigwig', 'normalization'])
    try:
        import pyBigWig
    except ImportError as exc:
        raise ValueError('--track-manifest needs pyBigWig (capzyme-dad[tracks]) to check BigWig headers') from exc
    tracks = []
    for row in rows:
        sample, sign, filename, normalization = (
            row[key].strip() for key in ('sample_id', 'strand', 'bigwig', 'normalization'))
        sign = {'+': 'plus', '-': 'minus'}.get(sign, sign)
        if not (sample and sign in STRANDS and filename and normalization):
            raise ValueError(f'Invalid track row in {path}')
        if (samples and sample not in samples) or (strand != 'both' and strand != sign):
            continue
        bigwig = (path.parent / filename).resolve()
        if not bigwig.is_file():
            raise ValueError(f'Missing BigWig: {bigwig}')
        try:
            with pyBigWig.open(str(bigwig)) as reader:
                dictionary = reader.chroms() if reader.isBigWig() else {}
                # Legacy converters omit contigs with no signal from the header.
                if not dictionary or any(sizes.get(contig) != length for contig, length in dictionary.items()):
                    raise ValueError(f'BigWig header and FASTA dictionary disagree: {bigwig}')
        except RuntimeError as exc:
            raise ValueError(f'Cannot read BigWig: {bigwig}') from exc
        group = row.get('autoscale_group', '').strip()
        tracks.append(Track(sample, sign, bigwig, normalization,
                            ('declared', normalization, group) if group else None))
    return tracks


def build_tracks(tracks, metadata, args, root, base):
    if not tracks:
        raise ValueError('No matching BigWig tracks')
    if len({track.path for track in tracks}) != len(tracks):
        raise ValueError('A BigWig file was selected more than once')
    missing = set(args.sample or []) - {track.sample for track in tracks}
    if missing:
        raise ValueError('Selected samples have no matching tracks: ' + ', '.join(sorted(missing)))
    label = lambda t: metadata.get(t.sample, {})
    tracks.sort(key=lambda t: (
        t.strand != 'plus', label(t).get('treatment', '').casefold(),
        natural_key(label(t).get('replicate', '').casefold()), natural_key(t.sample),
        t.normalization, t.path))
    colors = dict(TREATMENT_COLORS)
    if args.colors:
        rows = table(args.colors, ['treatment', 'color'])
        overrides = {row['treatment'].strip().casefold(): row['color'].strip() for row in rows}
        if len(overrides) != len(rows) or '' in overrides or not all(overrides.values()):
            raise ValueError('Color TSV needs unique nonempty treatments and colors')
        colors.update(overrides)
    # Derive fallback colors from labels instead of selection order.
    result, groups = [], {}
    for number, track in enumerate(tracks, 1):
        treatment = label(track).get('treatment', '')
        replicate = label(track).get('replicate', '')
        treatment_key = treatment.casefold()
        color = colors.get(treatment_key, PALETTE[int(digest(treatment_key)[:8], 16) % len(PALETTE)])
        details = ' '.join(filter(None, (track.sample, treatment, f'rep {replicate}' if replicate else '')))
        entry = dict(name=f'{details} ({STRANDS[track.strand]}, {track.normalization})',
                     type='wig', format='bigwig', url=asset_url(track.path, root, base),
                     order=number, color=color, height=args.track_height,
                     autoscale=True, windowFunction='max')
        if track.group:
            group = groups.setdefault(track.group, f'{args.space}-{len(groups)+1}')
            entry['autoscaleGroup'] = group
        result.append(entry)
    return result


def read_faidx(path):
    sizes = {}
    for line in path.read_text(encoding='utf-8').splitlines():
        contig, length, *_ = line.split('\t')
        if not contig or contig in sizes or not length.isascii() or not length.isdecimal() or int(length) < 1:
            raise ValueError('Missing, duplicate or invalid FASTA index contig')
        sizes[contig] = int(length)
    if not sizes:
        raise ValueError('Empty FASTA index')
    return sizes


def check_locus(value, sizes):
    if value in sizes:
        return
    contig, colon, coordinate = value.rpartition(':')
    endpoints = coordinate.replace(',', '').split('-')
    if (not colon or contig not in sizes or len(endpoints) > 2
            or not all(p.isascii() and p.isdecimal() for p in endpoints)
            or not 1 <= int(endpoints[0]) <= int(endpoints[-1]) <= sizes[contig]):
        raise ValueError(f'Initial locus is outside the reference or invalid: {value}')


def numeric(value):
    if value in (None, '', 'NA', 'NaN', '.'):
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError('ROI enrichment values must be finite or missing')
    return result


def roi_features(path, args, sizes):
    features = []
    with path.open(newline='', encoding='utf-8-sig') as source:
        rows = csv.DictReader(source, delimiter='\t')
        fields = set(rows.fieldnames or [])
        if len(fields) != len(rows.fieldnames or []):
            raise ValueError(f'Duplicate ROI columns in {path}')
        chrom = 'chromosome' if 'chromosome' in fields else 'chr'
        start = 'start' if 'start' in fields else 'position'
        filters = {'treatment': args.roi_treatment, 'hit': args.roi_significant,
                   'padj': args.roi_max_padj, 'log2FoldChange': args.roi_min_abs_lfc,
                   'baseMean': args.roi_min_base_mean}
        required = {chrom, start} | {k for k, v in filters.items() if v is not None and v is not False}
        if missing := required - fields:
            raise ValueError(f'Missing ROI columns in {path}: ' + ', '.join(sorted(missing)))
        for number, row in enumerate(rows, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'Malformed ROI row: {path}:{number}')
            if args.roi_treatment and row['treatment'] not in args.roi_treatment:
                continue
            if args.roi_significant and row['hit'].casefold() not in ('true', 't', '1'):
                continue
            padj, lfc, mean = (numeric(row.get(col)) for col in ('padj', 'log2FoldChange', 'baseMean'))
            for value, lower, upper in ((padj, 0, 1), (mean, 0, math.inf)):
                if value is not None and not lower <= value <= upper:
                    raise ValueError(f'Invalid padj or baseMean in {path}:{number}')
            if (args.roi_max_padj is not None and (padj is None or padj > args.roi_max_padj)
                    or args.roi_min_abs_lfc is not None and (lfc is None or abs(lfc) < args.roi_min_abs_lfc)
                    or args.roi_min_base_mean is not None and (mean is None or mean < args.roi_min_base_mean)):
                continue
            contig, first = row[chrom], int(row[start])
            last = int(row.get('end') or first)
            if contig not in sizes or not 1 <= first <= last <= sizes[contig]:
                raise ValueError(f'ROI {path}:{number} is outside the selected reference: {contig}:{first}-{last}')
            site = row.get('site_id') or f'{contig}:{first}'
            gene = next((row[key] for key in ('rna_name', 'gene_name', 'representative_symbol', 'Geneid')
                         if row.get(key) not in (None, '', 'NA', '.')), '')
            description = ' | '.join(escape(str(value)) for value in (site, gene, row.get('strand', ''),
                                     *[f'{k}={v:g}' for k, v in (('log2FC', lfc), ('padj', padj), ('baseMean', mean))
                                       if v is not None]) if value)
            feature = dict(chr=contig, start=first-1, end=last, name=description,
                           description=description, site_id=site)
            if gene:
                feature['rna_name'] = gene
            for key in ('strand', 'treatment'):
                if row.get(key):
                    feature[key] = row[key]
            for key, value in (('log2FoldChange', lfc), ('padj', padj), ('baseMean', mean)):
                if value is not None:
                    feature[key] = value
            features.append(feature)
    return features


def write_upload_readme(path, session, session_name, root, output, base):
    urls = [value for key, value in session['reference'].items() if key.endswith('URL')]
    urls.extend(track['url'] for track in session['tracks'])
    asset_paths = sorted({unquote(url[len(PLACEHOLDER)+1:]) for url in urls
                          if url.startswith(PLACEHOLDER+'/')})
    # Quoted repr keeps filenames with spaces or control characters on one line.
    items = '\n'.join(f'- {item!r}' for item in asset_paths)
    if base == PLACEHOLDER:
        resolution = f"""On your Mac, keep this README, the resolver and the template together.
From that folder, enter the direct HTTP(S) URL of the uploaded archive root
once when prompted.

```bash
printf 'ERDA archive URL: '
IFS= read -r ERDA_ARCHIVE_URL
python3 resolve_igv_url.py --template {session_name} \\
  --base-url "$ERDA_ARCHIVE_URL" --output hosted.session.json
```

Open `hosted.session.json` using the IGV Web App session loader."""
    else:
        resolution = (f"The archive URL was set at export. Open `{session_name}` "
                      "using the IGV Web App session loader.")
    path.write_text(f"""# IGV Web App export

Upload only the referenced assets listed below to one ERDA directory,
preserving their paths relative to the archive root. The path of this
session folder relative to that root is `{output.relative_to(root).as_posix()}`.
For a linked FASTA, upload the target bytes as a regular file at the listed
path. Keep sample manifests, original statistical tables, logs and other
audit/provenance files outside the upload. The browser needs HTTP byte-range
access and cross-origin access to the files.

{items}

{resolution}

The final session JSON contains the track labels and any embedded ROI features.
Review it before sharing. The resolver uses only Python 3's standard library.
""", encoding='utf-8')


def generate(args):
    asset_root = Path(args.asset_root).resolve(strict=True)
    output = Path(args.output_dir).resolve()
    if not asset_root.is_dir() or output == asset_root or not output.is_relative_to(asset_root):
        raise ValueError('--output-dir must be a new directory inside an existing --asset-root')
    if output.exists():
        raise ValueError('--output-dir already exists; choose a fresh directory')
    if args.track_height < 1:
        raise ValueError('--track-height must be positive')
    if args.bundle_reference and (args.space != 'ncrna' or args.fasta_url
                                  or args.index_url or args.gzi_url):
        raise ValueError('--bundle-reference is for local ncRNA FASTA assets only')
    if any((args.roi_treatment, args.roi_significant, args.roi_max_padj is not None,
            args.roi_min_abs_lfc is not None, args.roi_min_base_mean is not None)) and not args.roi:
        raise ValueError('ROI filters require --roi')
    for value, maximum in ((args.roi_max_padj, 1), (args.roi_min_abs_lfc, math.inf),
                           (args.roi_min_base_mean, math.inf)):
        if value is not None and (not math.isfinite(value) or not 0 <= value <= maximum):
            raise ValueError('ROI cutoffs must be finite and nonnegative; padj must be at most 1')
    base = http_url(args.base_url, base=True) if args.base_url else PLACEHOLDER
    # A staged link can name the future hosted asset without duplicating a
    # large shared FASTA. Identity and indexing use the actual target bytes.
    reference_path = Path(args.reference)
    fasta_asset = reference_path.parent.resolve() / reference_path.name
    fasta = fasta_asset.resolve(strict=True)
    if not fasta.is_file():
        raise ValueError('Reference FASTA must be a file')
    before = fasta.stat()
    pin = expected_digest(args.reference_sha256, 'Mapping FASTA SHA-256')
    reference_hash = sha256(fasta)
    if pin and pin != reference_hash:
        raise ValueError('FASTA SHA-256 does not match --reference-sha256')
    metadata = read_sample_metadata(args.sample_metadata, args.replicate_column)
    reference = dict(id=args.reference_id or args.space,
                     name=args.reference_name or fasta.name)
    reference['fastaURL'] = (
        asset_url(output / 'reference' / fasta.name, asset_root, PLACEHOLDER) if args.bundle_reference else
        http_url(args.fasta_url) if args.fasta_url else asset_url(fasta_asset, asset_root, PLACEHOLDER))
    with fasta.open('rb') as handle:
        compressed = handle.read(2) == b'\x1f\x8b'
    if args.gzi_url and not compressed:
        raise ValueError('--gzi-url requires a BGZF-compressed FASTA')
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.capzyme-igv-', dir=output.parent) as temp:
        staging = Path(temp)
        directory = staging / 'reference'
        directory.mkdir()
        index_name = fasta.name + '.fai'
        gzi_name = fasta.name + '.gzi'
        command = [args.samtools, 'faidx', '--fai-idx', str(directory / index_name)]
        if compressed:
            command += ['--gzi-idx', str(directory / gzi_name)]
        completed = subprocess.run([*command, str(fasta)], check=False, capture_output=True, text=True)
        if completed.returncode or 'duplicate sequence' in completed.stderr.lower():
            raise ValueError('samtools faidx failed to produce an unambiguous index: ' + completed.stderr.strip())
        sizes = read_faidx(directory / index_name)
        reference['indexURL'] = http_url(args.index_url) if args.index_url else asset_url(
            output / 'reference' / index_name, asset_root, PLACEHOLDER)
        if compressed:
            if not (directory / gzi_name).is_file():
                raise ValueError('samtools faidx did not produce the BGZF index')
            reference['compressedIndexURL'] = http_url(args.gzi_url) if args.gzi_url else asset_url(
                output / 'reference' / gzi_name, asset_root, PLACEHOLDER)
        sizes_name = 'chrom.sizes'
        with (directory / sizes_name).open('x', encoding='utf-8') as file:
            for contig, length in sizes.items():
                file.write(f'{contig}\t{length}\n')
        reference['chromSizesURL'] = asset_url(output / 'reference' / sizes_name, asset_root, PLACEHOLDER)
        if args.bundle_reference:
            if fasta.name == sizes_name:
                raise ValueError('FASTA filename conflicts with the generated chrom.sizes filename')
            bundled = directory / fasta.name
            shutil.copyfile(fasta, bundled)
            if sha256(bundled) != reference_hash:
                raise ValueError('Bundled FASTA checksum differs from the original')
        after = fasta.stat()
        if (after.st_ino, after.st_mtime_ns, after.st_size) != (before.st_ino, before.st_mtime_ns, before.st_size):
            raise ValueError('Reference FASTA changed during export')

        samples = set(args.sample or [])
        tracks, saved_metadata = [], {}
        for dirname in args.tracks_dir or []:
            path = Path(dirname).resolve(strict=True)
            selected, labels = saved_tracks(path, sizes, reference_hash, pin, samples, args.strand)
            tracks.extend(selected)
            for sample in {track.sample for track in selected} & labels.keys():
                previous = saved_metadata.setdefault(sample, labels[sample])
                if previous != labels[sample] and sample not in metadata:
                    raise ValueError(f'Conflicting saved metadata for {sample}; supply --sample-metadata')
        if args.track_manifest:
            tracks = manifest_tracks(Path(args.track_manifest).resolve(strict=True),
                                     sizes, pin, samples, args.strand)
        session = dict(reference=reference,
                       tracks=build_tracks(tracks, saved_metadata | metadata, args, asset_root, PLACEHOLDER))
        if args.locus:
            check_locus(args.locus, sizes)
            session['locus'] = args.locus
        if args.roi:
            regions = []
            for item in args.roi:
                path = Path(item)
                features = roi_features(path, args, sizes)
                if features:
                    regions.append(dict(name=path.stem, color='rgba(230,159,0,0.24)', features=features))
            session['roi'] = regions
        session_name = f'{args.space}.session.json'
        emitted = session if base == PLACEHOLDER else resolve_urls(session, base)
        write_json(staging / session_name, emitted)
        shutil.copyfile(Path(__file__).with_name('resolve_igv_url.py'), staging / 'resolve_igv_url.py')
        write_upload_readme(staging / 'README.md', session, session_name, asset_root, output, base)
        output.mkdir()
        for item in staging.iterdir():
            item.rename(output / item.name)
    return output / session_name


def parser():
    cli = argparse.ArgumentParser(prog='capzyme igv-session', description=__doc__,
                                 epilog='Use capzyme igv-session resolve --help to fill an archive URL in a template.')
    cli.add_argument('--space', choices=('ncrna', 'genome'), required=True)
    cli.add_argument('--reference', required=True, help='Exact mapping FASTA (plain or BGZF)')
    cli.add_argument('--reference-sha256', help='Mapping FASTA digest; required when absent from track provenance')
    cli.add_argument('--reference-id')
    cli.add_argument('--reference-name')
    cli.add_argument('--asset-root', required=True, help='Local directory corresponding to the hosted archive root')
    cli.add_argument('--output-dir', required=True, help='New directory inside --asset-root')
    cli.add_argument('--base-url', help='Hosted archive directory URL; otherwise emit a template')
    cli.add_argument('--bundle-reference', action='store_true', help='Copy a small ncRNA FASTA into the output')
    cli.add_argument('--fasta-url', help='External URL for the exact reference FASTA')
    cli.add_argument('--index-url', help='External URL for its existing FAI')
    cli.add_argument('--gzi-url', help='External URL for its existing BGZF index')
    cli.add_argument('--samtools', default='samtools')
    sources = cli.add_mutually_exclusive_group(required=True)
    sources.add_argument('--tracks-dir', action='append', help='Complete CapZyme-DAD BigWig output directory; repeatable')
    sources.add_argument('--track-manifest', help='Legacy BigWig TSV: sample_id, strand, bigwig, normalization[, autoscale_group]')
    cli.add_argument('--sample-metadata', help='Optional TSV with sample_id, treatment and biological_replicate or replicate')
    cli.add_argument('--replicate-column', help='Use this sample metadata column for biological replicate labels')
    cli.add_argument('--sample', action='append', help='Select a sample ID; repeatable')
    cli.add_argument('--strand', choices=('plus', 'minus', 'both'), default='both')
    cli.add_argument('--track-height', type=int, default=55)
    cli.add_argument('--colors', help='Optional TSV with treatment and color')
    cli.add_argument('--locus', help='Initial contig or contig:start-end (one-based)')
    cli.add_argument('--roi', action='append', help='Saved CapZymeR results TSV; repeatable')
    cli.add_argument('--roi-treatment', action='append', help='Exact treatment label; repeatable')
    cli.add_argument('--roi-significant', action='store_true', help='Restrict to saved hit flags')
    cli.add_argument('--roi-max-padj', type=float)
    cli.add_argument('--roi-min-abs-lfc', type=float)
    cli.add_argument('--roi-min-base-mean', type=float)
    return cli


def main():
    if sys.argv[1:2] == ['resolve']:
        resolve_main(sys.argv[2:], prog='capzyme igv-session resolve')
    else:
        cli = parser()
        try:
            print(generate(cli.parse_args()))
        except (ValueError, OSError, KeyError) as exc:
            cli.exit(1, f'{cli.prog}: {exc}\n')


if __name__ == '__main__':
    main()
