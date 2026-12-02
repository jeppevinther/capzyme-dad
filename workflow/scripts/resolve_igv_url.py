#!/usr/bin/env python3
"""Fill archive URLs in an IGV session template using Python's standard library."""
import argparse
import json
from pathlib import Path
from urllib.parse import urlsplit

PLACEHOLDER = '__CAPZYME_BASE_URL__'
URL_FIELDS = {'url', 'fastaURL', 'indexURL', 'chromSizesURL', 'compressedIndexURL'}


def http_url(value, *, base=False):
    parsed = urlsplit(value)
    if (parsed.scheme not in ('http', 'https') or not parsed.hostname or parsed.username is not None
            or any(c.isspace() for c in value) or (base and (parsed.query or parsed.fragment))):
        raise ValueError(f'Expected an absolute HTTP(S) {"archive directory" if base else "asset"} URL')
    return value.rstrip('/') if base else value


def resolve_urls(value, base):
    if isinstance(value, list):
        return [resolve_urls(item, base) for item in value]
    if isinstance(value, dict):
        return {
            key: base + item[len(PLACEHOLDER):]
            if key in URL_FIELDS and isinstance(item, str) and item.startswith(PLACEHOLDER + '/')
            else resolve_urls(item, base)
            for key, item in value.items()
        }
    return value


def write_json(path, data):
    with path.open('x', encoding='utf-8') as output:
        json.dump(data, output, ensure_ascii=False, indent=2, allow_nan=False)
        output.write('\n')


def main(argv=None, prog=None):
    cli = argparse.ArgumentParser(prog=prog, description=__doc__)
    cli.add_argument('--template', type=Path, required=True)
    cli.add_argument('--base-url', required=True)
    cli.add_argument('--output', type=Path, required=True)
    args = cli.parse_args(argv)
    try:
        session = json.loads(args.template.read_text(encoding='utf-8'))
        if not isinstance(session, dict) or not isinstance(session.get('tracks'), list):
            raise ValueError('Expected an IGV JSON session with tracks')
        resolved = resolve_urls(session, http_url(args.base_url, base=True))
        if session == resolved:
            raise ValueError('No CapZyme archive URL placeholders found')
        write_json(args.output, resolved)
    except (ValueError, OSError) as exc:
        cli.exit(1, f'{cli.prog}: {exc}\n')
    print(args.output)


if __name__ == '__main__':
    main()
