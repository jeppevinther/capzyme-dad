"""Installed dispatcher; standalone tools never import Snakemake."""
from pathlib import Path
import runpy
import sys


def version(checkout):
    if (checkout / 'toolbox.py').is_file():
        import tomllib
        with (checkout / 'pyproject.toml').open('rb') as config:
            return tomllib.load(config)['project']['version']
    from importlib.metadata import version as distribution_version
    return distribution_version('capzyme-dad')


def main():
    checkout = Path(__file__).resolve().parent.parent
    if sys.argv[1:] == ['--version']:
        print(f'capzyme {version(checkout)}')
        return
    if (checkout / 'toolbox.py').is_file():
        root = checkout
    else:
        from importlib.util import find_spec
        root = Path(next(iter(find_spec('capzyme_resources').submodule_search_locations)))
    if len(sys.argv) > 1 and sys.argv[1] == 'report':
        sys.argv = [str(root / 'workflow/scripts/run_report.py'), *sys.argv[2:]]
        script = root / 'workflow/scripts/run_report.py'
    elif len(sys.argv) > 1 and sys.argv[1] in ('fusion', 'reference', 'igv-session'):
        name = {'fusion': 'fusion.py', 'reference': 'cellular_reference.py',
                'igv-session': 'igv_session.py'}[sys.argv[1]]
        script = root / 'workflow/scripts' / name
        sys.argv = [str(script), *sys.argv[2:]]
    elif len(sys.argv) > 1 and sys.argv[1] == 'workflow':
        sys.argv = [str(root / 'capzyme.py'), *sys.argv[2:]]
        script = root / 'capzyme.py'
    elif len(sys.argv) == 1 or sys.argv[1] in ('-h', '--help'):
        print('CapZyme-DAD: Data Analysis and Display for CapZyme-seq\n\n'
              'Commands: count, bigwig, trim, rna-align, genome-align, collapse, index-record, report\n'
              'Fusion analysis: fusion {sites,align,extract,count,map,report}\n'
              'Cellular references: reference {cellular-build,cellular-validate}\n'
              'Browser sessions: igv-session [resolve]\n'
              'Optional coordinator: workflow {doctor,example,check,preview,run}\n'
              'Use capzyme --version for the version and capzyme COMMAND --help for command options.')
        return
    else:
        script = root / 'toolbox.py'
    if script.parent != root:
        sys.path.insert(0, str(script.parent))
    runpy.run_path(str(script), run_name='__main__')
