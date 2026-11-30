"""Write a small artificial cellular reference example into a fresh directory."""

import argparse
from pathlib import Path


def generate(out):
    out.mkdir(parents=True)
    files = {
        'rna.fa': '>long\nACGTGGGGGG\n>curated\nACGTCA\n>alternate\nCCGGAA\n>uncertain\nNACTTT\n',
        'rna_members.tsv': 'member_id\tsource_class\tgene_symbol\tbiotype\tcount_reference\tcount_strand\tcount_position\n'
                           'long\tannotated_rna\tDemoA\tRNA\tlegacy_a\t+\t1\n'
                           'alternate\tannotated_rna\tDemoB\tRNA\tlegacy_a\t+\t1\n'
                           'curated\tcurated\tDemoC\tRNA\t\t\t\n',
        'genome.fa': '>demo\nACGTCCGT\nTTACGTTT\nAA\n',
        'genome.fa.fai': 'demo\t18\t6\t8\t9\n',
        'samples.tsv': 'sample_id\treplicate_block\tincluded\nA\tblock1\t1\nB\tblock1\t1\nC\tblock2\t1\nD\tblock3\t0\n',
        'rna_counts.tsv': 'chromosome\tstrand\tstart\tend\tA\tB\tC\tD\n'
                          'legacy_a\t+\t1\t1\t4\t2\t3\t99\n'
                          'curated\t+\t1\t1\t6\t0\t2\t99\n'
                          'uncertain\t+\t1\t1\t3\t1\t1\t99\n'
                          'wider_reference\t+\t1\t1\t1\t1\t1\t99\n',
        'genome_counts.tsv': 'chromosome\tstrand\tstart\tend\tA\tB\tC\tD\n'
                             'demo\t+\t1\t1\t4\t0\t2\t100\n'
                             'demo\t+\t5\t5\t4\t2\t0\t100\n'
                             'demo\t-\t8\t8\t2\t0\t4\t100\n'
                             'demo\t+\t18\t18\t3\t0\t3\t100\n',
        'genome_members.tsv': 'member_id\tchromosome\tstrand\tposition_5p\tsource_class\tgene_symbol\tbiotype\n'
                              'supplied\tdemo\t+\t1\tannotated_start\tDemoD\tRNA\n',
        'genome_windows.fa': '>supplied\nCCGGAAAA\n',
    }
    for filename, contents in files.items():
        (out/filename).write_text(contents, encoding='utf8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    generate(parser.parse_args().directory)
