#!/usr/bin/env python3
"""Tests of tests/check_outputs.py on runs of a few letters, written by hand. python3 tests/test_check_outputs.py; exit 0 when every check passes."""
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
fails = checks = 0


def run(join, letters, action='unseen'):
    """one contig, joined at 40-52 with letters that stand in none of the two segments and on no read of the table"""
    draw = random.Random(5)
    s = ''.join(draw.choice('ACGT') for _ in range(92))
    text = s[:40] + (s[40:52].lower() if letters == 'small' else s[40:52]) + s[52:]
    name = 'NODE_1_length_92_cov_9.0000_unk'
    with tempfile.TemporaryDirectory() as d:
        def write(f, lines):
            with open(os.path.join(d, f), 'w') as h:
                h.write('\n'.join(lines) + '\n')
        write('contigs.fasta', ['>' + name, text])
        write('assembly_graph.gfa', ['H\tVN:Z:1.0', 'S\t1\t' + s[:40], 'S\t2\t' + s[52:]])
        write('p2_edits.tsv', ['record\tfeature\toperation\tstart\tend\tbases', f'{name}\tOP\t{join}\t40\t52\t12'])
        said = ('NA', 'NA') if action == 'unseen' else ('N', '0.5')
        write('base_certainty.tsv', ['contig\tposition\taction\twritten\tmost_probable\terror_probability\tfragments\tcalls_for_written\tcalls_for_most_probable\tother_genome'] +
              [f'{name}\t{p}\t{action}\t{s[p]}\t{said[0]}\t{said[1]}\t0\t0\t0\t.' for p in range(40, 52)])
        out = subprocess.run([sys.executable, os.path.join(HERE, 'check_outputs.py'), d], capture_output=True, text=True).stdout
    broken = next((int(x.split()[1]) for x in out.split('\n') if x.startswith('  masked.a_letter_has_a_source: ')), 0)
    passed = next((int(x.split()[0]) for x in out.split('; ') if 'no source but the reads of their join' in x), 0)
    return broken, passed, out


def check(what, got, want):
    global fails, checks
    checks += 1
    if got[:2] != want:
        fails += 1
        print(f'  FAIL  {what}: broken, passed = {got[:2]}, not {want}\n{got[2]}')


# The letters of a gap that reads closed: a source that only p2_edits.tsv names.
check('capitals, four molecules across', run('join:read:gap=12:reads=4:pairs=0', 'capital'), (0, 12))
check('capitals, two molecules across', run('join:read:gap=12:reads=2:pairs=0', 'capital'), (0, 12))
check('capitals, one molecule across', run('join:read:gap=12:reads=1:pairs=3', 'capital'), (12, 0))
check('capitals, only pairs across', run('join:read:gap=12:reads=0:pairs=3', 'capital'), (12, 0))
check('small letters, one molecule across', run('join:read:gap=12:reads=1:pairs=0', 'small'), (0, 12))
check('small letters, no molecule across', run('join:read:gap=12:reads=0:pairs=1', 'small'), (12, 0))
check('letters that the join left open', run('join:read:gap=12:reads=4:pairs=0', 'small', 'guess'), (12, 0))
check('another kind of join', run('join:ends:gap=12:p=0.9990', 'capital'), (12, 0))
print(f'check_outputs.py: {checks} checks, {fails} failed')
sys.exit(1 if fails else 0)
