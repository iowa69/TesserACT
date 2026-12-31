#!/usr/bin/env python3
"""check_all_n.py RUN RUN_N: is RUN_N (--uncertain-letters N) the same run as RUN (small letters), with an N for each small letter?

Contigs, scaffolds and their names, the table of the letters, the AGP, the graph. Left aside: records wholly in small letters, which RUN_N leaves out, and what stands
behind them. Prints "same", how many letters are N and how many of them are small in RUN, or "other" and what differs."""
import os
import re
import sys


def fasta(path):
    out = []
    if os.path.exists(path):
        for line in open(path):
            if line[0] == '>':
                out.append([line[1:].strip(), []])
            else:
                out[-1][1].append(line.strip())
    return [(n, ''.join(s)) for n, s in out]


def rows(path):
    out = {}
    if os.path.exists(path):
        for line in list(open(path))[1:]:
            v = line.rstrip('\n').split('\t')
            out[v[0], int(v[1])] = v[2:]
    return out


low, high = sys.argv[1:3]
bad = []
hide = lambda s: re.sub('[a-z]', 'N', s)
a, b = (fasta(d + '/contigs.fasta') for d in (low, high))
x, y = ([(n, s) for n, s in v if not n.endswith('_short')] for v in (a, b))
if [n for n, _ in x] != [n for n, _ in y]:
    bad.append('names of contigs')
text = dict(x)
for (n, s), (_, t) in zip(x, y):
    if hide(s) != t:
        p = next((i for i, (c, d) in enumerate(zip(hide(s), t)) if c != d), -1)
        bad.append(f'{n} at {p}: {s[max(0, p - 5):p + 6]} is {t[max(0, p - 5):p + 6]}')
shorts = lambda v: [s for n, s in v if n.endswith('_short') and not s.islower()]
if shorts(a) != shorts(b):
    bad.append(f'{len(shorts(b))} short pieces and not {len(shorts(a))}: {len(set(shorts(a)) - set(shorts(b)))} are lost, {len(set(shorts(b)) - set(shorts(a)))} are new')
if any(re.search('[a-z]', s) for _, s in b):
    bad.append('small letters in contigs.fasta')
u, v = (fasta(d + '/scaffolds.fasta') for d in (low, high))
if [n for n, _ in u] != [n for n, _ in v]:
    bad.append('names of scaffolds')
for (n, s), (_, t) in zip(u, v):                              # the small letters of --meta that no table names (bridges, weak ends) are capitals in scaffolds.fasta: check_outputs.py compares it with the contigs
    if len(s) != len(t) or any(d != 'N' if c.islower() else c != d and d != 'N' for c, d in zip(s, t)):
        bad.append(f'scaffold {n}')
r, q = (rows(d + '/base_certainty.tsv') for d in (low, high))
for k, w in q.items():
    was = r.get(k)
    c = text[k[0]][k[1]] if k[0] in text else '?'
    if was is None:
        if not c.islower():
            bad.append(f'a row for {k}, a capital letter')
        continue
    small = c.islower() or was[0] == 'breaks_gene'
    if w[0] != ('masked' if small and was[0] != 'strain' else was[0]) or (was[0] != 'breaks_gene' and w[1:7] != was[1:7]):
        bad.append(f'row {k}: {was} is {w}')
if set(r) - set(q):
    bad.append(f'{len(set(r) - set(q))} rows are lost')
agp = [open(d + '/scaffolds.agp').read().splitlines() if os.path.exists(d + '/scaffolds.agp') else [] for d in (low, high)]
if len(agp[0]) != len(agp[1]):
    bad.append('rows of scaffolds.agp')
contig, scaffold = dict(y), dict(v)
for s, t in zip(*agp):                                        # a stretch that several contigs hold: where one of them has N, the row names another one that shows the letters
    if s == t:
        continue
    s, t = s.split('\t'), t.split('\t')
    at = contig.get(t[5], '')[int(t[6]) - 1:int(t[7])] if len(t) > 8 and t[4] == 'W' else ''
    if len(t) > 8 and t[8] == '-':
        at = at[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    if s[:5] != t[:5] or at != scaffold.get(t[0], '')[int(t[1]) - 1:int(t[2])] or not at:
        bad.append(f'scaffolds.agp: {t}')
for f in ('gaps.tsv', 'replicons.tsv', 'own_copies.tsv'):
    s, t = (open(d + '/' + f).read() if os.path.exists(d + '/' + f) else '' for d in (low, high))
    if f == 'own_copies.tsv':                                 # its last column lists the open letters, small or N
        s, t = (re.sub(r'\t[^\t]*$', '', z, flags=re.M) for z in (s, t))
    if s != t:
        bad.append(f)
g = [[z for z in open(d + '/assembly_graph.gfa') if z[0] in 'SL'] for d in (low, high)]
if g[0] != g[1]:
    bad.append('assembly_graph.gfa')
n = sum(t.count('N') for _, t in y)
print('other: ' + '; '.join(bad[:5]) if bad else f"same {n} N, {n - sum(s.count('N') for _, s in x)} of them small without the option")
sys.exit(bool(bad))
