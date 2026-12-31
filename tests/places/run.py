#!/usr/bin/env python3
"""Small cases: one place of a real sample each, cut out with cut.sh, and its drawn twin (draw.py). They run in seconds and show what a rule does there.

  run.py [--asm PATH] [--jobs N] [NAME ...]          all of list.tsv, or those named
  run.py --try "SWITCH=1 ..." NAME                   the same place with other switches, nothing expected

list.tsv, one line per question: name, from, to, switches ("-" for none), whole, broken, once, open or files, what it is about.
`whole`: one contig holds the true letters from..to (positions in ref.fa, from 1). `broken`: none may, the letters do not decide it.
`once`: no stretch of 1,000 of the true letters from..to stands in the contigs twice.
`open`: it should be whole and is not yet; no failure either way, and the line says when it is.
`files`: only that the files agree is asked, as in every case (tests/check_outputs.py); from and to are "-".
A switch that begins with - is an option (--meta). Fails if an answer is another one, if the files of the run tell different stories, or if a contig joins what the true sequence does not (two pieces of 200 letters, in another order or place).
A drawn case is made on the way. A real one whose reads are not here is named and skipped; at least one has to run."""
import argparse, concurrent.futures, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(os.path.dirname(HERE))
PLACES = os.environ.get('PLACES', os.path.join(os.path.dirname(TREE), 'places'))
PIECE = 200
LONG = 1000
sys.path.insert(0, HERE)
import draw


def fasta(path):
    out = []
    for line in open(path):
        if line[0] == '>': out.append([line[1:].split()[0], []])
        else: out[-1][1].append(line.strip().upper())
    return [(name, ''.join(parts)) for name, parts in out]


def turned(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def wrong(contig, truth):
    """Joins in the contig that the truth does not have: pieces that stand once in it, one after the other in the contig, elsewhere in the truth."""
    n, last = 0, None
    for i in range(0, len(contig) - PIECE + 1, PIECE):
        w = contig[i:i + PIECE]
        at = [(1, truth.find(w))] if w in truth else [(-1, truth.find(turned(w)))] if turned(w) in truth else []
        if not at or truth.count(w) + truth.count(turned(w)) != 1: continue
        strand, p = at[0]
        here = (strand, p - strand * i)
        if last and (here[0] != last[0] or abs(here[1] - last[1]) > 50): n += 1
        last = here
    return n


def run(asm, name, start, end, switches):
    env = {k: v for k, v in os.environ.items() if not k.startswith('TESSERACT_')}
    env.update(x.split('=', 1) for x in switches.split() if '=' in x)
    options = [x for x in switches.split() if x.startswith('--')]
    with tempfile.TemporaryDirectory(prefix='place.') as tmp:
        place, out = os.path.join(PLACES, name), os.path.join(tmp, 'out')
        if name.startswith('drawn_'):
            place = os.path.join(tmp, name)
            draw.write(name, place)
        truth = fasta(os.path.join(place, 'ref.fa'))[0][1]
        p = subprocess.run([asm, '-1', place + '/R1.fastq.gz', '-2', place + '/R2.fastq.gz', '-o', out, '-t', '2', *options], env=env, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True)
        if p.returncode: return {'error': p.stdout[-600:], 'log': p.stdout}
        contigs = [s for _, s in fasta(os.path.join(out, 'contigs.fasta'))]
        c = subprocess.run([sys.executable, os.path.join(TREE, 'tests', 'check_outputs.py'), out], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    text = truth[start - 1:end]
    both = [c + '|' + turned(c) for c in contigs]
    twice = sum(sum(c.count(text[i:i + LONG]) for c in both) > 1 for i in range(0, len(text) - LONG + 1, PIECE))
    return {'twice': twice, 'files': c.stdout if c.returncode else '', 'whole': any(text in c or text in turned(c) for c in contigs), 'contigs': len(contigs), 'longest': max(map(len, contigs), default=0),
            'Ns': sum(c.count('N') for c in contigs), 'wrong': sum(wrong(c, truth) for c in contigs), 'log': p.stdout}


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--asm', default=os.path.join(TREE, 'tesseract-asm'))
    a.add_argument('--jobs', type=int, default=2)
    a.add_argument('--try', dest='attempt', metavar='SWITCHES')
    a.add_argument('--log', metavar='WORD', help='also show the lines of the log with this word')
    a.add_argument('names', nargs='*')
    o = a.parse_args()
    cases = [line.rstrip('\n').split('\t') for line in open(os.path.join(HERE, 'list.tsv')) if line.strip() and line[0] != '#']
    if o.names: cases = [c for c in cases if c[0] in o.names]
    if o.attempt is not None: cases = [[*c[:3], o.attempt, '', c[5]] for c in {c[0]: c for c in cases}.values()]
    if not cases: sys.exit('no such case')
    away = {c[0] for c in cases if not c[0].startswith('drawn_') and not os.path.exists(os.path.join(PLACES, c[0], 'ref.fa'))}
    for name in sorted(away): print(f'  AWAY  {name}: no reads in {PLACES}')
    cases = [c for c in cases if c[0] not in away]
    failed = 0
    with concurrent.futures.ThreadPoolExecutor(o.jobs) as pool:
        for c, r in zip(cases, pool.map(lambda c: run(o.asm, c[0], int(c[1]) if c[1] != '-' else 1, int(c[2]) if c[2] != '-' else 1, c[3]), cases)):
            if 'error' in r: ok, said = False, 'the engine stopped: ' + r['error']
            else:
                ok = not r['wrong'] and not r['files'] and (o.attempt is not None or c[4] in ('open', 'files') or (r['twice'] == 0 if c[4] == 'once' else r['whole'] == (c[4] == 'whole')))
                said = f"{'files agree' if c[4] == 'files' and not r['files'] else f"{r['twice']} stretches twice" if c[4] == 'once' else 'whole' if r['whole'] else 'broken'} contigs={r['contigs']} longest={r['longest']} Ns={r['Ns']} wrong_joins={r['wrong']}" + (' FILES DISAGREE:\n' + r['files'] if r['files'] else '')
            failed += not ok
            word = 'FAIL' if not ok else 'OPEN' if c[4] == 'open' and not r['whole'] else 'PASS'
            print(f"  {word}  {c[0]} [{c[3]}] {said} | {c[5]}")
            if o.log: print(''.join('        ' + x + '\n' for x in r['log'].splitlines() if o.log in x), end='')
    print(f'places: {failed}/{len(cases)} failed' + (f', {len(away)} away' if away else ''))
    return 1 if failed or not cases else 0


if __name__ == '__main__': sys.exit(main())
