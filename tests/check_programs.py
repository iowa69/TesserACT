#!/usr/bin/env python3
"""Two programs from one source (src/program.h): tesseract-asm for isolates, metatesseract-asm for metagenomes. Is each of them free of what only the other
one needs, and does each do what the trial engine, on which all other tests run, does for its kind of sample?

  check_programs.py [--asm ./tesseract-asm] [--meta ./metatesseract-asm] [--trial ./tesseract-trial] [--build build] [--no-runs]
  check_programs.py --since COMMIT [--jobs 2] [--work DIR]
        builds both engines of COMMIT and of this tree with the same stamps: which of them is still the same file? After a change that is meant for
        metagenomes alone tesseract-asm has to be; then nothing that was measured on isolates has to be measured again."""
import argparse, hashlib, os, re, shutil, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_save_points import Runner, check, environment, isolate, last, log, metagenome, same

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRETCH = 30          # lines that two files of the two folders may not have in common: then they belong into one that both use

def sources(*folders): return [os.path.join(ROOT, 'src', d, n) for d in folders for n in sorted(os.listdir(os.path.join(ROOT, 'src', d))) if n.endswith(('.cpp', '.h', '.inc'))]
def text(path): return open(path, encoding='utf-8').read()
def name(path): return os.path.relpath(path, os.path.join(ROOT, 'src'))
def nm(*args): return subprocess.run(['nm', *args], capture_output=True, text=True).stdout

def the_source():
    branched = set(re.search(r'^BRANCHED +:= ((?:.*\\\n)*.*)$', text(os.path.join(ROOT, 'Makefile')), re.M).group(1).replace('\\\n', ' ').split())
    using = {name(p) for p in sources('', 'isolate', 'meta') if '#include "program.h"' in text(p)}
    # this_engine.cpp has a branch in what the Makefile gives it: the checksum of its sources
    check(using == {b + '.cpp' for b in branched - {'this_engine'}}, 'the files with a branch are those that are compiled for each program', str(sorted(using ^ {b + '.cpp' for b in branched - {'this_engine'}})))
    lines = {}
    for p in sources('isolate'):
        l = [re.sub(r'\s+', ' ', x).strip() for x in text(p).split('\n')]
        for i in range(len(l) - STRETCH + 1): lines.setdefault('\n'.join(l[i:i + STRETCH]), (name(p), i + 1))
    twice = []
    for p in sources('meta'):
        l = [re.sub(r'\s+', ' ', x).strip() for x in text(p).split('\n')]
        for i in range(len(l) - STRETCH + 1):
            if '\n'.join(l[i:i + STRETCH]) in lines: twice.append(f'{name(p)}:{i + 1} = {"%s:%d" % lines[chr(10).join(l[i:i + STRETCH])]}')
    check(not twice, f'no {STRETCH} lines stand in src/isolate and in src/meta', ' '.join(twice[:3]))

def the_engines(asm, meta, build):
    switches = re.findall(r'"(TESSERACT_[A-Z0-9_]+)"', text(os.path.join(ROOT, 'src/meta/meta_switches.inc')))
    held = {e: {s for s in re.findall(rb'TESSERACT_[A-Z0-9_]+', open(e, 'rb').read())} for e in (asm, meta)}
    there = [s for s in switches if s.encode() in held[asm]]
    check(len(switches) > 10 and not there, f'tesseract-asm knows none of the {len(switches)} switches of a metagenome', ' '.join(there))
    check(all(s.encode() in held[meta] for s in switches), 'metatesseract-asm knows them all')
    own = {d: {l.split()[-1] for f in os.listdir(os.path.join(build, d)) if f.endswith('.o') for l in nm('--defined-only', '-g', os.path.join(build, d, f)).split('\n') if ' T ' in l} for d in ('isolate', 'meta')}
    has = {e: {l.split()[-1] for l in nm('--defined-only', e).split('\n') if l} for e in (asm, meta)}
    if not has[asm] or not own['meta']: print('  --    the steps in the engines are not looked for: no nm, or engines without names'); return
    found = sorted(own['meta'] & has[asm])
    check(not found, f'tesseract-asm holds none of the {len(own["meta"])} functions of src/meta', ' '.join(found[:4]))
    check(own['meta'] <= has[meta], 'metatesseract-asm holds them all')
    table = [s for s in has[meta] if 'isolateMode' in s]
    check(not table, 'metatesseract-asm has no table of rules for isolates', ' '.join(table))

def the_runs(asm, meta, trial, work):
    made = {}
    for kind, engine, (r1, r2, more) in (('isolate', asm, isolate(work)), ('metagenome', meta, metagenome(work))):
        for mode in ([], ['--mode', 'bold']):
            what = ' '.join([kind] + mode[1:]); a, b = (os.path.join(work, what.replace(' ', '_') + e) for e in ('.own', '.trial'))
            points = [] if mode else ['--save-points', 'polished']
            ok = check(Runner(engine, r1, r2, [])(a, *mode, *points) == 0, f'{what}: {os.path.basename(engine)} assembles it', last(a))
            if ok and check(Runner(trial, r1, r2, more)(b, *mode) == 0, f'{what}: the trial engine assembles it', last(b)): same(f'{what}: both write the same files', b, a)
        made[kind] = (os.path.join(work, kind + '.own'), engine, r1, r2)
    for kind, other, us, them in (('isolate', 'metagenome', 'tesseract', 'metatesseract'), ('metagenome', 'isolate', 'metatesseract', 'tesseract')):
        out, _, r1, r2 = made[kind]; on = os.path.join(work, kind + '.on')
        rc = Runner(made[other][1], r1, r2, [])(on, '--continue-from', out)
        check(rc != 0 and f'written by {us}, and this is {them}' in log(on), f'a save point of {us} is refused by {them}, with the reason', last(on))
    out, _, r1, r2 = made['isolate']; no = os.path.join(work, 'no')
    check(Runner(asm, r1, r2, ['--meta'])(no) == 2 and 'metatesseract-asm' in log(no) and not os.path.isdir(no), 'tesseract-asm --meta stops at once and names the other engine', last(no))
    helps = [subprocess.run([e, '--help'], capture_output=True, text=True, env=environment()).stdout for e in (asm, meta)]
    check('--organism NAME' in helps[0] and '--organism NAME' not in helps[1] and not any('--meta ' in h for h in helps), 'each engine describes its own options')
    first = [subprocess.run([e, '--version'], capture_output=True, text=True, env=environment()).stdout.split('\n') for e in (asm, meta)]
    check(first[0][0] == first[1][0] and first[0][0].startswith('TesserACT ') and 'metatesseract' in first[1][1] and 'metatesseract' not in ''.join(first[0]), 'one version, and metatesseract-asm says who it is')

def since(commit, jobs, work):
    trees = {}
    for which in ('before', 'now'):
        d = trees[which] = os.path.join(work, which); os.makedirs(d)
        if which == 'before':
            a = subprocess.run(['git', '-C', ROOT, 'archive', commit, 'src', 'Makefile'], stdout=subprocess.PIPE, check=True).stdout; subprocess.run(['tar', '-x', '-C', d], input=a, check=True)
        else: shutil.copytree(os.path.join(ROOT, 'src'), os.path.join(d, 'src')); shutil.copy(os.path.join(ROOT, 'Makefile'), d)
        p = subprocess.run(['make', '-C', d, f'-j{jobs}', 'GIT_COMMIT=same', 'SOURCESUM=same', 'tesseract-asm', 'metatesseract-asm'], capture_output=True, text=True)
        if p.returncode: print(p.stderr[-2000:]); return 2
    for e in ('tesseract-asm', 'metatesseract-asm'):
        a, b = (hashlib.sha256(open(os.path.join(trees[w], e), 'rb').read()).hexdigest() for w in ('before', 'now'))
        print(f'{e}: {"THE SAME FILE" if a == b else "another program"} as at {commit}')
    return 0

def main():
    o = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for n, d in (('asm', 'tesseract-asm'), ('meta', 'metatesseract-asm'), ('trial', 'tesseract-trial'), ('build', 'build')): o.add_argument('--' + n, default=os.path.join(ROOT, d))
    o.add_argument('--no-runs', action='store_true'); o.add_argument('--since'); o.add_argument('--jobs', default='2'); o.add_argument('--work')
    a = o.parse_args(); work = tempfile.mkdtemp(prefix='tesseract-programs.', dir=a.work)
    try:
        if a.since: return since(a.since, a.jobs, work)
        the_source(); the_engines(os.path.abspath(a.asm), os.path.abspath(a.meta), os.path.abspath(a.build))
        if not a.no_runs: the_runs(*(os.path.abspath(p) for p in (a.asm, a.meta, a.trial)), work)
    finally: shutil.rmtree(work, ignore_errors=True)
    print(f'check_programs: {check.done} checks, {check.failed} failed'); return check.failed > 0
if __name__ == '__main__': sys.exit(main())
