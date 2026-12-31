#!/usr/bin/env python3
"""Save points of whole runs (src/save_point.h): a run that goes on from one writes the files of a run in one piece, byte for byte, and a file that is
damaged, half written, or from another run is refused.

  check_save_points.py --asm ./tesseract-trial [--points NAMES] [--work DIR]              two small drawn samples, an isolate and a metagenome
  check_save_points.py --asm ./tesseract-trial --reads R1 R2 [--meta] [--threads 6] ...   the comparison alone, on real reads
  check_save_points.py --compare DIR DIR                                                 are the files of two runs the same?

Compared is every file: byte for byte, but for report.json and report.html, where times, paths, memory, threads, and what says that the run was continued
are taken out. The logs behind the point are compared line by line, too, without times and memory: they say what every step counted, and so tell of a hidden
state long before it changes a letter."""
import argparse, collections, gzip, json, os, random, re, shutil, signal, subprocess, sys, tempfile, time

# ---- are two runs the same? ----------------------------------------------------------------------------------------------------
FREE = {'command', 'started_at', 'started', 'peak_memory_bytes', 'continued', 'reads_kept', 'threads', 'provenance', 'ms'}
def plain(x):
    if isinstance(x, dict): return {k: plain(v) for k, v in x.items() if k not in FREE and 'seconds' not in k and not k.endswith('_ms')}
    return [plain(v) for v in x] if isinstance(x, list) else x
def differ(x, y, at=''):
    if isinstance(x, dict) and isinstance(y, dict):
        for k in sorted(set(x) | set(y)):
            if k in x and k in y: yield from differ(x[k], y[k], at + '/' + k)
            else: yield f'{at}/{k} is only in one'
    elif isinstance(x, list) and isinstance(y, list):
        if len(x) != len(y): yield f'{at} has {len(x)} and {len(y)} entries'
        for i, (u, v) in enumerate(zip(x, y)): yield from differ(u, v, f'{at}[{i}]')
    elif x != y: yield f'{at}: {str(x)[:60]!r} and {str(y)[:60]!r}'
def page(text, folders):
    for d in folders: text = text.replace(d, 'OUT')
    for what in (r'<li><b>Not in one piece</b>.*?</li>', r'<span class="pill">(\d+ threads|[\d.]+ (ms|s|min|h)[^<]*|\d+ m \d\d s|\d+ min[^<]*|\d{4}-\d\d-\d\d [\d:]+)</span>', r'<dt>(Started|Wall clock|Peak memory|Threads|Time)</dt><dd>.*?</dd>',
                 r'<div class="card-l">Runtime</div>.*?</div><div class="card-s">.*?</div>', r'<h4>Command</h4><pre>[^<]*</pre>', r'\b(?:\d+ h )?\d+ m \d\d s\b', r'\b\d[\d.]*(?: |&nbsp;)?(?:ms|s|min|h)\b', r'(?s)<section id="timeline">.*?</section>'):
        text = re.sub(what, '', text)
    return text.split('\n')
def compare(a, b):
    """What is different between the output folders of two runs; the number of files that are the same."""
    files = [{n for n in os.listdir(d) if not n.startswith('save_point.')} for d in (a, b)]
    bad = [f'only {d} has {n}' for d, own, other in ((a, files[0], files[1]), (b, files[1], files[0])) for n in sorted(own - other)]
    same = 0
    for n in sorted(files[0] & files[1]):
        x, y = (open(os.path.join(d, n), 'rb').read() for d in (a, b))
        if n == 'report.json': d = list(differ(plain(json.loads(x)), plain(json.loads(y))))
        elif n == 'report.html':
            u, v = (page(t.decode('utf-8', 'replace'), (os.path.abspath(a), os.path.abspath(b), a, b)) for t in (x, y))
            d = [f'line {i + 1}' for i, (p, q) in enumerate(zip(u, v)) if p != q] + ([f'{len(u)} and {len(v)} lines'] if len(u) != len(v) else [])
        else: d = [] if x == y else [f'{len(x)} and {len(y)} bytes']
        if d: bad.append(n + ': ' + '; '.join(d[:6]))
        else: same += 1
    return bad, same
def behind(log, start):
    lines = open(log, errors='replace').read().split('\n')
    at = [i for i, l in enumerate(lines) if l.startswith(start)]
    if not at: return None
    out = collections.Counter()
    for l in lines[at[-1] + 1:]:
        if re.match(r'\[(memory|save-point|continue|outputs)| +warning: memory limit: ', l): continue             # outputs: how many files of an earlier run were in the folder
        l = re.sub(r'\S*/(?=[A-Za-z_]+\.[a-z_]+)', 'OUT/', l)
        l = re.sub(r'seconds asked=[\d.]+ written=[\d.]+', '', l)
        l = re.sub(r'\b(\w*(?:seconds|ms|sec|secs|time)|s|rss_delta_mb)=-?[\d.]+', r'\1=#', l)      # times, and one figure of the memory
        out[re.sub(r'\b[\d.]+ ?(s|min)\b|(?:(?<=peak memory )|(?<=input bases kept for this pass: ))[\d.]+ [KMG]B', '#', l).rstrip()] += 1
    return out
def compare_logs(one, continued, point):
    x, y = behind(one, f'[save-point] {point},'), behind(continued, '[continue]')
    if x is None or y is None: return [f'no line of the save point in {one if x is None else continued}'], 0
    return ['- ' + l for l in (x - y).elements()] + ['+ ' + l for l in (y - x).elements()], sum((x & y).values())

# ---- drawn samples ---------------------------------------------------------------------------------------------------------------
def dna(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def turned(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def changed(r, s, share): return ''.join(r.choice('ACGT'.replace(c, '')) if r.random() < share else c for c in s)
def sample(folder, name, seed, molecules):
    """`molecules`: (letters, round, depth). Pairs of 150 letters with errors that their qualities tell of."""
    r = random.Random(seed); paths = [os.path.join(folder, f'{name}_{i}.fq.gz') for i in (1, 2)]; pairs = []
    for text, ring, depth in molecules:
        long = text + text[:500] if ring else text
        for _ in range(int(depth * len(text) / 300)):
            size = max(160, int(r.gauss(340, 40))); at = r.randrange(0, max(1, len(text) if ring else len(text) - size)); f = long[at:at + size]
            if r.random() < 0.5: f = turned(f)
            pairs.append((f[:150], turned(f[-150:])))
    r.shuffle(pairs)
    for i, p in enumerate(paths):
        with gzip.open(p, 'wt', compresslevel=1) as o:
            for n, pair in enumerate(pairs):
                s, q = list(pair[i]), []
                for j in range(len(s)):
                    low = r.random() < 0.02 + 0.1 * j / 150
                    q.append('#' if low and r.random() < 0.3 else '3' if low else 'I')
                    if r.random() < (0.05 if low else 0.0005): s[j] = r.choice('ACGT')
                o.write(f'@r{n}/{i + 1}\n{"".join(s)}\n+\n{"".join(q)}\n')
    return paths
def isolate(folder):
    r = random.Random(3); g = dna(r, 90000); twice = dna(r, 1400)
    g = g[:20000] + twice + g[20000:45000] + turned(twice) + g[45000:70000] + changed(r, twice, 0.02) + g[70000:]
    return sample(folder, 'isolate', 4, [(g, False, 11), (dna(r, 5200), True, 60)]) + [[]]
def metagenome(folder):
    r = random.Random(6); a = dna(r, 40000); shared = dna(r, 2500); b = dna(r, 30000); c = dna(r, 25000)
    return sample(folder, 'meta', 7, [(a[:15000] + shared + a[15000:], False, 30), (changed(r, a, 0.008), False, 9), (b[:9000] + shared + b[9000:], False, 14), (c, False, 5), (dna(r, 5000), True, 80)]) + [['--meta']]

# ---- runs --------------------------------------------------------------------------------------------------------------------------
class Checks:
    def __init__(self): self.done = self.failed = 0
    def __call__(self, ok, what, detail=''):
        self.done += 1; self.failed += not ok
        print(('  ok    ' if ok else '  FAIL  ') + what + ('' if ok or not detail else f' -- {detail}'), flush=True)
        return ok
check = Checks()
def environment(extra=None): return {**{k: v for k, v in os.environ.items() if not k.startswith('TESSERACT_')}, **(extra or {})}
class Runner:
    def __init__(self, asm, r1, r2, more): self.asm, self.reads, self.more = asm, ['-1', r1, '-2', r2], more
    def command(self, out, *options, threads=3, reads=None, more=None): return [self.asm] + (reads or self.reads) + ['-o', out, '-t', str(threads)] + (self.more if more is None else more) + list(options)
    def start(self, out, *options, env=None, **k):
        with open(out + '.log', 'w') as log: return subprocess.Popen(self.command(out, *options, **k), stdout=log, stderr=log, env=environment(env))
    def __call__(self, out, *options, **k): return self.start(out, *options, **k).wait()
def log(out): return open(out + '.log', errors='replace').read()
def last(out): return log(out).strip().split('\n')[-1][:400]
def same(what, one, other, point=None):
    if not os.path.isdir(other): return check(False, what, 'no output folder')
    bad, n = compare(one, other); lines = 0
    if point and not bad: bad, lines = compare_logs(one + '.log', other + '.log', point)
    return check(not bad and n >= 6, f'{what} ({n} files' + (f', {lines} lines of the log' if point else '') + ')', ' | '.join(bad[:5]))
def point_file(out, p): return os.path.join(out, 'save_point.' + p)

def whole(work, points, kind, run, threads):
    """The proof: from every point, with several numbers of threads, the files of the run in one piece."""
    plain_run, one = os.path.join(work, kind + '.plain'), os.path.join(work, kind + '.one')
    check(run(plain_run, threads=threads[0]) == 0, f'{kind}: a run without save points', last(plain_run))
    if not check(run(one, '--save-points', 'all', threads=threads[0]) == 0, f'{kind}: a run that writes them', last(one)): return None
    same(f'{kind}: writing save points changes nothing', plain_run, one)
    check(not [n for n in os.listdir(plain_run) if 'save_point' in n], f'{kind}: no save point without the option')
    for p in points:
        if not check(os.path.isfile(point_file(one, p)), f'{kind}: {p} is written', last(one)): continue
        for t in threads:
            out = os.path.join(work, f'{kind}.{p}.{t}')
            check(run(out, '--continue-from', one, '--continue-at', p, threads=t) == 0, f'{kind}: goes on from {p} with {t} threads', last(out))
            same(f'{kind}: from {p} with {t} threads it is the run in one piece', one, out, p)
            c = json.load(open(os.path.join(out, 'report.json'))).get('continued', {}) if os.path.isfile(os.path.join(out, 'report.json')) else {}
            check(c.get('point') == p and c.get('other_engine') is False and 'Not in one piece' in open(os.path.join(out, 'report.html')).read(), f'{kind}: the reports say so', str(c)[:200])
            shutil.rmtree(out, ignore_errors=True)
    return one

def shim(work):
    """A library that says how much room a disk has: FREE_ON_DISK bytes."""
    lib = os.path.join(work, 'disk.so')
    if not sys.platform.startswith('linux'): return ''
    if not os.path.isfile(lib):
        open(lib + '.c', 'w').write('#define _GNU_SOURCE\n#include <dlfcn.h>\n#include <stdlib.h>\n#include <sys/statvfs.h>\n'
            'static int say(const char* f, const char* p, struct statvfs* s) { int (*real)(const char*, struct statvfs*) = dlsym(RTLD_NEXT, f); int e = real(p, s); const char* n = getenv("FREE_ON_DISK");\n'
            '  if (!e && n) s->f_bavail = strtoull(n, 0, 10) / s->f_frsize; return e; }\n'
            'int statvfs(const char* p, struct statvfs* s) { return say("statvfs", p, s); }\n')
        if subprocess.run(['cc', '-shared', '-fPIC', '-o', lib, lib + '.c', '-ldl'], stderr=subprocess.DEVNULL).returncode: return ''
    return lib
def small(work, points, asm, only=None, threads=(3, 1, 5)):
    for make, kind in ((isolate, 'isolate'), (metagenome, 'metagenome')):
        if only and kind != only: continue
        r1, r2, more = make(work); run = Runner(asm, r1, r2, more)
        one = whole(work, points, kind, run, list(threads))
        if not one: continue
        at = points[-1]; before = {n: open(os.path.join(one, n), 'rb').read() for n in os.listdir(one)}

        # twice in a row, writing the later points anew, and each of them again
        for i, p in enumerate(points):
            a = os.path.join(work, kind + '.again')
            check(run(a, '--continue-from', one, '--continue-at', p, '--save-points', 'all', threads=2) == 0, f'{kind}: goes on from {p} and writes the later points', last(a))
            same(f'{kind}: and is the run in one piece', one, a, p)
            check(sorted(n for n in os.listdir(a) if 'save_point' in n) == sorted('save_point.' + q for q in points[i + 1:]), f'{kind}: only the later points are there', str(os.listdir(a)))
            for q in points[i + 1:]:
                b = os.path.join(work, kind + '.twice')
                check(run(b, '--continue-from', a, '--continue-at', q, threads=4) == 0, f'{kind}: from {p}, and from there again from {q}', last(b))
                same(f'{kind}: from {p} to {q} to the end is the run in one piece', one, b, q)
                check([e['up_to'] for e in json.load(open(os.path.join(b, 'report.json')))['continued']['engines']] == [p, q], f'{kind}: the report names both parts')
                shutil.rmtree(b, ignore_errors=True)
            shutil.rmtree(a, ignore_errors=True)
        # into the folder of the first run, the way a user goes on after a power cut
        own = os.path.join(work, kind + '.own'); shutil.copytree(one, own)
        check(run(own, '--continue-from', own) == 0, f'{kind}: goes on in the same folder', last(own)); same(f'{kind}: and is the run in one piece', one, own, at); shutil.rmtree(own, ignore_errors=True)

        # ---- refused: the exit code, the sentence, and the folder that is not touched
        victim = os.path.join(work, kind + '.refused'); os.makedirs(victim); keep = os.path.join(victim, 'contigs.fasta')
        def refused(what, sentence, *options, source=one, env=None, **k):
            open(keep, 'w').write('kept')
            e = run(victim, '--continue-from', source, *options, env=env, **k); text = log(victim)
            check(e == 1 and re.search(sentence, text.strip().split('\n')[-1]) is not None and open(keep).read() == 'kept', f'{kind}: refused: {what}', f'exit {e}: {last(victim)}')
        other = sample(work, 'other', 99, [(dna(random.Random(1), 20000), False, 10)])
        refused('other reads', 'written from other reads', reads=['-1', other[0], '-2', other[1]])
        refused('the two files the other way round', 'written from other reads', reads=['-1', r2, '-2', r1])
        refused('one read file as single reads', 'written from', reads=['-s', r1])
        refused('--meta or not', "written by (meta)?tesseract, and this is", more=[] if more else ['--meta'])
        refused('another ladder', '-k acts before', '-k', '21,33,55')
        refused('--min-link', '--min-link acts before', '--continue-at', at, '--min-link', '4')
        refused('--no-correct', 'the read correction', '--no-correct')
        refused('a switch that was asked before', 'TESSERACT_CHIMERA_FACTOR was asked before', '--continue-at', at, env={'TESSERACT_CHIMERA_FACTOR': '1.23'})
        refused('a folder without a save point', 'there is no save point in it', source=work)
        if len(points) > 1: refused('a point that is not there', 'there is no file', '--continue-at', points[0], source=victim)
        # ---- the same reads under other names, another folder for them, and what acts only behind the point
        moved = os.path.join(work, 'moved'); os.makedirs(moved, exist_ok=True); names = [shutil.copy(p, os.path.join(moved, f'x{i}.fq.gz')) for i, p in enumerate((r1, r2))]
        out = os.path.join(work, kind + '.moved')
        check(run(out, '--continue-from', one, reads=['-1', names[0], '-2', names[1]]) == 0, f'{kind}: the same reads under other names are taken', last(out)); shutil.rmtree(out, ignore_errors=True); shutil.rmtree(moved)
        late = {'TESSERACT_CUT_AT_N': '1', 'TESSERACT_END_SOLVER': '0'}; a, b = os.path.join(work, kind + '.late1'), os.path.join(work, kind + '.late2')
        run(a, env=late); check(run(b, '--continue-from', one, env=late) == 0, f'{kind}: switches of the last steps may be others', last(b)); same(f'{kind}: and act as in a run in one piece', a, b)
        check('TESSERACT_CUT_AT_N=1 was not set so in the first run' in log(b) or 'TESSERACT_END_SOLVER' in log(b), f'{kind}: the log names them'); shutil.rmtree(a, ignore_errors=True); shutil.rmtree(b, ignore_errors=True)

        # ---- where the last steps keep the reads: in memory in the run in one piece; in the one that goes on in a file beside the results (--meta), or nowhere, and the read files are read again
        def place(d):
            kept = re.findall(r'^\[memory\] reads kept for the last steps: [\d.]+ MB(; their files are read again)?', log(d), re.M)            # TESSERACT_LEAN = 0
            return ['gz again' if k else 'in memory' for k in kept] or re.findall(r'^\[memory\] reads for the last steps: (in memory|in a file|gz again)', log(d), re.M)
        a = os.path.join(work, kind + '.packed'); e = run(a, '--continue-from', one, '--max-memory', '0.05'); there = 'in a file' if more else 'gz again'
        check(e == 0 and place(one) == ['in memory'] and place(a) == [there], f'{kind}: the reads lie {there} and not in memory', f'exit {e}, {place(one)}, {place(a)}: {last(a)}')
        same(f'{kind}: and it is the run in one piece', one, a, at); check(not [n for n in os.listdir(a) if n.startswith('.packed')], f'{kind}: that file is gone afterwards'); shutil.rmtree(a, ignore_errors=True)

        # ---- what acts behind an earlier point only: the later ones are refused, the earlier one is taken, and the run is the one in one piece with it
        for option, point in ((['--min-link', '4'], 'graph'), (['-c', '4'], 'corrected')):
            if point not in points: continue
            a, b = os.path.join(work, kind + '.opt1'), os.path.join(work, kind + '.opt2')
            check(run(a, '--save-points', point, *option) == 0 and run(b, '--continue-from', one, *option) == 0 and log(b).count(' cannot be used: ') == len(points) - 1 - points.index(point) and f'[continue] from save point {point} ' in log(b),
                  f'{kind}: {" ".join(option)} goes on from {point}', last(b)); same(f'{kind}: and is the run in one piece with {" ".join(option)}', a, b, point)
            shutil.rmtree(a, ignore_errors=True); shutil.rmtree(b, ignore_errors=True)

        # ---- damaged
        hurt = os.path.join(work, kind + '.hurt'); os.makedirs(hurt); r = random.Random(8)
        data = before['save_point.' + at]
        def damaged(what, content, sentence):
            open(point_file(hurt, at), 'wb').write(content); refused(what, sentence, source=hurt)
        damaged('cut short by one byte', data[:-1], 'is not whole')
        damaged('half of it', data[:len(data) // 2], 'is not whole')
        damaged('an empty file', b'', 'is no save point')
        damaged('a text file', b'hello world\n' * 100, 'is no save point')
        for i in range(6):
            where = r.randrange(len(data)); d = bytearray(data); d[where] ^= 1 << r.randrange(8); damaged(f'one bit of byte {where}', bytes(d), 'save point|format|machine|damaged|whole|holds')
        os.remove(point_file(hurt, at)); open(point_file(hurt, at) + '.part', 'wb').write(data); refused('a file that was not finished', 'there is no save point in it', source=hurt)
        if len(points) > 1:                                     # the latest is damaged: the one before it is taken, and the log says it
            open(point_file(hurt, at), 'wb').write(data[:-5]); shutil.copy(point_file(one, points[-2]), hurt); out = os.path.join(work, kind + '.earlier')
            check(run(out, '--continue-from', hurt) == 0 and f'save point {at} cannot be used' in log(out) and f'from save point {points[-2]} ' in log(out), f'{kind}: a damaged point, and the one before it is taken', last(out))
            same(f'{kind}: and it is the run in one piece', one, out, points[-2]); shutil.rmtree(out, ignore_errors=True)
        shutil.rmtree(hurt); shutil.rmtree(victim)

        # ---- a run that is stopped at any moment, and one that has no room
        seconds = json.load(open(os.path.join(one, 'report.json')))['total_seconds']; taken = 0
        for i, how in enumerate([signal.SIGINT, signal.SIGKILL, signal.SIGTERM] + [signal.SIGKILL] * 9):
            cut = os.path.join(work, kind + '.cut'); p = run.start(cut, '--save-points', 'all'); time.sleep(r.uniform(0.05, 1.0) * seconds); p.send_signal(how); p.wait()
            there = [q for q in points if os.path.isfile(point_file(cut, q))]; out = os.path.join(work, kind + '.on'); e = run(out, '--continue-from', cut)
            if not there: check(e == 1 and 'there is no save point in it' in last(out), f'{kind}: stopped by {how.name} before a point: said', last(out))
            else: taken += 1; check(e == 0, f'{kind}: stopped by {how.name} behind {there[-1]}: goes on', last(out)); same(f'{kind}: and is the run in one piece', one, out, there[-1])
            shutil.rmtree(cut, ignore_errors=True); shutil.rmtree(out, ignore_errors=True)
        check(taken > 0, f'{kind}: some of the stopped runs had a save point')
        # A limit on the size of a file plays the full disk: the save points hold the reads and are larger than everything else.
        full = os.path.join(work, kind + '.full'); limit = min(len(before['save_point.' + p]) for p in points) - 1; most = max(len(v) for n, v in before.items() if 'save_point' not in n)
        if limit > most:
            import resource
            def tight(): signal.signal(signal.SIGXFSZ, signal.SIG_IGN); resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
            with open(full + '.log', 'w') as l: e = subprocess.run(run.command(full, '--save-points', 'all'), stdout=l, stderr=l, env=environment(), preexec_fn=tight).returncode
            check(e == 0 and log(full).count('warning: step left out: save point') == len(points) and not [n for n in os.listdir(full) if 'save_point' in n], f'{kind}: no room: said, nothing half is left, and the run goes on', last(full))
            bad, n = compare(one, full); bad = [b for b in bad if not b.startswith('report.')]
            check(not bad and n >= 5, f'{kind}: and its files are those of any run', ' | '.join(bad)); shutil.rmtree(full, ignore_errors=True)
        else: check(False, f'{kind}: the test of a full disk cannot be made', f'{limit} {most}')

        # ---- the first command once more, into the folder of a run that has save points: nothing whole is lost before there is something as good
        def folder(name, points=points):
            d = os.path.join(work, kind + name); os.makedirs(d)
            for q in points: shutil.copy(point_file(one, q), d)
            return d
        def files(d): return {q: open(point_file(d, q), 'rb').read() for q in points if os.path.isfile(point_file(d, q))}
        old = {q: before['save_point.' + q] for q in points}; fits = f'[save-point] {at} of an earlier run is whole and fits this one'
        d = folder('.repeat0'); open(point_file(d, at) + '.part', 'wb').write(b'half'); p = run.start(d, '--save-points', 'all'); until = time.time() + 120
        while time.time() < until and p.poll() is None and fits not in log(d): time.sleep(0.002)
        p.kill(); p.wait(); text = log(d)
        check(fits in text and f'--continue-from {d}' in text and 'correcting' not in text, f'{kind}: the command once more: the start says that a point is there, and how to go on from it', text[-600:])
        check(files(d) == old and not os.path.exists(point_file(d, at) + '.part'), f'{kind}: killed before its first point: the old ones are there, the half one is not', str(os.listdir(d)))
        check(run(d + 'on', '--continue-from', d) == 0, f'{kind}: and can be used', last(d + 'on')); same(f'{kind}: and lead to the run in one piece', one, d + 'on', at); shutil.rmtree(d + 'on', ignore_errors=True); shutil.rmtree(d)
        for i in range(5):                                      # killed anywhere: each point is the old or the new one, whole
            d = folder(f'.repeat{i + 1}'); p = run.start(d, '--save-points', 'all'); time.sleep(r.uniform(0.1, 1.1) * seconds); p.kill(); p.wait(); now = files(d); new = [q for q in points if now.get(q) != old[q]]
            check(sorted(now) == sorted(points), f'{kind}: the command once more, killed ({len(new)} new): every point is there', str(os.listdir(d)))
            for q in points:
                check(run(d + 'on', '--continue-from', d, '--continue-at', q) == 0, f'{kind}: and {q} can be used', last(d + 'on')); same(f'{kind}: and leads to the run in one piece', one, d + 'on', q); shutil.rmtree(d + 'on', ignore_errors=True)
            shutil.rmtree(d)
        d = folder('.repeat6'); e = run(d, '--save-points', at); now = files(d)
        check(e == 0 and now[at] != old[at] and all(now[q] == old[q] for q in points if q != at), f'{kind}: the command once more, to its end: its own point is in the place of the old one, others stay', last(d)); same(f'{kind}: and its files are those of any run', one, d)
        check(run(d + 'on', '--continue-from', d) == 0, f'{kind}: and the new point can be used', last(d + 'on')); same(f'{kind}: and leads to the run in one piece', one, d + 'on', at); shutil.rmtree(d + 'on', ignore_errors=True); shutil.rmtree(d)
        d = folder('.repeat7'); e = run(d); check(e == 0 and fits in log(d) and files(d) == old, f'{kind}: a run that writes no points says it, too, and leaves them', last(d)); same(f'{kind}: and its files are those of any run', one, d); shutil.rmtree(d)
        d = folder('.repeat8'); e = run(d, '--save-points', at, reads=['-1', other[0], '-2', other[1]]); text = log(d)
        check(e == 0 and f'[save-point] {at} of an earlier run does not fit this one (it was written from other reads' in text and ' is whole and fits ' not in text and files(d)[at] != old[at], f'{kind}: old points of other reads: said, and replaced by the new one', last(d)); shutil.rmtree(d)
        # no room for both: the disk ends in the middle of the new one, or is seen to be too small before
        if limit > most:
            d = folder('.repeat9')
            with open(d + '.log', 'w') as l: e = subprocess.run(run.command(d, '--save-points', 'all'), stdout=l, stderr=l, env=environment(), preexec_fn=tight).returncode
            check(e == 0 and files(d) == old and log(d).count('The one of an earlier run stays') == len(points) and not [n for n in os.listdir(d) if n.endswith('.part')], f'{kind}: the disk is full before the new point is whole: said, and the old one stays', last(d)); shutil.rmtree(d)
        if shim(work):
            small_disk = lambda free: {'LD_PRELOAD': shim(work), 'FREE_ON_DISK': str(free)}
            letters = sum(json.load(open(os.path.join(one, 'report.json')))['input'][n] for n in ('bases', 'quality_trimmed_bases')); need = len(old[at]) * 3 // 2 + (256 << 20) + letters * 95 // 100
            d = folder('.repeat10'); e = run(d, '--save-points', at, env=small_disk(need - (1 << 20)))
            check(e == 0 and files(d) == old and 'The one of an earlier run stays' in log(d), f'{kind}: no room for both: said, no new one is written, and the old one stays', last(d)); bad, n = compare(one, d)
            check(bad == ['report.json: /steps_left_out is only in one'] and n >= 5, f'{kind}: and its files are those of any run, but that the report names the point as left out', ' | '.join(bad))
            check(run(d + 'on', '--continue-from', d) == 0, f'{kind}: and it can be used', last(d + 'on')); same(f'{kind}: and leads to the run in one piece', one, d + 'on', at); shutil.rmtree(d + 'on', ignore_errors=True)
            e = run(d, '--save-points', at, env=small_disk(need + (8 << 20))); check(e == 0 and files(d)[at] != old[at], f'{kind}: a little more room: the new one is written', last(d)); shutil.rmtree(d)
        else: print('  --    the free room of a disk cannot be played here (cc and LD_PRELOAD)')

        # ---- one save point at a time
        # (into a folder with a half file that a killed run left, and with old points that are none)
        single = os.path.join(work, kind + '.single'); os.makedirs(single)
        for p in points: open(point_file(single, p), 'wb').write(b'old'); open(point_file(single, p) + '.part', 'wb').write(b'half')
        check(run(single, '--save-points', 'all', '--one-save-point') == 0 and [n for n in os.listdir(single) if 'save_point' in n] == ['save_point.' + at], f'{kind}: --one-save-point leaves the last one, and nothing of an earlier run', last(single))
        check(run(single + '2', '--continue-from', single) == 0, f'{kind}: and it can be used', last(single + '2')); same(f'{kind}: and leads to the run in one piece', one, single + '2', at); shutil.rmtree(single + '2', ignore_errors=True)
        shutil.rmtree(single, ignore_errors=True)
        check(all(open(os.path.join(one, n), 'rb').read() == v for n, v in before.items()), f'{kind}: whoever goes on leaves the folder of the first run as it was')
    for options, sentence in ((['--save-points', 'nonsense'], "there is no save point 'nonsense'"), (['--continue-at', points[0]], 'needs --continue-from'), (['--one-save-point'], 'needs --save-points'), (['--continue-from', one, '--continue-at', 'x'], "there is no save point 'x'")):
        p = subprocess.run(run.command(os.path.join(work, 'none'), *options), stderr=subprocess.PIPE, text=True, env=environment()); check(p.returncode in (1, 2) and sentence in p.stderr, 'options: ' + ' '.join(options[:1]) + ' ' + sentence, p.stderr[-200:])
    ledger = os.path.join(work, 'ledger'); check(run(ledger, '--save-points', 'all', env={'TESSERACT_LEDGER': '1'}) == 0 and 'the decision ledger is on' in log(ledger) and not [n for n in os.listdir(ledger) if 'save_point' in n], 'with the decision ledger no point is written, and it is said', last(ledger))

def main():
    o = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    o.add_argument('--asm'); o.add_argument('--points'); o.add_argument('--reads', nargs=2); o.add_argument('--meta', action='store_true'); o.add_argument('--threads', help='the first for the run in one piece, each for one that goes on; 6,1,4 with --reads, else 3,1,5')
    o.add_argument('--work'); o.add_argument('--keep', action='store_true'); o.add_argument('--compare', nargs=2); o.add_argument('--options', default='')
    o.add_argument('--only', choices=('isolate', 'metagenome'), help='one of the two drawn samples, so that both can go side by side')
    a = o.parse_args()
    if a.compare:
        bad, n = compare(*a.compare); print(f'{n} files the same' + ''.join('\nDIFFERENT ' + b for b in bad)); return bool(bad)
    asm = os.path.abspath(a.asm); text = subprocess.run([asm, '--help'], capture_output=True, text=True).stdout
    points = a.points.split(',') if a.points else re.findall(r'^ {26}([a-z]+) {2,}', text[text.index('SAVE POINTS'):text.index('--one-save-point')], re.M)
    print('points:', ', '.join(points)); work = tempfile.mkdtemp(prefix='tesseract-save.', dir=a.work)
    try:
        if a.reads: whole(work, points, 'reads', Runner(asm, *a.reads, (['--meta'] if a.meta else []) + a.options.split()), [int(t) for t in (a.threads or '6,1,4').split(',')])
        else: small(work, points, asm, a.only, [int(t) for t in (a.threads or '3,1,5').split(',')])
    finally:
        if a.keep: print('kept:', work)
        else: shutil.rmtree(work, ignore_errors=True)
    print(f'check_save_points: {check.done} checks, {check.failed} failed'); return check.failed > 0
if __name__ == '__main__': sys.exit(main())
