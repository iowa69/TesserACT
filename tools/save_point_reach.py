#!/usr/bin/env python3
"""Which changes between two source trees act before a save point? (src/save_point.h)

  save_point_reach.py OLD_TREE NEW_TREE POINT

A save point can be used by a newer engine, but what has changed in the steps BEFORE the point has no effect in a run that goes on from it. This lists
the changed source files that act there. Exit status: 0 none does, 1 some do or may, 2 the question could not be asked.

Both trees built (make) with the same compiler: the machine code is compared. From main() every function is followed that can be reached without passing
the function behind the point; where the code of none of them has changed, nothing before the point has. That is a proof, not a guess: comments, new
functions of later steps and headers that only those read do not count. A function whose code has changed is named, with its file.
One tree built, or neither: a changed file acts before the point if any of its functions can be reached so, or if it cannot be told.
Needs objdump (binutils), x86-64 or any machine that objdump writes in the same way; elsewhere nothing can be told, and everything counts."""
import bisect, collections, glob, hashlib, os, re, subprocess, sys

# The function that stands behind each point, in the order of the run: a run that goes on from the point enters it at once (src/assembler.cpp).
BEHIND = {'corrected': 'ladderSteps', 'graph': 'graphSteps', 'polished': 'lastSteps'}

def run(*c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def bare(name): return re.sub(r'\.\d+(?=\.|$)', '', name)          # kTable.12 and f.constprop.0: the numbers move when something else is added

class Unit:
    """One object file: its functions, what each refers to, and a text of each that is the same when the code is the same."""
    def __init__(self, path, version):
        self.name = os.path.basename(path)[:-2]; self.version = version.encode(); data = open(path, 'rb').read()
        self.sections = {}; self.symbols = {}; self.functions = collections.defaultdict(list); self.objects = collections.defaultdict(list); self.weak = set(); self.strong = set()
        for m in re.finditer(r'^ *\d+ (\S+) +([0-9a-f]+) +[0-9a-f]+ +[0-9a-f]+ +([0-9a-f]+) .*\n +(.*)$', run('objdump', '-hw', path).replace('  CONTENTS', '\n  CONTENTS').replace('  ALLOC', '\n  ALLOC'), re.M):
            size, at = int(m[2], 16), int(m[3], 16); self.sections[m[1]] = data[at:at + size] if 'CONTENTS' in m[4] else None
        for l in run('objdump', '-t', path).split('\n'):
            m = re.match(r'([0-9a-f]+) (.{7}) (\S+)\s+([0-9a-f]+)\s+(?:\.hidden )?(\S+)$', l)
            if not m or m[3] == '*UND*': continue
            at, flags, section, size, name = int(m[1], 16), m[2], m[3], int(m[4], 16), m[5]
            self.symbols[name] = (section, at)
            if 'F' in flags: self.functions[section].append((at, size, name)); (self.weak if 'w' in flags else self.strong).add(name)
            elif 'O' in flags or (size and 'd' not in flags): self.objects[section].append((at, size, name))
        for table in (self.functions, self.objects):
            for v in table.values(): v.sort()
        self.relocs = collections.defaultdict(list); section = None
        for l in run('objdump', '-rw', path).split('\n'):
            if l.startswith('RELOCATION RECORDS FOR ['): section = l[24:-2]
            elif re.match(r'[0-9a-f]+ R_', l): at, kind, value = l.split(None, 2); self.relocs[section].append((int(at, 16), kind, value))
        for v in self.relocs.values(): v.sort()
        self.refs = collections.defaultdict(set); self.text = {}; self._read(path)

    def _in(self, table, section, at):
        v = table.get(section, []); i = bisect.bisect_right(v, (at, 1 << 62, '')) - 1
        return v[i] if i >= 0 and at < v[i][0] + max(1, v[i][1]) else None

    def _target(self, value, more):
        """(section, offset) of what a relocation names, or (None, its name) when it stands in another unit."""
        m = re.match(r'(.+?)(?:([+-])0x([0-9a-f]+))?$', value); name = m[1]; add = (int(m[3], 16) * (1 if m[2] == '+' else -1) if m[3] else 0) + more
        if name in self.sections: return name, add
        if name in self.symbols: s, at = self.symbols[name]; return s, at + add
        return None, name

    def _say(self, section, at, owner, seen=()):
        """A text for what stands there, the same in another build when it is the same thing; what is reached through it goes to the owner's list."""
        if section is None: self.refs[owner].add(at); return bare(at)
        f = self._in(self.functions, section, at)
        if f:
            self.refs[owner].add(f[2])
            return f'{bare(f[2])}+{at - f[0]:x}' if f[2] != owner else f'@{at - f[0]:x}'
        content = self.sections.get(section); o = self._in(self.objects, section, at)
        if o:
            name = bare(o[2]); start, size = o[0], o[1]
            if content is None or (section, start) in seen or not section.startswith(('.rodata', '.data')) : return f'{name}+{at - start:x}'
            return f'{name}+{at - start:x}={self._content(section, start, size, owner, seen + ((section, start),))}'
        if content is None: return section
        if '.str' in section: end = content.find(b'\0', at); return repr(content[at:end].replace(self.version, b'VERSION'))
        m = re.search(r'\.cst(\d+)$', section)
        if m: return content[at:at + int(m[1])].hex()
        jumps = []                                                 # the table of a switch: places in the function that has it
        for where, kind, value in self.relocs.get(section, [])[bisect.bisect_left(self.relocs.get(section, []), (at,)):]:
            if where != at + 4 * len(jumps): break
            s, to = self._target(value, -(where - at)); g = self._in(self.functions, s, to) if s else None
            if not g or bare(g[2]).split('.cold')[0] != bare(owner).split('.cold')[0]: break
            jumps.append(f'{to - g[0]:x}')
        return 'switch ' + ' '.join(jumps) if jumps else content[at:at + 16].hex()

    def _content(self, section, at, size, owner, seen):
        h = hashlib.md5(self.sections[section][at:at + size].replace(self.version, b'VERSION')); r = self.relocs.get(section, [])
        for where, kind, value in r[bisect.bisect_left(r, (at,)):]:
            if where >= at + size: break
            h.update(f'{where - at} {self._say(*self._target(value, 0), owner, seen)}'.encode())
        return h.hexdigest()

    def _read(self, path):
        section = None; lines = []                                   # (address, text, [(place, relocation)])
        def done():
            for i, (at, text, relocs) in enumerate(lines):
                f = self._in(self.functions, section, at)
                if not f: continue
                following = lines[i + 1][0] if i + 1 < len(lines) else len(self.sections[section] or b'')
                text = re.sub(r'\s*#.*', '', text)
                m = re.search(r'\b([0-9a-f]+) <[^>]*>$', text)
                if m: text = text[:m.start()] + ('' if relocs else self._say(section, int(m[1], 16), f[2]))
                for where, value in relocs: text += ' ' + self._say(*self._target(value, following - where), f[2])
                self.text.setdefault(f[2], []).append(text)
        for l in run('objdump', '-drw', '--no-show-raw-insn', path).split('\n'):
            if l.startswith('Disassembly of section '): done(); section = l[23:-1]; lines = []; continue
            m = re.match(r'\s*([0-9a-f]+): (R_\S+)\s+(\S+)$', l)
            if m: lines[-1][2].append((int(m[1], 16), m[3])); continue
            m = re.match(r'\s*([0-9a-f]+):\t(.*)$', l)
            if m:
                t = re.split(r'\t+(?=[0-9a-f]+: R_)', m[2]); lines.append((int(m[1], 16), t[0].strip(), []))
                for x in t[1:]: at, kind, value = x.replace(':', '').split(); lines[-1][2].append((int(at, 16), value))
        done()
        for f, t in self.text.items():
            while t and re.match(r'(data16 |cs )*(nop|xchg +%ax,%ax)', t[-1]): t.pop()
            self.text[f] = '\n'.join(t)

class Tree:
    def __init__(self, folder, point):
        self.folder = folder; paths = {os.path.basename(p): p for d in ('', 'isolate', 'meta') for e in ('cpp', 'h', 'inc') for p in glob.glob(os.path.join(folder, 'src', d, '*.' + e))}
        self.files = {n: open(p, 'rb').read() for n, p in paths.items()}
        if not self.files: sys.exit(f'{folder}: no source files in {folder}/src')
        m = re.search(rb'kVersion\S*\s*=\s*"([^"]+)"', self.files.get('version.h', b'')); version = m[1].decode() if m else '?version?'
        self.units, self.why = {}, ''
        objects = {os.path.basename(p)[:-2]: p for d in ('', 'isolate', 'meta', 'for_trial') for p in glob.glob(os.path.join(folder, 'build', d, '*.o'))}; needed = {n[:-4] for n in self.files if n.endswith('.cpp') and n != 'model_main.cpp'} & (set(objects) | {'main', 'assembler'})
        missing = [n for n in ('main', 'assembler') if n not in objects]; self.reads = {}
        if missing: self.why = 'it is not built'; return
        for n in sorted(needed):
            d = objects[n][:-2] + '.d'; self.reads[n] = {os.path.basename(x) for x in re.findall(r'\bsrc/(\S+?)(?=[\s\\:]|$)', open(d).read())} if os.path.exists(d) else None
            newest = max([os.path.getmtime(paths[x]) for x in (self.reads[n] or {n + '.cpp'}) if x in paths] or [0])
            if newest > os.path.getmtime(objects[n]): self.why = f'{n}.o is older than its source: run make'; return
        try: self.units = {n: Unit(objects[n], version) for n in sorted(needed)}
        except (OSError, subprocess.CalledProcessError) as e: self.units = {}; self.why = f'objdump cannot read it: {e}'; return
        where = collections.defaultdict(list)
        for u in self.units.values():
            for f in u.strong: where[f].append(u)
        for u in self.units.values():
            for f in u.weak: where[f].append(u)
        steps = list(BEHIND.values()); steps = steps[steps.index(BEHIND[point]):]      # run() can enter each of them
        behind = [f for u in self.units.values() for f in u.strong if re.search('Assembler\\d+(' + '|'.join(steps) + ')E', f)]
        gone = [w for w in steps if not any(re.fullmatch(r'_ZN\w*Assembler\d+' + w + r'E\w*', f) for f in behind)]
        if gone: self.units = {}; self.why = f'it has no function {", ".join(gone)}: this engine does not know the point, or the compiler put the function into another one'; return
        self.before = set(); todo = [(self.units['main'], 'main')] + [(u, f) for u in self.units.values() for f in u.strong if f.startswith('_GLOBAL__sub_I_')]
        while todo:
            u, f = todo.pop()
            if (u.name, f) in self.before or f in behind or bare(f).split('.')[0] in behind: continue
            self.before.add((u.name, f))
            for g in u.refs.get(f, ()): todo += [(v, g) for v in ([u] if g in u.text else where.get(g, []))]
    def code(self):
        out = collections.defaultdict(set)
        for u, f in self.before:
            unit = self.units[u]; out[('' if f in unit.weak else u, bare(f))].add(unit.text.get(f, ''))
        return out

def main():
    if len(sys.argv) != 4 or sys.argv[3] not in BEHIND: print(__doc__ + '\npoints: ' + ', '.join(BEHIND)); return 2
    old, new = (Tree(d, sys.argv[3]) for d in sys.argv[1:3]); point = sys.argv[3]
    changed = sorted(n for n in set(old.files) | set(new.files) if old.files.get(n) != new.files.get(n))
    print(f'{len(changed)} source files are not the same' + (': ' + ', '.join(changed) if changed else ''))
    for t in (old, new):
        if t.why: print(f'{t.folder}: {t.why}')
    if not changed: return 0
    acts, cannot = {}, {}
    if old.units and new.units:
        a, b = old.code(), new.code(); differ = [k for k in set(a) | set(b) if a.get(k) != b.get(k)]
        names = dict(zip([f for _, f in differ], subprocess.run(['c++filt'], input='\n'.join(re.sub(r'\.(cold|constprop|isra|part)\b.*', '', f) for _, f in differ), capture_output=True, text=True).stdout.split('\n'))) if differ else {}
        units = collections.defaultdict(set)
        for u, f in differ:
            for t in (old, new):
                for v, g in t.before:
                    if bare(g) == f and (u == '' or u == v): units[v].add(names[f])
        print(f'{len(a)} functions of the old engine and {len(b)} of the new one act before {point}; the code of {len(differ)} is not the same')
        for n in changed:
            own = units.get(n[:-4], set()) if n.endswith('.cpp') else set()
            if own: acts[n] = own
            elif not n.endswith('.cpp'):
                by = [u for u in units if any(t.reads.get(u) is None or n in t.reads[u] for t in (old, new) if u in t.reads)]
                if by: cannot[n] = 'read by ' + ', '.join(sorted(by)[:6]) + ', where code has changed'
        if differ and not acts and not cannot: cannot = {n: 'the code of a function has changed and it cannot be told why' for n in changed}
    else:
        t = new if new.units else old if old.units else None
        for n in changed:
            if not t: cannot[n] = 'neither tree is built'
            elif n.endswith('.cpp'):
                u = t.units.get(n[:-4])
                if not u: cannot[n] = 'not in the tree that is built'
                elif any((n[:-4], f) in t.before for f in u.strong): acts[n] = {'one of its functions can be reached before the point'}
            else:
                by = [u for u in t.units if (t.reads[u] is None or n in t.reads[u]) and any((u, f) in t.before for f in t.units[u].strong)]
                if by: cannot[n] = 'read by ' + ', '.join(by[:6]) + (' ...' if len(by) > 6 else '') + ', of which something acts before the point'
    def cut(s): return s if len(s) < 140 else s[:137] + '...'
    if not acts and not cannot: print(f'none of the changes acts before {point}: a run that goes on from it is the run of the new engine'); return 0
    print(f'these act before {point}; in a run that goes on from it these changes have no effect:')
    for n, why in acts.items(): print(f'  {n}: ' + '; '.join(cut(re.sub(r'\(.*', '()', w.replace('(anonymous namespace)::', ''))) for w in sorted(why)[:8]) + (f' and {len(why) - 8} more' if len(why) > 8 else ''))
    for n, why in cannot.items(): print(f'  {n}: cannot be told, so it counts: {why}')
    return 1
if __name__ == '__main__': sys.exit(main())
