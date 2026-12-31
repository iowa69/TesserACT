#!/usr/bin/env python3
"""check_outputs.py RUN_DIR [RUN_DIR ...] [-q] [--list N] [--before RUN_DIR0] : do the files of a finished run tell the same story?

Works from the files alone: no reads, no finished genome, nothing but Python. Every file is read as its user would read it, and what
two files both say is compared: the letters and lengths of contigs and scaffolds, their names, the AGP, the graph with its paths, the
tables of bases, ends, edits and molecules, the numbers of the report (JSON and HTML), of SUMMARY.txt, and of the log.

One line per rule that is broken: its name, how often, the first cases. The last line says how many rules were asked and how many broke;
exit code 1 when one did. A rule whose files a run did not write is not asked. -q: only the last line of every run.

--before RUN_DIR0: a run of the same reads without the second layer (TESSERACT_SECOND_LAYER=0). Then every contig of it has to stand in one
of the new contigs with all its letters, those aside that a join gave up at its ends; no letter inside it may have changed, no N come or
gone; no contig may be lost and no short piece be new; without a join the contigs are the same. A rule that RUN_DIR0 breaks too does not count.

  cut.*         cut_at_n.tsv (--cut-at-n)
  contigs.*     contigs.fasta by itself              ends.*       ends.tsv
  scaffolds.*   scaffolds.fasta by itself            edits.*      p2_edits.tsv
  agp.* gaps.*  scaffolds.agp rebuilds the scaffolds replicons.*  replicons.tsv
  gfa.*         segments, links, paths               selfqa.*     p2_self_qa.*
  masked.*      base_certainty.tsv                   all_n.*      --uncertain-letters N: no small letter in any file
                                                     json.* html.* summary.* stats.* log.* ledger.*

A full metagenome has some hundred thousand contigs and tens of millions of rows in base_certainty.tsv. So a table is read row by row, a text
stands in memory once, and what the tables say of a letter is a bit in one byte per letter (Marks), not a number in a set.
"""
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

TURN = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
NAME = re.compile(r'^NODE_(\d+)_length_(\d+)_cov_(-?[\d.]+|nan|inf)(.*)$')


def rc(s):
    return s[::-1].translate(TURN)


def fasta(path):
    names, seqs = [], []
    with open(path) as f:
        for line in f:
            if line[0] == '>':
                if seqs:
                    seqs[-1] = ''.join(seqs[-1])
                names.append(line[1:].split()[0])
                seqs.append([])
            else:
                seqs[-1].append(line.rstrip('\n'))
    if seqs:
        seqs[-1] = ''.join(seqs[-1])
    return names, seqs


def table(path):
    """row by row, as dicts by the header; lines that start with '# ' are remarks"""
    head = None
    with open(path) as f:
        for x in f:
            if not x.strip() or x.startswith('# '):
                continue
            if head is None:
                head = x.rstrip('\n').lstrip('#').split('\t')
            else:
                yield dict(zip(head, x.rstrip('\n').split('\t')))


def same(a, b):
    """equal but for case and for N on one side"""
    if len(a) != len(b):
        return False
    a, b = a.upper(), b.upper()
    if a == b:
        return True
    for i in range(0, len(a), 256):                               # letter by letter only where a piece differs
        p, q = a[i:i + 256], b[i:i + 256]
        if p != q and not all(x == y or x == 'N' or y == 'N' for x, y in zip(p, q)):
            return False
    return True


def same_inside(piece, whole):
    """does `whole` show `piece`, on either strand, but for case and N"""
    piece, whole = piece.upper(), whole.upper()
    both = (whole, rc(whole))
    if any(piece in t for t in both):
        return True
    if 'N' not in whole and not re.search('[^ACGTN]', piece):     # an N of `whole` stands for any letter; without one there is nothing more to find
        return False
    form = re.compile(''.join(f'[{c}N]' for c in piece))
    re.purge()                                                    # a pattern of a long piece is large
    return any(form.search(t) for t in both)


class Marks:
    """What the tables say of the letters of the contigs: one byte for every letter of a contig that is spoken of, one bit for every word below."""
    ROW, OPEN, SMALL, TIP, LISTED, GUESS, CONCLUDED = 1, 2, 4, 8, 16, 32, 64
    # ROW: base_certainty.tsv has a row; OPEN: ... that says why there is an N; SMALL: ... that answers for lower case; GUESS: a letter that nothing
    # proves (action "guess"). From p2_edits.tsv, TIP: of a tip without support: small, whatever is known of the single letter; LISTED: a row speaks of it.
    # From own_copies.tsv, CONCLUDED: it follows from the graph (certain_ends.h); base_certainty.tsv does not repeat these letter by letter
    SET = {b: bytes(x | b for x in range(256)) for b in (8, 16, 64)}
    LACKS = {b: bytes(not x & b for x in range(256)) for b in (1 | 64, 4 | 16 | 64)}
    HAS = {b: bytes(bool(x & b) for x in range(256)) for b in (32,)}

    def __init__(self, text):
        self.text, self.of = text, {}

    def at(self, n):
        m = self.of.get(n)
        if m is None:
            m = self.of[n] = bytearray(len(self.text[n]))
        return m

    def span(self, n, start, end, bit):
        m = self.at(n)
        start, end = max(0, start), min(end, len(m))
        if start < end:
            m[start:end] = m[start:end].translate(self.SET[bit])

    def where(self, n, bit):
        """the letters with this bit"""
        t = self.of[n].translate(self.HAS[bit]) if n in self.of else b''
        i = t.find(1)
        while i >= 0:
            yield i
            i = t.find(1, i + 1)

    def lacking(self, n, letters, bits):
        """is there one among the letters (a byte 1 each) of contig n that has none of these bits"""
        if n not in self.of:
            return 1 in letters
        return bool(int.from_bytes(letters, 'little') & int.from_bytes(self.of[n].translate(self.LACKS[bits]), 'little'))


def nstat(lengths, share):
    total, at = sum(lengths), 0
    for i, n in enumerate(sorted(lengths, reverse=True)):
        at += n
        if at >= share * total:
            return n, i + 1
    return 0, 0


class Book:
    """the rules that were asked, and of each that is broken the first `show` cases (below 0: all); `count` says how many there were"""
    def __init__(self, show=3):
        self.asked, self.broken, self.count, self.note, self.show = set(), {}, Counter(), '', show

    def rule(self, name, fine, what=''):
        self.asked.add(name)
        if not fine:
            v = self.broken.setdefault(name, [])
            self.count[name] += 1
            if self.show < 0 or len(v) < self.show:
                v.append(str(what))
        return fine


def last_words(path):
    """what check() asks the log for: of every line of this form the last one"""
    forms = dict(small=r'\[base-certainty\] small_letters=\d+ .*\(mode (\d)\)', second=r'\[second-look\] .* of_bridges=', written=r'\[base-certainty\] written_n=(\d+) table_rows=(\d+)',
                 short=r'\[short-pieces\] considered=\d+ written=(\d+) bases=(\d+)', paths=r'\[agpgfa\] .*P_emitted=(\d+)')
    first = {k: re.compile(v) for k, v in forms.items()}
    said = {}
    with open(path, errors='replace') as f:
        for line in f:
            if '[' in line:
                for k, v in first.items():
                    for m in v.finditer(line):
                        said[k] = m.groups()
    return said


def check(run, show=3):
    b = Book(show)
    at = lambda n: os.path.join(run, n)
    there = lambda n: os.path.isfile(at(n)) and os.path.getsize(at(n)) > 0
    if not there('contigs.fasta'):
        b.rule('contigs.there', False, 'no contigs.fasta')
        return b

    # ---- --uncertain-letters N: whatever would be in lower case is an N, in every file with sequences, and a contig may begin or end with one
    all_n = {}
    if there('report.json'):
        a = json.load(open(at('report.json'))).get('assembly', {})
        all_n = {k: a[k] for k in ('letters_n', 'letters_n_else_in_lower_case') if k in a}
    if all_n:
        for f in sorted(os.listdir(run)):
            if f.endswith('.fasta'):
                with open(at(f)) as h:
                    bad = next((x for x in h if x[0] != '>' and re.search('[a-z]', x)), '')
                b.rule('all_n.no_small_letter', not bad, f'{f}: {bad[:60].strip()}')
        b.rule('all_n.some_would_be_small', all_n['letters_n_else_in_lower_case'] <= all_n['letters_n'], all_n)

    # ---- contigs.fasta
    names, seqs = fasta(at('contigs.fasta'))
    text = dict(zip(names, seqs))
    # ---- cut_at_n.tsv: there with --cut-at-n only. Every contig that held an N, piece by piece; the pieces are the records of contigs.fasta.
    parent, numbers, cut, left, away = {}, {}, there('cut_at_n.tsv'), [], 0      # piece -> its contig; the numbers of the contigs that are cut; the letters left out
    if cut:
        whole = defaultdict(list)
        for r in table(at('cut_at_n.tsv')):
            whole[r['contig']].append(r)
        for n, v in whole.items():
            m, end, piece = NAME.match(n), 0, 0
            if not b.rule('cut.name_form', m and n not in text, n):
                continue
            numbers[int(m[1])] = n
            before = 'N'
            for r in v:
                x, y = int(r['start']), int(r['end'])
                b.rule('cut.no_hole', x == end and y > x, f'{n} {x}-{y}')
                b.rule('cut.parted_by_n', r['what'] in ('N', 'piece', 'too_short') and (r['what'] == 'N' or before == 'N'), f"{n} {x}-{y} {r['what']}")
                end, before = y, r['what']
                if r['what'] == 'N':
                    away += y - x
                    continue
                piece += 1
                if r['what'] == 'too_short':
                    left.append(r['letters'].upper())
                    b.rule('cut.letters_of_what_is_left_out', re.fullmatch('[ACGTacgt]{%d}' % (y - x), r['letters']), f'{n} {x}-{y}')
                    continue
                q = NAME.match(r['name'])
                b.rule('cut.piece_is_a_contig', len(text.get(r['name'], '')) == y - x, f"{n} {x}-{y}: {r['name']}")
                b.rule('cut.name_of_the_piece', q and q[1] == m[1] and q[3] == m[3] and q[4] == f'_cut{piece}' + m[4].replace('_circular', ''), f"{r['name']} of {n}")
                parent[r['name']] = n
            b.rule('cut.to_the_end', end == int(m[2]), f'{n}: {end}')
            b.rule('cut.an_n_in_it', any(r['what'] == 'N' for r in v), n)
        for n in names:
            b.rule('cut.every_piece_listed', ('_cut' in n) == (n in parent), n)
            b.rule('cut.no_n_left', 'N' not in text[n].upper(), n)
    else:
        for n in names:
            b.rule('cut.table_beside', '_cut' not in n, n)
    numbers = sorted(set(numbers) | {int(m[1]) for m in map(NAME.match, names) if m}) if cut else range(1, len(names) + 1)
    b.rule('contigs.names_once', len(text) == len(names), [n for n, c in Counter(names).items() if c > 1][:3])
    contigs, short = [], []
    for i, (n, s) in enumerate(zip(names, seqs)):
        m = NAME.match(n)
        if not b.rule('contigs.name_form', m, n):
            continue
        b.rule('contigs.numbers_run_on', cut or int(m[1]) == i + 1, f'{n} is record {i + 1}')
        b.rule('contigs.length_in_name', int(m[2]) == len(s), f'{n} holds {len(s)}')
        b.rule('contigs.letters', s and not re.search('[^ACGTNacgtn]', s), n)
        b.rule('contigs.no_n_at_an_end', s and (all_n or s[0] not in 'Nn' and s[-1] not in 'Nn'), n)
        (short if n.endswith('_short') else contigs).append(n)
        b.rule('contigs.short_pieces_last', n.endswith('_short') or not short, n)
    if cut:                                                   # a contig may have left more than one piece, or none
        b.rule('contigs.numbers_run_on', list(numbers) == list(range(1, len(numbers) + 1)), 'a number that neither contigs.fasta nor cut_at_n.tsv has')
        order = [(int(NAME.match(n)[1]), int((re.search(r'_cut(\d+)', n) or [0, 0])[1])) for n in names if NAME.match(n)]
        b.rule('cut.pieces_in_order', order == sorted(set(order)), 'contigs.fasta')
    # Block by block, the longest first; a piece stands where its contig stood. A chromosome may follow the order of a layout; a spike-in got its name after the ordering.
    before = None
    for n in contigs:
        m = NAME.match(parent.get(n, n))
        block = re.match('(_chr|_plas_[0-9]+|_plas|_own|)', m[4])[0]   # _own: short arms with their copies (own_copy.h), behind the contigs
        if '_spikein' not in n:
            if before and before[0] == block != '_chr':
                b.rule('contigs.longest_first', before[1] >= int(m[2]), f'{n} behind one of {before[1]}')
            before = (block, int(m[2]))
    isshort = set(short)
    total = sum(len(text[n]) for n in contigs)

    marks = Marks(text)
    log = last_words(at('assembly.log')) if there('assembly.log') else {}

    # ---- own_copies.tsv: the copies of shared pieces at the ends of the records (own_copy.h). The scaffolds hold what is between them.
    middle = {n: [0, len(text[n])] for n in contigs}
    if there('own_copies.tsv'):
        for r in table(at('own_copies.tsv')):
            n, x, y = r['record'], int(r['start']), int(r['end'])
            if not b.rule('own.names_a_contig', n in middle, n):
                continue
            b.rule('own.at_an_end', (x == 0 if r['side'] == 'front' else y == len(text[n])) and x < y, f'{n} {x}-{y}')
            middle[n][0 if r['side'] == 'front' else 1] = y if r['side'] == 'front' else x
            if 'concluded' in r:
                c = int(r['concluded'])
                b.rule('own.concluded_inside', 0 <= c <= y - x, f'{n} {x}-{y}: {c}')
                b.rule('own.concluded_chance', 0 <= float(r['chance']) <= 0.02, f"{n} {x}-{y}: {r['chance']}")
                marks.span(n, x if r['side'] == 'front' else y - c, x + c if r['side'] == 'front' else y, Marks.CONCLUDED)
            b.rule('own.open_is_n', all(text[n][int(q)] == 'N' or text[n][int(q)].islower() for q in r['open'].split(',') if q != '-'), n)

    # ---- scaffolds.fasta; without it the contigs are the scaffolds
    scaffolds, sname = None, contigs
    if there('scaffolds.fasta'):
        sname, x = fasta(at('scaffolds.fasta'))
        scaffolds = dict(zip(sname, x))
        b.rule('scaffolds.names_once', len(scaffolds) == len(sname))
        for i, (n, s) in enumerate(zip(sname, x)):
            m = NAME.match(n)
            if not b.rule('scaffolds.name_form', m, n):
                continue
            b.rule('scaffolds.numbers_run_on', int(m[1]) == i + 1, n)
            b.rule('scaffolds.length_in_name', int(m[2]) == len(s), f'{n} holds {len(s)}')
            b.rule('scaffolds.no_n_at_an_end', s and (all_n or s[0] != 'N' and s[-1] != 'N'), n)
            b.rule('scaffolds.no_short_piece', not n.endswith('_short'), n)
        b.rule('scaffolds.not_more_than_contigs', len(sname) <= len(numbers) - len(short), f'{len(sname)} scaffolds, {len(contigs)} contigs')
        b.rule('scaffolds.agp_beside', there('scaffolds.agp'))

    # ---- scaffolds.agp: every scaffold from its rows
    gaps, gapletters, gaprows = 0, 0, []
    if there('scaffolds.agp') and scaffolds is not None:
        rows = defaultdict(list)
        for line in open(at('scaffolds.agp')):
            if not line.startswith('#'):
                f = line.rstrip('\n').split('\t')
                rows[f[0]].append(f)
        b.rule('agp.all_scaffolds', list(rows) == sname, 'other scaffolds, or in another order')
        placed, spoken = Counter(), defaultdict(list)
        for n, v in rows.items():
            s, end = scaffolds.get(n, ''), 0
            for i, f in enumerate(v):
                a, e = int(f[1]), int(f[2])
                b.rule('agp.no_hole', a == end + 1 and e >= a and int(f[3]) == i + 1, f'{n} row {i + 1}')
                end = e
                part = s[a - 1:e]
                if f[4] in ('N', 'U'):                        # one gap can have more rows than one: U, and N for the letters beside it
                    gaps += i == 0 or v[i - 1][4] == 'W'
                    gapletters += e - a + 1
                    gaprows.append((n, f[1], f[2], f[4], f[6]))
                    b.rule('agp.gap_is_n', set(part) == {'N'} and int(f[5]) == len(part), f'{n} {a}-{e}')
                    b.rule('agp.unknown_is_100', f[4] != 'U' or f[5] == '100', f'{n} {a}-{e}: U with {f[5]}')
                    b.rule('agp.gap_words', len(f) == 9 and f[6] in ('scaffold', 'repeat') and f[7] == 'yes' and
                           set(f[8].split(';')) <= {'paired-ends', 'align_genus', 'map', 'unspecified'}, f'{n} {a}-{e}: {f[6:]}')
                    continue
                b.rule('agp.component_type', f[4] == 'W', f'{n} row {i + 1}: {f[4]}')
                if '_unlisted_' in f[5] and any(part.upper() in t or rc(part.upper()) in t for t in left):      # below the minimum: cut_at_n.tsv has it
                    continue
                if '_unlisted_' in f[5] and all_n and cut and set(part) == {'N'} and (a == 1 or e == len(s)):      # no gap row at an end; the report counts these N with the others
                    gaps += 1
                    gapletters += e - a + 1
                    continue
                if '_unlisted_' in f[5]:
                    b.rule('agp.text_of_a_contig', False, f'{n} {a}-{e}: {f[5]}')
                    continue
                if not b.rule('agp.names_a_contig', f[5] in text and f[5] not in isshort, f'{n} row {i + 1}: {f[5]}'):
                    continue
                x, y = int(f[6]), int(f[7])
                spoken[f[5]].append((x, y))
                c = text[f[5]]
                piece = c[x - 1:y] if f[8] == '+' else rc(c[x - 1:y])
                b.rule('agp.rebuilds_the_text', x >= 1 and y <= len(c) and same(piece, part), f'{n} {a}-{e}: {f[5]} {x}-{y} {f[8]}')
                b.rule('agp.same_letters_open', piece.upper() == part.upper(), f'{n} {a}-{e}: N in one of the two files only')
                if [x - 1, y] == middle[f[5]]:
                    placed[f[5]] += 1
            b.rule('agp.to_the_end', end == len(s), f'{n}: {end} of {len(s)}')
            b.rule('agp.contig_at_both_ends', v[0][4] == 'W' and v[-1][4] == 'W', n)
        for n in contigs:
            want = 0 if n.endswith('_own') or middle[n][0] >= middle[n][1] else 1      # a piece that is all copy stands in no scaffold
            b.rule('agp.every_contig_once', placed[n] == want, f'{n} stands {placed[n]} times')
        for n, v in spoken.items():
            v.sort()
            b.rule('agp.no_base_twice', all(q[0] > p[1] for p, q in zip(v, v[1:])), f'{n}: {v}')
    elif scaffolds is None and there('scaffolds.agp'):
        b.rule('agp.scaffolds_beside', False, 'scaffolds.agp without scaffolds.fasta')

    parted = scaffolds is not None
    slen = [len(s) for s in (scaffolds.values() if parted else (text[n] for n in contigs))]
    scaffolds = rows = x = s = None                           # their text is not needed any more

    # ---- assembly_graph.gfa: read once, and asked below
    segments, links, paths = {}, 0, {}
    L, P = [], []
    if there('assembly_graph.gfa'):
        with open(at('assembly_graph.gfa')) as h:
            for line in h:
                f = line.rstrip('\n').split('\t')
                if f[0] == 'S':
                    b.rule('gfa.segment_once', f[1] not in segments, f[1])
                    segments[f[1]] = f[2]
                    ln = [t for t in f[3:] if t.startswith('LN:i:')]
                    b.rule('gfa.segment_length', not ln or int(ln[0][5:]) == len(f[2]), f[1])
                elif f[0] == 'L':
                    L.append(f)
                elif f[0] == 'P':
                    P.append(f)
        links = len(L)

    # ---- gaps.tsv: every gap row of scaffolds.agp, and what is known of it
    b.rule('gaps.beside_the_agp', there('gaps.tsv') == there('scaffolds.agp') or not there('gaps.tsv') and all(x[3:] == ('N', 'scaffold') for x in gaprows),
           'gaps.tsv without scaffolds.agp, or gaps of which it should speak')
    if there('gaps.tsv'):
        rows = list(table(at('gaps.tsv')))
        told = [(r['scaffold'], r['start'], r['end'], r['component_type'], r['gap_type']) for r in rows]
        rest = Counter(gaprows) - Counter(told)
        b.rule('gaps.rows_of_the_agp', not Counter(told) - Counter(gaprows) and [x for x in gaprows if x not in rest] == told and
               (not rest or bool(parent) and all(x[3:] == ('N', 'scaffold') for x in rest)), f'{len(told)} rows, scaffolds.agp {len(gaprows)}')     # letters that --cut-at-n takes out stand in cut_at_n.tsv
        for r in rows:
            w = f"{r['scaffold']} {r['start']}-{r['end']}"
            size, kind = int(r['end']) - int(r['start']) + 1, r['length_is']
            b.rule('gaps.kind', kind in ('counted', 'estimated', 'unknown', 'overlap', 'not_recorded'), f'{w}: {kind}')
            b.rule('gaps.unknown_is_u', (r['component_type'] == 'U') == (kind == 'unknown' and size == 100), f"{w}: {r['component_type']}, {kind}")
            b.rule('gaps.estimate', re.fullmatch('-?[0-9]+', r['estimate']) if kind == 'estimated' else r['estimate'] == '-' or kind in ('unknown', 'not_recorded'), f"{w}: {kind} {r['estimate']}")
            b.rule('gaps.deviation', r['standard_deviation'] == '-' or r['estimate'] != '-' and float(r['standard_deviation']) > 0, f"{w}: {r['standard_deviation']}")
            names4 = [r[k] for k in ('repeat_contig', 'repeat_segment', 'repeat_length', 'repeat_copies')]
            if r['gap_type'] != 'repeat' or names4 == ['-'] * 4:
                b.rule('gaps.repeat_named', names4 == ['-'] * 4, f'{w}: {names4}')
                continue
            t = segments.get(r['repeat_segment'], '')
            b.rule('gaps.repeat_segment', (not segments or len(t) == int(r['repeat_length'])) and float(r['repeat_copies']) >= 0, f'{w}: {names4}')
            c = r['repeat_contig']
            b.rule('gaps.repeat_contig', c == '-' or c in text and (cut or not t or same_inside(t, text[c])), f'{w}: {names4}')

    # ---- base_certainty.tsv: every N of a contig has its row, every row its letter
    masks = 0
    every_small = log.get('small') == ('2',)                  # --meta, --uncertain-letters lower: every uncertain place has its most probable letter, small
    if there('base_certainty.tsv'):
        unread, below = [], set()
        ties = defaultdict(list)                              # the letters between two ends that a solver joined
        voted = defaultdict(list)                             # ... and those that it took from reads across the gap, with the number of molecules (copies and mates count once)
        plain = set()                                         # places of `unread` that no rule calls open: the join knew their letter
        if there('p2_edits.tsv'):
            for r in table(at('p2_edits.tsv')):
                if r['feature'] == 'OP' and r['operation'].startswith('join'): ties[r['record']].append((int(r['start']), int(r['end'])))
                across = re.match(r'join:read:.*:reads=(\d+)', r['operation']) if r['feature'] == 'OP' else None
                if across: voted[r['record']].append((int(r['start']), int(r['end']), int(across[1])))
                if r['operation'].startswith('lowercase') or r['operation'] == 'weak_tip':
                    x, y = int(r['start']), int(r['end'])
                    if r['record'] in text: marks.span(r['record'], x, y, Marks.TIP)

        def judge(r):
            """All rules for one row. Returns the bits of its letter if every row with the same words on the same letter fares alike: no rule is broken and none
            has asked for the place."""
            nonlocal masks
            bits = Marks.ROW | (Marks.GUESS if r['action'] in ('guess', 'corrected', 'second_look', 'gene_stop', 'gene_codon') else 0)
            n, p, broken, alike = r['contig'], int(r['position']), b.count.total(), True
            if not b.rule('masked.names_a_contig', n in text and n not in isshort, n):
                return 0
            if not b.rule('masked.inside', p < len(text[n]), f'{n} {p}'):
                return 0
            c, m = text[n][p], marks.at(n)
            if every_small:
                b.rule('masked.one_molecule_is_small', r.get('fragments') != '1' or c.islower() or c == 'N', f'{n} {p}: {c}')
                sure = r['action'] in ('agreed', 'kept') or (r['action'] == 'corrected' and int(r['fragments']) > 1 and float(r['error_probability']) <= 0.01)      # as sure as other letters: more than one molecule, and the limit of the judge
                b.rule('masked.uncertain_is_small', sure or r['action'] in ('unseen', 'mixed', 'strain') or c.islower() or c == 'N', f"{n} {p}: {c} {r['action']}")
            if r['action'] == 'mixed' and c.islower(): bits |= Marks.SMALL      # ... which is small where it is no surer than one read makes it
            if r['action'].startswith('gene_'):                          # TESSERACT_GENE_WITNESS: a gene chose between the letters of two reads
                b.rule('masked.gene_one_call_each', r['fragments'] in ('1', '2') and r['calls_for_written'] == '1', f'{n} {p}')
                b.rule('masked.gene_says_why', re.fullmatch(r'reads [ACGT] \S+:1, gene ' + c.upper() + r' \S+:1', r.get('reads_and_gene', '')), f"{n} {p}: {r.get('reads_and_gene')}")
            if r['action'] == 'second_look':                             # TESSERACT_SECOND_LOOK: a small letter that a read shows on the finished text
                b.rule('masked.second_look_has_a_read', r['fragments'] != '0' and r['calls_for_written'] != '0' and r['written'] == r['most_probable'], f'{n} {p}')
            if r['action'] == 'breaks_gene':                             # TESSERACT_GENE_VETO: a letter that would end a gene in its middle was taken back
                alike, w = False, r['written']
                b.rule('masked.breaks_gene_says_why', w in tuple('ACGT') and re.fullmatch('reads ' + w + r' \S+:1, gene against it \S+:1', r.get('reads_and_gene', '')), f"{n} {p}: {r.get('reads_and_gene')}")
                five = text[n][max(0, p - 2):p].upper() + w + text[n][p + 1:p + 3].upper()
                b.rule('masked.breaks_gene_is_a_stop', re.search('(?=TAA|TAG|TGA|TTA|CTA|TCA)', five), f'{n} {p}: {five}')
                r['action'] = 'masked'
            b.rule('all_n.every_doubt_is_n', not all_n or r['action'] in ('masked', 'strain', 'mixed', 'unseen', 'corrected', 'agreed', 'kept'), f"{n} {p}: {r['action']}")
            r['action'] = {'weighed': 'lone', 'second_look': 'guess', 'mixed': 'doubtful', 'gene_stop': 'guess', 'gene_codon': 'guess'}.get(r['action'], r['action'])      # TESSERACT_BEST_LETTER: a small letter; a letter that stands
            b.rule('masked.action', r['action'] in ('masked', 'lone', 'guess', 'corrected', 'agreed', 'kept', 'doubtful', 'unseen', 'strain', 'bridge', 'weak_end'), r['action'])
            alike &= r['action'] != 'agreed'
            b.rule('masked.two_agree', r['action'] != 'agreed' or (c.isupper() == (p < 0 or not m[p] & Marks.TIP) and int(r['fragments']) > 1), f'{n} {p}: {c}')
            b.rule('masked.kept_has_a_read', r['action'] != 'kept' or int(r['fragments']) > 0, f'{n} {p}: {c}')
            b.rule('masked.row_once', not m[p] & Marks.ROW if p >= 0 else (n, p) not in below, f'{n} {p}')
            w, best, wrong = r.get('written') or r.get('best_guess'), r.get('most_probable', 'N'), r.get('error_probability', 'NA')
            if best in 'ACGT' and w in tuple('ACGT') and wrong != 'NA':       # the chance is that of the written letter
                b.rule('masked.most_probable', w == best if float(wrong) < 0.5 else w != best or r['action'] != 'strain' or float(wrong) == 0.5, f"{n} {p}: written {w} is wrong with {wrong}, table {best}")
            if r['action'] == 'strain':
                b.rule('masked.other_genome', r['other_genome'] == 'N' or r['other_genome'] != best, f'{n} {p}: {best} for both genomes')
            if r['action'] == 'masked':
                bits |= Marks.OPEN
                masks += 1
                b.rule('masked.is_n', c == 'N', f'{n} {p}: {c}')
            elif r['action'] == 'strain' and c == 'N':          # the letter of one of two genomes, and it is open which one
                bits |= Marks.OPEN
                masks += 1
            else:
                if c.islower():
                    bits |= Marks.SMALL
                b.rule('masked.small_letter', r['action'] not in ('lone', 'guess', 'bridge', 'weak_end') or c.islower(), f'{n} {p}: {c}')
                w = r.get('written') or r.get('best_guess')            # best_guess: the name of this column up to 1.9.2
                b.rule('masked.letter_stands', c.upper() == w, f'{n} {p}: {c}, table {w}')
                # A letter that is given as the most probable one, or that stands in a join, and that no read shows: then the graph had it. (A letter
                # "unseen" elsewhere may come from a read that is not laid as far as the end of the contig.)
                if r.get('fragments') == '0' and segments and r['action'] != 'bridge':      # what a bridge puts in is the letter of its own read
                    alike = False
                    if c.islower() if r['action'] != 'unseen' else any(x <= p < y for x, y in ties[n]):
                        unread.append((n, p))
                        if r['action'] == 'unseen': plain.add((n, p))
            if p < 0:
                below.add((n, p))
                return 0
            m[p] |= bits
            return bits if alike and b.count.total() == broken else 0

        # Of the millions of rows most say the same but for their place: the rules are asked for the first of a kind, and what it says of its letter holds for all.
        kinds, head, name, t = {}, None, None, ''
        with open(at('base_certainty.tsv')) as h:
            for line in h:
                if line[0] < '$' and (not line.strip() or line.startswith('# ')):
                    continue
                if head is None:
                    head = line.rstrip('\n').lstrip('#').split('\t')
                    by_place = head[:2] == ['contig', 'position']
                    continue
                kind = None
                cell = line.split('\t', 2)
                if by_place and len(cell) == 3 and cell[1].isdigit():
                    n, p, words = cell[0], int(cell[1]), cell[2]
                    if n != name:
                        name, t = n, text[n] if n in text and n not in isshort else ''
                        m = marks.at(n) if t else None
                    if p < len(t):
                        kind = t[p] + words
                        bits, had = kinds.get(kind, 0), m[p]
                        if bits and not had & 1:                  # Marks.ROW
                            m[p] = had | bits
                            if bits & 2:                          # Marks.OPEN
                                masks += 1
                            continue
                bits = judge(dict(zip(head, line.rstrip('\n').split('\t'))))
                if bits and kind:
                    kinds[kind] = bits
        kinds = None
        if every_small and 'second' in log:                   # TESSERACT_SECOND_LOOK: no small letter without its reason
            letter = bytes(chr(x) in 'acgt' for x in range(256))
            for n in contigs:
                lone = []
                if marks.lacking(n, text[n].encode('ascii', 'replace').translate(letter), Marks.ROW | Marks.CONCLUDED):
                    m = marks.at(n)
                    lone = [x.start() for x in re.finditer('[acgt]', text[n]) if not m[x.start()] & (Marks.ROW | Marks.CONCLUDED)]
                b.rule('masked.every_small_listed', not lone, f'{n} {lone[:5]}')
        if unread:                                            # it stands in a segment, in a place that differs from the contig only where the table has a row
            W, far, found = 14, 30, set()

            def seek(places, texts):
                want = defaultdict(list)
                for n, p in places:
                    for i in range(max(0, p - far), min(len(text[n]), p + far + 1) - W + 1):
                        want[text[n][i:i + W].upper()].append((n, p, i))
                for s in texts:
                    for t in (s, rc(s)):
                        for i in range(len(t) - W + 1):
                            for n, p, j in want.get(t[i:i + W], ()):
                                x, d = text[n], i - j         # letter q of the contig is letter q + d of the segment
                                if (n, p) not in found and 0 <= p + d < len(t) and x[p].upper() == t[p + d]:
                                    a, e, m = max(0, p - far, -d), min(len(x), p + far + 1, len(t) - d), marks.at(n)
                                    if all(x[q].upper() == t[q + d] or m[q] & Marks.ROW for q in range(a, e)):
                                        found.add((n, p))
            walk = {f[1]: {x[:-1] for x in f[2].split(',')} for f in P}
            own = defaultdict(list)
            for n, p in unread:
                own[n].append((n, p))
            for n in own:                                     # most stand in the segments that the contig is made of; for the others the whole graph is gone through
                seek(own[n], [segments[x] for x in walk.get(n, ()) if x in segments])
            rest = [x for x in unread if x not in found]
            if rest:
                seek(rest, segments.values())
            by_join = 0                                       # the judge lays the reads of a close second genome elsewhere, so a join may know more than the table
            for n, p in unread:
                fine = (n, p) in found
                if not fine and (n, p) in plain:              # one molecule is enough for a small letter, a capital needs two
                    across = max((k for x, y, k in voted[n] if x <= p < y), default=0)
                    fine = across >= (1 if text[n][p].islower() else 2)
                    by_join += fine
                b.rule('masked.a_letter_has_a_source', fine, f'{n} {p}: {text[n][p]}, it stands on no read and in no segment')
            if by_join:
                b.note += f'; {by_join} letters have no source but the reads of their join'
        for n in contigs:
            for m in re.finditer('[Nn]', text[n]):
                b.rule('masked.every_n_listed', marks.at(n)[m.start()] & Marks.OPEN, f'{n} {m.start()}')
    else:
        for n in contigs:
            b.rule('masked.no_n_without_table', 'N' not in text[n].upper(), n)

    # ---- the links and paths of assembly_graph.gfa
    if there('assembly_graph.gfa'):
        known = set()
        for f in L:
            if not b.rule('gfa.link_between_segments', f[1] in segments and f[3] in segments, '\t'.join(f)):
                continue
            ov = int(re.match(r'\d+', f[5])[0])
            x = segments[f[1]] if f[2] == '+' else rc(segments[f[1]])
            y = segments[f[3]] if f[4] == '+' else rc(segments[f[3]])
            b.rule('gfa.link_overlap', x[len(x) - ov:] == y[:ov], '\t'.join(f))
            flip = {'+': '-', '-': '+'}
            known.add((f[1] + f[2], f[3] + f[4]))
            known.add((f[3] + flip[f[4]], f[1] + flip[f[2]]))
        for f in P:
            b.rule('gfa.path_once', f[1] not in paths, f[1])
            steps = f[2].split(',')
            paths[f[1]] = steps
            if not b.rule('gfa.path_names_a_contig', f[1] in text and f[1] not in isshort, f[1]):
                continue
            if not b.rule('gfa.path_of_segments', all(s[:-1] in segments for s in steps), f[1]):
                continue
            ovs = f[3].split(',') if f[3] != '*' else []
            b.rule('gfa.path_overlaps', len(ovs) == len(steps) - 1, f[1])
            word = ''
            for i, s in enumerate(steps):
                t = segments[s[:-1]] if s[-1] == '+' else rc(segments[s[:-1]])
                if i:
                    b.rule('gfa.path_over_links', (steps[i - 1], s) in known, f'{f[1]}: {steps[i - 1]} {s}')
                word += t if not i else t[int(ovs[i - 1][:-1]):]
            t = text[f[1]]                                     # the graph may hold another letter where the most probable one was written small
            if open_at := list(marks.where(f[1], Marks.GUESS)):
                t = list(t)
                for i in open_at:
                    t[i] = 'N'
                t = ''.join(t)
            b.rule('gfa.path_spells_the_contig', same(word, t), f[1])
        spelled = set(segments.values())
        for n in short:                                       # wholly in small letters: the record of one molecule (TESSERACT_LONE_PIECES), which the graph need not hold
            b.rule('gfa.short_piece_is_a_segment', text[n].islower() or text[n] in spelled or rc(text[n]) in spelled, n)

    # ---- lower case and p2_edits.tsv
    if there('p2_edits.tsv'):
        for r in table(at('p2_edits.tsv')):
            n = r['record']
            if not b.rule('edits.names_a_contig', n in text and n not in isshort, f"{n} {r['feature']}"):
                continue
            s, e = int(r['start']), int(r['end'])
            marks.span(n, s, e, Marks.LISTED)
            if r['operation'].startswith(('trim_', 'rename')):     # where the letters stood before the cut
                continue
            b.rule('edits.inside', 0 <= s <= e <= len(text[n]), f"{n} {r['feature']} {r['operation']} {s}-{e} of {len(text[n])}")
            if r['operation'].startswith('lowercase') or 'tip' in r['operation']:
                b.rule('edits.lower_case_there', text[n][s:e] and not re.search('[ACGT]', text[n][s:e]), f'{n} {s}-{e}')
        letter = bytes(chr(x) in 'abcdefghijklmnopqrstuvwxyz' for x in range(256))
        for n in contigs:
            low = text[n].encode('ascii', 'replace').translate(letter)
            if marks.lacking(n, low, Marks.LISTED | Marks.SMALL | Marks.CONCLUDED):
                m = marks.at(n)
                for x in re.finditer('[a-z]+', text[n]):
                    s, e = x.span()
                    b.rule('edits.lower_case_listed', all(q & (Marks.LISTED | Marks.SMALL | Marks.CONCLUDED) for q in m[s:e]), f'{n} {s}-{e}')
            elif 1 in low:
                b.rule('edits.lower_case_listed', True)

    # ---- ends.tsv
    endrows = tips = lowered = 0
    if there('ends.tsv'):
        got = Counter()
        for r in table(at('ends.tsv')):
            n = r['record']
            endrows += 1
            got[(n, r['end'])] += 1
            if not b.rule('ends.names_a_contig', n in text and n not in isshort, n):
                continue
            s = text[n]
            b.rule('ends.length', int(r['length']) == len(s), n)
            b.rule('ends.topology', (r['topology'] == 'circular') == ('_circular' in n), n)
            low = int(r['lowercased_bp'])
            tips += int(r['unsupported_tip_bp'])
            lowered += low
            tip = s[:low] if r['end'] == 'L' else s[len(s) - low:]
            b.rule('ends.tip_in_lower_case', not re.search('[ACGT]', tip), f"{n} {r['end']} {low}")
            for q in r['partners'].split(';') + [r['best_partner']]:
                if q != '-':
                    b.rule('ends.partner_is_a_contig', q.rsplit(':', 2)[0] in text, f'{n}: {q}')

        for n in contigs:
            want = 1 if len(text[n]) >= 500 else 0
            b.rule('ends.two_rows_per_contig', got[(n, 'L')] == want and got[(n, 'R')] == want, n)
        got = None

    # ---- replicons.tsv against the names
    reps = {}                                                 # is it a circle
    if there('replicons.tsv'):
        rows = []
        for r in table(at('replicons.tsv')):
            n = r['record']
            rows.append(n)
            reps[n] = r['topology'] == 'circular'
            if n not in text:
                b.rule('replicons.names_a_contig', False, n)
                continue
            tag = NAME.match(n)[4]
            b.rule('replicons.length', int(r['length']) == len(text[n]), n)
            b.rule('replicons.topology_in_name', (r['topology'] == 'circular') == ('_circular' in tag), n)
            plain = re.sub(r'^_cut\d+', '', tag).replace('_circular', '').replace('_spikein', '').strip('_')
            b.rule('replicons.class_in_name', r['class'] == ('spikein' if '_spikein' in tag else plain), f"{n}: {r['class']}")
            b.rule('replicons.spikein_in_name', (r['spikein'] == '1') == ('_spikein' in tag), n)
        b.rule('replicons.one_row_per_contig', rows == [n for n in contigs if not n.endswith('_own')], f'{len(rows)} rows, {len(contigs)} contigs')
    groups = sorted({int(m[1]) for n in sname for m in [re.search(r'_plas_(\d+)', n)] if m})
    b.rule('scaffolds.plasmid_groups_run_on', groups == list(range(1, len(groups) + 1)), groups)
    if parted:
        inside = set(groups)
        for n in contigs:
            m = re.search(r'_plas_(\d+)', n)
            b.rule('contigs.plasmid_group_of_a_scaffold', not m or int(m[1]) in inside, n)

    # ---- p2_self_qa.*
    if there('p2_self_qa.contigs.tsv'):
        rows = []
        for r in table(at('p2_self_qa.contigs.tsv')):
            rows.append(r['contig'])
            b.rule('selfqa.length', r['contig'] in text and int(r['len']) == len(text[r['contig']]), r['contig'])
        b.rule('selfqa.all_contigs', rows == [n for n in contigs if len(text[n]) >= 500], f'{len(rows)} rows')
        if os.path.isfile(at('p2_self_qa.absent.bed')):
            for line in open(at('p2_self_qa.absent.bed')):
                f = line.split('\t')
                b.rule('selfqa.place_inside', f[0] in text and 0 <= int(f[1]) < int(f[2]) <= len(text[f[0]]), line.strip())
        q = dict(x.rstrip('\n').split('\t')[:2] for x in open(at('p2_self_qa.tsv')) if '\t' in x)
        big = [len(text[n]) for n in contigs if len(text[n]) >= 500]
        b.rule('selfqa.counts', int(q['asm_records']) == len(big) and int(q['asm_bases']) == sum(big), f"{q['asm_records']} {q['asm_bases']} against {len(big)} {sum(big)}")

    if there('thin_contigs.fasta'):
        tn, ts = fasta(at('thin_contigs.fasta'))
        whole = '\n'.join(text[n].upper() for n in contigs)
        for n, s in zip(tn, ts):
            b.rule('thin.not_among_contigs', n.startswith('THIN_') and s.upper() not in whole and rc(s.upper()) not in whole, n)
            m = re.match(r'THIN_\d+_length_(\d+)', n)
            b.rule('thin.length_in_name', m and int(m[1]) == len(s), n)

    if there('second_copies.fasta'):
        cn, cs = fasta(at('second_copies.fasta'))
        canon = lambda x: min(x.upper(), rc(x.upper()))
        sure = lambda x: x.isupper() and 'N' not in x

        def held(words):
            """of these words those that the contigs hold: is the last one there in capitals and without N"""
            words, last = {x for w in words for x in (w, rc(w))}, {}
            for s in text.values():
                t = s.upper()
                for i in range(len(t) - 30):
                    if t[i:i + 31] in words:
                        last[canon(t[i:i + 31])] = sure(s[i:i + 31])
            return last
        lost = Counter(x for s in cs for x in (s[i:i + 31] for i in range(len(s) - 30)) if sure(x))
        there_ = held(lost)
        lost = {x: n for x, n in lost.items() if canon(x) not in there_}
        # A letter in doubt was asked again after the copies were left out: there a contig may show another one now, small or N.
        near = lambda x: (canon(x[:i] + c + x[i + 1:]) for i in range(31) for c in 'ACGTN')
        there_ = held({w for x in lost for w in near(x)}) if lost else {}
        gone = sum(n for x, n in lost.items() if not any(there_.get(w) is False for w in near(x)))
        b.rule('copies.no_word_lost', gone == 0, f'{gone} words of the copies are in no contig')
        for n, s in zip(cn, cs):
            m = re.match(r'COPY_\d+_length_(\d+)_cov_', n)
            b.rule('copies.length_in_name', m and int(m[1]) == len(s), n)

    # ---- the numbers of report.json
    clen = [len(text[n]) for n in contigs]
    J = {}
    if there('report.json'):
        J = json.load(open(at('report.json')))
        a = J['assembly']
        if all_n:
            b.rule('all_n.letters_counted', all_n['letters_n'] == sum(text[n].count('N') for n in contigs) + away, f"{all_n['letters_n']}, files {sum(text[n].count('N') for n in contigs)} and {away} cut out")
        n50, l50 = nstat(slen, .5)
        cn50, cl50 = nstat(clen, .5)
        want = dict(contigs=len(slen), total_length=sum(slen), largest=max(slen), n50=n50, l50=l50, n90=nstat(slen, .9)[0], gap_bases=gapletters,
                    scaffold_gaps=gaps, contig_count=len(clen), contig_total_length=sum(clen), contig_largest=max(clen), contig_n50=cn50)
        if segments:
            want.update(gfa_segments=len(segments), gfa_links=links)
        for k, v in want.items():
            b.rule('json.' + k, a[k] == v, f'{a[k]}, files {v}')
        if cut:
            for k, v in dict(cut_at_n_contigs=len(set(whole)), cut_at_n_pieces=len(parent), cut_at_n_letters=away, cut_at_n_too_short=len(left),
                             cut_at_n_too_short_letters=sum(map(len, left))).items():
                b.rule('json.' + k, a.get(k) == v, f'{a.get(k)}, cut_at_n.tsv {v}')
        else:
            b.rule('json.no_cut_without_table', 'cut_at_n_contigs' not in a, 'cut_at_n_contigs')
        t = a['contig_table']
        b.rule('json.table', [x['length'] for x in t] == slen, f'{len(t)} rows, {len(slen)} records')
        if len(t) == len(sname):
            for n, x in zip(sname, t):
                b.rule('json.table_depth', abs(float(NAME.match(n)[3]) - x['coverage']) < 1e-3, f"{n}: {x['coverage']}")
        b.rule('json.table_gaps', sum(x['gap_bases'] for x in t) == gapletters, '')
        p2 = J.get('p2', {})
        if 'ends' in p2 and endrows:
            e = p2['ends']
            b.rule('json.ends', e['ends'] == endrows and e['tip_bases'] == tips and e['lowercased_bases'] == lowered,
                   f"{e['ends']} {e['tip_bases']} {e['lowercased_bases']}, table {endrows} {tips} {lowered}")
        r3 = p2.get('r3', {})
        if reps and 'written_circular' in r3:
            circles = sum(reps.values())
            b.rule('json.circles', r3['written_circular'] == circles, f"{r3['written_circular']}, names {circles}")
            for x in r3.get('circles', []):
                b.rule('json.circle_is_a_contig', x['record'] in text, x['record'])
        if reps and 'spikein' in p2.get('f5', {}):
            b.rule('json.spikein', p2['f5']['spikein'] == sum('_spikein' in n for n in contigs), p2['f5']['spikein'])
        y = J.get('second_layer')
        if y:
            rows = [x for x in table(at('p2_edits.tsv')) if x['feature'] == 'SL'] if there('p2_edits.tsv') else []
            last = [x for x in rows if ':rule=last_' in x['operation']]              # TESSERACT_LAST_LINKS: known neighbours asked once more
            made = [x for x in rows if ':rule=last_' not in x['operation']]
            grown = [x for x in made if x['operation'].startswith('grown')]          # TESSERACT_LAYER_GROW: letters behind an open end
            if not parent:                                     # a join that a cut goes through has a row for each piece
                b.rule('json.second_layer_joins', y['joins'] == len(made) - len(grown), f"{y['joins']}, p2_edits.tsv {len(made) - len(grown)}")
                b.rule('json.second_layer_grown', y.get('grown_ends', 0) == len(grown) and y.get('grown_letters', 0) == sum(int(x['bases']) for x in grown),
                       f"{y.get('grown_ends', 0)} {y.get('grown_letters', 0)}, p2_edits.tsv {len(grown)}")
                b.rule('json.last_links_joins', J.get('last_links', {}).get('joins', 0) == len(last), f"{J.get('last_links')}, p2_edits.tsv {len(last)}")
            inner = {(x['record'], int(x[k])) for x in last for k in ('start', 'end')}      # an end that grew, and was then joined to its known neighbour
            for x in grown:
                n, start, end = x['record'], int(x['start']), int(x['end'])
                b.rule('edits.grown_at_the_end', n in text and (start == 0 or end == len(text[n]) or (n, start) in inner or (n, end) in inner), f'{n} {start}-{end}')

    # ---- report.html: the data of the graph picture and the cards
    if there('report.html'):
        page = open(at('report.html')).read()
        m = re.search(r'<script type="application/json" id="graph-data">(.*?)</script>', page, re.S)
        if m:
            g = json.loads(m[1])
            b.rule('html.graph_segments', len(g['seg']) + g['left_out'] == len(segments), f"{len(g['seg'])} of {len(segments)}")
            walks = {w[0] for w in g['walk']}
            for n in walks:
                b.rule('html.graph_names_contigs', n in text and n not in isshort, n)
            for n in paths:
                b.rule('html.graph_has_every_path', n in walks, n)
            for n in contigs:
                if len(text[n]) >= 500 and n not in parent:       # a walk spells whole segments: a piece has none
                    b.rule('html.graph_shows_every_contig', n in walks, n)
            for p in g['plas']:
                b.rule('html.graph_plasmid_length', p[0] in text and p[1] == len(text[p[0]]), p[0])
            marked = {p[0] for p in g['plas']}
            for n in contigs:
                b.rule('html.graph_marks_plasmids', ('_plas' in n or '_circular' in n) == (n in marked), n)
        plain = re.sub(r'<(script|style|svg).*?</\1>', ' ', page, flags=re.S)
        plain = re.sub(r'(\|\s*)+', '|', re.sub(r'<[^>]+>', '|', plain))
        for word, value in (('Contigs', len(clen)), ('Scaffolds', len(slen))):
            m = re.search(r'\|' + word + r'\|([\d,]+)\|', plain)
            if m and J:
                b.rule('html.card_' + word.lower(), int(m[1].replace(',', '')) == value, f'{m[1]}, files {value}')
        if gaps:
            b.rule('html.no_false_word_on_gaps', 'every contig is contiguous sequence with no N placeholders' not in ' '.join(plain.split()), f'{gaps} gaps')

    # ---- assembly_stats.tsv, SUMMARY.txt
    n50, l50 = nstat(clen, .5)
    n90, l90 = nstat(clen, .9)
    if there('assembly_stats.tsv'):
        q = dict(x.rstrip('\n').split('\t') for x in open(at('assembly_stats.tsv')) if '\t' in x)
        want = dict(contigs=len(clen), total_bp=total, largest=max(clen), N50=n50, L50=l50, N90=n90, L90=l90)
        if short:
            want.update(short_pieces=len(short), short_pieces_bp=sum(len(text[n]) for n in short))
        for k, v in want.items():
            b.rule('stats.' + k, q.get(k) == str(v), f'{q.get(k)}, files {v}')
    if there('SUMMARY.txt'):
        s = open(at('SUMMARY.txt')).read()
        m = re.search(r'contigs\.fasta +(\d+) contigs, (\d+) bp; largest (\d+); N50 (\d+)', s)
        if m:
            b.rule('summary.contigs', [int(x) for x in m.groups()] == [len(clen), total, max(clen), n50], m[0])
        m = re.search(r'scaffolds\.fasta +(\d+) records', s)
        b.rule('summary.scaffolds', (not parted) == (m is None) and (not m or int(m[1]) == len(slen)), m and m[0])
        m = re.search(r'cut at N +(\d+) of (\d+) contigs held an N and became (\d+) pieces.*?; (\d+) pieces? \((\d+) letters\)', s)
        if cut and not whole:
            b.rule('summary.cut_at_n', re.search(r'cut at N .*no contig held an N', s), '')
        elif cut:
            b.rule('summary.cut_at_n', m and [int(x) for x in m.groups()] == [len(set(whole)), len(numbers) - len(short), len(parent), len(left), sum(map(len, left))], m and m[0])
        m = re.search(r'uncertain letters +every one is an N, as asked for(?:, and so taken out: (\d+) would|: (\d+) in contigs\.fasta, (\d+) of them)', s)
        b.rule('summary.all_n', bool(m) == bool(all_n) and (not m or [int(x) for x in m.groups() if x] == list(all_n.values())[1 if m[1] else 0:]), m and m[0])
        m = re.search(r'circles +(\d+) replicons written circular', s)
        if m and reps:
            b.rule('summary.circles', int(m[1]) == sum('_circular' in n for n in contigs), m[0])
        m = re.search(r'second layer +(\d+) ', s)
        if m and J.get('second_layer'):
            b.rule('summary.second_layer', int(m[1]) == J['second_layer']['joins'], m[0])

    # ---- assembly.log
    if there('assembly.log'):
        m = log.get('written')
        if m and there('base_certainty.tsv'):
            b.rule('log.written_n', int(m[0]) == sum(text[n].count('N') for n in contigs) == masks, f'{m[0]}, table {masks}')
        m = log.get('short')
        if m:
            b.rule('log.short_pieces', int(m[0]) == len(short) and int(m[1]) == sum(len(text[n]) for n in short), m)
        m = log.get('paths')
        if m and segments:
            b.rule('log.paths', int(m[0]) == len(paths), f'{m[0]}, file {len(paths)}')

    # ---- decisions.tsv: the rows of the second layer name contigs and places
    for f in ('decisions.tsv', 'decisions.tsv.gz'):
        if there(f):
            n = {'second_layer': 0, 'last_links': 0}
            with (gzip.open(at(f), 'rt') if f.endswith('gz') else open(at(f))) as h:
                head = h.readline().rstrip('\n').split('\t')
                kind, dec, split = head.index('kind'), head.index('decision'), head.index('per_source_split')
                for line in h:
                    r = line.rstrip('\n').split('\t')
                    if r[kind] not in n or r[dec] != 'accept':
                        continue
                    n[r[kind]] += 1
                    m = re.match(r'in=(\S+):(\d+)-(\d+)', r[split])
                    b.rule('ledger.names_a_contig', m and m[1] in text and int(m[2]) <= int(m[3]) <= len(text[m[1]]), r[split])
            for k in n:
                if J.get(k):
                    b.rule(f'ledger.{k}_joins', n[k] == J[k]['joins'], f"{n[k]} rows, report {J[k]['joins']}")
    return b


def beside(run, before, b):
    """what the second layer may and may not have done to the run without it"""
    n0, s0 = fasta(os.path.join(before, 'contigs.fasta'))
    n1, s1 = fasta(os.path.join(run, 'contigs.fasta'))
    old = [(n, s.upper()) for n, s in zip(n0, s0) if not n.endswith('_short')]
    new = [(n, s.upper()) for n, s in zip(n1, s1) if not n.endswith('_short')]
    if len(old) == len(new):                                       # an end may grow without a join: the old text whole, and a row for every letter beside it
        grown, same = {}, {x for _, x in new}
        edits = os.path.join(run, 'p2_edits.tsv')
        for line in open(edits) if os.path.exists(edits) else ():
            r = line.rstrip('\n').split('\t')
            if len(r) > 4 and r[1] == 'SL' and r[2].startswith('grown'):
                grown.setdefault(r[0], []).append((int(r[3]), int(r[4])))

        def only_grown(s):
            for n, t in new:
                for u in (s, rc(s)):
                    p = t.find(u) if n in grown else -1
                    if p >= 0 and all(any(x <= i < y for x, y in grown[n]) for i in (*range(p), *range(p + len(u), len(t)))):
                        return True
            return False
        gone = [n for n, s in old if s not in same and not only_grown(s)]
        b.rule('before.nothing_joined_nothing_changed', not gone, gone[:1] and gone[0])
    text, starts = '|'.join(s for _, s in new), Counter()
    given, taken = 0, []
    for n, s in sorted(old, key=lambda x: -len(x[1])):
        found = None
        for k in (0, 5, 10, 20, 40, 60, 100, 150, 250, 400):      # letters given up at an end
            for left, right in {(k, k), (0, k), (k, 0)}:
                core = s[left:len(s) - right]
                if len(core) < 20:
                    continue
                for t in {core, rc(core)}:
                    p = text.find(t)
                    while p >= 0 and found is None:
                        if not any(x < p + len(t) and p < y for x, y in taken):
                            found = (p, p + len(t))
                        p = text.find(t, p + 1)
                if found:
                    break
            if found:
                break
        b.rule('before.every_contig_kept', found, n)
        if found:
            taken.append(found)
            given += len(s) - (found[1] - found[0])
    b.rule('before.not_more_contigs', len(new) <= len(old), f'{len(old)} before, {len(new)} now')
    p0 = {s.upper() for n, s in zip(n0, s0) if n.endswith('_short')}
    edits = os.path.join(run, 'p2_edits.tsv')
    rewritten = os.path.exists(edits) and any('\tMO\trewrite' in line for line in open(edits))   # the other copy's letters come from the graph then
    for n, s in zip(n1, s1):
        if n.endswith('_short') and not rewritten:
            b.rule('before.no_new_short_piece', s.upper() in p0 or rc(s.upper()) in p0, n)
    b.note += f'; {len(old)} contigs before, {len(new)} now, {given} letters at most given up at joined ends'


def main():
    a, quiet, show, runs, before = sys.argv[1:], False, 3, [], None
    while a:
        x = a.pop(0)
        if x == '-q':
            quiet = True
        elif x == '--list':
            show = int(a.pop(0))
        elif x == '--before':
            before = a.pop(0)
        elif x in ('-h', '--help'):
            print(__doc__)
            return 0
        else:
            runs.append(x)
    if not runs:
        print(__doc__)
        return 2
    bad = 0
    for run in runs:
        b = check(run, show)
        if before:
            beside(run, before, b)
            for name in set(check(before, 0).broken) & set(b.broken):      # not the layer's doing
                b.note += f'; broken before too: {name}'
                del b.broken[name]
        if not quiet:
            for k in sorted(b.broken):
                v = b.broken[k]
                print(f'  {k}: {b.count[k]}  ' + ' | '.join(v[:show]))
        print(f'{run}: {len(b.asked)} rules asked, {len(b.broken)} broken' + b.note + (': ' + ' '.join(sorted(b.broken)) if quiet and b.broken else ''))
        bad += bool(b.broken)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
