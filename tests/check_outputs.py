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
  masked.*      base_certainty.tsv                   json.* html.* summary.* stats.* log.* ledger.*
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
                names.append(line[1:].split()[0])
                seqs.append([])
            else:
                seqs[-1].append(line.rstrip('\n'))
    return names, [''.join(s) for s in seqs]


def table(path):
    """rows as dicts by the header; lines that start with '# ' are remarks"""
    with open(path) as f:
        lines = [x.rstrip('\n') for x in f if x.strip() and not x.startswith('# ')]
    head = lines[0].lstrip('#').split('\t') if lines else []
    return head, [dict(zip(head, x.split('\t'))) for x in lines[1:]]


def same(a, b):
    """equal but for case and for N on one side"""
    if len(a) != len(b):
        return False
    a, b = a.upper(), b.upper()
    return a == b or all(x == y or x == 'N' or y == 'N' for x, y in zip(a, b))


def same_inside(piece, whole):
    """does `whole` show `piece`, on either strand, but for case and N"""
    form = ''.join(f'[{c}N]' for c in piece.upper())
    return bool(re.search(form, whole.upper()) or re.search(form, rc(whole.upper())))


def nstat(lengths, share):
    total, at = sum(lengths), 0
    for i, n in enumerate(sorted(lengths, reverse=True)):
        at += n
        if at >= share * total:
            return n, i + 1
    return 0, 0


class Book:
    def __init__(self):
        self.asked, self.broken, self.note = set(), defaultdict(list), ''

    def rule(self, name, fine, what=''):
        self.asked.add(name)
        if not fine:
            self.broken[name].append(str(what))
        return fine


def check(run):
    b = Book()
    at = lambda n: os.path.join(run, n)
    there = lambda n: os.path.isfile(at(n)) and os.path.getsize(at(n)) > 0
    if not there('contigs.fasta'):
        b.rule('contigs.there', False, 'no contigs.fasta')
        return b

    # ---- contigs.fasta
    names, seqs = fasta(at('contigs.fasta'))
    text = dict(zip(names, seqs))
    # ---- cut_at_n.tsv: there with --cut-at-n only. Every contig that held an N, piece by piece; the pieces are the records of contigs.fasta.
    parent, numbers, cut, left, away = {}, {}, there('cut_at_n.tsv'), [], 0      # piece -> its contig; the numbers of the contigs that are cut; the letters left out
    if cut:
        head, rows = table(at('cut_at_n.tsv'))
        whole = defaultdict(list)
        for r in rows:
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
        b.rule('contigs.no_n_at_an_end', s and s[0] not in 'Nn' and s[-1] not in 'Nn', n)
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

    guessed = defaultdict(set)                                # letters that nothing proves, small: base_certainty.tsv, action "guess"
    if there('base_certainty.tsv'):
        for r in table(at('base_certainty.tsv'))[1]:
            if r['action'] in ('guess', 'corrected', 'second_look', 'gene_stop', 'gene_codon'):
                guessed[r['contig']].add(int(r['position']))

    # ---- own_copies.tsv: the copies of shared pieces at the ends of the records (own_copy.h). The scaffolds hold what is between them.
    middle = {n: [0, len(text[n])] for n in contigs}
    if there('own_copies.tsv'):
        for r in table(at('own_copies.tsv'))[1]:
            n, x, y = r['record'], int(r['start']), int(r['end'])
            if not b.rule('own.names_a_contig', n in middle, n):
                continue
            b.rule('own.at_an_end', (x == 0 if r['side'] == 'front' else y == len(text[n])) and x < y, f'{n} {x}-{y}')
            middle[n][0 if r['side'] == 'front' else 1] = y if r['side'] == 'front' else x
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
            b.rule('scaffolds.no_n_at_an_end', s and s[0] != 'N' and s[-1] != 'N', n)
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

    # ---- gaps.tsv: every gap row of scaffolds.agp, and what is known of it
    segment = {}
    if there('assembly_graph.gfa'):
        segment = {f[1]: f[2] for f in (x.rstrip('\n').split('\t') for x in open(at('assembly_graph.gfa')) if x[0] == 'S')}
    b.rule('gaps.beside_the_agp', there('gaps.tsv') == there('scaffolds.agp') or not there('gaps.tsv') and all(x[3:] == ('N', 'scaffold') for x in gaprows),
           'gaps.tsv without scaffolds.agp, or gaps of which it should speak')
    if there('gaps.tsv'):
        head, rows = table(at('gaps.tsv'))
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
            t = segment.get(r['repeat_segment'], '')
            b.rule('gaps.repeat_segment', (not segment or len(t) == int(r['repeat_length'])) and float(r['repeat_copies']) >= 0, f'{w}: {names4}')
            c = r['repeat_contig']
            b.rule('gaps.repeat_contig', c == '-' or c in text and (cut or not t or same_inside(t, text[c])), f'{w}: {names4}')

    # ---- assembly_graph.gfa
    segments, links, paths = {}, 0, {}
    if there('assembly_graph.gfa'):
        L, P = [], []
        for line in open(at('assembly_graph.gfa')):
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
            open_at = guessed.get(f[1], ())                    # the graph may hold another letter where the most probable one was written small
            b.rule('gfa.path_spells_the_contig', same(word, ''.join('N' if i in open_at else c for i, c in enumerate(text[f[1]])) if open_at else text[f[1]]), f[1])
        spelled = set(segments.values())
        for n in short:                                       # wholly in small letters: the record of one molecule (TESSERACT_LONE_PIECES), which the graph need not hold
            b.rule('gfa.short_piece_is_a_segment', text[n].islower() or text[n] in spelled or rc(text[n]) in spelled, n)

    # ---- base_certainty.tsv: every N of a contig has its row, every row its letter
    masks = 0
    small = defaultdict(set)                                  # letters in lower case that this table answers for
    m = re.findall(r'\[base-certainty\] small_letters=\d+ .*\(mode (\d)\)', open(at('assembly.log'), errors='replace').read()) if there('assembly.log') else []
    every_small = m and m[-1] == '2'                          # --meta, --uncertain-letters lower: every uncertain place has its most probable letter, small
    if there('base_certainty.tsv'):
        head, rows = table(at('base_certainty.tsv'))
        open_ = defaultdict(set)
        unread = []
        ties = defaultdict(list)                              # the letters between two ends that a solver joined
        tipped = defaultdict(set)                             # the letters of a tip without support: small, whatever is known of the single letter
        if there('p2_edits.tsv'):
            for r in table(at('p2_edits.tsv'))[1]:
                if r['feature'] == 'OP' and r['operation'].startswith('join'): ties[r['record']].append((int(r['start']), int(r['end'])))
                if r['operation'].startswith('lowercase') or r['operation'] == 'weak_tip': tipped[r['record']].update(range(int(r['start']), int(r['end'])))
        for r in rows:
            n, p = r['contig'], int(r['position'])
            if not b.rule('masked.names_a_contig', n in text and n not in isshort, n):
                continue
            if not b.rule('masked.inside', p < len(text[n]), f'{n} {p}'):
                continue
            c = text[n][p]
            if every_small:
                b.rule('masked.one_molecule_is_small', r.get('fragments') != '1' or c.islower() or c == 'N', f'{n} {p}: {c}')
                sure = r['action'] in ('agreed', 'kept') or (r['action'] == 'corrected' and int(r['calls_for_most_probable']) > 1)      # as sure as other letters, by two molecules
                b.rule('masked.uncertain_is_small', sure or r['action'] in ('unseen', 'mixed', 'strain') or c.islower() or c == 'N', f"{n} {p}: {c} {r['action']}")
            if r['action'] == 'mixed' and c.islower(): small[n].add(p)      # ... which is small where it is no surer than one read makes it
            if r['action'].startswith('gene_'):                          # TESSERACT_GENE_WITNESS: a gene chose between the letters of two reads
                b.rule('masked.gene_one_call_each', r['fragments'] in ('1', '2') and r['calls_for_written'] == '1', f'{n} {p}')
                b.rule('masked.gene_says_why', re.fullmatch(r'reads [ACGT] \S+:1, gene ' + c.upper() + r' \S+:1', r.get('reads_and_gene', '')), f"{n} {p}: {r.get('reads_and_gene')}")
            if r['action'] == 'second_look':                             # TESSERACT_SECOND_LOOK: a small letter that a read shows on the finished text
                b.rule('masked.second_look_has_a_read', r['fragments'] != '0' and r['calls_for_written'] != '0' and r['written'] == r['most_probable'], f'{n} {p}')
            if r['action'] == 'breaks_gene':                             # TESSERACT_GENE_VETO: a letter that would end a gene in its middle was taken back
                w = r['written']
                b.rule('masked.breaks_gene_says_why', w in tuple('ACGT') and re.fullmatch('reads ' + w + r' \S+:1, gene against it \S+:1', r.get('reads_and_gene', '')), f"{n} {p}: {r.get('reads_and_gene')}")
                five = text[n][max(0, p - 2):p].upper() + w + text[n][p + 1:p + 3].upper()
                b.rule('masked.breaks_gene_is_a_stop', re.search('(?=TAA|TAG|TGA|TTA|CTA|TCA)', five), f'{n} {p}: {five}')
                r['action'] = 'masked'
            r['action'] = {'weighed': 'lone', 'second_look': 'guess', 'mixed': 'doubtful', 'gene_stop': 'guess', 'gene_codon': 'guess'}.get(r['action'], r['action'])      # TESSERACT_BEST_LETTER: a small letter; a letter that stands
            b.rule('masked.action', r['action'] in ('masked', 'lone', 'guess', 'corrected', 'agreed', 'kept', 'doubtful', 'unseen', 'strain', 'bridge', 'weak_end'), r['action'])
            b.rule('masked.two_agree', r['action'] != 'agreed' or (c.isupper() == (p not in tipped[n]) and int(r['fragments']) > 1), f'{n} {p}: {c}')
            b.rule('masked.kept_has_a_read', r['action'] != 'kept' or int(r['fragments']) > 0, f'{n} {p}: {c}')
            b.rule('masked.row_once', (p, 'x') not in open_[n], f'{n} {p}')
            open_[n].add((p, 'x'))
            w, best, wrong = r.get('written') or r.get('best_guess'), r.get('most_probable', 'N'), r.get('error_probability', 'NA')
            if best in 'ACGT' and w in tuple('ACGT') and wrong != 'NA':       # the chance is that of the written letter
                b.rule('masked.most_probable', w == best if float(wrong) < 0.5 else w != best or r['action'] != 'strain' or float(wrong) == 0.5, f"{n} {p}: written {w} is wrong with {wrong}, table {best}")
            if r['action'] == 'strain':
                b.rule('masked.other_genome', r['other_genome'] == 'N' or r['other_genome'] != best, f'{n} {p}: {best} for both genomes')
            if r['action'] == 'masked':
                open_[n].add(p)
                masks += 1
                b.rule('masked.is_n', c == 'N', f'{n} {p}: {c}')
            elif r['action'] == 'strain' and c == 'N':          # the letter of one of two genomes, and it is open which one
                open_[n].add(p)
                masks += 1
            else:
                if c.islower():
                    small[n].add(p)
                b.rule('masked.small_letter', r['action'] not in ('lone', 'guess', 'bridge', 'weak_end') or c.islower(), f'{n} {p}: {c}')
                w = r.get('written') or r.get('best_guess')            # best_guess: the name of this column up to 1.9.2
                b.rule('masked.letter_stands', c.upper() == w, f'{n} {p}: {c}, table {w}')
                # A letter that is given as the most probable one, or that stands in a join, and that no read shows: then the graph had it. (A letter
                # "unseen" elsewhere may come from a read that is not laid as far as the end of the contig.)
                if r.get('fragments') == '0' and segments and r['action'] != 'bridge' and (      # what a bridge puts in is the letter of its own read
                        c.islower() if r['action'] != 'unseen' else any(x <= p < y for x, y in ties[n])):
                    unread.append((n, p))
        if every_small and re.search(r'\[second-look\] .* of_bridges=', open(at('assembly.log'), errors='replace').read()):      # TESSERACT_SECOND_LOOK: no small letter without its reason
            for n in contigs:
                lone = [m.start() for m in re.finditer('[acgt]', text[n]) if (m.start(), 'x') not in open_[n]]
                b.rule('masked.every_small_listed', not lone, f'{n} {lone[:5]}')
        if unread:                                            # it stands in a segment, in a place that differs from the contig only where the table has a row
            W, far, want, found = 14, 30, defaultdict(list), set()
            for n, p in unread:
                for i in range(max(0, p - far), min(len(text[n]), p + far + 1) - W + 1):
                    want[text[n][i:i + W].upper()].append((n, p, i))
            for s in segments.values():
                for t in (s, rc(s)):
                    for i in range(len(t) - W + 1):
                        for n, p, j in want.get(t[i:i + W], ()):
                            x, d = text[n], i - j             # letter q of the contig is letter q + d of the segment
                            if (n, p) not in found and 0 <= p + d < len(t) and x[p].upper() == t[p + d]:
                                a, e = max(0, p - far, -d), min(len(x), p + far + 1, len(t) - d)
                                if all(x[q].upper() == t[q + d] or (q, 'x') in open_[n] for q in range(a, e)):
                                    found.add((n, p))
            for n, p in unread:
                b.rule('masked.a_letter_has_a_source', (n, p) in found, f'{n} {p}: {text[n][p]}, it stands on no read and in no segment')
        for n in contigs:
            for m in re.finditer('[Nn]', text[n]):
                b.rule('masked.every_n_listed', m.start() in open_[n], f'{n} {m.start()}')
    else:
        for n in contigs:
            b.rule('masked.no_n_without_table', 'N' not in text[n].upper(), n)

    # ---- lower case and p2_edits.tsv
    lower = {n: [m.span() for m in re.finditer('[a-z]+', text[n])] for n in contigs}
    if there('p2_edits.tsv'):
        head, rows = table(at('p2_edits.tsv'))
        listed = defaultdict(set)                             # letters that a row speaks of
        for r in rows:
            n = r['record']
            if not b.rule('edits.names_a_contig', n in text and n not in isshort, f"{n} {r['feature']}"):
                continue
            s, e = int(r['start']), int(r['end'])
            listed[n].update(range(s, min(e, len(text[n]))))
            if r['operation'].startswith(('trim_', 'rename')):     # where the letters stood before the cut
                continue
            b.rule('edits.inside', 0 <= s <= e <= len(text[n]), f"{n} {r['feature']} {r['operation']} {s}-{e} of {len(text[n])}")
            if r['operation'].startswith('lowercase') or 'tip' in r['operation']:
                b.rule('edits.lower_case_there', text[n][s:e] and not re.search('[ACGT]', text[n][s:e]), f'{n} {s}-{e}')
        for n in contigs:
            for s, e in lower[n]:
                b.rule('edits.lower_case_listed', (listed[n] | small[n]).issuperset(range(s, e)), f'{n} {s}-{e}')

    # ---- ends.tsv
    endrows = tips = lowered = 0
    if there('ends.tsv'):
        head, rows = table(at('ends.tsv'))
        endrows = len(rows)
        got = Counter((r['record'], r['end']) for r in rows)
        for n in contigs:
            want = 1 if len(text[n]) >= 500 else 0
            b.rule('ends.two_rows_per_contig', got[(n, 'L')] == want and got[(n, 'R')] == want, n)
        for r in rows:
            n = r['record']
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

    # ---- replicons.tsv against the names
    reps = {}
    if there('replicons.tsv'):
        head, rows = table(at('replicons.tsv'))
        reps = {r['record']: r for r in rows}
        b.rule('replicons.one_row_per_contig', [r['record'] for r in rows] == [n for n in contigs if not n.endswith('_own')], f'{len(rows)} rows, {len(contigs)} contigs')
        for r in rows:
            n = r['record']
            if n not in text:
                b.rule('replicons.names_a_contig', False, n)
                continue
            tag = NAME.match(n)[4]
            b.rule('replicons.length', int(r['length']) == len(text[n]), n)
            b.rule('replicons.topology_in_name', (r['topology'] == 'circular') == ('_circular' in tag), n)
            plain = re.sub(r'^_cut\d+', '', tag).replace('_circular', '').replace('_spikein', '').strip('_')
            b.rule('replicons.class_in_name', r['class'].replace('_spikein', '') == plain, f"{n}: {r['class']}")
            b.rule('replicons.spikein_in_name', (r['spikein'] == '1') == ('_spikein' in tag), n)
    groups = sorted({int(m[1]) for n in sname for m in [re.search(r'_plas_(\d+)', n)] if m})
    b.rule('scaffolds.plasmid_groups_run_on', groups == list(range(1, len(groups) + 1)), groups)
    if scaffolds is not None:
        inside = set(groups)
        for n in contigs:
            m = re.search(r'_plas_(\d+)', n)
            b.rule('contigs.plasmid_group_of_a_scaffold', not m or int(m[1]) in inside, n)

    # ---- p2_self_qa.*
    if there('p2_self_qa.contigs.tsv'):
        head, rows = table(at('p2_self_qa.contigs.tsv'))
        b.rule('selfqa.all_contigs', [r['contig'] for r in rows] == [n for n in contigs if len(text[n]) >= 500], f'{len(rows)} rows')
        for r in rows:
            b.rule('selfqa.length', r['contig'] in text and int(r['len']) == len(text[r['contig']]), r['contig'])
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

    # ---- the numbers of report.json
    slen = [len(s) for s in (scaffolds.values() if scaffolds is not None else (text[n] for n in contigs))]
    clen = [len(text[n]) for n in contigs]
    J = {}
    if there('report.json'):
        J = json.load(open(at('report.json')))
        a = J['assembly']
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
            circles = sum(r['topology'] == 'circular' for r in reps.values())
            b.rule('json.circles', r3['written_circular'] == circles, f"{r3['written_circular']}, names {circles}")
            for x in r3.get('circles', []):
                b.rule('json.circle_is_a_contig', x['record'] in text, x['record'])
        if reps and 'spikein' in p2.get('f5', {}):
            b.rule('json.spikein', p2['f5']['spikein'] == sum('_spikein' in n for n in contigs), p2['f5']['spikein'])
        y = J.get('second_layer')
        if y:
            made = [x for x in table(at('p2_edits.tsv'))[1] if x['feature'] == 'SL'] if there('p2_edits.tsv') else []
            grown = [x for x in made if x['operation'].startswith('grown')]          # TESSERACT_LAYER_GROW: letters behind an open end
            if not parent:                                     # a join that a cut goes through has a row for each piece
                b.rule('json.second_layer_joins', y['joins'] == len(made) - len(grown), f"{y['joins']}, p2_edits.tsv {len(made) - len(grown)}")
                b.rule('json.second_layer_grown', y.get('grown_ends', 0) == len(grown) and y.get('grown_letters', 0) == sum(int(x['bases']) for x in grown),
                       f"{y.get('grown_ends', 0)} {y.get('grown_letters', 0)}, p2_edits.tsv {len(grown)}")
            for x in grown:
                b.rule('edits.grown_at_the_end', x['record'] in text and (int(x['start']) == 0 or int(x['end']) == len(text[x['record']])), f"{x['record']} {x['start']}-{x['end']}")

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
        b.rule('summary.scaffolds', (scaffolds is None) == (m is None) and (not m or int(m[1]) == len(slen)), m and m[0])
        m = re.search(r'cut at N +(\d+) of (\d+) contigs held an N and became (\d+) pieces.*?; (\d+) pieces? \((\d+) letters\)', s)
        if cut and not whole:
            b.rule('summary.cut_at_n', re.search(r'cut at N .*no contig held an N', s), '')
        elif cut:
            b.rule('summary.cut_at_n', m and [int(x) for x in m.groups()] == [len(set(whole)), len(numbers) - len(short), len(parent), len(left), sum(map(len, left))], m and m[0])
        m = re.search(r'circles +(\d+) replicons written circular', s)
        if m and reps:
            b.rule('summary.circles', int(m[1]) == sum('_circular' in n for n in contigs), m[0])
        m = re.search(r'second layer +(\d+) ', s)
        if m and J.get('second_layer'):
            b.rule('summary.second_layer', int(m[1]) == J['second_layer']['joins'], m[0])

    # ---- assembly.log
    if there('assembly.log'):
        log = open(at('assembly.log'), errors='replace').read()
        m = re.findall(r'\[base-certainty\] written_n=(\d+) table_rows=(\d+)', log)
        if m and there('base_certainty.tsv'):
            b.rule('log.written_n', int(m[-1][0]) == sum(text[n].count('N') for n in contigs) == masks, f'{m[-1][0]}, table {masks}')
        m = re.findall(r'\[short-pieces\] considered=\d+ written=(\d+) bases=(\d+)', log)
        if m:
            b.rule('log.short_pieces', int(m[-1][0]) == len(short) and int(m[-1][1]) == sum(len(text[n]) for n in short), m[-1])
        m = re.findall(r'\[agpgfa\] .*P_emitted=(\d+)', log)
        if m and segments:
            b.rule('log.paths', int(m[-1]) == len(paths), f'{m[-1]}, file {len(paths)}')

    # ---- decisions.tsv: the rows of the second layer name contigs and places
    for f in ('decisions.tsv', 'decisions.tsv.gz'):
        if there(f):
            n = 0
            with (gzip.open(at(f), 'rt') if f.endswith('gz') else open(at(f))) as h:
                head = h.readline().rstrip('\n').split('\t')
                kind, dec, split = head.index('kind'), head.index('decision'), head.index('per_source_split')
                for line in h:
                    r = line.rstrip('\n').split('\t')
                    if r[kind] != 'second_layer' or r[dec] != 'accept':
                        continue
                    n += 1
                    m = re.match(r'in=(\S+):(\d+)-(\d+)', r[split])
                    b.rule('ledger.names_a_contig', m and m[1] in text and int(m[2]) <= int(m[3]) <= len(text[m[1]]), r[split])
            if J.get('second_layer'):
                b.rule('ledger.second_layer_joins', n == J['second_layer']['joins'], f"{n} rows, report {J['second_layer']['joins']}")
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
    b.note = f'; {len(old)} contigs before, {len(new)} now, {given} letters at most given up at joined ends'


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
        b = check(run)
        if before:
            beside(run, before, b)
            for name in set(check(before).broken) & set(b.broken):      # not the layer's doing
                b.note += f'; broken before too: {name}'
                del b.broken[name]
        if not quiet:
            for k in sorted(b.broken):
                v = b.broken[k]
                print(f'  {k}: {len(v)}  ' + ' | '.join(v[:show]))
        print(f'{run}: {len(b.asked)} rules asked, {len(b.broken)} broken' + b.note + (': ' + ' '.join(sorted(b.broken)) if quiet and b.broken else ''))
        bad += bool(b.broken)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
