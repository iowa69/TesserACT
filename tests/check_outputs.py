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

  contigs.*     contigs.fasta by itself              ends.*       ends.tsv
  scaffolds.*   scaffolds.fasta by itself            edits.*      p2_edits.tsv
  agp.*         scaffolds.agp rebuilds the scaffolds replicons.*  replicons.tsv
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
    b.rule('contigs.names_once', len(text) == len(names), [n for n, c in Counter(names).items() if c > 1][:3])
    contigs, short = [], []
    for i, (n, s) in enumerate(zip(names, seqs)):
        m = NAME.match(n)
        if not b.rule('contigs.name_form', m, n):
            continue
        b.rule('contigs.numbers_run_on', int(m[1]) == i + 1, f'{n} is record {i + 1}')
        b.rule('contigs.length_in_name', int(m[2]) == len(s), f'{n} holds {len(s)}')
        b.rule('contigs.letters', s and not re.search('[^ACGTNacgtn]', s), n)
        b.rule('contigs.no_n_at_an_end', s and s[0] not in 'Nn' and s[-1] not in 'Nn', n)
        (short if n.endswith('_short') else contigs).append(n)
        b.rule('contigs.short_pieces_last', n.endswith('_short') or not short, n)
    isshort = set(short)
    total = sum(len(text[n]) for n in contigs)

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
        b.rule('scaffolds.not_more_than_contigs', len(sname) <= len(contigs), f'{len(sname)} scaffolds, {len(contigs)} contigs')
        b.rule('scaffolds.agp_beside', there('scaffolds.agp'))

    # ---- scaffolds.agp: every scaffold from its rows
    gaps, gapletters = 0, 0
    if there('scaffolds.agp') and scaffolds is not None:
        rows = defaultdict(list)
        for line in open(at('scaffolds.agp')):
            if not line.startswith('#'):
                f = line.rstrip('\n').split('\t')
                rows[f[0]].append(f)
        b.rule('agp.all_scaffolds', list(rows) == sname, 'other scaffolds, or in another order')
        placed = Counter()
        for n, v in rows.items():
            s, end = scaffolds.get(n, ''), 0
            for i, f in enumerate(v):
                a, e = int(f[1]), int(f[2])
                b.rule('agp.no_hole', a == end + 1 and e >= a and int(f[3]) == i + 1, f'{n} row {i + 1}')
                end = e
                part = s[a - 1:e]
                if f[4] == 'N':
                    gaps += 1
                    gapletters += e - a + 1
                    b.rule('agp.gap_is_n', set(part) == {'N'} and int(f[5]) == len(part), f'{n} {a}-{e}')
                    continue
                if '_unlisted_' in f[5]:
                    b.rule('agp.text_of_a_contig', False, f'{n} {a}-{e}: {f[5]}')
                    continue
                if not b.rule('agp.names_a_contig', f[5] in text and f[5] not in isshort, f'{n} row {i + 1}: {f[5]}'):
                    continue
                x, y = int(f[6]), int(f[7])
                c = text[f[5]]
                piece = c[x - 1:y] if f[8] == '+' else rc(c[x - 1:y])
                b.rule('agp.rebuilds_the_text', x >= 1 and y <= len(c) and same(piece, part), f'{n} {a}-{e}: {f[5]} {x}-{y} {f[8]}')
                b.rule('agp.same_letters_open', piece.upper() == part.upper(), f'{n} {a}-{e}: N in one of the two files only')
                if x == 1 and y == len(c):
                    placed[f[5]] += 1
            b.rule('agp.to_the_end', end == len(s), f'{n}: {end} of {len(s)}')
            b.rule('agp.contig_at_both_ends', v[0][4] != 'N' and v[-1][4] != 'N', n)
        for n in contigs:
            b.rule('agp.every_contig_once', placed[n] == 1, f'{n} stands {placed[n]} times')
    elif scaffolds is None and there('scaffolds.agp'):
        b.rule('agp.scaffolds_beside', False, 'scaffolds.agp without scaffolds.fasta')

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
            b.rule('gfa.path_spells_the_contig', same(word, text[f[1]]), f[1])
        spelled = set(segments.values())
        for n in short:
            b.rule('gfa.short_piece_is_a_segment', text[n] in spelled or rc(text[n]) in spelled, n)

    # ---- base_certainty.tsv: every N of a contig has its row, every row its letter
    masks = 0
    if there('base_certainty.tsv'):
        head, rows = table(at('base_certainty.tsv'))
        open_ = defaultdict(set)
        for r in rows:
            n, p = r['contig'], int(r['position'])
            if not b.rule('masked.names_a_contig', n in text and n not in isshort, n):
                continue
            if not b.rule('masked.inside', p < len(text[n]), f'{n} {p}'):
                continue
            c = text[n][p]
            b.rule('masked.action', r['action'] in ('masked', 'doubtful', 'unseen'), r['action'])
            b.rule('masked.row_once', (p, 'x') not in open_[n], f'{n} {p}')
            open_[n].add((p, 'x'))
            if r['action'] == 'masked':
                open_[n].add(p)
                masks += 1
                b.rule('masked.is_n', c == 'N', f'{n} {p}: {c}')
            else:
                b.rule('masked.letter_stands', c.upper() == r['best_guess'], f"{n} {p}: {c}, table {r['best_guess']}")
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
                b.rule('edits.lower_case_listed', listed[n].issuperset(range(s, e)), f'{n} {s}-{e}')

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
        b.rule('replicons.one_row_per_contig', [r['record'] for r in rows] == contigs, f'{len(rows)} rows, {len(contigs)} contigs')
        for r in rows:
            n = r['record']
            if n not in text:
                b.rule('replicons.names_a_contig', False, n)
                continue
            tag = NAME.match(n)[4]
            b.rule('replicons.length', int(r['length']) == len(text[n]), n)
            b.rule('replicons.topology_in_name', (r['topology'] == 'circular') == ('_circular' in tag), n)
            plain = tag.replace('_circular', '').replace('_spikein', '').strip('_')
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
            b.rule('json.second_layer_joins', y['joins'] == len(made), f"{y['joins']}, p2_edits.tsv {len(made)}")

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
                if len(text[n]) >= 500:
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
    if len(old) == len(new):
        gone = [(n, s) for n, s in old if s not in {x for _, x in new}]
        b.rule('before.nothing_joined_nothing_changed', not gone, gone[:1] and gone[0][0])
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
