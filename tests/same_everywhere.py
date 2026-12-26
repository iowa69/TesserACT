#!/usr/bin/env python3
"""Reads for the comparison between systems: the same bytes wherever this runs (whole numbers only).

usage: same_everywhere.py OUT_DIR     writes OUT_DIR/{deep,thin}_{1,2}.fq.gz

A made-up genome with what makes an assembler think: an element in six places, two long pairs of copies that differ in
a few letters, a stretch that stands twice in a row, stretches poor and rich in GC, and a small circle in more copies.
"""
import gzip
import os
import random
import sys

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


class Draw:
    """random.Random is the same everywhere for getrandbits; everything else is made from it here."""

    def __init__(self, seed):
        self.r = random.Random(seed)

    def below(self, n):
        bits = n.bit_length()
        while True:
            x = self.r.getrandbits(bits)
            if x < n:
                return x

    def text(self, n, gc=50):
        return ''.join('GC'[self.below(2)] if self.below(100) < gc else 'AT'[self.below(2)] for _ in range(n))

    def changed(self, text, places):
        text = list(text)
        for _ in range(places):
            i = self.below(len(text))
            text[i] = 'ACGT'['ACGT'.index(text[i]) ^ (1 + self.below(3))]
        return ''.join(text)


def turned(s):
    return s.translate(COMPLEMENT)[::-1]


def genome(d):
    element, far, near = d.text(1300), d.text(5200), d.text(2400, 56)
    row = d.text(420)
    parts = []
    for i in range(24):
        parts.append(d.text(9000 + d.below(5000), (50, 50, 34, 50, 64, 50)[i % 6]))
        if i % 4 == 1:
            parts.append(element if i % 8 == 1 else turned(d.changed(element, 2)))
        if i in (3, 14):
            parts.append(far if i == 3 else d.changed(far, 9))
        if i in (6, 19):
            parts.append(near if i == 6 else turned(d.changed(near, 5)))
        if i == 10:
            parts.append(row + d.changed(row, 3))
    return ''.join(parts), d.text(2100) + element + d.text(1700)


def simulate(d, sources, name):
    with open(name + '_1.fq.gz', 'wb') as f1, open(name + '_2.fq.gz', 'wb') as f2, \
         gzip.GzipFile('', 'wb', 1, f1, 0) as g1, gzip.GzipFile('', 'wb', 1, f2, 0) as g2:
        jobs = []
        for text, depth, circle in sources:
            around = text + text[:900] if circle else text
            jobs += [(around, len(text) if circle else 0)] * (len(text) * depth // 300)
        for i in range(len(jobs) - 1, 0, -1):
            j = d.below(i + 1)
            jobs[i], jobs[j] = jobs[j], jobs[i]
        for n, (text, circle) in enumerate(jobs):
            size = 200 + sum(d.below(81) for _ in range(5))                     # 200 ... 600, mean 400
            at = d.below(circle or len(text) - size + 1)
            piece = text[at:at + size]
            ends = [piece[:150], turned(piece)[:150]]
            if d.below(2):
                ends.reverse()
            for g, s in zip((g1, g2), ends):
                letters, quality = list(s), []
                for i in range(150):
                    q = 37 if d.below(100) < 92 - i // 6 else 12 + d.below(14)
                    if d.below(100000) < (40 if q == 37 else 2600):
                        letters[i] = 'ACGT'['ACGT'.index(letters[i]) ^ (1 + d.below(3))]
                    quality.append(chr(33 + q))
                g.write(('@r%d\n%s\n+\n%s\n' % (n, ''.join(letters), ''.join(quality))).encode())


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    d = Draw(20261226)
    chromosome, circle = genome(d)
    simulate(d, [(chromosome, 45, False), (circle, 130, True)], os.path.join(out, 'deep'))
    simulate(d, [(chromosome, 9, False), (circle, 30, True)], os.path.join(out, 'thin'))


main()
