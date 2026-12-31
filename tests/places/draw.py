#!/usr/bin/env python3
"""Drawn twins of the small cases: an invented genome of the same shape, and its reads. They are made when run.py asks, always the same, so the test
runs for everybody; the real samples stay where they are. Write one as real files, to look at: draw.py NAME DIR

A twin is one function here that returns (true sequence, or a list of them, molecules, library). `Library` draws molecules as a sequencer does: lengths around 230, reads of
136 letters, one letter in 300 misread; `thin` places keep only a share of the molecules over them."""
import gzip, os, random, sys

READ, MEAN, SPREAD, DEPTH, WRONG = 136, 231, 60, 30, 1 / 300


def turned(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


class Library:
    def __init__(self, seed): self.r = random.Random(seed)

    def dna(self, n): return ''.join(self.r.choice('ACGT') for _ in range(n))

    def side(self, n, twice):
        """n letters, in which every piece of `twice` stands somewhere: the rules learn what strays do from reads that run through short repeats"""
        s, room = self.dna(n), n // (len(twice) + 1)
        for i, x in enumerate(twice): s = s[:(i + 1) * room] + x + s[(i + 1) * room + len(x):]
        return s

    def molecules(self, genome, thin=(), depth=DEPTH, mean=MEAN):
        """thin: (from, to, share) in the genome, from 0; of the molecules over such a stretch that share is there"""
        out, kept = [], 0
        for _ in range(depth * len(genome) // (2 * READ)):
            n = max(READ, round(self.r.gauss(mean, SPREAD)))
            at = self.r.randrange(len(genome) - n)
            share = min([s for a, b, s in thin if at < b and at + n > a], default=1)
            if share < 1:
                kept += share
                if kept < 1: continue
                kept -= 1
            out.append(genome[at:at + n])
        return out

    def switched(self, genome, molecules, twice, share=0.06):
        """that share of the molecules that hold a whole piece of `twice` goes on behind another copy of it, as in a real sample: made while they were copied"""
        out = []
        for m in molecules:
            for x in twice:
                i = m.find(x)
                if i < 0 or self.r.random() >= share: continue
                there = self.places(genome, x)
                k = self.r.choice(there)
                m = (m[:i] + genome[k:k + len(m) - i])
                break
            out.append(m)
        return out

    @staticmethod
    def places(genome, x):
        out, k = [], genome.find(x)
        while k >= 0: out.append(k); k = genome.find(x, k + 1)
        return out

    def reads(self, molecules):
        for i in self.r.sample(range(len(molecules)), len(molecules)):
            m = molecules[i] if self.r.random() < 0.5 else turned(molecules[i])
            yield [''.join(self.r.choice('ACGT'.replace(c, '')) if self.r.random() < WRONG else c for c in s) for s in (m[:READ], turned(m)[:READ])]


def drawn_thin_tandem():
    """A R B1 R B2 R E: a gene of 87 letters three times, spacers of 29 and 31 letters at a third of the depth, and one molecule whose first read runs
    from B1 to B1, as if a second B1 followed."""
    L = Library(581)
    R, B1, B2 = L.dna(87), L.dna(29), L.dna(31)
    twice = [L.dna(L.r.randint(87, 105)) for _ in range(40)]
    A, E = L.side(80000, twice), L.side(80000, twice[::-1])
    genome = A + R + B1 + R + B2 + R + E
    a = len(A) + len(R)
    b = a + len(B1) + len(R)
    stray = (B1 + R + B1 + R + B2)[2:][:MEAN - 40]
    return genome, L.switched(genome, L.molecules(genome, [(a, a + len(B1), 0.35), (b, b + len(B2), 0.35)]), twice) + [stray], L


def drawn_true_loop():
    """A R B R B R E: the same spacer twice. Nobody may write it once."""
    L = Library(578)
    R, B = L.dna(87), L.dna(29)
    twice = [L.dna(L.r.randint(87, 105)) for _ in range(40)]
    genome = L.side(80000, twice) + R + B + R + B + R + L.side(80000, twice[::-1])
    return genome, L.switched(genome, L.molecules(genome), twice), L


def drawn_two_genomes(seed=591):
    """Two genomes of a mixture that differ by a letter every 60 to 220, at 11x and 6x, and twice in twelve only after 380 to 420, further than most
    molecules reach: there the depths alone say that both go on, and nobody knows whose the letter is."""
    L = Library(seed)
    one = L.dna(40000)
    two, at, n = list(one), 0, 0
    while True:
        n += 1
        at += L.r.randint(380, 420) if n % 12 < 2 else L.r.randint(60, 220)
        if at >= len(one): break
        two[at] = L.r.choice('ACGT'.replace(one[at], ''))
    two = ''.join(two)
    return [one, two], L.molecules(one, depth=11, mean=350) + L.molecules(two, depth=6, mean=350), L


def drawn_second_strain(seed=613):
    """An isolate at 40x and beside it a close relative at 7x. The two are the same but for a region every 9,000 to 15,000 letters, where the relative has
    six to nine stretches of its own, as after an exchange with a third strain: 250 to 420 letters, one in twelve another one, 130 to 240 apart. In a
    region the pairs tell the two apart, between two of them the depth alone: each of the two gets a contig with the thousands of letters they share."""
    L = Library(seed)
    one = L.dna(160000)
    two, at = list(one), 0
    while True:
        at += L.r.randint(9000, 15000)
        if at > len(one) - 9000: break
        for _ in range(L.r.randint(6, 9)):
            n = L.r.randint(250, 420)
            for i in range(at, at + n):
                if L.r.random() < 1 / 12: two[i] = L.r.choice('ACGT'.replace(one[i], ''))
            at += n + L.r.randint(130, 240)
    two = ''.join(two)
    return [one, two], L.molecules(one, depth=40, mean=350) + L.molecules(two, depth=7, mean=350), L


def write(name, out):
    genome, molecules, library = globals()[name]()
    genomes = genome if isinstance(genome, list) else [genome]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'ref.fa'), 'w') as f: f.writelines(f'>{name}{i or ""}\n{g}\n' for i, g in enumerate(genomes))
    with gzip.open(os.path.join(out, 'R1.fastq.gz'), 'wt', 6) as one, gzip.open(os.path.join(out, 'R2.fastq.gz'), 'wt', 6) as two:
        for i, pair in enumerate(library.reads(molecules)):
            for f, s, k in ((one, pair[0], 1), (two, pair[1], 2)): f.write(f'@p{i + 1}/{k}\n{s}\n+\n{"F" * len(s)}\n')


if __name__ == '__main__':
    if len(sys.argv) != 3 or not sys.argv[1].startswith('drawn_') or sys.argv[1] not in globals(): sys.exit(__doc__)
    write(sys.argv[1], sys.argv[2])
