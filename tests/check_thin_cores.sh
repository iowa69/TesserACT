#!/usr/bin/env bash
# TESSERACT_THIN_CORES in the whole engine: a small genome with pairs of repeats, sequenced thinly.
#   2 (log only) writes the same contigs as 0; 1 cuts contigs that cross from one copy to the other, and no
#   contig that runs through one copy.
# usage: check_thin_cores.sh [BIN] [SEED] [ENV=VAL ...]
set -uo pipefail
while IFS= read -r v; do unset "$v"; done < <(compgen -e | grep '^TESSERACT_' || true)
BIN=${1:-./tesseract-asm}; SEED=${2:-3}; shift $(( $# > 2 ? 2 : $# ))
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
python3 - "$TMP" "$SEED" <<'PY'
import random, sys, os
d = sys.argv[1]; random.seed(int(sys.argv[2]))
rs = lambda n: "".join(random.choice("ACGT") for _ in range(n))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
reps = [rs(random.randint(120, 240)) for _ in range(24)]
order = list(range(24)) * 2; random.shuffle(order)
g, at = rs(3000), []
for r in order:
    at.append((r, len(g))); g += reps[r] + rs(3000)
with open(os.path.join(d, "words"), "w") as o:      # copy, repeat, unique word before, unique word behind, length
    for i, (r, p) in enumerate(at): print(i, r, g[p - 45:p - 5], g[p + len(reps[r]) + 5:p + len(reps[r]) + 45], len(reps[r]), file=o)
f1, f2 = open(os.path.join(d, "R1.fq"), "w"), open(os.path.join(d, "R2.fq"), "w")
err = lambda s: "".join(random.choice("ACGT") if random.random() < 0.004 else c for c in s)
for i in range(int(len(g) * 8 / 300)):
    n = max(160, int(random.gauss(380, 60))); p = random.randrange(len(g) - n); f = g[p:p + n]
    if random.random() < 0.5: f = rc(f)
    for o, s in ((f1, f[:150]), (f2, rc(f)[:150])): o.write(f"@r{i}\n{err(s)}\n+\n{'I' * 150}\n")
PY
for m in 0 1 2; do
    env "$@" TESSERACT_THIN_CORES=$m "$BIN" -1 "$TMP/R1.fq" -2 "$TMP/R2.fq" -o "$TMP/o$m" -t 2 > "$TMP/o$m.log" 2>&1 || { echo "  FAIL  mode $m does not run"; tail -5 "$TMP/o$m.log"; exit 1; }
done
python3 - "$TMP" <<'PY'
import sys
d = sys.argv[1]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def load(m):
    out = []
    for l in open(f"{d}/o{m}/contigs.fasta"):
        if l[0] == ">": out.append([])
        else: out[-1].append(l.strip().upper())
    return ["".join(x) for x in out]
W = [l.split() for l in open(d + "/words")]
def ways(seqs):
    right = crossed = 0
    for s in seqs:
        for t in (s, rc(s)):
            for i, r, a, _, n in W:
                p = t.find(a)
                if p < 0: continue
                for j, q, _, b, _ in W:
                    if q == r and abs(t.find(b, p) - (p + 50 + int(n))) <= 5 and t.find(b, p) >= 0:
                        right += i == j; crossed += i != j
    return right, crossed
base, act = ways(load(0)), ways(load(1))
print(f"  right ways through a repeat {base[0]} -> {act[0]}, crossed {base[1]} -> {act[1]}")
bad = 0
def check(ok, what):
    global bad
    print("  ok   " if ok else "  FAIL ", what); bad += not ok
check(open(d + "/o0/contigs.fasta").read() == open(d + "/o2/contigs.fasta").read(), "log only: the same contigs")
check("[thin-cores] mode=2" in open(d + "/o2.log").read() and "[thin-cores]" not in open(d + "/o0.log").read(), "the stretches are logged with 2 and not with 0")
check(base[1] > 0, "the genome has crossed contigs without the rule")
check(act[1] < base[1], "the rule cuts crossed contigs")
check(act[0] == base[0], "no right way is cut")
sys.exit(bad > 0)
PY
