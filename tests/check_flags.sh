#!/usr/bin/env bash
# Every flag the help text and README advertise must exist, parse, and take
# effect. A flag that is documented but silently ignored is worse than one that
# is missing, because nothing fails.
set -uo pipefail
# Release defaults: an exported TESSERACT_* experiment environment must neither fail nor
# mask these checks.
while IFS= read -r v; do unset "$v"; done < <(compgen -e | grep '^TESSERACT_' || true)
BIN=${1:-./tesseract-asm}
MODELBIN=${2:-./tesseract-model}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0

ok()   { printf "  ok    %s\n" "$1"; pass=$((pass+1)); }
bad()  { printf "  FAIL  %s -- %s\n" "$1" "$2"; fail=$((fail+1)); }

# --- a tiny but real dataset ------------------------------------------------
python3 - "$TMP" <<'PY'
import random, sys, gzip, os
random.seed(7)
d = sys.argv[1]
g = "".join(random.choice("ACGT") for _ in range(60000))
rep = "".join(random.choice("ACGT") for _ in range(800))
g = g[:20000] + rep + g[20000:40000] + rep + g[40000:]
open(os.path.join(d, "ref.fa"), "w").write(">ref\n" + g + "\n")
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
r1, r2 = [], []
for i in range(12000):
    p = random.randint(0, len(g) - 400)
    frag = g[p:p + random.randint(280, 360)]
    r1.append(frag[:150]); r2.append(rc(frag[-150:]))
for name, rs in (("R1", r1), ("R2", r2)):
    with gzip.open(os.path.join(d, f"{name}.fq.gz"), "wt") as fh:
        for i, s in enumerate(rs):
            fh.write(f"@r{i}\n{s}\n+\n{'I'*len(s)}\n")
PY

R1="$TMP/R1.fq.gz"; R2="$TMP/R2.fq.gz"

run () {   # run OUTDIR extra-args...
  local out="$1"; shift
  "$BIN" -1 "$R1" -2 "$R2" -o "$out" -t 4 "$@" > "$out.log" 2>&1
}

# --- 1. flags parse and the run succeeds ------------------------------------
for spec in \
  "--mode fast" "--mode standard" "--mode careful" "--mode aggressive" \
  "--aggressive" "--no-correct" "--no-resolve" "--no-scaffold" "--no-polish" \
  "--min-contig 500" "-k 21,33" "-k 21,55,127" "-c 2" "--min-link 3" "--tie-ratio 1.3" \
  "--quiet" "--map-polish none"
do
  d="$TMP/f$(echo "$spec" | tr -d ' /,.-')"
  mkdir -p "$d"
  if run "$d" $spec && [ -s "$d/contigs.fasta" ]; then ok "$spec"; else bad "$spec" "run failed"; fi
done

# --- 1b. a flag that cannot act says so --------------------------------------
# The one-fragment bridge extends the dropout bridge and its two-fragment floor.
# SINGLE_GUARD is one of the alpha rules and gives the same warning in its own name, so it is off here.
for spec in "TESSERACT_DROPOUT_BRIDGE=0" "TESSERACT_DROPOUT_BRIDGE_MIN_READS=3" "TESSERACT_DROPOUT_BRIDGE_MIN_READS=2"; do
  d="$TMP/single${spec##*_}"; mkdir -p "$d"
  env TESSERACT_SINGLE_GUARD=0 TESSERACT_DROPOUT_SINGLE=1 "$spec" "$BIN" -1 "$R1" -2 "$R2" -o "$d" -t 4 > "$d.log" 2>&1
  cat "$d/assembly.log" >> "$d.log" 2>/dev/null
  n=$(grep -c 'TESSERACT_DROPOUT_SINGLE has no effect' "$d.log"); acts=$(grep -c 'dropout-single-cal' "$d.log")
  if [ "$spec" = "TESSERACT_DROPOUT_BRIDGE_MIN_READS=2" ]; then
    if [ "$n" -eq 0 ] && [ "$acts" -gt 0 ]; then ok "DROPOUT_SINGLE acts with $spec"; else bad "DROPOUT_SINGLE with $spec" "warnings=$n calibrations=$acts"; fi
  else
    if [ "$n" -gt 0 ] && [ "$acts" -eq 0 ]; then ok "DROPOUT_SINGLE warns with $spec"; else bad "DROPOUT_SINGLE with $spec" "warnings=$n calibrations=$acts"; fi
  fi
done

# --- 2. flags that must be rejected ----------------------------------------
for spec in "-k 4" "-k 200" "--mode nonsense" "--map-polish nonsense" "--nosuchflag" \
            "--tie-ratio 0" "--min-link -5" "-t 0" "--simplify-rounds 0" \
            "--polish-passes -1" "--qtrim-quality 99" "--tie-ratio abc"; do
  d="$TMP/r$(echo "$spec" | tr -d ' /,.-')"; mkdir -p "$d"
  if run "$d" $spec; then bad "reject $spec" "accepted an invalid value"; else ok "reject $spec"; fi
done

# --- 2b. malformed TESSERACT_* values must be rejected ----------------------
# 1.3.0 read these with atoi/atof and ran: 1e9 became 1 (the guard silently off), true
# became 0, -1 wrapped to SIZE_MAX, 4294967296 was undefined. Now: exit 2, flag named.
for e in "TESSERACT_MIN_FALLBACK_DEST=1e9" "TESSERACT_MIN_FALLBACK_DEST=abc" \
         "TESSERACT_MIN_FALLBACK_DEST=4294967296" "TESSERACT_MIN_FALLBACK_DEST=-1" \
         "TESSERACT_GAPCLOSE_VOTES=-1" "TESSERACT_JOIN_TRACE=true" "TESSERACT_RC_DOVETAIL=true" \
         "TESSERACT_ROUTE_DISTANCE=2" "TESSERACT_COMMON_PREFIX=inf" "TESSERACT_JOIN_TRACE=" \
         "TESSERACT_SPADES_BULGE_RATIO=2.5" "TESSERACT_PATH_BULGE=-0.1" "TESSERACT_SPADES_TIP_RCTC=abc" \
         "TESSERACT_SPADES_RR_SUPPORT_RATIO=1.5" "TESSERACT_EC_ALL_LINKS=yes" "TESSERACT_LEDGER=2" \
         "TESSERACT_EVALUATE=true" "TESSERACT_LINKAGE_VETO=2" "TESSERACT_ARM_CORE=yes" \
         "TESSERACT_SELFCAL=2" "TESSERACT_STRAND_BUBBLES=yes" "TESSERACT_STRAND_FLOOR=1.5" "TESSERACT_STRAND_CAP=abc" \
         "TESSERACT_EVAL_R10=2" "TESSERACT_EVAL_COMPLETE=yes" "TESSERACT_ONE_PLACE=3" "TESSERACT_ONE_PLACE=on" "TESSERACT_RING_PROOF=3" "TESSERACT_RING_PROOF=on" "TESSERACT_END_SOLVER=3" "TESSERACT_END_SOLVER=on" "TESSERACT_SECOND_LAYER=3" "TESSERACT_SECOND_LAYER=on" "TESSERACT_SHORT_PIECES=2" "TESSERACT_THIN_ORGANISM=2" "TESSERACT_LABEL_READS_ONLY=2" "TESSERACT_REPLICON_TRUE_DEPTH=on" \
         "TESSERACT_ROUTE_SOLVER=3" "TESSERACT_ROUTE_SOLVER=on" "TESSERACT_ROUTE_LADDER=3" "TESSERACT_MOSAIC=4" "TESSERACT_MOSAIC=on"; do
  d="$TMP/e$(printf '%s' "$e" | tr -c 'A-Za-z0-9' '_')"; mkdir -p "$d"
  env "$e" "$BIN" -1 "$R1" -2 "$R2" -o "$d" -t 4 > "$d.log" 2>&1; rc=$?
  if [ "$rc" -ne 2 ]; then bad "reject env $e" "exit $rc, expected 2"
  elif grep -q "^error: ${e%%=*}='" "$d.log"; then ok "reject env $e"
  else bad "reject env $e" "exit 2 without naming the flag"; fi
done
# The solver for contig ends, one of the alpha rules: unset is the same run as 1. 0 says nothing; 2 writes to the log alone and
# leaves every sequence, table and graph as 0 has it; 1 says what it wrote.
for v in none 0 2 1; do
  mkdir -p "$TMP/ends$v"
  if [ "$v" = none ]; then "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/ends$v" -t 4 > "$TMP/ends$v.log" 2>&1
  else TESSERACT_END_SOLVER=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/ends$v" -t 4 > "$TMP/ends$v.log" 2>&1; fi
done
if [ -s "$TMP/ends0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/ends0" "$TMP/ends2" \
   && ! grep -q "^\[end-solver\]" "$TMP/ends0.log" && grep -q "^\[end-solver\] mode=2 contigs=" "$TMP/ends2.log"; then
  ok "TESSERACT_END_SOLVER: 0 is silent, 2 only logs"
else bad "TESSERACT_END_SOLVER" "2 changed a file, or the log is not as it should be"; fi
if [ -s "$TMP/ends1/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/endsnone" "$TMP/ends1" \
   && grep -q "^\[end-solver\] mode=1 contigs=" "$TMP/endsnone.log" && grep -q "^\[end-solver\] written joins=" "$TMP/ends1.log"; then
  ok "TESSERACT_END_SOLVER: 1 acts, and is what a run without the switch does"
else bad "TESSERACT_END_SOLVER" "1 failed, did not say what it wrote, or differs from the default"; fi
# The second layer, alone among the late steps: 0 says nothing, 2 writes to the log alone, 1 leaves files that agree with each other.
for v in 0 2 1; do
  mkdir -p "$TMP/second$v"
  TESSERACT_MOSAIC=0 TESSERACT_RING_PROOF=0 TESSERACT_SECOND_LAYER=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/second$v" -t 4 > "$TMP/second$v.log" 2>&1
done
if [ -s "$TMP/second0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/second0" "$TMP/second2" \
   && ! grep -q "^\[second-layer\]" "$TMP/second0.log" && grep -q "^\[second-layer\] mode=2 " "$TMP/second2.log" && ! grep -q '"second_layer"' "$TMP/second0/report.json" "$TMP/second2/report.json"; then
  ok "TESSERACT_SECOND_LAYER: 0 is silent, 2 only logs"
else bad "TESSERACT_SECOND_LAYER" "2 changed a file, or the log is not as it should be"; fi
if [ -s "$TMP/second1/contigs.fasta" ] && grep -q "^\[second-layer\] mode=1 " "$TMP/second1.log" && grep -q '"second_layer"' "$TMP/second1/report.json" \
   && python3 "$(dirname "$0")/check_outputs.py" -q --before "$TMP/second0" "$TMP/second1"; then
  ok "TESSERACT_SECOND_LAYER: 1 acts, and its files agree"
else bad "TESSERACT_SECOND_LAYER" "1 failed, or its files do not agree"; fi
# Two texts that meet inside a contig, again alone: 0 says nothing; 2 writes to the log alone; 1 and 3 run; unset is the same run as 1.
for v in none 0 2 1 3; do
  mkdir -p "$TMP/mos$v"
  if [ "$v" = none ]; then TESSERACT_SECOND_LAYER=0 TESSERACT_RING_PROOF=0 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/mos$v" -t 4 > "$TMP/mos$v.log" 2>&1
  else TESSERACT_SECOND_LAYER=0 TESSERACT_RING_PROOF=0 TESSERACT_MOSAIC=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/mos$v" -t 4 > "$TMP/mos$v.log" 2>&1; fi
done
if [ -s "$TMP/mosnone/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/mosnone" "$TMP/mos1" && diff -rq -x 'report.*' "$TMP/mos0" "$TMP/mos2" \
   && grep -q "^\[mosaic\] mode=1 " "$TMP/mosnone.log" && ! grep -q "^\[mosaic\]" "$TMP/mos0.log" && grep -q "^\[mosaic\] mode=2 " "$TMP/mos2.log"; then
  ok "TESSERACT_MOSAIC: on by default, 0 is silent, 2 only logs"
else bad "TESSERACT_MOSAIC" "0 or 2 changed a file, or the log is not as it should be"; fi
if [ -s "$TMP/mos1/contigs.fasta" ] && [ -s "$TMP/mos3/contigs.fasta" ] && grep -q "^\[mosaic\] mode=1 " "$TMP/mos1.log" && grep -q "^\[mosaic\] mode=3 " "$TMP/mos3.log"; then
  ok "TESSERACT_MOSAIC: 1 and 3 run"
else bad "TESSERACT_MOSAIC" "1 or 3 failed or did not say what it did"; fi
# The late steps together: all on log change nothing; all acting leave files that agree. The program for finished runs reads every file it
# needs (written anew they are the same bytes) and does what the whole assembly does. Only the audit of new contig ends is not in a finished run.
for v in 2 1; do
  mkdir -p "$TMP/late$v"
  TESSERACT_MOSAIC=$v TESSERACT_SECOND_LAYER=$v TESSERACT_RING_PROOF=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/late$v" -t 4 > "$TMP/late$v.log" 2>&1
done
if [ -s "$TMP/late2/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/second0" "$TMP/late2"; then ok "late steps: all three on log change nothing"
else bad "late steps" "on log they changed a file"; fi
if [ -s "$TMP/late1/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/endsnone" "$TMP/late1" && python3 "$(dirname "$0")/check_outputs.py" -q --before "$TMP/second0" "$TMP/late1"; then ok "late steps: all three act, the files agree, and a run without switches does the same"
else bad "late steps" "all three on: failed, or the files do not agree"; fi
LATE="$(dirname "$BIN")/late-steps"
if [ -x "$LATE" ]; then
  if TESSERACT_MOSAIC=0 TESSERACT_SECOND_LAYER=0 TESSERACT_RING_PROOF=0 "$LATE" "$TMP/second0" "$R1" "$R2" "$TMP/late_same" 4 --rewrite > "$TMP/late_same.log" 2>&1 \
     && bash "$(dirname "$0")/same_records.sh" --bytes "$TMP/second0" "$TMP/late_same"; then ok "late-steps: reads a finished run without loss"
  else bad "late-steps" "the files written anew are not those of the run"; fi
  if "$LATE" "$TMP/second0" "$R1" "$R2" "$TMP/late_alone" 4 > "$TMP/late_alone.log" 2>&1 && bash "$(dirname "$0")/same_records.sh" "$TMP/late1" "$TMP/late_alone"; then
    ok "late-steps: a finished run gets the same files as the whole assembly"
  else bad "late-steps" "not the files of the whole assembly"; fi
else bad "late-steps" "not built (make late-steps)"; fi
# ...and a valid configuration (the K2 arm) is accepted and recorded with parsed values.
# 1.4.0: FIXES, PREFIX_MIN_BODY and DROPOUT_BRIDGE are on by default, so the K2 arm now also
# names their 1.3.0 values (RELEASE_PLAN 1.4.0 step 4d).
mkdir -p "$TMP/k2env"
if env TESSERACT_COMMON_PREFIX=0 TESSERACT_MIN_FALLBACK_DEST=1000000000 \
       TESSERACT_REQUIRE_SUPPORT_SINGLE=1 TESSERACT_EXCLUDE_SHARED_REPEAT_SUPPORT=1 \
       TESSERACT_FIXES=0 TESSERACT_PREFIX_MIN_BODY=0 TESSERACT_DROPOUT_BRIDGE=0 \
       "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/k2env" -t 4 --tie-ratio 2.0 > "$TMP/k2env.log" 2>&1 \
   && [ -s "$TMP/k2env/contigs.fasta" ] \
   && grep -qx "\[config\] TESSERACT_MIN_FALLBACK_DEST=1000000000" "$TMP/k2env.log" \
   && grep -qx "\[config\] TESSERACT_REQUIRE_SUPPORT_SINGLE=1 (on)" "$TMP/k2env.log"; then
  ok "valid env accepted and logged as [config]"
else
  bad "valid env" "run failed or [config] lines missing"
fi

# --- 3. flags must actually take effect ------------------------------------
mkdir -p "$TMP/base" "$TMP/minc"
run "$TMP/base"; run "$TMP/minc" --min-contig 100000
a=$(grep -c '^>' "$TMP/base/contigs.fasta" 2>/dev/null); a=${a:-0}
b=$(grep -c '^>' "$TMP/minc/contigs.fasta" 2>/dev/null); b=${b:-0}
[ "$b" -lt "$a" ] && ok "--min-contig changes output ($a -> $b)" || bad "--min-contig" "no effect ($a -> $b)"

[ -s "$TMP/base/assembly_graph.gfa" ] && ok "GFA written by default" || bad "GFA" "missing"
[ -s "$TMP/base/report.html" ] && ok "HTML report written" || bad "report.html" "missing"
[ -s "$TMP/base/report.json" ] && ok "JSON report written" || bad "report.json" "missing"

# Every reproducible output, not only contigs.fasta (presence and bytes).
differs() {
  local f d=""
  for f in contigs.fasta scaffolds.fasta scaffolds.agp assembly_graph.gfa; do
    if [ -e "$1/$f" ] || [ -e "$2/$f" ]; then cmp -s "$1/$f" "$2/$f" || d="$d $f"; fi
  done
  printf '%s' "$d"
}

# determinism
mkdir -p "$TMP/d1" "$TMP/d2"
run "$TMP/d1"; run "$TMP/d2"
dd=$(differs "$TMP/d1" "$TMP/d2")
[ -s "$TMP/d1/contigs.fasta" ] && [ -z "$dd" ] \
  && ok "deterministic across runs" || bad "determinism" "outputs differ:$dd"

# thread invariance
mkdir -p "$TMP/t1" "$TMP/t8"
"$BIN" -1 "$R1" -2 "$R2" -o "$TMP/t1" -t 1 >/dev/null 2>&1
"$BIN" -1 "$R1" -2 "$R2" -o "$TMP/t8" -t 8 >/dev/null 2>&1
td=$(differs "$TMP/t1" "$TMP/t8")
[ -s "$TMP/t1/contigs.fasta" ] && [ -z "$td" ] \
  && ok "thread-invariant" || bad "thread invariance" "outputs differ:$td"

# --- 3a. the solver for the knots of the graph (TESSERACT_ROUTE_SOLVER) --------
# One of the alpha rules, so unset is the same run as 1. 0 writes no line of it; 2 writes its answers and leaves every output
# as 0 has it; 1 gives the same outputs with 1, 4 and 24 threads.
for v in 0 2 1; do
  mkdir -p "$TMP/rs$v"
  env TESSERACT_ROUTE_SOLVER=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/rs$v" -t 4 > "$TMP/rs$v.log" 2>&1
  n=$(grep -c '^\[route-solver' "$TMP/rs$v.log")
  case $v in
    0) like=rs0; said=$([ "$n" -eq 0 ] && echo yes) ;;
    2) like=rs0; said=$(grep -q '^\[route-solver-result\] mode=2 k=[0-9]* exits=' "$TMP/rs$v.log" && echo yes) ;;
    1) like=base; said=$(grep -q '^\[route-solver-result\] mode=1 k=[0-9]* exits=' "$TMP/base.log" && [ "$n" -eq "$(grep -c '^\[route-solver' "$TMP/base.log")" ] && echo yes) ;;
  esac
  rd=$(differs "$TMP/$like" "$TMP/rs$v")
  [ -s "$TMP/rs$v/contigs.fasta" ] && [ -z "$rd" ] && [ "$said" = yes ] \
    && ok "TESSERACT_ROUTE_SOLVER=$v: outputs identical to $([ $like = base ] && echo unset || echo 0) ($n lines)" || bad "TESSERACT_ROUTE_SOLVER=$v" "outputs differ:$rd, $n lines"
done
for t in 1 4 24; do
  mkdir -p "$TMP/rs1t$t"
  env TESSERACT_ROUTE_SOLVER=1 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/rs1t$t" -t $t > "$TMP/rs1t$t.log" 2>&1
done
rd="$(differs "$TMP/rs1t1" "$TMP/rs1t4")$(differs "$TMP/rs1t1" "$TMP/rs1t24")"
[ -s "$TMP/rs1t1/contigs.fasta" ] && [ -z "$rd" ] && grep -q '^\[route-solver-result\] mode=1 k=[0-9]* exits=' "$TMP/rs1t24.log" \
  && ok "TESSERACT_ROUTE_SOLVER=1: 1, 4 and 24 threads give the same outputs" || bad "TESSERACT_ROUTE_SOLVER=1 threads" "outputs differ:$rd"

# TESSERACT_ROUTE_LADDER: three copies of 90 bases; one word of 99 bases across a border is in no read, all words of 77 and
# 87 are. The last graph has no road through the tandem any more, and two copies are written. Asked at the steps before,
# the solver keeps the road.
python3 - "$TMP" <<'PY'
import gzip, os, random, sys
random.seed(11)
d = sys.argv[1]
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
unit, rep = rnd(90), rnd(700)
g = rnd(20000) + unit * 3 + rnd(20000) + rep + rnd(20000) + rep + rnd(15000)
word = (unit * 3)[88:187]
open(os.path.join(d, "ladder.txt"), "w").write(g[19850:20420] + "\n")
a, b = [], []
while len(a) < 12000:
    n = min(600, max(200, int(random.gauss(400, 50))))
    p = random.randint(0, len(g) - n)
    x, y = g[p:p + 150], rc(g[p + n - 150:p + n])
    if any(w in s for w in (word, rc(word)) for s in (x, y)): continue
    if random.random() < 0.5: x, y = y, x
    a.append(x); b.append(y)
for name, reads in (("L1", a), ("L2", b)):
    with gzip.open(os.path.join(d, name + ".fq.gz"), "wt") as fh:
        for i, s in enumerate(reads): fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
PY
holds() {   # holds CONTIGS TEXTFILE -- the text or its reverse complement is in a contig
  python3 - "$1" "$2" <<'PY'
import sys
t = open(sys.argv[2]).read().strip()
r = t[::-1].translate(str.maketrans("ACGT", "TGCA"))
s = "".join(">" if l[0] == ">" else l.strip() for l in open(sys.argv[1]))
sys.exit(0 if t in s or r in s else 1)
PY
}
for v in "0 1" "1 0" "1 2" "1 1"; do
  set -- $v; o="$TMP/lad$1$2"; mkdir -p "$o"
  env TESSERACT_ROUTE_SOLVER=$1 TESSERACT_ROUTE_LADDER=$2 "$BIN" -1 "$TMP/L1.fq.gz" -2 "$TMP/L2.fq.gz" -o "$o" -t 4 > "$o.log" 2>&1
done
[ -s "$TMP/lad01/contigs.fasta" ] && [ -z "$(differs "$TMP/lad01" "$TMP/lad10")$(differs "$TMP/lad01" "$TMP/lad12")" ] && ! holds "$TMP/lad10/contigs.fasta" "$TMP/ladder.txt" \
  && ok "TESSERACT_ROUTE_LADDER: nothing alone, nothing with 2" || bad "TESSERACT_ROUTE_LADDER off or 2" "outputs differ, or the short tandem is not short"
holds "$TMP/lad11/contigs.fasta" "$TMP/ladder.txt" && grep -q '^\[route-solver-ladder\] k=99 roads=' "$TMP/lad11.log" \
  && ok "TESSERACT_ROUTE_LADDER=1: all three copies of the tandem are written" || bad "TESSERACT_ROUTE_LADDER=1" "three copies are not in the contigs"

# --- 3b. the v1.8 flags (src/v18_flags.h), all default off ------------------
# Unset, a run is the 1.7.0 path. (a) Set to their off values it must be the same run, byte for
# byte, and must write none of the new files. (b) The three report-only switches -- the decision
# ledger, the evaluation, the graph figure -- must leave every assembly output alone while
# writing their own. (c) A figure command that fails must not fail the run.
V18_SWITCHES="TESSERACT_SPADES_EC_ORDER TESSERACT_SPADES_TIP_TOPOLOGY TESSERACT_SPADES_TIP_REQUEUE
  TESSERACT_SPADES_SCHEDULE TESSERACT_SPADES_ISOLATED_FINAL TESSERACT_SPADES_CLEANUP TESSERACT_SPADES_UNITS
  TESSERACT_SPADES_EC_BOUND TESSERACT_SPADES_EARLY_GAPCLOSE TESSERACT_SPADES_BULGE_PATHS
  TESSERACT_SPADES_BULGE_PROJECT TESSERACT_EC_ALL_LINKS TESSERACT_SIMPLIFY_CONVERGE TESSERACT_LOCAL_WEAK_GUARD
  TESSERACT_BUBBLE_GUARDS
  TESSERACT_GC_FIT_CONVERGE TESSERACT_COLLAPSED_CORE TESSERACT_LONE_EVIDENCE TESSERACT_THREAD_SUPPORT
  TESSERACT_SCAF_RUNNERUP TESSERACT_GAPFILL_LOCAL_FLOOR TESSERACT_GAPFILL_PROVE_TRUNCATED TESSERACT_LOCAL_UNIQUE TESSERACT_DROPOUT_LOCAL
  TESSERACT_PAIR_BAR_LOCAL TESSERACT_SPADES_RR_AMBIGUOUS_ALL TESSERACT_SPADES_RR_REACH_ALL
  TESSERACT_SPADES_RR_TRIVIAL_SUFFIX TESSERACT_SPADES_RR_WEIGHT TESSERACT_SPADES_SCAF_MUST_OVERLAP
  TESSERACT_LEDGER TESSERACT_EVALUATE
  TESSERACT_WEAK_CORE_GUARD TESSERACT_ANCHOR_NONCORE TESSERACT_LOOP_DOMINANCE TESSERACT_CORE_LOOKTHROUGH
  TESSERACT_ARM_CORE TESSERACT_LINKAGE_VETO TESSERACT_ROUTE_LINKED TESSERACT_THREAD_REACH
  TESSERACT_DIRECT_REPEAT_GUARD TESSERACT_REPEAT_END_MARK
  TESSERACT_EVAL_LINK_ALL TESSERACT_EVAL_PARITY_UNKNOWN TESSERACT_EVAL_R10 TESSERACT_EVAL_ARMS
  TESSERACT_EVAL_COMPOSITE TESSERACT_EVAL_EVENTS TESSERACT_EVAL_GRAPH_NA TESSERACT_EVAL_GC_FIT_LONG TESSERACT_EVAL_COMPLETE"
V18_RATIOS="TESSERACT_SPADES_BULGE_RATIO TESSERACT_SPADES_TIP_RCTC TESSERACT_PATH_BULGE TESSERACT_SPADES_RR_SUPPORT_RATIO"
V18_FILES="decisions.tsv decisions.tsv.gz decisions.dm_cells.tsv dm_objects.tsv dm_objects.tsv.gz graph.svg evaluation.tsv evaluation.contigs.tsv evaluation.junctions.tsv evaluation.disputed.tsv evaluation.events.tsv evaluation.linkage.tsv"
v18off=()
for f in $V18_SWITCHES $V18_RATIOS; do v18off+=("$f=0"); done
newfiles() { local f n=""; for f in $V18_FILES; do [ -e "$1/$f" ] && n="$n $f"; done; printf '%s' "$n"; }

mkdir -p "$TMP/v18off"
env "${v18off[@]}" "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/v18off" -t 4 > "$TMP/v18off.log" 2>&1
vd=$(differs "$TMP/base" "$TMP/v18off")
[ -s "$TMP/v18off/contigs.fasta" ] && [ -z "$vd" ] \
  && ok "v1.8 flags set to off (${#v18off[@]}): outputs identical to unset" || bad "v1.8 flags off" "outputs differ:$vd"
nf="$(newfiles "$TMP/base")$(newfiles "$TMP/v18off")"
[ -z "$nf" ] && ! grep -q '"evaluation"' "$TMP/base/report.json" "$TMP/v18off/report.json" \
  && ! grep -q 'id="evaluation"' "$TMP/base/report.html" "$TMP/v18off/report.html" \
  && ok "v1.8 off: no ledger, evaluation or figure output" || bad "v1.8 off" "new output present:$nf"

# 1.9.2: report.html carries the assembly graph for the browser to draw (on by default, report-only).
mkdir -p "$TMP/noview"
env TESSERACT_GRAPH_VIEW=0 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/noview" -t 4 > "$TMP/noview.log" 2>&1
gd=$(differs "$TMP/base" "$TMP/noview")
[ -s "$TMP/noview/contigs.fasta" ] && [ -z "$gd" ] && ! grep -qE 'id="graph"|PlastrDraw|graph-data' "$TMP/noview/report.html" \
  && ok "TESSERACT_GRAPH_VIEW=0: no graph in the report, outputs identical" || bad "TESSERACT_GRAPH_VIEW=0" "outputs differ:$gd, or a graph in the report"
[ "$(grep -c 'id="graph-data"' "$TMP/base/report.html")" -eq 1 ] && grep -q 'PlastrDraw' "$TMP/base/report.html" \
  && [ "$(grep -o '<script' "$TMP/base/report.html" | wc -l)" -eq "$(grep -o '</script>' "$TMP/base/report.html" | wc -l)" ] \
  && ! grep -oE '(src|href)="https?:[^"]*"' "$TMP/base/report.html" | grep -q . \
  && ok "the report carries the graph and its drawing script, and asks for nothing from outside" || bad "graph in report.html" "missing, or an address outside the file"

printf '%s\n' '#!/bin/sh' \
  'printf '"'"'<svg xmlns="http://www.w3.org/2000/svg"><title>%s segments</title></svg>\n'"'"' "$(grep -c "^S" "$1")" > "$2"' \
  > "$TMP/draw.sh"
mkdir -p "$TMP/v18rep"
env TESSERACT_LEDGER=1 TESSERACT_EVALUATE=1 TESSERACT_GRAPH_FIGURE_CMD="sh '$TMP/draw.sh'" \
    "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/v18rep" -t 4 > "$TMP/v18rep.log" 2>&1; rc=$?
rd=$(differs "$TMP/base" "$TMP/v18rep")
[ "$rc" -eq 0 ] && [ -s "$TMP/v18rep/contigs.fasta" ] && [ -z "$rd" ] \
  && ok "ledger, evaluation and figure on: assembly outputs identical" \
  || bad "v1.8 report-only switches" "exit $rc, outputs differ:$rd"
cols=$(awk -F'\t' '{ print NF }' "$TMP/v18rep/decisions.tsv" 2>/dev/null | sort -u | tr '\n' ' ')
[ "$cols" = "27 " ] && head -1 "$TMP/v18rep/decisions.tsv" | grep -q '^seq	type	k	round	rule	node	' \
  && grep -q '^[0-9]*	note	.	.	TESSERACT_LEDGER	.*	1	\.$' "$TMP/v18rep/decisions.tsv" \
  && grep -q '^\[ledger\] rows=[0-9]* file=' "$TMP/v18rep.log" \
  && ok "TESSERACT_LEDGER=1 writes decisions.tsv (27 columns, header, flag notes)" \
  || bad "TESSERACT_LEDGER=1" "decisions.tsv missing or malformed (columns: $cols)"
# TESSERACT_DM=audit (needs the ledger): the matrix verdicts are written next to the 1.7 decisions and
# change nothing; TESSERACT_LEDGER_GZIP_BYTES compresses a large ledger and the object file. The
# dataset above is error-free (no graph decision to audit), so these use the same genome read with
# a 0.4% substitution error rate.
python3 - "$TMP" <<'PY'
import random, sys, gzip, os
random.seed(7)
d = sys.argv[1]
g = open(os.path.join(d, "ref.fa")).read().split("\n")[1]
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def err(s):
    s = list(s)
    for j in range(len(s)):
        if random.random() < 0.004: s[j] = random.choice("ACGT")
    return "".join(s)
r1, r2 = [], []
for i in range(12000):
    p = random.randint(0, len(g) - 400)
    frag = g[p:p + random.randint(280, 360)]
    r1.append(err(frag[:150])); r2.append(err(rc(frag[-150:])))
for name, rs in (("E1", r1), ("E2", r2)):
    with gzip.open(os.path.join(d, f"{name}.fq.gz"), "wt") as fh:
        for i, s in enumerate(rs):
            fh.write(f"@r{i}\n{s}\n+\n{'I'*len(s)}\n")
PY
E1="$TMP/E1.fq.gz"; E2="$TMP/E2.fq.gz"
mkdir -p "$TMP/ebase" "$TMP/dmaud" "$TMP/dmgz" "$TMP/dmnoled" "$TMP/dmact"
"$BIN" -1 "$E1" -2 "$E2" -o "$TMP/ebase" -t 4 > "$TMP/ebase.log" 2>&1
env TESSERACT_LEDGER=1 TESSERACT_DM=audit TESSERACT_DM_LEDGER=full TESSERACT_DM_OBJECTS=1 \
    "$BIN" -1 "$E1" -2 "$E2" -o "$TMP/dmaud" -t 4 > "$TMP/dmaud.log" 2>&1; rc=$?
ad=$(differs "$TMP/ebase" "$TMP/dmaud")
[ "$rc" -eq 0 ] && [ -s "$TMP/dmaud/contigs.fasta" ] && [ -z "$ad" ] \
  && ok "TESSERACT_DM=audit: assembly outputs identical" || bad "TESSERACT_DM=audit" "exit $rc, outputs differ:$ad"
dmn=$(awk -F'\t' '$5 ~ /^dm:/ { n++ } END { print n+0 }' "$TMP/dmaud/decisions.tsv" 2>/dev/null)
dmk=$(awk -F'\t' '$5 ~ /^dm:/ && $27 == "." { n++ } END { print n+0 }' "$TMP/dmaud/decisions.tsv" 2>/dev/null)
[ "$dmn" -gt 0 ] && [ "$dmk" -eq 0 ] && [ -s "$TMP/dmaud/decisions.dm_cells.tsv" ] && [ -s "$TMP/dmaud/dm_objects.tsv" ] \
  && grep -q '^\[dm\] audit cells=' "$TMP/dmaud.log" \
  && ok "TESSERACT_DM=audit: $dmn dm rows, each with an obj_key; cells and object files written" \
  || bad "TESSERACT_DM=audit rows" "dm rows=$dmn without key=$dmk, or a file is missing"
env TESSERACT_LEDGER=1 TESSERACT_DM=audit TESSERACT_DM_LEDGER=full TESSERACT_DM_OBJECTS=1 TESSERACT_LEDGER_GZIP_BYTES=10000 \
    "$BIN" -1 "$E1" -2 "$E2" -o "$TMP/dmgz" -t 4 > "$TMP/dmgz.log" 2>&1; rc=$?
gd=$(differs "$TMP/ebase" "$TMP/dmgz")
[ "$rc" -eq 0 ] && [ -z "$gd" ] && [ -s "$TMP/dmgz/decisions.tsv.gz" ] && [ ! -e "$TMP/dmgz/decisions.tsv" ] \
  && [ -s "$TMP/dmgz/dm_objects.tsv.gz" ] && [ ! -e "$TMP/dmgz/dm_objects.tsv" ] \
  && [ "$(gzip -dc "$TMP/dmgz/decisions.tsv.gz" | wc -l)" -eq "$(wc -l < "$TMP/dmaud/decisions.tsv")" ] \
  && grep -q '^\[ledger\] rows=[0-9]* file=.*decisions.tsv.gz gzip bytes=[0-9]* rules: ' "$TMP/dmgz.log" \
  && ok "TESSERACT_LEDGER_GZIP_BYTES: decisions.tsv.gz and dm_objects.tsv.gz, same rows, outputs identical, histogram in the close line" \
  || bad "TESSERACT_LEDGER_GZIP_BYTES" "exit $rc, outputs differ:$gd, or the compressed files are wrong"
env TESSERACT_DM=audit "$BIN" -1 "$E1" -2 "$E2" -o "$TMP/dmnoled" -t 4 > "$TMP/dmnoled.log" 2>&1; rc=$?
nd=$(differs "$TMP/ebase" "$TMP/dmnoled")
[ "$rc" -eq 0 ] && [ -z "$nd" ] && [ -z "$(newfiles "$TMP/dmnoled")" ] && [ ! -e "$TMP/dmnoled/decisions.dm_cells.tsv" ] \
  && grep -q 'TESSERACT_DM=audit needs TESSERACT_LEDGER=1' "$TMP/dmnoled.log" \
  && ok "TESSERACT_DM=audit without the ledger: says so, writes nothing, outputs identical" \
  || bad "TESSERACT_DM=audit without the ledger" "exit $rc, outputs differ:$nd, or files written"
env TESSERACT_LEDGER=1 TESSERACT_DM=act "$BIN" -1 "$E1" -2 "$E2" -o "$TMP/dmact" -t 4 > "$TMP/dmact.log" 2>&1; rc=$?
cd2=$(differs "$TMP/ebase" "$TMP/dmact")
[ "$rc" -eq 0 ] && [ -z "$cd2" ] && grep -q 'running as audit' "$TMP/dmact.log" \
  && ok "TESSERACT_DM=act: reported and run as audit, outputs identical" \
  || bad "TESSERACT_DM=act" "exit $rc, outputs differ:$cd2"
grep -q '"evaluation": {' "$TMP/v18rep/report.json" \
  && grep -q 'id="evaluation"' "$TMP/v18rep/report.html" \
  && ok "TESSERACT_EVALUATE=1 reaches report.json and report.html" || bad "TESSERACT_EVALUATE=1" "no evaluation in the reports"
[ -s "$TMP/v18rep/graph.svg" ] && grep -q 'id="graph"' "$TMP/v18rep/report.html" \
  && grep -q "<title>$(grep -c '^S' "$TMP/v18rep/assembly_graph.gfa") segments</title>" "$TMP/v18rep/report.html" \
  && ok "TESSERACT_GRAPH_FIGURE_CMD draws this run's GFA into report.html and graph.svg" \
  || bad "TESSERACT_GRAPH_FIGURE_CMD" "figure missing from report.html or graph.svg"

mkdir -p "$TMP/v18nofig"
env TESSERACT_GRAPH_FIGURE_CMD="/nonexistent/plastr draw" \
    "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/v18nofig" -t 4 > "$TMP/v18nofig.log" 2>&1; rc=$?
fd=$(differs "$TMP/base" "$TMP/v18nofig")
[ "$rc" -eq 0 ] && [ -z "$fd" ] && [ ! -e "$TMP/v18nofig/graph.svg" ] \
  && grep -q 'The assembly graph was not drawn' "$TMP/v18nofig/report.html" \
  && ok "a figure command that cannot run is one line in the report, not a failed run" \
  || bad "failing figure command" "exit $rc, outputs differ:$fd"

# The runner's options for them: --ledger, --evaluate auto|on|off, --graph-figure auto|on|off.
RUNNER="$(cd "$(dirname "$0")/.." && pwd)/tesseract"
ABSBIN="$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")"
if [ -f "$RUNNER" ]; then
  for spec in "--evaluate maybe" "--graph-figure sometimes"; do
    TESSERACT_ASM="$ABSBIN" bash "$RUNNER" -1 "$R1" -2 "$R2" -o "$TMP/rbad" -t 4 $spec > "$TMP/rbad.log" 2>&1; rc=$?
    [ "$rc" -eq 2 ] && grep -q "needs auto, on or off" "$TMP/rbad.log" && [ ! -e "$TMP/rbad/contigs.fasta" ] \
      && ok "tesseract rejects $spec" || bad "tesseract $spec" "exit $rc, expected 2 with a message"
  done
  TESSERACT_ASM="$ABSBIN" bash "$RUNNER" -1 "$R1" -2 "$R2" -o "$TMP/roff" -t 4 --gc-robust off \
      --evaluate off --graph-figure off > "$TMP/roff.log" 2>&1; rc1=$?
  TESSERACT_ASM="$ABSBIN" TESSERACT_GRAPH_FIGURE_CMD="sh '$TMP/draw.sh'" bash "$RUNNER" -1 "$R1" -2 "$R2" \
      -o "$TMP/ron" -t 4 --gc-robust off --ledger --evaluate on > "$TMP/ron.log" 2>&1; rc2=$?
  xd=$(differs "$TMP/roff" "$TMP/ron")
  [ "$rc1" -eq 0 ] && [ "$rc2" -eq 0 ] && [ -s "$TMP/ron/contigs.fasta" ] && [ -z "$xd" ] \
    && ok "tesseract --ledger --evaluate on (+ figure): assembly outputs identical to all three off" \
    || bad "tesseract report options" "exit $rc1/$rc2, outputs differ:$xd"
  [ -z "$(newfiles "$TMP/roff")" ] && ! grep -qE '^ +(OK|WARN|FAIL) +(evaluation|graph figure|ledger) ' "$TMP/roff/SUMMARY.txt" \
    && ok "tesseract with the three off: no new file, no new summary line" \
    || bad "tesseract --evaluate off --graph-figure off" "new output:$(newfiles "$TMP/roff")"
  [ -s "$TMP/ron/decisions.tsv" ] && [ -s "$TMP/ron/graph.svg" ] \
    && grep -qE '^ +OK +ledger ' "$TMP/ron/SUMMARY.txt" && grep -qE '^ +OK +graph figure ' "$TMP/ron/SUMMARY.txt" \
    && grep -qE '^ +(OK|WARN) +evaluation ' "$TMP/ron/SUMMARY.txt" \
    && ok "tesseract --ledger --evaluate on: decisions.tsv, graph.svg and their summary lines" \
    || bad "tesseract --ledger --evaluate on" "missing output or summary line"
  # auto (the default of both): with a mapper on the PATH the runner asks for the evaluation by
  # itself, and the browser draws the graph; plastr and node are used only by --graph-figure on. Stand-ins, so the check does not depend on what is
  # installed: this plastr accepts exactly `draw --help` and `draw GRAPH.gfa -o OUT.svg`.
  mkdir -p "$TMP/fakebin"
  printf '%s\n' '#!/bin/sh' '[ "$1" = draw ] || exit 2' '[ "$2" = --help ] && exit 0' \
    '[ $# -ge 4 ] && [ "$3" = -o ] || { echo "usage: plastr draw GRAPH.gfa -o OUT.svg" >&2; exit 2; }' \
    'for a in "$@"; do case "$a" in --highlight=*) [ -s "${a#--highlight=}" ] || exit 5;; esac; done' \
    'printf '"'"'<svg xmlns="http://www.w3.org/2000/svg"><title>plastr %s segments</title></svg>\n'"'"' "$(grep -c "^S" "$2")" > "$4"' \
    > "$TMP/fakebin/plastr"
  printf '%s\n' '#!/bin/sh' 'echo v20.0.0' > "$TMP/fakebin/node"   # nothing here may need it
  printf '%s\n' '#!/bin/sh' 'exit 0' > "$TMP/fakebin/minimap2"
  chmod +x "$TMP/fakebin/plastr" "$TMP/fakebin/node" "$TMP/fakebin/minimap2"
  PATH="$TMP/fakebin:$PATH" TESSERACT_ASM="$ABSBIN" bash "$RUNNER" -1 "$R1" -2 "$R2" -o "$TMP/rauto" -t 4 \
      --gc-robust off > "$TMP/rauto.log" 2>&1; rc=$?
  ad=$(differs "$TMP/roff" "$TMP/rauto")
  [ "$rc" -eq 0 ] && [ -z "$ad" ] && [ ! -e "$TMP/rauto/decisions.tsv" ] && [ ! -e "$TMP/rauto/graph.svg" ] \
    && grep -q 'id="graph-data"' "$TMP/rauto/report.html" && grep -qE '^ +OK +graph picture ' "$TMP/rauto/SUMMARY.txt" \
    && ! grep -q 'id="graph-data"' "$TMP/roff/report.html" && ! grep -q 'graph picture' "$TMP/roff/SUMMARY.txt" \
    && ok "tesseract, auto: the graph is in report.html, no graph.svg, outputs identical; off: no graph in the report" \
    || bad "tesseract --graph-figure auto" "exit $rc, outputs differ:$ad, or the graph is missing from (or left in) a report"
  PATH="$TMP/fakebin:$PATH" TESSERACT_ASM="$ABSBIN" bash "$RUNNER" -1 "$R1" -2 "$R2" -o "$TMP/rfig" -t 4 \
      --gc-robust off --evaluate off --graph-figure on > "$TMP/rfig.log" 2>&1; rc=$?
  ad=$(differs "$TMP/roff" "$TMP/rfig")
  [ "$rc" -eq 0 ] && [ -z "$ad" ] && grep -q 'id="graph-data"' "$TMP/rfig/report.html" \
    && grep -q "<title>plastr $(grep -c '^S' "$TMP/rfig/assembly_graph.gfa") segments</title>" "$TMP/rfig/graph.svg" \
    && grep -qE '^ +OK +graph figure ' "$TMP/rfig/SUMMARY.txt" \
    && ok "tesseract --graph-figure on, plastr and node on the PATH: also graph.svg, by 'plastr draw GFA -o SVG', outputs identical" \
    || bad "tesseract --graph-figure on" "exit $rc, outputs differ:$ad, or no figure"
  grep -q "^\[config\] TESSERACT_EVAL_MAPPER=$TMP/fakebin/minimap2\$" "$TMP/rauto/assembly.log" \
    && grep -q '"evaluation": {' "$TMP/rauto/report.json" \
    && grep -qE '^ +(OK|WARN) +evaluation ' "$TMP/rauto/SUMMARY.txt" \
    && ok "tesseract, auto with a mapper on the PATH: evaluation asked for, mapper path passed" \
    || bad "tesseract --evaluate auto" "no evaluation, or the mapper path was not passed"
  # the runner's GC retry reads only the resolver's [gc-repeat] line, never the evaluation's
  printf '%s\n' '[evaluate] enabled=1 eval_gc_bias=2.17 x=1' 'gc_bias=9.9 stray' > "$TMP/gclog.txt"
  gcfn=$(grep '^gcbias_of()' "$RUNNER")
  [ -n "$gcfn" ] && [ -z "$(bash -c "$gcfn"'; gcbias_of "$1"' _ "$TMP/gclog.txt")" ] \
    && [ "$(printf '%s\n' '[gc-repeat] enabled=1 gc_bias=1.23 gc_p50=1' >> "$TMP/gclog.txt"; bash -c "$gcfn"'; gcbias_of "$1"' _ "$TMP/gclog.txt")" = 1.23 ] \
    && ok "runner GC retry reads gc_bias only from [gc-repeat]" || bad "runner gcbias_of" "reads a non-resolver gc_bias"
  bash "$RUNNER" --help | grep -q -- '--evaluate MODE' && bash "$RUNNER" --help | grep -q -- '--graph-figure MODE' \
    && bash "$RUNNER" --help | grep -q -- '--ledger ' \
    && ok "tesseract --help lists the three options" || bad "tesseract --help" "an option is missing"
fi

# --- 4. the model path ------------------------------------------------------
if [ -x "$MODELBIN" ]; then
  mkdir -p "$TMP/mdl"
  cp "$TMP/ref.fa" "$TMP/mdl/A_chr.fasta"
  python3 - "$TMP" <<'PY'
import random, sys, os
random.seed(11)
d = sys.argv[1]
g = open(os.path.join(d, "ref.fa")).read().split("\n", 1)[1].replace("\n", "")
for n in "BCDEFGHIJ":
    s = list(g)
    for _ in range(len(g) // 200):        # a few percent divergence
        i = random.randrange(len(s)); s[i] = random.choice("ACGT")
    open(os.path.join(d, "mdl", f"{n}_chr.fasta"), "w").write(f">{n}\n" + "".join(s) + "\n")
PY
  if "$MODELBIN" --organism test --out "$TMP/test.tsm" --min-support 2 "$TMP"/mdl/*.fasta \
       > "$TMP/model.log" 2>&1 && [ -s "$TMP/test.tsm" ]; then
    ok "tesseract-model builds a model"
  else
    bad "tesseract-model" "did not produce a model"
  fi
  if grep -q "excluded" "$TMP/model.log"; then ok "model reports exclusions"; else bad "model exclusions" "not reported"; fi

  "$MODELBIN" --organism test --out "$TMP/excl.tsm" --exclude A --min-support 2 \
      "$TMP"/mdl/*.fasta > "$TMP/excl.log" 2>&1
  grep -q "1 accessions excluded" "$TMP/excl.log" \
    && ok "--exclude is honoured and recorded" || bad "--exclude" "not recorded"

  # --model is an author-only option since 1.3.0 (eb1933e): without TESSERACT_MODEL_AUTHOR it
  # is refused at the argument. The checks below exercise the author path, so they set it --
  # they used to pass only in a shell that happened to export it, and failed everywhere else.
  mkdir -p "$TMP/noauthor"
  if run "$TMP/noauthor" --organism test --model "$TMP/test.tsm"; then
    bad "--model without TESSERACT_MODEL_AUTHOR" "accepted"
  elif grep -q "is not a supported option" "$TMP/noauthor.log"; then
    ok "--model is refused without TESSERACT_MODEL_AUTHOR"
  else
    bad "--model without TESSERACT_MODEL_AUTHOR" "failed without the documented message"
  fi
  export TESSERACT_MODEL_AUTHOR=1

  mkdir -p "$TMP/withmodel"
  if run "$TMP/withmodel" --organism test --model "$TMP/test.tsm" \
     && grep -q "model joining" "$TMP/withmodel.log"; then
    ok "--model runs the model stage"
  else
    bad "--model" "stage did not run"
  fi

  # A model the user named and TesserACT cannot read is fatal rather than a
  # warning: an assembly built without the model differs from one built with it
  # in exactly the junctions the model exists to settle, so carrying on would
  # return a different result under the same command line.
  mkdir -p "$TMP/badmodel"
  if run "$TMP/badmodel" --model "$TMP/does-not-exist.tsm"; then
    bad "missing model" "should have failed, not assembled without the model"
  elif grep -qiE "cannot open (--model file|model file)" "$TMP/badmodel.log"; then
    ok "an unreadable --model is a fatal error"
  else
    bad "missing model" "failed without saying the model could not be read"
  fi

  # IS panel
  head -2 "$TMP/ref.fa" > "$TMP/is.fna"
  mkdir -p "$TMP/withis"
  if run "$TMP/withis" --organism test --model "$TMP/test.tsm" --is-panel "$TMP/is.fna" \
     && grep -q "insertion-sequence panel" "$TMP/withis.log"; then
    ok "--is-panel loads"
  else
    bad "--is-panel" "not loaded"
  fi
fi

printf "\n%d passed, %d failed\n" "$pass" "$fail"
[ "$fail" -eq 0 ]
