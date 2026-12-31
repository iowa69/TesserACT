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

# A Mac has bash 3.2 and no GNU tools: no ${x^}, no sed -i, no grep -P, no {n} above 255, \t only as $'\t', and its wc writes blanks before the number.
count () { wc "$1" | tr -d ' '; }       # count -l or count -c, of standard input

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

# --- 0. every table of rules can be put in force: a start without input is enough, and comes before the runs ---------------
for m in conservative bold; do for o in "" --meta; do
  "$BIN" -1 "$TMP/none_1.fq" -2 "$TMP/none_2.fq" -o "$TMP/none" --mode $m $o > "$TMP/none.log" 2>&1; e=$?
  if [ $e -eq 1 ] && grep -q "input file not found" "$TMP/none.log" && grep -qE "^\[mode\] name=$m rules=([1-9][0-9]*) in_force=\1\$" "$TMP/none.log"; then ok "--mode $m $o starts, with all its rules"
  else bad "--mode $m $o" "exit $e: $(grep -E 'error|^\[mode\]' "$TMP/none.log" | head -2 | tr '\n' ' ')"; fi
done; done

# --- 1. flags parse and the run succeeds ------------------------------------
for spec in \
  "--mode fast" "--mode standard" "--mode careful" "--mode aggressive" "--mode conservative" "--mode normal" "--mode bold" \
  "--aggressive" "--no-correct" "--no-resolve" "--no-scaffold" "--no-polish" \
  "--min-contig 500" "-k 21,33" "-k 21,55,127" "-c 2" "--min-link 3" "--tie-ratio 1.3" \
  "--quiet" "--map-polish none"
do
  d="$TMP/f$(echo "$spec" | tr -d ' /,.-')"
  mkdir -p "$d"
  if run "$d" $spec && [ -s "$d/contigs.fasta" ]; then ok "$spec"; else bad "$spec" "run failed"; fi
done

# --mode normal is a run without --mode, file by file; the others say who they are and how many rules they have
mkdir -p "$TMP/nomode"; run "$TMP/nomode"
for m in normal standard; do
  if diff -rq -x 'report.*' "$TMP/nomode" "$TMP/fmode$m" > /dev/null && ! grep -q '^\[mode\]' "$TMP/fmode$m.log"; then ok "--mode $m is a run without --mode"
  else bad "--mode $m" "another result than without --mode: $(diff -rq -x 'report.*' "$TMP/nomode" "$TMP/fmode$m" | head -3)"; fi
done
# --save-points, --one-save-point, --continue-from, --continue-at: the run that goes on is the run in one piece (all else: check_save_points.py)
if run "$TMP/saved" --save-points all --one-save-point && [ "$(ls "$TMP/saved" | grep -c '^save_point\.')" = 1 ] && at=$(ls "$TMP/saved" | sed -n 's/^save_point\.//p') &&
   run "$TMP/on" --continue-from "$TMP/saved" --continue-at "$at" && grep -q "^\[continue\] from save point $at " "$TMP/on.log" && ! grep -q '^\[1/7\]' "$TMP/on.log" &&
   diff -rq -x 'report.*' "$TMP/nomode" "$TMP/on" > /dev/null; then ok "--save-points, --continue-from: goes on, and is the run in one piece"
else bad "--save-points, --continue-from" "$(tail -n 1 "$TMP/on.log" 2>/dev/null) $(diff -rq "$TMP/nomode" "$TMP/on" 2>&1 | head -3)"; fi
for m in conservative bold; do
  M=$(printf '%s' "$m" | cut -c1 | tr a-z A-Z)${m#?}         # kConservative, kBold
  n=$(sed -n "/k$M\\[\\]/,/^};/p" "$(dirname "$0")/../src/isolate/isolate_rules.cpp" | grep -c '{"TESSERACT_')
  if grep -q "^\[mode\] name=$m rules=$n in_force=$n\$" "$TMP/fmode$m.log" && grep -q "\"mode\": *\"$m\"" "$TMP/fmode$m/report.json"; then ok "--mode $m: log and report name it, with its $n rules"
  else bad "--mode $m" "$(grep '^\[mode\]' "$TMP/fmode$m.log") against $n rows of its table; report.json: $(grep -m1 '"mode"' "$TMP/fmode$m/report.json")"; fi
  if [ "$n" -gt 0 ] || diff -rq -x 'report.*' "$TMP/nomode" "$TMP/fmode$m" > /dev/null; then ok "--mode $m: nothing changes without a rule"
  else bad "--mode $m" "it has no rule, and yet another result"; fi
done
mkdir -p "$TMP/moderel"
if ! TESSERACT_RULES=release run "$TMP/moderel" --mode bold && grep -q "needs the rules" "$TMP/moderel.log"; then ok "--mode bold does not go with TESSERACT_RULES=release"
else bad "--mode bold with TESSERACT_RULES=release" "accepted"; fi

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
            "--save-points nonsense" "--one-save-point" "--continue-at polished" "--continue-from $TMP/none" \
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
         "TESSERACT_EVAL_R10=2" "TESSERACT_EVAL_COMPLETE=yes" "TESSERACT_CUT_FILLS=2" "TESSERACT_CUT_FILLS=on" "TESSERACT_LONE_PIECES=2" "TESSERACT_LONE_PIECES=on" "TESSERACT_ONE_PLACE=3" "TESSERACT_ONE_PLACE=on" "TESSERACT_RING_PROOF=3" "TESSERACT_RING_PROOF=on" "TESSERACT_END_SOLVER=3" "TESSERACT_END_SOLVER=on" "TESSERACT_SECOND_LAYER=3" "TESSERACT_SECOND_LAYER=on" "TESSERACT_LAST_LINKS=3" "TESSERACT_LAST_LINKS=on" "TESSERACT_SHORT_PIECES=2" "TESSERACT_THIN_ORGANISM=2" "TESSERACT_LABEL_READS_ONLY=2" "TESSERACT_REPLICON_TRUE_DEPTH=on" \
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
# Letters where reads contradict each other: 0 is the default; 1 says what it did, and its files agree.
for v in none 0 1; do
  mkdir -p "$TMP/better$v"
  if [ "$v" = none ]; then TESSERACT_THIN_LETTERS=1 TESSERACT_THIN_PLACES=1 TESSERACT_SMALL_LETTERS=1 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/better$v" -t 4 > "$TMP/better$v.log" 2>&1
  else TESSERACT_THIN_LETTERS=1 TESSERACT_THIN_PLACES=1 TESSERACT_SMALL_LETTERS=1 TESSERACT_BEST_LETTER=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/better$v" -t 4 > "$TMP/better$v.log" 2>&1; fi
done
if [ -s "$TMP/betternone/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/betternone" "$TMP/better0" && ! grep -q "^\[best-letter\]" "$TMP/better0.log" \
   && grep -q "^\[best-letter\] pass=1 " "$TMP/better1.log" && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/better1"; then
  ok "TESSERACT_BEST_LETTER: off by default and silent, on the files agree"
else bad "TESSERACT_BEST_LETTER" "0 is not the default, or 1 failed or left files that do not agree"; fi
# What a written letter is worth, learned by depth: 0 is the default and silent; 1 says what it learned, and its files agree.
for v in 0 1; do
  mkdir -p "$TMP/trust$v"
  TESSERACT_THIN_LETTERS=1 TESSERACT_THIN_PLACES=1 TESSERACT_SMALL_LETTERS=1 TESSERACT_BEST_LETTER=1 TESSERACT_LETTER_TRUST=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/trust$v" -t 4 > "$TMP/trust$v.log" 2>&1
done
if [ -s "$TMP/trust0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/better1" "$TMP/trust0" && ! grep -q "^\[letter-trust\]" "$TMP/trust0.log" \
   && grep -q "^\[letter-trust\] " "$TMP/trust1.log" && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/trust1"; then
  ok "TESSERACT_LETTER_TRUST: off by default and silent, on the files agree"
else bad "TESSERACT_LETTER_TRUST" "0 is not the default, or 1 failed or left files that do not agree"; fi
# Who reads the letters of single reads at the ends: nothing changes where letters are not made small; with small ones 0 is the default, and the files of 1 and 2 agree.
for v in none 0 1 2; do
  mkdir -p "$TMP/endletters_$v" "$TMP/endletters_N$v"
  n=(TESSERACT_THIN_LETTERS=1 TESSERACT_THIN_PLACES=1 TESSERACT_END_SOLVER=1 TESSERACT_EVIDENCE=1); [ $v = none ] || n+=(TESSERACT_ENDS_LETTERS=$v)
  env "${n[@]}" "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/endletters_N$v" -t 4 > "$TMP/endletters_N$v.log" 2>&1
  env "${n[@]}" TESSERACT_SMALL_LETTERS=2 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/endletters_$v" -t 4 > "$TMP/endletters_$v.log" 2>&1
done
if [ -s "$TMP/endletters_Nnone/contigs.fasta" ] && [ -s "$TMP/endletters_none/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/endletters_Nnone" "$TMP/endletters_N1" && diff -rq -x 'report.*' "$TMP/endletters_Nnone" "$TMP/endletters_N2" \
   && diff -rq -x 'report.*' "$TMP/endletters_none" "$TMP/endletters_0" && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/endletters_1" "$TMP/endletters_2"; then
  ok "TESSERACT_ENDS_LETTERS: off by default, silent without small letters, on the files agree"
else bad "TESSERACT_ENDS_LETTERS" "0 is not the default, it speaks without small letters, or 1 or 2 left files that do not agree"; fi
# Letters that a join leaves open: 0 is the default and silent; 1 asks the reads, and its files agree.
for v in 0 1; do mkdir -p "$TMP/joinletters$v"; TESSERACT_JOIN_LETTERS=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/joinletters$v" -t 4 > "$TMP/joinletters$v.log" 2>&1; done
if [ -s "$TMP/joinletters0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/endsnone" "$TMP/joinletters0" && ! grep -q "^\[join-letters\]" "$TMP/joinletters0.log" \
   && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/joinletters1"; then
  ok "TESSERACT_JOIN_LETTERS: off by default and silent, on the files agree"
else bad "TESSERACT_JOIN_LETTERS" "0 is not the default, or 1 failed or left files that do not agree"; fi
# And of all reads, written where two molecules agree: 0 is the default, 1 leaves files that agree.
for v in 0 1; do mkdir -p "$TMP/agreed$v"; TESSERACT_JOIN_LETTERS=1 TESSERACT_LAYER_AGREED=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/agreed$v" -t 4 > "$TMP/agreed$v.log" 2>&1; done
if [ -s "$TMP/agreed0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/joinletters1" "$TMP/agreed0" && ! grep -q "two molecules or more agree on" "$TMP/agreed0.log" \
   && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/agreed1"; then
  ok "TESSERACT_LAYER_AGREED: off by default and silent, on the files agree"
else bad "TESSERACT_LAYER_AGREED" "0 is not the default, or 1 failed or left files that do not agree"; fi
# A letter of one molecule that others contradict: 0 is the default, 1 leaves files that agree.
for v in 0 1; do mkdir -p "$TMP/lonejudged$v"; TESSERACT_LONE_JUDGED=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/lonejudged$v" -t 4 > "$TMP/lonejudged$v.log" 2>&1; done
if [ -s "$TMP/lonejudged0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/joinletters0" "$TMP/lonejudged0" && ! grep -q "of one molecule that others contradict" "$TMP/lonejudged0.log" \
   && grep -q "of one molecule that others contradict" "$TMP/lonejudged1.log" && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/lonejudged1"; then
  ok "TESSERACT_LONE_JUDGED: off by default and silent, on the files agree"
else bad "TESSERACT_LONE_JUDGED" "0 is not the default, or 1 failed or left files that do not agree"; fi
# The second layer, alone among the late steps: 0 says nothing, 2 writes to the log alone, 1 leaves files that agree with each other.
for v in 0 2 1; do
  mkdir -p "$TMP/second$v"
  TESSERACT_MOSAIC=0 TESSERACT_RING_PROOF=0 TESSERACT_LAST_LINKS=0 TESSERACT_SECOND_LAYER=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/second$v" -t 4 > "$TMP/second$v.log" 2>&1
done
if [ -s "$TMP/second0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/second0" "$TMP/second2" \
   && ! grep -q "^\[second-layer\]" "$TMP/second0.log" && grep -q "^\[second-layer\] mode=2 " "$TMP/second2.log" && ! grep -q '"second_layer"' "$TMP/second0/report.json" "$TMP/second2/report.json"; then
  ok "TESSERACT_SECOND_LAYER: 0 is silent, 2 only logs"
else bad "TESSERACT_SECOND_LAYER" "2 changed a file, or the log is not as it should be"; fi
if [ -s "$TMP/second1/contigs.fasta" ] && grep -q "^\[second-layer\] mode=1 " "$TMP/second1.log" && grep -q '"second_layer"' "$TMP/second1/report.json" \
   && python3 "$(dirname "$0")/check_outputs.py" -q --before "$TMP/second0" "$TMP/second1"; then
  ok "TESSERACT_SECOND_LAYER: 1 acts, and its files agree"
else bad "TESSERACT_SECOND_LAYER" "1 failed, or its files do not agree"; fi
# The last question to the known links, behind the layer: the same.
for v in 0 2 1; do
  mkdir -p "$TMP/lastlinks$v"
  TESSERACT_MOSAIC=0 TESSERACT_RING_PROOF=0 TESSERACT_SECOND_LAYER=1 TESSERACT_LAST_LINKS=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/lastlinks$v" -t 4 > "$TMP/lastlinks$v.log" 2>&1
done
if [ -s "$TMP/lastlinks0/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/second1" "$TMP/lastlinks0" && diff -rq -x 'report.*' "$TMP/lastlinks0" "$TMP/lastlinks2" \
   && ! grep -q "^\[last-links\]" "$TMP/lastlinks0.log" && grep -q "^\[last-links\] mode=2 " "$TMP/lastlinks2.log" && ! grep -q '"last_links"' "$TMP/lastlinks0/report.json" "$TMP/lastlinks2/report.json"; then
  ok "TESSERACT_LAST_LINKS: 0 is silent, 2 only logs"
else bad "TESSERACT_LAST_LINKS" "2 changed a file, or the log is not as it should be"; fi
if [ -s "$TMP/lastlinks1/contigs.fasta" ] && grep -q "^\[last-links\] mode=1 " "$TMP/lastlinks1.log" && grep -q '"last_links"' "$TMP/lastlinks1/report.json" \
   && python3 "$(dirname "$0")/check_outputs.py" -q --before "$TMP/second0" "$TMP/lastlinks1"; then
  ok "TESSERACT_LAST_LINKS: 1 acts, and its files agree"
else bad "TESSERACT_LAST_LINKS" "1 failed, or its files do not agree"; fi
# Two texts that meet inside a contig, again alone: 0 says nothing; 2 writes to the log alone; 1 and 3 run; unset is the same run as 1.
for v in none 0 2 1 3; do
  mkdir -p "$TMP/mos$v"
  if [ "$v" = none ]; then TESSERACT_SECOND_LAYER=0 TESSERACT_RING_PROOF=0 TESSERACT_LAST_LINKS=0 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/mos$v" -t 4 > "$TMP/mos$v.log" 2>&1
  else TESSERACT_SECOND_LAYER=0 TESSERACT_RING_PROOF=0 TESSERACT_LAST_LINKS=0 TESSERACT_MOSAIC=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/mos$v" -t 4 > "$TMP/mos$v.log" 2>&1; fi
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
  TESSERACT_MOSAIC=$v TESSERACT_SECOND_LAYER=$v TESSERACT_LAST_LINKS=$v TESSERACT_RING_PROOF=$v "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/late$v" -t 4 > "$TMP/late$v.log" 2>&1
done
if [ -s "$TMP/late2/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/second0" "$TMP/late2"; then ok "late steps: all of them on log change nothing"
else bad "late steps" "on log they changed a file"; fi
if [ -s "$TMP/late1/contigs.fasta" ] && diff -rq -x 'report.*' "$TMP/endsnone" "$TMP/late1" && python3 "$(dirname "$0")/check_outputs.py" -q --before "$TMP/second0" "$TMP/late1"; then ok "late steps: all of them act, the files agree, and a run without switches does the same"
else bad "late steps" "all of them on: failed, or the files do not agree"; fi
LATE="$(dirname "$BIN")/late-steps"
if [ -x "$LATE" ]; then
  if TESSERACT_MOSAIC=0 TESSERACT_SECOND_LAYER=0 TESSERACT_LAST_LINKS=0 TESSERACT_RING_PROOF=0 "$LATE" "$TMP/second0" "$R1" "$R2" "$TMP/late_same" 4 --rewrite > "$TMP/late_same.log" 2>&1 \
     && bash "$(dirname "$0")/same_records.sh" --bytes "$TMP/second0" "$TMP/late_same"; then ok "late-steps: reads a finished run without loss"
  else bad "late-steps" "the files written anew are not those of the run"; fi
  if "$LATE" "$TMP/second0" "$R1" "$R2" "$TMP/late_alone" 4 > "$TMP/late_alone.log" 2>&1 && bash "$(dirname "$0")/same_records.sh" "$TMP/late1" "$TMP/late_alone"; then
    ok "late-steps: a finished run gets the same files as the whole assembly"
  else bad "late-steps" "not the files of the whole assembly"; fi
  head -c $(($(wc -c < "$R1") / 2)) "$R1" > "$TMP/late_cut.fq.gz"
  if ! "$LATE" "$TMP/second0" "$TMP/none.fq" "$R2" "$TMP/late_none" 4 > "$TMP/late_none.log" 2>&1 && [ ! -e "$TMP/late_none" ] \
     && ! "$LATE" "$TMP/second0" "$TMP/late_cut.fq.gz" "$R2" "$TMP/late_cut" 4 > "$TMP/late_cut.log" 2>&1 && [ ! -e "$TMP/late_cut" ]; then
    ok "late-steps: reads that are missing or cut end it, without files that look like a result"
  else bad "late-steps" "without the reads it copied the run and said it was done"; fi
else bad "late-steps" "not built (make late-steps)"; fi
# A run that gets no more memory ends with a message, not with an abort (134). (A Mac takes no limit of address space.)
if (ulimit -v 200000) 2> /dev/null; then
  (ulimit -c 0; ulimit -v 200000; exec "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/nomem" -t 2) > "$TMP/nomem.log" 2>&1; rc=$?
  if [ "$rc" -eq 0 ] || { [ "$rc" -eq 1 ] && grep -q "^error: " "$TMP/nomem.log"; }; then ok "no memory: the run ends with a message (exit $rc)"
  else bad "no memory" "exit $rc: $(tail -1 "$TMP/nomem.log")"; fi
fi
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
# other thread numbers: once, before a release (ALL_THREADS=1), as in run_tests.sh
if [ "${ALL_THREADS:-0}" = 1 ]; then
for t in 1 4 24; do
  mkdir -p "$TMP/rs1t$t"
  env TESSERACT_ROUTE_SOLVER=1 "$BIN" -1 "$R1" -2 "$R2" -o "$TMP/rs1t$t" -t $t > "$TMP/rs1t$t.log" 2>&1
done
rd="$(differs "$TMP/rs1t1" "$TMP/rs1t4")$(differs "$TMP/rs1t1" "$TMP/rs1t24")"
[ -s "$TMP/rs1t1/contigs.fasta" ] && [ -z "$rd" ] && grep -q '^\[route-solver-result\] mode=1 k=[0-9]* exits=' "$TMP/rs1t24.log" \
  && ok "TESSERACT_ROUTE_SOLVER=1: 1, 4 and 24 threads give the same outputs" || bad "TESSERACT_ROUTE_SOLVER=1 threads" "outputs differ:$rd"
fi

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
  gcfn=$(grep '^gcbias_of()' "$(dirname "$RUNNER")/scripts/tesseract-run")
  [ -n "$gcfn" ] && [ -z "$(bash -c "$gcfn"'; gcbias_of "$1"' _ "$TMP/gclog.txt")" ] \
    && [ "$(printf '%s\n' '[gc-repeat] enabled=1 gc_bias=1.23 gc_p50=1' >> "$TMP/gclog.txt"; bash -c "$gcfn"'; gcbias_of "$1"' _ "$TMP/gclog.txt")" = 1.23 ] \
    && ok "runner GC retry reads gc_bias only from [gc-repeat]" || bad "runner gcbias_of" "reads a non-resolver gc_bias"
  bash "$RUNNER" --help | grep -q -- '--evaluate MODE' && bash "$RUNNER" --help | grep -q -- '--graph-figure MODE' \
    && bash "$RUNNER" --help | grep -q -- '--ledger ' \
    && ok "tesseract --help lists the three options" || bad "tesseract --help" "an option is missing"
fi

# --- 3z. a genome of which one molecule was read (TESSERACT_LONE_PIECES) --------
# A library of its own: fragments of 200 to 340 letters, so that the two reads of the lone molecule overlap.
python3 - "$TMP" <<'PY'
import gzip, os, random, sys
random.seed(23); d = sys.argv[1]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
g = "".join(open(os.path.join(d, "ref.fa")).read().split("\n")[1:]); f = "".join(random.choice("ACGT") for _ in range(266))
open(os.path.join(d, "lone.txt"), "w").write(f + "\n" + rc(f) + "\n")
P = [f]
for _ in range(6000):
    n = random.randint(200, 340); p = random.randint(0, len(g) - n); s = g[p:p + n]; P.append(s if random.random() < 0.5 else rc(s))
for name, end in (("R1", lambda s: s[:150]), ("R2", lambda s: rc(s)[:150])):
    with gzip.open(os.path.join(d, f"lone_{name}.fq.gz"), "wt") as fh:
        for i, s in enumerate(P): fh.write(f"@m{i}\n{end(s)}\n+\n{'I' * 150}\n")
PY
lone () {   # lone OUTDIR SWITCH extra-args...: how often contigs.fasta shows the molecule (either strand), and its letters as written
  local out="$1" on="$2"; shift 2
  TESSERACT_LONE_PIECES=$on "$BIN" -1 "$TMP/lone_R1.fq.gz" -2 "$TMP/lone_R2.fq.gz" -o "$out" -t 4 --meta "$@" > "$out.log" 2>&1 || return 1
  awk '/^>/{if(s!="")print s; s=""; next}{s=s $0}END{print s}' "$out/contigs.fasta" > "$out/lines"
  echo "$(tr acgt ACGT < "$out/lines" | grep -cFf "$TMP/lone.txt") $(awk '/^[acgt]+$/ && length($0) == 266 { n++ } END { print n + 0 }' "$out/lines")"
}
mkdir -p "$TMP/lone0" "$TMP/lone1" "$TMP/loneN"
a=$(lone "$TMP/lone0" 0); b=$(lone "$TMP/lone1" 1); c=$(lone "$TMP/loneN" 1 --uncertain-letters N)
if [ "$a" = "0 0" ] && [ "$b" = "1 1" ]; then ok "TESSERACT_LONE_PIECES writes the genome that one molecule shows, in small letters"
else bad "TESSERACT_LONE_PIECES" "expected '0 0' without and '1 1' with it, got '$a' and '$b'"; fi
a=$(python3 "$(dirname "$0")/check_all_n.py" "$TMP/lone1" "$TMP/loneN")
if [ "$c" = "0 0" ] && [ "${a%% *}" = same ]; then ok "... and leaves it out where letters of one read are to be N, and nothing else"; else bad "TESSERACT_LONE_PIECES with --uncertain-letters N" "got '$c', $a"; fi
if cmp -s <(grep -v _short "$TMP/lone0/contigs.fasta" | grep '^>') <(grep -v _short "$TMP/lone1/contigs.fasta" | grep '^>'); then ok "... and changes no contig"
else bad "TESSERACT_LONE_PIECES" "the contigs changed"; fi

# --- 3y. a piece that two molecules share (TESSERACT_OWN_COPY) -----------------
# Two rings with the same 900 letters: longer than a molecule of the library, so no read says which arm goes on to which.
python3 - "$TMP" <<'PY'
import gzip, os, random, sys
random.seed(31); d = sys.argv[1]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA")); new = lambda n: "".join(random.choice("ACGT") for _ in range(n))
r = new(900); P = []
open(os.path.join(d, "both.txt"), "w").write(r[400:460] + "\n" + rc(r[400:460]) + "\n")
for g, pairs in ((r + new(9000), 1500), (r + new(8000), 700)):
    for _ in range(pairs):
        n = random.randint(250, 450); p = random.randrange(len(g)); s = (g + g)[p:p + n]; P.append(s if random.random() < 0.5 else rc(s))
for name, end in (("R1", lambda s: s[:150]), ("R2", lambda s: rc(s)[:150])):
    with gzip.open(os.path.join(d, f"both_{name}.fq.gz"), "wt") as fh:
        for i, s in enumerate(P): fh.write(f"@b{i}\n{end(s)}\n+\n{'I' * 150}\n")
PY
both () {   # both OUTDIR SWITCH: how often contigs.fasta shows the middle of the shared letters, and is there a table of the copies
  TESSERACT_OWN_COPY=$2 "$BIN" -1 "$TMP/both_R1.fq.gz" -2 "$TMP/both_R2.fq.gz" -o "$1" -t 4 --meta > "$1.log" 2>&1 || return 1
  echo "$(awk '/^>/{if(s!="")print s; s=""; next}{s=s toupper($0)}END{print s}' "$1/contigs.fasta" | grep -oFf "$TMP/both.txt" | count -l) $([ -e "$1/own_copies.tsv" ] && echo table)"
}
mkdir -p "$TMP/both0" "$TMP/both1"
a=$(both "$TMP/both0" 0); b=$(both "$TMP/both1" 1)
if [ "$a" = "1 " ] && [ "$b" = "3 table" ]; then ok "TESSERACT_OWN_COPY gives both rings their copy of the piece that they share"
else bad "TESSERACT_OWN_COPY" "expected the piece once without it, and with it once more in either ring, got '$a' and '$b'"; fi
if python3 "$(dirname "$0")/check_outputs.py" "$TMP/both1" > "$TMP/both1.check" 2>&1; then ok "... and all files agree"
else bad "TESSERACT_OWN_COPY" "$(tail -3 "$TMP/both1.check")"; fi
# Whose letter it is where the reads show two: the same copies, and the letter of the piece stands. (In any order: with small letters TESSERACT_CERTAIN_ENDS
# adds its rows and puts them all in the order of the contigs, with N it does not run.)
mkdir -p "$TMP/bothshare" "$TMP/bothN"
TESSERACT_OWN_SHARE=1 "$BIN" -1 "$TMP/both_R1.fq.gz" -2 "$TMP/both_R2.fq.gz" -o "$TMP/bothshare" -t 4 --meta > "$TMP/bothshare.log" 2>&1
TESSERACT_OWN_SHARE=0 "$BIN" -1 "$TMP/both_R1.fq.gz" -2 "$TMP/both_R2.fq.gz" -o "$TMP/bothN" -t 4 --meta --uncertain-letters N > "$TMP/bothN.log" 2>&1
if python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/bothshare" && python3 "$(dirname "$0")/check_outputs.py" -q "$TMP/bothN" \
   && grep -q "own-copy. pieces=.* of_the_other=" "$TMP/bothshare.log" && ! grep -q "of_the_other=" "$TMP/bothN.log" \
   && cmp -s <(cut -f1-6 "$TMP/bothshare/own_copies.tsv" | sort) <(cut -f1-6 "$TMP/bothN/own_copies.tsv" | sort); then ok "TESSERACT_OWN_SHARE: the same copies, and all files agree"
else bad "TESSERACT_OWN_SHARE" "$(grep -h "own-copy. pieces" "$TMP/bothN.log" "$TMP/bothshare.log" | tail -2)"; fi

# --- 3x. --cut-at-n -------------------------------------------------------------
# A genome and a ring at a low depth, one letter in fifty wrong: at some places the reads do not prove the letter. It is written as N where that is asked for.
python3 - "$TMP" <<'PY'
import gzip, os, random, sys
random.seed(1); d = sys.argv[1]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA")); new = lambda n: "".join(random.choice("ACGT") for _ in range(n))
P = []
for text in (new(40000), new(7000)):
    size = len(text)
    for i in range(7 * size // 300):
        n = random.randint(280, 420)
        p = random.randrange(size) if size == 7000 else random.randrange(size - n)
        s = (text + text)[p:p + n]; P.append(s if random.random() < 0.5 else rc(s))
random.shuffle(P)
noisy = lambda s: "".join(random.choice("ACGT") if random.random() < 0.02 else c for c in s)
for name, end in (("R1", lambda s: s[:150]), ("R2", lambda s: rc(s)[:150])):
    with gzip.open(os.path.join(d, f"open_{name}.fq.gz"), "wt") as fh:
        for i, s in enumerate(P): fh.write(f"@o{i}\n{noisy(end(s))}\n+\n{'I' * 150}\n")
PY
CHECK="$(dirname "$0")/check_outputs.py"
opened () { local out="$1"; shift; mkdir -p "$out"; "$BIN" -1 "$TMP/open_R1.fq.gz" -2 "$TMP/open_R2.fq.gz" -o "$out" -t 4 "$@" > "$out.log" 2>&1; }
# What the option should write, made from the run without it: the contigs parted at N, short pieces of the graph as they are.
parted () { python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def fasta(p):
    r = []
    for l in open(p + "/contigs.fasta"):
        if l[0] == ">": r.append([l[1:].strip(), ""])
        else: r[-1][1] += l.strip()
    return r
off, on, least = fasta(sys.argv[1]), fasta(sys.argv[2]), int(sys.argv[3])
want = []
for n, s in off:
    parts = [x for x in re.split("[Nn]+", s) if x]
    if len(parts) == 1 and parts[0] == s: want.append((n, s)); continue
    longest = max(range(len(parts)), key=lambda i: len(parts[i]))         # it stays, however short
    keep = [len(x) >= least or i == longest for i, x in enumerate(parts)]
    m = re.match(r"(NODE_\d+_length_)\d+(_cov_[\d.]+)(.*)", n)
    want += [(f"{m[1]}{len(x)}{m[2]}_cut{i + 1}{m[3].replace('_circular', '')}", x) for i, (x, k) in enumerate(zip(parts, keep)) if k]
on = [(n, s) for n, s in on]
cut = sum("_cut" in n for n, _ in on)
same = [n for n, _ in on] == [n for n, _ in want] and [s.upper() for _, s in on] == [s.upper() for _, s in want]
print("same" if same else "other", "cut" if cut else "whole", "open" if any("N" in s.upper() for _, s in on) else "closed")
PY
}
least () { sed -n 's/^\[cut-at-n\] .* minimum=\([0-9]*\) .*/\1/p' "$1.log" "$1/assembly.log" 2>/dev/null | head -1; }
letters () { grep -v '^>' "$1" 2>/dev/null | tr -cd N | count -c; }
few="--uncertain-letters single-read"                   # --meta alone leaves no N here: every letter has its evidence
all="--uncertain-letters N"; low="--uncertain-letters lower"
opened "$TMP/open0" $all; opened "$TMP/open1" $all --cut-at-n; opened "$TMP/open2" --meta $few; opened "$TMP/open3" --meta $few --cut-at-n
opened "$TMP/open4" --meta $few --cut-at-n --min-contig 1000; opened "$TMP/open5" --meta --cut-at-n
opened "$TMP/open7" --meta $all; opened "$TMP/open25" --meta $all --cut-at-n
small () { grep -v '^>' "$1/contigs.fasta" 2>/dev/null | tr -cd acgt | count -c; }
a="$(letters "$TMP/open5/contigs.fasta") $(small "$TMP/open5")"; b=$(letters "$TMP/open7/contigs.fasta")
if [ "$b" -gt 0 ] && [ "$a" = "0 $b" ]; then ok "--meta writes every uncertain letter small, --uncertain-letters N writes N"
else bad "--uncertain-letters" "expected '0 $b' (N, small letters), got '$a'; $b N where N was asked for"; fi
# --uncertain-letters N: the run without it, and each of its small letters is an N: in the contigs, in the scaffolds, in the table. With --cut-at-n these are cut out. Bridges and
# weak ends are small too: the depth is low, and the runner's switches are on.
export TESSERACT_P2_CIRC=verify TESSERACT_P2_ENDS=1 TESSERACT_P2_TIPS_LOWERCASE=1 TESSERACT_P2_SELF_QA=1
opened "$TMP/alln0"; opened "$TMP/alln1" $all; opened "$TMP/alln2" $all --cut-at-n; opened "$TMP/alln3" --meta; opened "$TMP/alln4" --meta $all; opened "$TMP/alln5" --meta $all --cut-at-n
opened "$TMP/alln6" --mode conservative $low; opened "$TMP/alln7" --mode conservative $all
unset TESSERACT_P2_CIRC TESSERACT_P2_ENDS TESSERACT_P2_TIPS_LOWERCASE TESSERACT_P2_SELF_QA
for v in "0 1 isolate" "3 4 --meta" "6 7 --mode conservative"; do
  read -r x y w <<< "$v"
  a=$(python3 "$(dirname "$0")/check_all_n.py" "$TMP/alln$x" "$TMP/alln$y")
  if [ "${a%% *}" = same ]; then ok "--uncertain-letters N ($w): the run without it, with N for every small letter ($a)"; else bad "--uncertain-letters N ($w)" "$a"; fi
done
for v in "1 2 isolate" "4 5 --meta"; do
  read -r x y w <<< "$v"
  a=$(parted "$TMP/alln$x" "$TMP/alln$y" "$(least "$TMP/alln$y")")
  if [ "$a" = "same cut closed" ]; then ok "... and with --cut-at-n ($w) its contigs, parted at every one"; else bad "--uncertain-letters N --cut-at-n ($w)" "expected 'same cut closed', got '$a'"; fi
done
for v in 1 2 4 5 7; do
  if python3 "$CHECK" "$TMP/alln$v" > "$TMP/alln$v.check" 2>&1; then ok "... all files agree ($v)"; else bad "--uncertain-letters N, files of run $v" "$(tail -4 "$TMP/alln$v.check")"; fi
done
# Genes choose among small letters only: where an uncertain letter is N the switch changes no file. With letters it says what it did, and the files agree.
TESSERACT_GENE_WITNESS=2 opened "$TMP/open8" $all; opened "$TMP/open9" --meta; TESSERACT_GENE_WITNESS=2 opened "$TMP/open10" --meta
if diff -rq -x 'report.*' "$TMP/open0" "$TMP/open8" && ! grep -q '^\[gene-witness\]' "$TMP/open8.log" "$TMP/open9.log" && grep -q '^\[gene-witness\] mode=2 ' "$TMP/open10.log" \
   && [ "$(letters "$TMP/open9/contigs.fasta") $(small "$TMP/open9")" = "$(letters "$TMP/open10/contigs.fasta") $(small "$TMP/open10")" ] && python3 "$CHECK" -q "$TMP/open9" "$TMP/open10"; then ok "TESSERACT_GENE_WITNESS: off by default, nothing where uncertain letters are N, with --meta no more and no fewer small letters"
else bad "TESSERACT_GENE_WITNESS" "$(grep -h '^\[gene-witness\]' "$TMP/open8.log" "$TMP/open9.log" "$TMP/open10.log" | head -3)"; fi
# contigs.first_layer.fasta: what a run that ends in the last steps leaves. At a normal end it is gone, one of an earlier run and a half one too; and with --meta it is there before the joining steps.
mkdir -p "$TMP/first0" "$TMP/first1" "$TMP/first2"
for d in first0 first1 first2; do printf '>of_another_run\nACGT\n' | tee "$TMP/$d/contigs.first_layer.fasta" > "$TMP/$d/contigs.first_layer.fasta.tmp"; done
opened "$TMP/first0"; opened "$TMP/first1" --meta
if [ -s "$TMP/first0/contigs.fasta" ] && [ -s "$TMP/first1/contigs.fasta" ] && [ -z "$(ls "$TMP/first0" "$TMP/first1" | grep first_layer)" ] && diff -rq -x 'report.*' "$TMP/first1" "$TMP/open9" \
   && [ "$(grep -c 'the contigs before the last steps are in' "$TMP/first1.log")" = 1 ] && ! grep -q 'the contigs before the last steps are in' "$TMP/first0.log"; then ok "contigs.first_layer.fasta is gone at the end of a run, also one that was there before"
else bad "contigs.first_layer.fasta at the end of a run" "$(ls "$TMP/first0" "$TMP/first1" | grep first_layer | tr '\n' ' ')"; fi
caught=no                                             # killed as soon as the file is there: some tries, for the sample is small and its last steps are quick
for try in 1 2 3 4 5 6 7 8; do
  "$BIN" -1 "$TMP/open_R1.fq.gz" -2 "$TMP/open_R2.fq.gz" -o "$TMP/first2" -t 1 --meta > "$TMP/first2.log" 2>&1 & run=$!
  while kill -0 $run 2>/dev/null; do grep -q 'the contigs before the last steps are in' "$TMP/first2.log" && { kill -9 $run; break; }; sleep 0.01; done
  wait $run 2>/dev/null
  [ -e "$TMP/first2/contigs.fasta" ] || { caught=yes; break; }
done
if [ $caught = yes ] && [ "$(grep -c '^>NODE_' "$TMP/first2/contigs.first_layer.fasta")" -gt 0 ] && ! grep -q of_another_run "$TMP/first2/contigs.first_layer.fasta"; then ok "--meta, killed in the last steps: contigs.first_layer.fasta holds the contigs of this run"
else bad "--meta, killed in the last steps" "caught: $caught; $(ls "$TMP/first2" | tr '\n' ' ')"; fi
# An isolate, nothing said: small letters, and the second look, which asks small letters only. It is silent where an uncertain letter is N and with --meta;
# else no letter in capitals changes, the letters stay as many, and the files agree. --mode conservative writes N, unless small letters are asked for.
opened "$TMP/open12"; TESSERACT_SECOND_LOOK=1 opened "$TMP/open11" --mode conservative; TESSERACT_SECOND_LOOK=0 opened "$TMP/open13"; TESSERACT_SECOND_LOOK=1 opened "$TMP/open14" $low; TESSERACT_SECOND_LOOK=1 opened "$TMP/open15" --meta
opened "$TMP/open16" --mode conservative; opened "$TMP/open17" --mode conservative $low; opened "$TMP/open18" --mode conservative $all; opened "$TMP/open19" --cut-at-n
big () { grep -v '^>' "$1/contigs.fasta" 2>/dev/null | tr -d '\n' | tr 'acgtN' '.....' | cksum; }
a="$(letters "$TMP/open12/contigs.fasta") $(( $(small "$TMP/open12") > $(small "$TMP/open0") ))"
if [ "$a" = "0 1" ] && [ "$(letters "$TMP/open0/contigs.fasta")" -gt 0 ] && diff -rq -x 'report.*' "$TMP/open12" "$TMP/open14" && python3 "$CHECK" -q "$TMP/open12"; then ok "an isolate has small letters by default and no N where a read speaks, --uncertain-letters N writes N"
else bad "--uncertain-letters, an isolate" "expected '0 1' (N, more small letters than with N), got '$a'; $(letters "$TMP/open0/contigs.fasta") N where N was asked for"; fi
if diff -rq -x 'report.*' "$TMP/open16" "$TMP/open11" && diff -rq -x 'report.*' "$TMP/open9" "$TMP/open15" && ! grep -q '^\[second-look\]' "$TMP/open11.log" "$TMP/open9.log" "$TMP/open13.log" "$TMP/open15.log" "$TMP/open16.log" && grep -q '^\[second-look\] small_letters=' "$TMP/open12.log" "$TMP/open17.log" \
   && [ "$(big "$TMP/open12")" = "$(big "$TMP/open13")" ] && python3 "$CHECK" -q "$TMP/open13"; then ok "TESSERACT_SECOND_LOOK: on for isolates, nothing where uncertain letters are N or with --meta, else small letters alone change and the files agree"
else bad "TESSERACT_SECOND_LOOK" "$(grep -h '^\[second-look\]' "$TMP/open12.log" "$TMP/open11.log" "$TMP/open13.log" "$TMP/open15.log" | head -4)"; fi
if [ "$(letters "$TMP/open16/contigs.fasta")" -gt 0 ] && [ "$(letters "$TMP/open18/contigs.fasta")" -gt "$(letters "$TMP/open16/contigs.fasta")" ] && [ "$(small "$TMP/open18")" = 0 ] && [ "$(letters "$TMP/open17/contigs.fasta")" = 0 ] && python3 "$CHECK" -q "$TMP/open16" "$TMP/open17" "$TMP/open18"; then ok "--mode conservative writes N, small letters when they are asked for, and more N where all are to be"
else bad "--mode conservative, letters" "$(letters "$TMP/open16/contigs.fasta") N, with small letters $(letters "$TMP/open17/contigs.fasta")"; fi
if [ "$(letters "$TMP/open19/contigs.fasta")" = 0 ] && ! grep -q _cut "$TMP/open19/contigs.fasta" && grep -q 'Nothing is cut at a letter in lower case' "$TMP/open19/report.html" && ! grep -q 'Nothing is cut at a letter in lower case' "$TMP/open1/report.html"; then ok "--cut-at-n cuts at no small letter, and the report says so"
else bad "--cut-at-n beside small letters" "$(letters "$TMP/open19/contigs.fasta") N, $(grep -c _cut "$TMP/open19/contigs.fasta") pieces"; fi
# The program for finished runs reads the letters of every such run back: written anew the files are the same bytes. Letters of --meta it cannot, and says so.
if [ -x "$LATE" ]; then
  n=""
  for v in 0 12 13 16; do
    TESSERACT_MOSAIC=0 TESSERACT_SECOND_LAYER=0 TESSERACT_LAST_LINKS=0 TESSERACT_RING_PROOF=0 "$LATE" "$TMP/open$v" "$TMP/open_R1.fq.gz" "$TMP/open_R2.fq.gz" "$TMP/open_again$v" 4 --rewrite > "$TMP/open_again$v.log" 2>&1 \
      && bash "$(dirname "$0")/same_records.sh" --bytes "$TMP/open$v" "$TMP/open_again$v" > /dev/null || n="$n $v"
  done
  "$LATE" "$TMP/open9" "$TMP/open_R1.fq.gz" "$TMP/open_R2.fq.gz" "$TMP/open_again9" 4 > /dev/null 2>&1 && n="$n meta"
  if [ -z "$n" ]; then ok "late-steps: reads small letters and N of a finished run without loss"; else bad "late-steps, uncertain letters" "other files, or not refused:$n"; fi
fi
# A small letter that breaks a gene is taken back: asked only where uncertain letters are small, never with --meta. These genomes have no genes: then no letter changes.
TESSERACT_GENE_VETO=1 opened "$TMP/open21" $all; TESSERACT_GENE_VETO=0 opened "$TMP/open22"; TESSERACT_GENE_VETO=1 opened "$TMP/open24" --meta; TESSERACT_GENE_VETO=1 opened "$TMP/open20" $few; opened "$TMP/open23" $few
if diff -rq -x 'report.*' "$TMP/open0" "$TMP/open21" && diff -rq -x 'report.*' "$TMP/open12" "$TMP/open22" && diff -rq -x 'report.*' "$TMP/open9" "$TMP/open24" && diff -rq -x 'report.*' "$TMP/open23" "$TMP/open20" \
   && ! grep -q '^\[gene-veto\]' "$TMP/open0.log" "$TMP/open9.log" "$TMP/open20.log" "$TMP/open21.log" "$TMP/open22.log" "$TMP/open24.log" && grep -q '^\[gene-veto\] .* taken_back=0 ' "$TMP/open12.log" && python3 "$CHECK" -q "$TMP/open12" "$TMP/open22"; then
  ok "TESSERACT_GENE_VETO: on for isolates, asked only where small letters are shown, and silent on the letters where there are no genes"
else bad "TESSERACT_GENE_VETO" "$(grep -h '^\[gene-veto\]' "$TMP"/open{0,9,12,20,21,22,24}.log | head -4)"; fi
# Genes, one after the other, at a low depth: small letters, the second look and the gene rule in one run. The tables fit the text, a letter that was taken
# back is N and without the rule the small letter of its row; any number of threads gives the same bytes, and with --cut-at-n each N is a cut.
python3 - "$TMP/genes" <<'PY'
import gzip, random, sys
out, r = sys.argv[1], random.Random(7)
turn = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
codons = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT' if a + b + c not in ('TAA', 'TAG', 'TGA')]
weight, g = [r.expovariate(1) ** 2 for _ in codons], ''
while len(g) < 100000:
    gene = 'ATG' + ''.join(r.choices(codons, weight, k=r.randint(200, 500))) + r.choice(['TAA', 'TGA', 'TAG'])
    g += (gene if r.random() < .5 else turn(gene)) + ''.join(r.choice('ACGT') for _ in range(r.randint(30, 90)))
a, b = (gzip.open(out + f'_R{m}.fq.gz', 'wt', compresslevel=1) for m in (1, 2))
for i in range(int(len(g) * 6 / 200)):
    n = r.randint(250, 450); p = r.randrange(len(g) - n)
    f = g[p:p + n]
    if r.random() < .5: f = turn(f)
    for fh, s in ((a, f[:100]), (b, turn(f)[:100])):
        q = [15 if r.random() < .1 else 35 for _ in s]        # one call in ten is a bad one, and one in five of these is wrong
        s = ''.join(r.choice('ACGT'.replace(c, '')) if k == 15 and r.random() < .2 else c for c, k in zip(s, q))
        fh.write(f'@{i}\n{s}\n+\n{"".join(chr(33 + k) for k in q)}\n')
a.close(); b.close()
PY
# The last question to the known links is off here: it closes 12 gaps of this genome, and then the second look finds the right letter where the one that breaks a gene stood.
genes () { local out="$TMP/genes$1"; shift; TESSERACT_LAST_LINKS=${LAST:-0} "$BIN" -1 "$TMP/genes_R1.fq.gz" -2 "$TMP/genes_R2.fq.gz" -o "$out" "$@" > "$out.log" 2>&1; }
genes 0 -t 4; genes 1 -t 1; genes 8 -t 8; genes 3 -t 4 --cut-at-n; TESSERACT_GENE_VETO=0 genes 2 -t 4
a=$(python3 - "$TMP/genes0" "$TMP/genes2" <<'PY'
import re, sys
def read(d):
    t, n = {}, ''
    for l in open(d + '/contigs.fasta'):
        if l[0] == '>': n = l[1:].split()[0]; t[n] = ''
        else: t[n] += l.strip()
    return t, [l.rstrip('\n').split('\t') for l in open(d + '/base_certainty.tsv')][1:]
(on, rows), (off, _) = read(sys.argv[1]), read(sys.argv[2])
log = re.search(r'\[gene-veto\] .* taken_back=(\d+) ', open(sys.argv[1] + '.log').read())
back = {(r[0], int(r[1])): r[3] for r in rows if r[2] == 'breaks_gene'}
other = {(n, i): off[n][i] for n in on for i in range(len(on[n])) if on[n][i] != off[n][i]}
print(len(back) > 0, int(log.group(1)) == len(back), all(on[n][p] == 'N' for n, p in back), other == {k: w.lower() for k, w in back.items()}, any(r[2] == 'second_look' for r in rows))
PY
)
if [ "$a" = "True True True True True" ] && python3 "$CHECK" -q "$TMP/genes0" "$TMP/genes2" "$TMP/genes3"; then ok "small letters, second look and gene rule in one run: the tables fit, and a letter that breaks a gene is N and nothing else changes"
else bad "TESSERACT_GENE_VETO on genes" "got '$a' $(grep -h '^\[gene-veto\]' "$TMP/genes0.log")"; fi
if diff -rq -x 'report.*' "$TMP/genes0" "$TMP/genes1" && diff -rq -x 'report.*' "$TMP/genes0" "$TMP/genes8"; then ok "... with 1, 4 and 8 threads the same bytes"; else bad "small letters, second look and gene rule" "other bytes with other threads"; fi
LAST=1 genes 4 -t 1; LAST=1 genes 5 -t 8
n=$(sed -n 's/^\[last-links\] mode=1 .* joins=\([0-9]*\) .*/\1/p' "$TMP/genes4.log")
if [ "${n:-0}" -gt 0 ] && diff -rq -x 'report.*' "$TMP/genes4" "$TMP/genes5" && python3 "$CHECK" -q "$TMP/genes4" && [ "$(grep -c '^>' "$TMP/genes4/contigs.fasta")" -lt "$(grep -c '^>' "$TMP/genes0/contigs.fasta")" ]; then ok "TESSERACT_LAST_LINKS: gaps of a thin genome are closed, the files agree, and 1 and 8 threads give the same bytes"
else bad "TESSERACT_LAST_LINKS on a thin genome" "joins '$n', or its files do not agree, or other bytes with other threads"; fi
if grep -q 'would have broken a gene' "$TMP/genes0/report.html" && ! grep -q 'would have broken a gene' "$TMP/genes2/report.html"; then ok "... and the report says what an N means"; else bad "report.html" "no word on the N of a gene"; fi
if [ -x "$LATE" ]; then
  if TESSERACT_MOSAIC=0 TESSERACT_SECOND_LAYER=0 TESSERACT_LAST_LINKS=0 TESSERACT_RING_PROOF=0 "$LATE" "$TMP/genes0" "$TMP/genes_R1.fq.gz" "$TMP/genes_R2.fq.gz" "$TMP/genes_again" 4 --rewrite > "$TMP/genes_again.log" 2>&1 \
     && bash "$(dirname "$0")/same_records.sh" --bytes "$TMP/genes0" "$TMP/genes_again" > /dev/null; then ok "late-steps: reads a letter that was taken back without loss"
  else bad "late-steps, a letter that was taken back" "$(tail -n 1 "$TMP/genes_again.log")"; fi
fi
rm -rf "$TMP"/genes*
export TESSERACT_P2_CIRC=verify TESSERACT_P2_ENDS=1 TESSERACT_P2_TIPS_LOWERCASE=1 TESSERACT_P2_SELF_QA=1 TESSERACT_LEDGER=1; opened "$TMP/open6" --meta $few --cut-at-n
unset TESSERACT_P2_CIRC TESSERACT_P2_ENDS TESSERACT_P2_TIPS_LOWERCASE TESSERACT_P2_SELF_QA TESSERACT_LEDGER
for v in "0 1 isolate" "2 3 --meta"; do
  read -r x y w <<< "$v"
  a=$(parted "$TMP/open$x" "$TMP/open$y" "$(least "$TMP/open$y")")
  if [ "$(letters "$TMP/open$x/contigs.fasta")" -gt 0 ] && [ "$a" = "same cut closed" ]; then ok "--cut-at-n ($w): the contigs of a run without it, parted at every N"
  else bad "--cut-at-n ($w)" "expected 'same cut closed', got '$a' ($(letters "$TMP/open$x/contigs.fasta") N without it)"; fi
  f="$TMP/open$y/scaffolds.fasta"
  if [ "$(letters "$f")" -gt 0 ] && { [ ! -e "$TMP/open$x/scaffolds.fasta" ] || cmp -s "$TMP/open$x/scaffolds.fasta" "$f"; }; then ok "... scaffolds.fasta keeps the N"
  else bad "--cut-at-n ($w)" "scaffolds.fasta is missing, holds no N, or is another one"; fi
done
if grep -q '_circular' "$TMP/open2/contigs.fasta" && ! grep -q '_circular' "$TMP/open3/contigs.fasta"; then ok "... a circle that is cut is linear"
else bad "--cut-at-n" "the ring: $(grep -h '_circular' "$TMP/open2/contigs.fasta" "$TMP/open3/contigs.fasta" | tr '\n' ' ')"; fi
if grep -q "too_short" "$TMP/open3/cut_at_n.tsv" && [ ! -e "$TMP/open2/cut_at_n.tsv" ] && ! grep -q cut_at_n "$TMP/open2/report.json"; then ok "... what is too short stands in cut_at_n.tsv, which a run without the option has not"
else bad "--cut-at-n" "cut_at_n.tsv does not list what is too short, or stands beside a run without the option"; fi
if [ "$(least "$TMP/open4")" = 1000 ] && awk -F_ '/^>/ && !/_short$/ && $4 < 1000 { bad = 1 } END { exit bad }' "$TMP/open4/contigs.fasta"; then ok "... --min-contig holds for the pieces"
else bad "--cut-at-n --min-contig 1000" "$(grep -c '>' "$TMP/open4/contigs.fasta") records, minimum $(least "$TMP/open4")"; fi
if [ -s "$TMP/open5/contigs.fasta" ] && [ "$(letters "$TMP/open5/contigs.fasta")" = 0 ] && ! grep -q _cut "$TMP/open5/contigs.fasta"; then ok "... nothing is cut where every letter is written"
else bad "--meta --cut-at-n" "$(letters "$TMP/open5/contigs.fasta") N, $(grep -c _cut "$TMP/open5/contigs.fasta") pieces"; fi
for v in 0 1 2 3 5 6 19; do
  if python3 "$CHECK" "$TMP/open$v" > "$TMP/open$v.check" 2>&1; then ok "... all files agree ($v)"; else bad "--cut-at-n, files of run $v" "$(tail -4 "$TMP/open$v.check")"; fi
done
# With --min-contig 1000 whole contigs are left out as well, with the option or without it: scaffolds.agp calls them unlisted, and no table has them.
a=$(python3 "$CHECK" -q "$TMP/open4")
if grep -qE ' 0 broken| 1 broken: agp.text_of_a_contig$' <<< "$a"; then ok "... all files agree (4)"; else bad "--cut-at-n, files of run 4" "$a"; fi
# The check has to see what is wrong: one thing at a time is spoilt in a copy of the run.
spoil () {   # spoil RULE WHAT FILE CHANGE, in a copy of $of. CHANGE is python: every(), first() or line() say which lines, sub() or drop what becomes of them
  rm -rf "$TMP/spoilt"; cp -r "$of" "$TMP/spoilt"
  python3 - "$TMP/spoilt/$3" "$4" <<'PY'
import re, sys
t = open(sys.argv[1]).read().splitlines()
def sub(old, new): return lambda l: re.sub(old, new, l, count=1)
def drop(l): return None
def line(n, do): t[n - 1:n] = [x for x in [do(t[n - 1])] if x is not None]
def every(where, do): t[:] = [x for x in (do(l) if re.search(where, l) else l for l in t) if x is not None]
def first(where, do): line(next((i for i, l in enumerate(t, 1) if re.search(where, l)), len(t) + 1), do)
exec(sys.argv[2])
open(sys.argv[1], "w").write("".join(l + "\n" for l in t))
PY
  if cmp -s "$of/$3" "$TMP/spoilt/$3"; then bad "check_outputs.py: $2" "nothing was changed"; return; fi
  python3 "$CHECK" "$TMP/spoilt" > "$TMP/spoilt.check" 2>&1
  if [ $? -eq 1 ] && grep -q "^  $1:" "$TMP/spoilt.check"; then ok "check_outputs.py sees $2"; else bad "check_outputs.py: $2" "no word of $1: $(tail -3 "$TMP/spoilt.check")"; fi
}
of=$TMP/open6
spoil agp.rebuilds_the_text "a piece one letter aside in the AGP" scaffolds.agp 'every("_cut2", sub(r"\t1\t([0-9]*)\t([+-])$", r"\t2\t\1\t\2"))'
spoil agp.rebuilds_the_text "a piece turned in the AGP" scaffolds.agp 'every("_cut2", sub("[+-]$", lambda m: "-" if m[0] == "+" else "+"))'
spoil agp.names_a_contig "a contig that was cut, named whole" scaffolds.agp 'every("_cut1", sub("_cut1", ""))'
spoil agp.no_hole "a lost gap row" scaffolds.agp 'first(r"\tN\t1\t", drop)'
spoil cut.no_n_left "an N in a piece" contigs.fasta 'line(2, sub("^....", "ACNT"))'
spoil cut.no_hole "an N that cut_at_n.tsv does not list" cut_at_n.tsv 'first(r"\tN\t-\tN", drop)'
spoil cut.table_beside "pieces without their table" cut_at_n.tsv 'every("", drop)'
spoil cut.name_of_the_piece "a piece with the depth of another contig" cut_at_n.tsv 'every("_cut1", sub("(_cov_)[0-9.]*(_cut1)", r"\g<1>1.0000\2"))'
spoil edits.names_a_contig "a table that names whole contigs" p2_edits.tsv 't.append("NODE_1_length_40000_cov_1.0000\tX\tlowercase\t0\t1\t1")'
of=$TMP/alln1
spoil all_n.no_small_letter "a small letter where each is to be N" contigs.fasta 'line(2, sub("^.....", lambda m: m[0].replace("N", "A").lower()))'
spoil all_n.letters_counted "an N that the report does not count" contigs.fasta 'line(2, sub("[ACGT]{3}", lambda m: m[0][0] + "N" + m[0][2]))'
spoil all_n.every_doubt_is_n "a letter in doubt that is no N" base_certainty.tsv 'first(r"\tmasked\t", sub("masked", "guess"))'
# The gaps of the same sample without the option (open2): one of an unknown length, with letters beside it that the reads do not prove, and an estimate.
of=$TMP/open2
if grep -qE $'\tU\t100\tscaffold\tyes\tpaired-ends$' "$of/scaffolds.agp" && grep -qE $'\tN\tscaffold\testimated\t[0-9]+\t[0-9.]+\t' "$of/gaps.tsv" && grep -qE $'\tN\tscaffold\tcounted\t-\t-\t' "$of/gaps.tsv"; then
  ok "scaffolds.agp and gaps.tsv tell an unknown gap from an estimate, and from letters beside it"
else bad "scaffolds.agp, gaps.tsv" "$(grep -v $'\tW\t' "$of/scaffolds.agp" | tail -4) / $(tail -4 "$of/gaps.tsv")"; fi
spoil agp.unknown_is_100 "an unknown gap that takes in the letters beside it" scaffolds.agp 'every(r"\tU\t100\t", sub(r"\tU\t100\t", r"\tU\t99\t"))'
spoil gaps.rows_of_the_agp "an estimate that is called unknown in the AGP" scaffolds.agp 'first(r"\tU\t100\t", sub(r"\tU\t100\t", r"\tN\t100\t"))'
spoil agp.gap_words "a gap type that AGP does not have" scaffolds.agp 'first(r"\tscaffold\tyes", sub(r"\tscaffold\tyes", r"\tunknown\tyes"))'
spoil agp.gap_words "a repeat without linkage" scaffolds.agp 'first(r"\tscaffold\tyes", sub(r"\tscaffold\tyes", r"\trepeat\tno"))'
spoil agp.no_hole "a gap row that is lost" scaffolds.agp 'every(r"\tU\t100\t", drop)'
spoil agp.gap_is_n "a gap over letters" scaffolds.agp 'first(r"\tW\t", sub(r"\tW\t[^\t]*\t1\t([0-9]*)\t\+$", r"\tN\t\1\tscaffold\tyes\tpaired-ends"))'
spoil gaps.rows_of_the_agp "a row that gaps.tsv does not have" gaps.tsv 'line(len(t), drop)'
spoil gaps.unknown_is_u "an unknown length that the table calls an estimate" gaps.tsv 'every(r"\tunknown\t", sub(r"\tunknown\t", r"\testimated\t"))'
spoil gaps.repeat_named "a repeat gap that names no repeat it could be checked by" gaps.tsv 'line(len(t), sub(r"\t-\t-\t-\t-$", r"\t-\t7\t-\t-"))'
rm -rf "$TMP"/open[0-9]* "$TMP"/alln[0-7]* "$TMP"/open_again* "$TMP/spoilt" "$TMP/spoilt.check"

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

# --- the start of the wiring step on request ---------------------------------
# TESSERACT_WIRING_DUMP writes graph and reads as that step finds them; the assembly stays the same to the letter.
mkdir -p "$TMP/wired" "$TMP/wiredump"
if TESSERACT_CORE_WIRING=1 run "$TMP/wired" && TESSERACT_CORE_WIRING=1 TESSERACT_WIRING_DUMP="$TMP/start" run "$TMP/wiredump" \
   && cmp -s "$TMP/wired/contigs.fasta" "$TMP/wiredump/contigs.fasta" && head -1 "$TMP/start.before.gfa" | grep -q "^H.k.[0-9]" \
   && grep -q "^S" "$TMP/start.before.gfa" && [ "$(head -1 "$TMP/start.reads")" = "24000 24000" ] && [ "$(count -l < "$TMP/start.reads")" = 24001 ]; then
  ok "TESSERACT_WIRING_DUMP writes the graph and the reads, and changes nothing"
else
  bad "TESSERACT_WIRING_DUMP" "files missing or not whole, or the assembly changed"
fi
mkdir -p "$TMP/wirebad"
if TESSERACT_CORE_WIRING=1 TESSERACT_WIRING_DUMP="$TMP/no/such/folder/x" run "$TMP/wirebad"; then
  bad "TESSERACT_WIRING_DUMP" "a file that cannot be written was no error"
elif grep -q "TESSERACT_WIRING_DUMP: could not write" "$TMP/wirebad.log"; then
  ok "TESSERACT_WIRING_DUMP says when it cannot write"
else
  bad "TESSERACT_WIRING_DUMP" "failed without saying why"
fi

printf "\n%d passed, %d failed\n" "$pass" "$fail"
[ "$fail" -eq 0 ]
