#!/usr/bin/env bash
# The bash runner (tesseract), driven with a stand-in engine so no assembly is needed:
#   - a GC / thin-data re-run moves aside only what the engine wrote, and a failed re-run puts the
#     first attempt back (runner_report-1);
#   - an option without its value is an error, not an endless loop (-6);
#   - `tesseract evaluate` reaches the engine (-5);
#   - the figure command is quoted for /bin/sh whatever the path holds (-7);
#   - the graph-figure summary line follows the engine's own status line (-3);
#   - a metagenome is assembled as one only by metatesseract, and then none of the checks for one genome run; `tesseract --meta` starts it;
#   - the engine's forecast of its memory reaches the terminal while the engine runs;
#   - a library check that fired in the engine, and a step it had to leave out, are warnings in the summary;
#   - the read check takes every form of FASTQ the engine reads, and still refuses files that do not pair;
#   - one run per output folder.
set -u
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
T=$(mktemp -d "${TMPDIR:-/tmp}/tesseract-runner.XXXXXXXX"); trap 'rm -rf "$T"' EXIT
while IFS= read -r v; do unset "$v"; done < <(compgen -e | grep '^TESSERACT_' || true)
fails=0
ok()  { printf 'PASS  %s\n' "$1"; }
bad() { printf 'FAIL  %s  %s\n' "$1" "${2:-}"; fails=$((fails+1)); }
chk() { if [ "$2" -eq 0 ]; then ok "$1"; else bad "$1" "${3:-}"; fi; }
limit() {   # limit SECONDS COMMAND...: status 124 when it had to be stopped, as timeout says it (a Mac has no timeout)
    python3 -c 'import subprocess, sys
try: sys.exit(subprocess.run(sys.argv[2:], timeout=float(sys.argv[1])).returncode)
except subprocess.TimeoutExpired: sys.exit(124)' "$@"
}

# Stand-in engine: logs gc_bias=5.00; the GC re-run is the call that has TESSERACT_GC_AWARE_REPEAT set
# (the runner's GC profile). FAIL_GC=1 makes that call fail. It needs its inputs to exist.
cat > "$T/engine" <<'ENG'
#!/usr/bin/env bash
if [ "${1:-}" = evaluate ]; then echo "ENGINE-EVALUATE $*"; exit 0; fi
if [ "${1:-}" = --version ]; then echo "TesserACT stand-in"; exit 0; fi
r1=""; r2=""; out=""; args="$*"
while [ $# -gt 0 ]; do case "$1" in -1) r1="$2"; shift 2 ;; -2) r2="$2"; shift 2 ;; -o) out="$2"; shift 2 ;; *) shift ;; esac; done
[ -d "$out" ] && printf '%s\n' "$args" > "$out/args"
[ -d "$out" ] && env | grep '^TESSERACT_' | sort > "$out/env"
[ -e "$r1" ] && [ -e "$r2" ] || { echo "error: input file not found: $r1"; exit 1; }
if [ -n "${SHORT_OF_MEMORY:-}" ]; then echo "[memory] WARNING: this run will need about 50.0 GB at its largest"; sleep 5; exit "$SHORT_OF_MEMORY"; fi
if [ -n "${TESSERACT_GC_AWARE_REPEAT:-}" ]; then
    [ "${FAIL_GC:-0}" = 1 ] && { echo "error: boom"; exit 1; }
    echo "[gc-repeat] gc_bias=1.00"; printf '>c\nACGT\n' > "$out/contigs.fasta"; echo second > "$out/marker"
else
    echo "[gc-repeat] gc_bias=5.00"; printf '>c\nACGT\n' > "$out/contigs.fasta"; echo first > "$out/marker"
fi
none='{}'; printf '%s\n' "${REPORT:-$none}" > "$out/report.json"; echo 'S	0	A' > "$out/assembly_graph.gfa"
[ "${FIGSTATUS:-}" = drawn ] && echo "<svg/>" > "$out/graph.svg"
[ -n "${ENGLOG:-}" ] && printf '%s\n' "$ENGLOG" >&2
echo "[graph-figure] status=${FIGSTATUS:-not_drawn} reason=\"stand-in\"" >&2
exit 0
ENG
chmod +x "$T/engine"
export TESSERACT_ASM="$T/engine"
mkfq() {
    local m=2; case "$1" in *r1*) m=1 ;; esac
    awk -v m=$m 'BEGIN { srand(1); for (i = 0; i < 200; i++) { s = ""; for (j = 0; j < 100; j++) s = s substr("ACGT", int(rand() * 4) + 1, 1)
        q = sprintf("%100s", ""); gsub(/ /, "I", q); printf "@r%d/%d\n%s\n+\n%s\n", i, m, s, q } }' > "$1"
}
RUN() { bash "$ROOT/tesseract" "$@"; }

# 1. -o . with the reads and a notes file in it: they stay put, the first attempt goes aside
mkdir "$T/p1"; ( cd "$T/p1" && mkfq r1.fq && mkfq r2.fq && echo n > notes.txt &&
    RUN -1 r1.fq -2 r2.fq -o . --genome-size 0.006 --graph-figure off >run.out 2>&1 ); rc=$?
ls "$T/p1" > "$T/p1.ls"
[ -s "$T/p1/r1.fq" ] && [ -s "$T/p1/r2.fq" ] && [ -s "$T/p1/notes.txt" ] && [ ! -e "$T/p1/attempt1_gc_default/r1.fq" ] && [ ! -e "$T/p1/attempt1_gc_default/notes.txt" ]
chk "GC re-run leaves the user's files in OUT" $? "$(tr '\n' ' ' < "$T/p1.ls")"
[ "$(cat "$T/p1/marker")" = second ] && [ "$(cat "$T/p1/attempt1_gc_default/marker")" = first ]
chk "GC re-run result is in OUT, first attempt in attempt1_gc_default/" $?
grep '^  FAIL' "$T/p1/SUMMARY.txt" | grep -qv 'report.json' && bad "no FAIL in summary" || ok "no FAIL in summary"

# 2. a failing GC re-run: first attempt restored, WARN, exit 0
mkdir "$T/p2"; mkfq "$T/p2/r1.fq"; mkfq "$T/p2/r2.fq"
( cd "$T/p2" && FAIL_GC=1 RUN -1 r1.fq -2 r2.fq -o o --genome-size 0.006 --graph-figure off >run.out 2>&1 ); rc=$?
grep -q "OK     exit status" "$T/p2/o/SUMMARY.txt" && [ "$(cat "$T/p2/o/marker")" = first ] && [ ! -d "$T/p2/o/attempt1_gc_default" ] && [ -s "$T/p2/o/attempt1_gc_default.failed.log" ]
chk "failed GC re-run keeps the first attempt" $? "rc=$rc $(ls "$T/p2/o" | tr '\n' ' ')"
grep -q 'WARN.*GC bias.*re-assembly failed' "$T/p2/o/SUMMARY.txt"; chk "failed GC re-run is a WARN" $?
grep '^  FAIL' "$T/p2/o/SUMMARY.txt" | grep -qv 'report.json' && bad "failed GC re-run is not a FAIL" || ok "failed GC re-run is not a FAIL"

# 3. an option with no value ends with an error, not a hang
for o in --evaluate --graph-figure --gc-robust -o -t; do
    limit 10 bash "$ROOT/tesseract" -1 a -2 b $o >/dev/null 2>&1; rc=$?
    [ "$rc" -ne 124 ] && [ "$rc" -ne 0 ]; chk "$o as the last argument is an error" $? "rc=$rc"
done
limit 10 bash "$ROOT/tesseract" check -1 a -2 b --gc-robust >/dev/null 2>&1; rc=$?
[ "$rc" -ne 124 ]; chk "check ... --gc-robust (no value) does not hang" $? "rc=$rc"

# 4. tesseract evaluate reaches the engine
RUN evaluate --contigs g.fa -o x 2>&1 | grep -q 'ENGINE-EVALUATE evaluate --contigs g.fa -o x'; chk "tesseract evaluate runs the engine's evaluate" $?

# 5. the figure command survives /bin/sh in the C locale, whatever the drawer's path holds
D="$T/dräw it's"; mkdir -p "$D"; printf '#!/bin/sh\necho drawn\n' > "$D/tesseract-draw-graph"; chmod +x "$D/tesseract-draw-graph"
cat > "$T/engine2" <<'ENG'
#!/usr/bin/env bash
[ "${1:-}" = --version ] && { echo "TesserACT stand-in"; exit 0; }
out=""; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift 2 ;; *) shift ;; esac; done
printf '>c\nACGT\n' > "$out/contigs.fasta"
sh -c "$TESSERACT_GRAPH_FIGURE_CMD" > "$out/fig.out" 2>&1
ENG
chmod +x "$T/engine2"; mkdir "$T/p5"; mkfq "$T/p5/r1.fq"; mkfq "$T/p5/r2.fq"
# the runner finds the drawer beside itself: copy it into a tree with the odd path
mkdir -p "$D/bin"; cp "$ROOT/tesseract" "$ROOT/scripts/tesseract-run" "$D/bin/"; cp "$D/tesseract-draw-graph" "$D/bin/tesseract-draw-graph"
( cd "$T/p5" && LC_ALL=C TESSERACT_ASM="$T/engine2" bash "$D/bin/tesseract" -1 r1.fq -2 r2.fq -o o --graph-figure on --gc-robust off --evaluate off >run.out 2>&1 )
grep -q '^drawn$' "$T/p5/o/fig.out"; chk "figure command with a non-ASCII path and a quote runs under sh in the C locale" $? "$(head -c 200 "$T/p5/o/fig.out" 2>/dev/null)"

# 6. the graph-figure summary line follows the engine's status
mkdir "$T/p6"; mkfq "$T/p6/r1.fq"; mkfq "$T/p6/r2.fq"
( cd "$T/p6" && FIGSTATUS=not_drawn RUN -1 r1.fq -2 r2.fq -o o --graph-figure on --gc-robust off --evaluate off >run.out 2>&1 )
grep -q 'WARN.*graph figure' "$T/p6/o/SUMMARY.txt" && ! grep -q 'OK.*graph figure' "$T/p6/o/SUMMARY.txt"
chk "not_drawn from the engine is a WARN, not 'drawn into report.html'" $?
( cd "$T/p6" && FIGSTATUS=drawn RUN -1 r1.fq -2 r2.fq -o o2 --graph-figure on --gc-robust off --evaluate off >run.out 2>&1 )
grep -q 'graph figure.*no report.html' "$T/p6/o2/SUMMARY.txt"; chk "drawn without a report.html says so" $? "$(grep 'graph figure' "$T/p6/o2/SUMMARY.txt")"

# macOS has bash 3.2: there "${A[@]}" of an empty list stops the script ("unbound variable").
bare=$(grep -nE '(^|[^+])"\$\{[A-Za-z_]+\[@\]\}"' "$ROOT/tesseract" "$ROOT/metatesseract" "$ROOT/scripts/tesseract-run" | grep -vE '^[^:]*:[0-9]+:[[:space:]]*#' || true)
chk "every list that may be empty is written for bash 3.2" "$([ -z "$bare" ]; echo $?)" "$bare"
# And there the bracket behind the pattern of a case ends the $( ) around it: the pattern needs a bracket on both sides.
bare=$(grep -nE '\$\([^)]*case [^)]* in +[^( ]' "$ROOT/tesseract" "$ROOT/metatesseract" "$ROOT/install.sh" "$ROOT"/scripts/tesseract-* | grep -vE '^[^:]*:[0-9]+:[[:space:]]*#' || true)
chk "every case inside \$( ) is written for bash 3.2" "$([ -z "$bare" ]; echo $?)" "$bare"
# tesseract-draw-graph names the figure after the folder the graph really lies in, without readlink -f, and a circle of links does not hold it.
mkdir -p "$T/draw/real run" "$T/draw/links"; echo S > "$T/draw/real run/g.gfa"
( cd "$T/draw/links" && ln -s "../real run/g.gfa" one && ln -s "$T/draw/links/one" two && ln -s b a && ln -s a b )
drawn=$(cd "$T/draw" && PLASTR_BIN=/bin/echo bash "$ROOT/scripts/tesseract-draw-graph" links/two o.svg 2>&1)
case "$drawn" in *"title=Assembly graph (real run)") ok=0 ;; *) ok=1 ;; esac
chk "tesseract-draw-graph follows links to the folder of the graph" $ok "$drawn"
mkdir -p "$T/draw/other/elsewhere"; ln -s elsewhere "$T/draw/other/real run"
drawn=$(cd "$T/draw" && CDPATH="$T/draw/other" PLASTR_BIN=/bin/echo bash "$ROOT/scripts/tesseract-draw-graph" "real run/g.gfa" o.svg 2>&1)
case "$drawn" in *"title=Assembly graph (real run)") ok=0 ;; *) ok=1 ;; esac
chk "tesseract-draw-graph is not led elsewhere by CDPATH" $ok "$drawn"
( cd "$T/draw" && PLASTR_BIN=/bin/echo limit 20 bash "$ROOT/scripts/tesseract-draw-graph" links/a o.svg > circle.out 2>&1 ); rc=$?
chk "tesseract-draw-graph is not held by a circle of links" "$([ $rc -ne 124 ]; echo $?)" "exit=$rc"
# 7. --meta: only when it is asked for, and without what is meant for one genome
mkdir "$T/p7"; mkfq "$T/p7/r1.fq"; mkfq "$T/p7/r2.fq"
( cd "$T/p7" && RUN -1 r1.fq -2 r2.fq -o m --meta --genome-size 5 --graph-figure off --evaluate off >run.out 2>&1 )
[ "$(tr ' ' '\n' < "$T/p7/m/args" | grep -cx -- --meta)" = 1 ]; chk "--meta reaches the engine once" $? "$(cat "$T/p7/m/args" 2>/dev/null)"
[ "$(cat "$T/p7/m/marker")" = first ] && [ ! -d "$T/p7/m/attempt1_gc_default" ]; chk "--meta: no second assembly for GC bias" $?
[ ! -d "$T/p7/m/attempt1_default_k" ]; chk "--meta: no second assembly because the genome looks too small" $?
grep -q '^  settings metagenome' "$T/p7/m/SUMMARY.txt"; chk "--meta: the summary says so" $? "$(grep '^  settings' "$T/p7/m/SUMMARY.txt")"
grep -qE '^  WARN +(size|depth|GC bias)' "$T/p7/m/SUMMARY.txt" "$T/p7/m/preflight.txt" && bad "--meta: no warning meant for one genome" "$(grep -hE '^  WARN +(size|depth|GC bias)' "$T/p7/m/SUMMARY.txt" "$T/p7/m/preflight.txt")" || ok "--meta: no warning meant for one genome"
( cd "$T/p7" && RUN -1 r1.fq -2 r2.fq -o i --genome-size 0.006 --graph-figure off --evaluate off >run2.out 2>&1 )
grep -q -- --meta "$T/p7/i/args" && bad "no --meta unless it is asked for" || ok "no --meta unless it is asked for"
grep -qi metagenome "$T/p7/i/SUMMARY.txt" && bad "an isolate is not called a metagenome" || ok "an isolate is not called a metagenome"
flags=$(sed -n '/kMetagenome\[\]/,/^};/p' "$ROOT/src/meta/meta_rules.cpp" | grep -oE 'TESSERACT_[A-Z0-9_]+' | sort -u)
clash=$(for f in $flags; do grep "^$f=" "$T/p7/m/env"; done)
[ -n "$flags" ] && [ -z "$clash" ]; chk "--meta: the runner sets none of the rules for metagenomes itself" $? "$clash"
grep -q '^TESSERACT_DEEP_NORM=30$' "$T/p7/i/env"; chk "an isolate keeps the runner's profile" $?
( cd "$T/p7" && RUN -1 r1.fq -2 r2.fq -o x --meta --organism ecoli >run3.out 2>&1 ); rc=$?
[ "$rc" -eq 2 ] && [ ! -e "$T/p7/x" ] && grep -q -- '--meta and --organism' "$T/p7/run3.out"; chk "--meta with an organism model is an error" $? "rc=$rc"

# 7a. metatesseract: the same without the option. What `tesseract --meta` hands over gets the same run, files and output; only the three lines of the summary
# that name the call say what they said before.
META() { bash "$ROOT/metatesseract" "$@"; }
( cd "$T/p7" && META -1 r1.fq -2 r2.fq -o n --genome-size 5 --graph-figure off --evaluate off >run4.out 2>run4.err )
cmp -s <(sed 's/ n / m /' "$T/p7/n/args") "$T/p7/m/args" && cmp -s "$T/p7/n/env" "$T/p7/m/env"; chk "metatesseract starts the engine as tesseract --meta does" $? "$(cat "$T/p7/n/args" 2>/dev/null)"
grep -q '^  settings metagenome (' "$T/p7/n/SUMMARY.txt" && grep -q '^  version  metatesseract ' "$T/p7/n/SUMMARY.txt"; chk "metatesseract: the summary names it" $? "$(sed -n '3,4p' "$T/p7/n/SUMMARY.txt")"
( cd "$T/p7" && rm -rf m2 && RUN -1 r1.fq -2 r2.fq -o m2 --meta --genome-size 5 --graph-figure off --evaluate off >run5.out 2>run5.err )
grep -q 'starting metatesseract' "$T/p7/run5.err" && [ "$(wc -l < "$T/p7/run5.err" | tr -d ' ')" = 1 ]; chk "tesseract --meta says so on the error output, in one line" $? "$(cat "$T/p7/run5.err")"
same=$(diff "$T/p7/run4.out" <(sed 's/m2/n/g' "$T/p7/run5.out") | grep '^[<>]' | grep -vE '^[<>]   (version|settings) |GB free|GB available')     # another program may fill the disk or the memory in between
[ -z "$same" ] && [ "$(ls -A "$T/p7/n")" = "$(ls -A "$T/p7/m2")" ]; chk "... and gives what metatesseract gives" $? "$same"
( cd "$T/p7" && META -1 r1.fq -2 r2.fq -o y --organism ecoli >run6.out 2>&1 ); rc=$?
[ "$rc" -eq 2 ] && [ ! -e "$T/p7/y" ] && grep -q 'for isolates' "$T/p7/run6.out"; chk "metatesseract with an organism model is an error" $? "rc=$rc"
META models list >"$T/p7/run7.out" 2>&1; [ $? -eq 2 ] && grep -q 'tesseract models' "$T/p7/run7.out"; chk "metatesseract has no models" $?
RUN --help | grep -qE -- '--meta|[Ii]n an isolate' && bad "tesseract --help is about isolates alone" || ok "tesseract --help is about isolates alone"
META --help | grep -qE -- '--meta|--organism|[Ii]n an isolate' && bad "metatesseract --help is about metagenomes alone" || ok "metatesseract --help is about metagenomes alone"
# The place for a step before the reads: it may put other files in their place, and what follows takes those.
mkdir -p "$T/place/scripts"; cp "$ROOT/scripts/tesseract-run" "$T/place/scripts/"
sed 's/^before_reads() { :; }$/before_reads() { cp "$R1" "$OUT\/kept_1.fq"; cp "$R2" "$OUT\/kept_2.fq"; R1="$OUT\/kept_1.fq"; R2="$OUT\/kept_2.fq"; }/' "$ROOT/metatesseract" > "$T/place/metatesseract"
( cd "$T/p7" && bash "$T/place/metatesseract" -1 r1.fq -2 r2.fq -o z --graph-figure off --evaluate off >run8.out 2>&1 )
grep -q -- '-1 z/kept_1.fq -2 z/kept_2.fq' "$T/p7/z/args"; chk "metatesseract: a step before the reads can give others" $? "$(cat "$T/p7/z/args" 2>/dev/null)"
sed 's/^before_reads() { :; }$/before_reads() { return 1; }/' "$ROOT/metatesseract" > "$T/place/metatesseract"
( cd "$T/p7" && bash "$T/place/metatesseract" -1 r1.fq -2 r2.fq -o z2 >run9.out 2>&1 ); [ $? -eq 2 ] && [ ! -e "$T/p7/z2/args" ]; chk "... and when it fails, nothing is assembled" $?
# One number for both programs, wherever it is written.
v=$(sed -n 's/.*kVersion = "\([^"]*\)".*/\1/p' "$ROOT/src/version.h")
say=$(RUN --version | head -1); say2=$(META --version | head -1); con=$(sed -n 's/^{% set version = "\([^"]*\)" %}.*/\1/p' "$ROOT/conda/meta.yaml"); cit=$(sed -n 's/^version: *"\{0,1\}\([^"]*\)"\{0,1\}$/\1/p' "$ROOT/CITATION.cff")
[ -n "$v" ] && [ "$say" = "TesserACT $v" ] && [ "$say2" = "$say" ] && [ "$con" = "$v" ] && [ "$cit" = "$v" ]; chk "one version: source, both commands, conda recipe, citation" $? "source $v, tesseract '$say', metatesseract '$say2', conda $con, citation $cit"

# 7b. --cut-at-n: it reaches the engine once, and the summary says what the engine did
cutlog='[cut-at-n] contigs=120 cut=5 pieces=9 letters_n=7 minimum=254 too_short=3 too_short_letters=88'
( cd "$T/p7" && ENGLOG=$cutlog RUN -1 r1.fq -2 r2.fq -o c --cut-at-n --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
[ "$(tr ' ' '\n' < "$T/p7/c/args" | grep -cx -- --cut-at-n)" = 1 ]; chk "--cut-at-n reaches the engine once" $? "$(cat "$T/p7/c/args" 2>/dev/null)"
grep -q '^  OK     cut at N  *5 of 120 contigs held an N and became 9 pieces, 7 N taken out; 3 pieces (88 letters) below 254 bases left out' "$T/p7/c/SUMMARY.txt"
chk "--cut-at-n: the summary counts the pieces and what was left out" $? "$(grep 'cut at N' "$T/p7/c/SUMMARY.txt")"
grep -q -- --cut-at-n "$T/p7/i/args" || grep -q 'cut at N' "$T/p7/i/SUMMARY.txt"; chk "nothing is cut unless it is asked for" $((! $?))
grep 'cut at N' "$T/p7/c/SUMMARY.txt" | grep -q 'lower case'; chk "... and no word of small letters where there are none" $((! $?))
lowlog='[second-look] small_letters=25 changed=4 open=3 read_now=2 two_real_letters=0 of_bridges=2 changed_there=0
[gene-veto] small_letters_in_a_stop_codon=9 stops_in_a_gene=2 taken_back=2 learned_from=70762 kinds=1
[base-certainty] written_n=1 table_rows=39
[base-certainty] small_letters=38 written in lower case instead of N (mode 2)'
( cd "$T/p7" && ENGLOG="$lowlog
$cutlog" RUN -1 r1.fq -2 r2.fq -o l --cut-at-n --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
grep -q 'cut at N .*lists them; letters in lower case are not cut at (with --uncertain-letters N each of them is an N, and so cut)$' "$T/p7/l/SUMMARY.txt"; chk "--cut-at-n beside small letters: the summary says that they are not cut at" $? "$(grep 'cut at N' "$T/p7/l/SUMMARY.txt")"
grep -q '^  OK     uncertain letters  *38 in lower case, 1 written N (base_certainty.tsv lists them); a second look on the finished text gave 4 another letter, and 2 that were N a letter$' "$T/p7/l/SUMMARY.txt"
chk "small letters: the summary counts them, and what the second look changed" $? "$(grep 'uncertain letters' "$T/p7/l/SUMMARY.txt")"
grep -q '^  OK     letters taken back  *2 uncertain letters would have ended a gene in its middle and are N instead' "$T/p7/l/SUMMARY.txt"; chk "... and those that would have broken a gene" $? "$(grep 'taken back' "$T/p7/l/SUMMARY.txt")"
alllog='[base-certainty] written_n=39 table_rows=40
[base-certainty] all_n=38 letters are N that would be in lower case without --uncertain-letters N'
( cd "$T/p7" && ENGLOG="$alllog" RUN -1 r1.fq -2 r2.fq -o u --uncertain-letters N --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
grep -q -- '--uncertain-letters N' "$T/p7/u/args"; chk "--uncertain-letters N reaches the engine" $? "$(cat "$T/p7/u/args" 2>/dev/null)"
grep -q '^  OK     uncertain letters  *every one is an N, as asked for: 39 in contigs.fasta, 38 of them would be in lower case without --uncertain-letters N (base_certainty.tsv lists them)$' "$T/p7/u/SUMMARY.txt"
chk "... and the summary counts them" $? "$(grep 'uncertain letters' "$T/p7/u/SUMMARY.txt")"
( cd "$T/p7" && ENGLOG="$alllog
$cutlog" RUN -1 r1.fq -2 r2.fq -o v --uncertain-letters N --cut-at-n --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
grep -q '^  OK     uncertain letters  *every one is an N, as asked for, and so taken out: 38 would be in lower case without --uncertain-letters N (cut_at_n.tsv lists them)$' "$T/p7/v/SUMMARY.txt" && ! grep 'cut at N' "$T/p7/v/SUMMARY.txt" | grep -q 'lower case'
chk "... and with --cut-at-n that they were taken out" $? "$(grep 'uncertain letters\|cut at N' "$T/p7/v/SUMMARY.txt")"

# 7c. --mode: it reaches the engine as it is, the summary names it, and the runner's profile sets none of its rules (they would count as set by hand)
( cd "$T/p7" && ENGLOG='[mode] name=bold rules=4 in_force=3' RUN -1 r1.fq -2 r2.fq -o b --mode bold --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
grep -q -- '--mode bold' "$T/p7/b/args"; chk "--mode bold reaches the engine" $? "$(cat "$T/p7/b/args" 2>/dev/null)"
grep -q '^  OK     mode  *bold, 3 of its 4 rules in force' "$T/p7/b/SUMMARY.txt"; chk "--mode: the summary names it" $? "$(grep ' mode ' "$T/p7/b/SUMMARY.txt")"
( cd "$T/p7" && ENGLOG='[mode] name=bold rules=0 in_force=0' RUN -1 r1.fq -2 r2.fq -o b0 --mode bold --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 )
grep -q '^  WARN   mode  *bold was asked for, but this version has no rule' "$T/p7/b0/SUMMARY.txt"; chk "--mode without a rule says so" $? "$(grep ' mode ' "$T/p7/b0/SUMMARY.txt")"
grep -q '^  [A-Z]*  *mode ' "$T/p7/i/SUMMARY.txt"; chk "no mode is named unless one is asked for" $((! $?))
tables=$(cat "$ROOT/src/isolate/isolate_rules.cpp" "$ROOT/src/meta/meta_rules.cpp")
for t in kConservative kBold kConservativeMeta kBoldMeta; do
    flags=$(printf '%s\n' "$tables" | sed -n "/$t\\[\\]/,/^};/p" | grep -oE 'TESSERACT_[A-Z0-9_]+' | sort -u)
    clash=$(for f in $flags; do grep "^$f=" "$T/p7/b/env" "$T/p7/m/env"; done)
    [ -n "$flags" ] && [ -z "$clash" ]; chk "the runner sets none of the rules of $t itself" $? "$clash"
done

# 8. files that a full disk cut, although the engine ended with status 0; a summary that cannot be written; the engine's own error
cat > "$T/engine8" <<'ENG'
#!/usr/bin/env bash
[ "${1:-}" = --version ] && { echo "TesserACT stand-in"; exit 0; }
out=""; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift 2 ;; *) shift ;; esac; done
printf '>c\nACGT\n' > "$out/contigs.fasta"; echo 'S	0	A' > "$out/assembly_graph.gfa"
printf '{"version": "0"%s\n' "${JSON_END-\}}" > "$out/report.json"; printf '<html>%s\n' "${HTML_END-</html>}" > "$out/report.html"
[ -z "${SUM_FULL:-}" ] || ln -s /dev/full "$out/SUMMARY.txt"
[ -z "${ENGINE_FAILS:-}" ] || { echo "error: write failed on o/report.html (contigs.fasta is complete)" >&2; exit 1; }
ENG
chmod +x "$T/engine8"; mkdir "$T/p8"; mkfq "$T/p8/r1.fq"; mkfq "$T/p8/r2.fq"
RUN8() { ( cd "$T/p8" && rm -rf o && env TESSERACT_ASM="$T/engine8" "$@" bash "$ROOT/tesseract" -1 r1.fq -2 r2.fq -o o --genome-size 0.000004 --graph-figure off --gc-robust off --evaluate off >run.out 2>&1 ); }
RUN8 A=1; rc=$?; [ "$rc" -eq 0 ] && ! grep -q FAIL "$T/p8/o/SUMMARY.txt"; chk "whole reports pass" $? "rc=$rc $(grep FAIL "$T/p8/o/SUMMARY.txt")"
RUN8 JSON_END=,; rc=$?; [ "$rc" -eq 1 ] && grep -q 'FAIL.*report.json' "$T/p8/o/SUMMARY.txt"; chk "a cut report.json is a FAIL, exit status 1" $? "rc=$rc"
RUN8 HTML_END=; rc=$?; [ "$rc" -eq 1 ] && grep -q 'FAIL.*report.html' "$T/p8/o/SUMMARY.txt"; chk "a cut report.html is a FAIL, exit status 1" $? "rc=$rc"
RUN8 ENGINE_FAILS=1; rc=$?; [ "$rc" -eq 1 ] && grep -q 'report.html (contigs.fasta is complete)' "$T/p8/o/SUMMARY.txt"; chk "the summary repeats the engine's error" $? "rc=$rc"
if [ -e /dev/full ]; then RUN8 SUM_FULL=1; rc=$?; [ "$rc" -eq 1 ]; chk "a SUMMARY.txt that cannot be written: exit status 1" $? "rc=$rc"; fi
# 9. the read check takes what the engine reads
mkdir "$T/p9"; mkfq "$T/p9/r1.fq"; mkfq "$T/p9/r2.fq"
form() {   # NAME AWK-PROGRAM WANTED-EXIT: both files through the program (m = 1 or 2), then the check
    local m rc; for m in 1 2; do awk -v m=$m "$2" "$T/p9/r$m.fq" > "$T/p9/f$m.fq"; done
    RUN check -1 "$T/p9/f1.fq" -2 "$T/p9/f2.fq" --genome-size 0.006 > "$T/p9/out" 2>&1; rc=$?
    [ "$rc" -eq "$3" ]; chk "read check: $1" $? "rc=$rc $(grep FAIL "$T/p9/out" | tr '\n' ' ')"
}
form "plain files pass" '{ print }' 0
form "mate names ending in .1 and .2 pass" 'NR % 4 == 1 { sub(/\/[12]$/, "." m) } { print }' 0
form "a tab in the header, repeated behind the +, passes" 'NR % 4 == 1 { h = substr($0, 2); $0 = $0 "\tBC:Z:ACGT" } NR % 4 == 3 { $0 = "+" h "\tBC:Z:ACGT" } { print }' 0
form "blank lines between records and at the end pass" '{ print } NR == 8 || NR == 800 { print ""; print "" }' 0
form "Windows line ends pass" '{ print $0 "\r" }' 0
form "Windows line ends pass with reads of 98 bases and blank lines" 'NR % 2 == 0 { $0 = substr($0, 1, 98) } { print $0 "\r" } NR == 8 { print "\r" }' 0
form "one read less is refused, also with .1 and .2" 'm == 2 && NR <= 4 { next } NR % 4 == 1 { sub(/\/[12]$/, "." m) } { print }' 1
form "names that differ in more than .1 and .2 are refused" 'NR % 4 == 1 { sub(/\/[12]$/, m == 1 ? ".1" : "x.2") } { print }' 1
form "a quality line that is too short is refused" 'NR == 8 { $0 = substr($0, 2) } { print }' 1

# 10. what the engine reports reaches the summary
R2='{"version": "x", "p2": {"r2": {"enabled": 1, "fired": 1, "deep_visible": {"mode": 1, "pairs_are": "input"}, "verdict": "VERDICT", "min_fr_fit": 0.25}, "r3": {"verdict": "other"}}}'
mkdir "$T/p10"; mkfq "$T/p10/r1.fq"; mkfq "$T/p10/r2.fq"
summary() { ( cd "$T/p10" && rm -rf "$1" && RUN -1 r1.fq -2 r2.fq -o "$@" --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 ); }   # the summary is in p10/NAME
REPORT="${R2/VERDICT/fired_outward_and_fr_fit}" summary fired
grep -q "WARN *library .*'fired_outward_and_fr_fit'" "$T/p10/fired/SUMMARY.txt"; chk "a library that is not FR is a warning" $? "$(grep -i library "$T/p10/fired/SUMMARY.txt")"
for v in pass off not_evaluated; do REPORT="${R2/VERDICT/$v}" summary $v; ! grep -qE "WARN +library" "$T/p10/$v/SUMMARY.txt"; chk "library check '$v' is no warning" $?; done
ENGLOG="      warning: step left out: base-certainty: not enough memory
      warning: step left out: second-layer: a read file could not be read" summary without
grep -q 'WARN *steps left out *base-certainty: not enough memory; second-layer: a read file could not be read.*more$' "$T/p10/without/SUMMARY.txt"; chk "steps the engine left out are a warning" $? "$(grep 'left out' "$T/p10/without/SUMMARY.txt")"
grep -q 'left out' "$T/p10/pass/SUMMARY.txt" && bad "no such warning when none was left out" || ok "no such warning when none was left out"
ENGLOG="      warning: 'r1.fq.gz' goes on with 512 zero bytes behind its last gzip member: padding, or ..." summary zeros
grep -q "WARN *gzip *'r1.fq.gz' goes on with 512 zero bytes" "$T/p10/zeros/SUMMARY.txt"; chk "zero bytes behind the reads are a warning" $? "$(grep zero "$T/p10/zeros/SUMMARY.txt")"
ENGLOG="      warning: memory limit: 0.41 GB were in use up to the graph building, more than ..." summary over
grep -q "WARN *memory limit *0.41 GB were in use" "$T/p10/over/SUMMARY.txt"; chk "a run above its memory limit is a warning" $? "$(grep -i memory "$T/p10/over/SUMMARY.txt")"

# 11. a genome size that is none is an error, in Mb it is taken
for g in abc 0 0.0 5000000 -5 5Mb; do
    RUN check -1 "$T/p10/r1.fq" -2 "$T/p10/r2.fq" --genome-size $g > "$T/p10/out" 2>&1; rc=$?
    [ "$rc" -eq 2 ] && grep -q 'size in Mb' "$T/p10/out"; chk "--genome-size $g is an error" $? "rc=$rc $(tail -n 1 "$T/p10/out")"
done
for g in 5 5.1 .5 0.006; do
    RUN check -1 "$T/p10/r1.fq" -2 "$T/p10/r2.fq" --genome-size $g > "$T/p10/out" 2>&1; rc=$?
    [ "$rc" -eq 0 ] && grep -q "x for a $g Mb genome" "$T/p10/out"; chk "--genome-size $g is taken" $? "rc=$rc $(grep depth "$T/p10/out")"
done
# 12. every awk runs in the C locale: with a decimal comma, mawk writes 100,00 and compares it as text
mkdir "$T/awk"; printf '#!/bin/sh\n[ "$LC_ALL" = C ] || echo "$LC_ALL" >> "%s"\nexec "%s" "$@"\n' "$T/awk.locales" "$(command -v awk)" > "$T/awk/awk"; chmod +x "$T/awk/awk"
{ LC_ALL=de_DE.UTF-8 PATH="$T/awk:$PATH" summary locale; } 2>/dev/null
[ -s "$T/p10/locale/SUMMARY.txt" ] && [ ! -e "$T/awk.locales" ]; chk "every awk of a run has the C locale" $? "$(sort "$T/awk.locales" 2>/dev/null | uniq -c | tr '\n' ' ')"
# 13. a mapper that fails is a warning, never silence
mkdir "$T/map"; printf '#!/bin/sh\nexit 1\n' > "$T/map/bwa"; chmod +x "$T/map/bwa"
PATH="$T/map:$PATH" summary nomap
grep -q 'WARN *map-back *bwa gave no alignments, NOT checked' "$T/p10/nomap/SUMMARY.txt"; chk "a mapper that fails: the map-back check says so" $? "$(grep map-back "$T/p10/nomap/SUMMARY.txt")"
# 14. a failed run names the log that is there
( cd "$T/p10" && FAIL_GC=1 RUN -1 r1.fq -2 r2.fq -o failed --genome-size 0.006 --gc-robust on --graph-figure off --evaluate off >run.out 2>&1 ); rc=$?
log="$(sed -n 's/.*FAIL *exit status *1 (see \(.*\)).*/\1/p' "$T/p10/failed/SUMMARY.txt")"
[ "$rc" -eq 1 ] && [ -n "$log" ] && grep -q boom "$T/p10/$log"; chk "a failed run names its log" $? "rc=$rc $(grep 'exit status' "$T/p10/failed/SUMMARY.txt")"
# 15. without scaffolds.fasta nobody has shown that the contigs are complete
grep -q 'scaffolds.fasta .*not written: no scaffold has a gap' "$T/p10/pass/SUMMARY.txt" && ! grep -q 'scaffolds.fasta .*complete' "$T/p10/pass/SUMMARY.txt"; chk "no scaffolds.fasta: the summary does not call the contigs complete" $? "$(grep scaffolds.fasta "$T/p10/pass/SUMMARY.txt")"
# 16. the forecast of the memory is shown while the engine runs, and again when the run ended without a result
mkdir "$T/pm"; ( cd "$T/pm" && mkfq r1.fq && mkfq r2.fq ); : > "$T/pm/run.out"
( cd "$T/pm" && SHORT_OF_MEMORY=137 RUN -1 r1.fq -2 r2.fq -o m --meta --graph-figure off --evaluate off >run.out 2>&1 ) & runner=$!
early=1; for _ in $(seq 60); do sleep 0.5; grep -q '^  WARN .*50.0 GB' "$T/pm/run.out" && { kill -0 "$runner" 2>/dev/null && [ ! -e "$T/pm/m/SUMMARY.txt" ] && early=0; break; }; kill -0 "$runner" 2>/dev/null || break; done
chk "too little memory is told while the engine still runs" "$early" "$(tail -3 "$T/pm/run.out")"
wait "$runner"; rc=$?
[ "$rc" -ne 0 ] && grep -q 'memory. WARNING.*50.0 GB' "$T/pm/m/SUMMARY.txt"; chk "and in the summary of a run that ended without a result" $? "rc=$rc"

# 16. one run per folder: a second one is refused while the first lives, and what a killed run left behind does not stop anybody
mkdir -p "$T/p10/held/.running"; echo "$$ ${HOSTNAME:-}" > "$T/p10/held/.running/pid"; echo first > "$T/p10/held/assembly.log"
( cd "$T/p10" && RUN -1 r1.fq -2 r2.fq -o held --genome-size 0.006 >run.out 2>&1 ); rc=$?
[ "$rc" -eq 2 ] && grep -q "another run (process $$) is writing into held" "$T/p10/run.out" && [ "$(cat "$T/p10/held/assembly.log")" = first ] && [ -d "$T/p10/held/.running" ]
chk "a folder that another run writes into is refused" $? "rc=$rc $(tail -n 1 "$T/p10/run.out")"
mkdir -p "$T/nops"; printf '#!/bin/sh\nexit 127\n' > "$T/nops/ps"; chmod +x "$T/nops/ps"
( cd "$T/p10" && PATH="$T/nops:$PATH" RUN -1 r1.fq -2 r2.fq -o held --genome-size 0.006 >run.out 2>&1 ); rc=$?
[ "$rc" -eq 2 ] && [ "$(cat "$T/p10/held/assembly.log")" = first ] && [ -d "$T/p10/held/.running" ]; chk "also on a machine without ps" $? "rc=$rc $(tail -n 1 "$T/p10/run.out")"
gone=$(bash -c 'echo $$'); echo "$gone ${HOSTNAME:-}" > "$T/p10/held/.running/pid"; mkdir "$T/p10/held/.running/after.$gone"
( cd "$T/p10" && RUN -1 r1.fq -2 r2.fq -o held --genome-size 0.006 >run.out 2>&1 ); rc=$?
[ "$rc" -eq 2 ] && [ "$(cat "$T/p10/held/assembly.log")" = first ]; chk "of two runs that find the same old mark one goes on" $? "rc=$rc $(tail -n 1 "$T/p10/run.out")"
rmdir "$T/p10/held/.running/after.$gone"
( cd "$T/p10" && RUN -1 r1.fq -2 r2.fq -o held --genome-size 0.006 --gc-robust off --graph-figure off --evaluate off >run.out 2>&1 ); rc=$?
[ -s "$T/p10/held/contigs.fasta" ] && [ ! -e "$T/p10/held/.running" ]; chk "the mark of a killed run does not stop the next one" $? "rc=$rc $(tail -n 1 "$T/p10/run.out")"
# 17. a read file that is not there: the message says so, and nothing else goes wrong
( cd "$T/p10" && RUN -1 r1.fq -2 none.fq -o nofile --genome-size 0.006 >run.out 2>&1 ); rc=$?
[ "$rc" -eq 1 ] && grep -q "FAIL *file *cannot read 'none.fq'" "$T/p10/run.out" && ! grep -q 'line [0-9]' "$T/p10/run.out"; chk "a missing read file is one plain message" $? "rc=$rc $(grep 'line [0-9]' "$T/p10/run.out")"

# 18. a run that goes on from a save point: the bias of the library, measured before the point, is said again by the engine; the second assembly
# starts anew, without the options of the save point; and the summary says where the run went on
cat > "$T/engine3" <<'ENG'
#!/usr/bin/env bash
[ "${1:-}" = --version ] && { echo "TesserACT stand-in"; exit 0; }
out=""; args="$*"; from=0; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift 2 ;; --continue-from) from=1; shift ;; *) shift ;; esac; done
echo "$args" >> "$out/calls"
[ "$from" = 1 ] && [ -n "${REFUSE:-}" ] && { echo "error: cannot continue from x: TESSERACT_EC_RELATIVE was asked before this point"; exit 1; }
echo "[gc-repeat] enabled=0 gc_bias=${BIAS:-5.00} eval_gc_bias=1"
[ "$from" = 1 ] && echo "[continue] from save point polished (after the polishing) of x: 1 MB read"
[ "$from" = 0 ] && [ -s "$out/save_point.polished" ] && { echo "[save-point] polished of an earlier run is whole and fits this one: to go on from it, give the same command with --continue-from $out"; sleep "${SLOW:-0}"; }
[ "$from" = 1 ] && [ -n "${OTHER:-}" ] && echo "[continue] warning: this engine is another"
[ -n "${CUT:-}" ] && { echo x > "$out/save_point.polished"; exit 1; }
printf '>c\nACGT\n' > "$out/contigs.fasta"; echo '{}' > "$out/report.json"; echo 'S	0	A' > "$out/assembly_graph.gfa"
ENG
chmod +x "$T/engine3"; mkdir "$T/p18"; mkfq "$T/p18/r1.fq"; mkfq "$T/p18/r2.fq"
GO() { ( cd "$T/p18" && TESSERACT_ASM="$T/engine3" bash "$ROOT/tesseract" -1 r1.fq -2 r2.fq --genome-size 0.006 --graph-figure off --evaluate off "$@" >run.out 2>&1 ); }
CUT=1 GO -o first --save-points all; GO -o second --continue-from first --continue-at polished --save-points all; rc=$?
[ "$(wc -l < "$T/p18/second/attempt1_gc_default/calls")" -eq 1 ] && grep -q -- '--continue-from first --continue-at polished' "$T/p18/second/attempt1_gc_default/calls" && [ -s "$T/p18/second/calls" ] &&
    ! grep -q -- '--continue\|polished\|first' "$T/p18/second/calls" && grep -q -- '--save-points all' "$T/p18/second/calls"
chk "a bias measured before the save point leads to the second assembly, and that one starts anew" $? "$(cat "$T/p18/second/calls" "$T/p18/run.out" | tail -n 5)"
GO -o first --continue-from first --gc-robust off
grep -q 'OK     continued *from save point polished' "$T/p18/first/SUMMARY.txt" && grep -q gc_bias=5.00 "$T/p18/first/assembly.before.log"; chk "going on in the same folder keeps the log of the first part, and the summary says so" $? "$(tail -n 3 "$T/p18/run.out")"
OTHER=1 GO -o third --continue-from first --gc-robust off; grep -q 'WARN   continued .*Another build' "$T/p18/third/SUMMARY.txt"; chk "another engine for the first part is a warning" $?
REFUSE=1 GO -o fourth --continue-from second; rc=$?
[ "$rc" -eq 1 ] && grep -q 'FAIL   save point .*cannot continue.*--gc-robust on' "$T/p18/fourth/SUMMARY.txt"; chk "a save point that is refused: the summary has the sentence, and what to do" $? "rc=$rc $(tail -n 3 "$T/p18/run.out")"
CUT=1 GO -o "fif th" --save-points polished; SLOW=5 CUT=1 GO -o "fif th" --save-points polished --gc-robust off       # cut off, begun anew, cut off again
line="$(sed -n 's/^ *WARN *the folder holds a save point.*: //p' "$T/p18/run.out")"
( cd "$T/p18" && TESSERACT_ASM="$T/engine3" bash -c "$line" > run2.out 2>&1 ); rc=$?
grep -q "OK     continued *from save point polished" "$T/p18/fif th/SUMMARY.txt" && [ "$(tail -n 1 "$T/p18/fif th/calls" | grep -c -- '--save-points polished.*--continue-from fif th')" -eq 1 ]
chk "the first command once more: the terminal says that a save point is there, with a command that goes on from it" $? "rc=$rc '$line' $(grep FAIL "$T/p18/run2.out")"

[ "$fails" -eq 0 ] && echo "check_runner: ALL PASSED" || echo "check_runner: $fails FAILED"
exit $((fails > 0))
