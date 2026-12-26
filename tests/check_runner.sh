#!/usr/bin/env bash
# The bash runner (tesseract), driven with a stand-in engine so no assembly is needed:
#   - a GC / thin-data re-run moves aside only what the engine wrote, and a failed re-run puts the
#     first attempt back (runner_report-1);
#   - an option without its value is an error, not an endless loop (-6);
#   - `tesseract evaluate` reaches the engine (-5);
#   - the figure command is quoted for /bin/sh whatever the path holds (-7);
#   - the graph-figure summary line follows the engine's own status line (-3).
set -u
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
T=$(mktemp -d "${TMPDIR:-/tmp}/tesseract-runner.XXXXXXXX"); trap 'rm -rf "$T"' EXIT
while IFS= read -r v; do unset "$v"; done < <(compgen -e | grep '^TESSERACT_' || true)
fails=0
ok()  { printf 'PASS  %s\n' "$1"; }
bad() { printf 'FAIL  %s  %s\n' "$1" "${2:-}"; fails=$((fails+1)); }
chk() { if [ "$2" -eq 0 ]; then ok "$1"; else bad "$1" "${3:-}"; fi; }

# Stand-in engine: logs gc_bias=5.00; the GC re-run is the call that has TESSERACT_GC_AWARE_REPEAT set
# (the runner's GC profile). FAIL_GC=1 makes that call fail. It needs its inputs to exist.
cat > "$T/engine" <<'ENG'
#!/usr/bin/env bash
if [ "${1:-}" = evaluate ]; then echo "ENGINE-EVALUATE $*"; exit 0; fi
if [ "${1:-}" = --version ]; then echo "TesserACT stand-in"; exit 0; fi
r1=""; r2=""; out=""
while [ $# -gt 0 ]; do case "$1" in -1) r1="$2"; shift 2 ;; -2) r2="$2"; shift 2 ;; -o) out="$2"; shift 2 ;; *) shift ;; esac; done
[ -e "$r1" ] && [ -e "$r2" ] || { echo "error: input file not found: $r1"; exit 1; }
if [ -n "${TESSERACT_GC_AWARE_REPEAT:-}" ]; then
    [ "${FAIL_GC:-0}" = 1 ] && { echo "error: boom"; exit 1; }
    echo "[gc-repeat] gc_bias=1.00"; printf '>c\nACGT\n' > "$out/contigs.fasta"; echo second > "$out/marker"
else
    echo "[gc-repeat] gc_bias=5.00"; printf '>c\nACGT\n' > "$out/contigs.fasta"; echo first > "$out/marker"
fi
echo '{}' > "$out/report.json"; echo 'S	0	A' > "$out/assembly_graph.gfa"
[ "${FIGSTATUS:-}" = drawn ] && echo "<svg/>" > "$out/graph.svg"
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
    timeout 10 bash "$ROOT/tesseract" -1 a -2 b $o >/dev/null 2>&1; rc=$?
    [ "$rc" -ne 124 ] && [ "$rc" -ne 0 ]; chk "$o as the last argument is an error" $? "rc=$rc"
done
timeout 10 bash "$ROOT/tesseract" check -1 a -2 b --gc-robust >/dev/null 2>&1; rc=$?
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
mkdir -p "$D/bin"; cp "$ROOT/tesseract" "$D/bin/tesseract"; cp "$D/tesseract-draw-graph" "$D/bin/tesseract-draw-graph"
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
bare=$(grep -nE '(^|[^+])"\$\{[A-Za-z_]+\[@\]\}"' "$ROOT/tesseract" | grep -vE '^[0-9]+:[[:space:]]*#' || true)
chk "every list that may be empty is written for bash 3.2" "$([ -z "$bare" ]; echo $?)" "$bare"
[ "$fails" -eq 0 ] && echo "check_runner: ALL PASSED" || echo "check_runner: $fails FAILED"
exit $((fails > 0))
