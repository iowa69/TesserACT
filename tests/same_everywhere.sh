#!/usr/bin/env bash
# same_everywhere.sh OUT_FILE : assembles the made-up reads of same_everywhere.py and writes the checksums of the reads
# and of every result to OUT_FILE. The file must be the same on every system (.github/workflows/ci.yml compares them).
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
out=$1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sum() { if command -v sha256sum > /dev/null 2>&1; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -c1-16; }
python3 "$here/tests/same_everywhere.py" "$work"
: > "$out"
for set in deep thin mixed; do      # mixed: the reads of thin as if they were a metagenome, by the other program
    of=$set; command=tesseract; [ $set != mixed ] || { of=thin; command=metatesseract; }
    for mate in 1 2; do gunzip -c "$work/${of}_$mate.fq.gz" > "$work/reads"; echo "$set reads_$mate $(sum "$work/reads")" >> "$out"; done
    "$here/$command" -1 "$work/${of}_1.fq.gz" -2 "$work/${of}_2.fq.gz" -o "$work/$set" -t 3 > "$work/$set.log" 2>&1 || { cat "$work/$set.log"; exit 1; }
    for f in contigs.fasta scaffolds.fasta assembly_graph.gfa ends.tsv replicons.tsv base_certainty.tsv; do
        [ ! -e "$work/$set/$f" ] || echo "$set $f $(sum "$work/$set/$f")" >> "$out"
    done
    # What was learned on the way, so that a difference says where it begins.
    { grep -h -E '^\[(repeat-joint-model|gc-repeat|copy-bases|end-solver)\]' "$work/$set/assembly.log" || true; } |
        sed -E 's/ ?(seconds|read|learn|solve|written|asked)=[0-9.]+s?//g; s/ seconds.*//' | sed "s/^/$set /" >> "$out"
    echo "$set contigs $(grep -c '^>' "$work/$set/contigs.fasta")" >> "$out"
done
cat "$out"
