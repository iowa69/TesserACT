#!/usr/bin/env bash
# same_records.sh [--bytes] A B: do two run folders hold the same assembly? For runs of the engine and of tools/late_steps_main.cpp.
# Lower case (bases without support at the end of a contig) and the rows of the edit table about it are left out, unless --bytes asks for the
# very same files: the audit of a new end needs the corrected reads, which no finished run holds. The order of the rows
# of the edit table is not compared either: inside one place it follows the strand that the contig was written on first.
bytes=0; [ "$1" = --bytes ] && { bytes=1; shift; }
a=$1; b=$2; bad=0
differ() { echo "same_records: $1 differs"; bad=1; }
for f in contigs.fasta scaffolds.fasta scaffolds.agp gaps.tsv assembly_graph.gfa base_certainty.tsv replicons.tsv p2_edits.tsv; do
  if [ ! -e "$a/$f" ] || [ ! -e "$b/$f" ]; then [ ! -e "$a/$f" ] && [ ! -e "$b/$f" ] || differ "$f (one of them has none)"
  elif [ $bytes = 1 ]; then cmp -s "$a/$f" "$b/$f" || differ "$f"
  elif [ $f = contigs.fasta ]; then cmp -s <(tr a-z A-Z < "$a/$f") <(tr a-z A-Z < "$b/$f") || differ "$f"
  elif [ $f = p2_edits.tsv ]; then cmp -s <(grep -vE $'\t(tips_lowercase|dropout_single\tweak_tip)\t' "$a/$f" | sort) <(grep -vE $'\t(tips_lowercase|dropout_single\tweak_tip)\t' "$b/$f" | sort) || differ "$f"
  else cmp -s "$a/$f" "$b/$f" || differ "$f"; fi
done
exit $bad
