#!/usr/bin/env bash
# Cut one place out of a sample: the read pairs of the place and 80 kb on both sides, and the true sequence there.
#   cut.sh NAME BAM REF CONTIG FROM TO [FLANK]
# The rules learn from what is around: with 20 or 40 kb the engine had too little to tell strays by, and this set showed nothing.
# BAM: all reads on the finished genome REF, sorted and indexed. Writes $PLACES/NAME/{R1.fastq.gz,R2.fastq.gz,ref.fa} and prints FROM and TO in
# ref.fa, for a line in list.tsv (run.py says what it means). A pair is taken with both reads if one of them lies there, so strays come along.
# The reads are not in git: a sample is somebody's, and the repository is public. $PLACES (default: ../../../places beside this tree) holds them.
set -euo pipefail
[ $# -ge 6 ] || { sed -n '2,8p' "$0" >&2; exit 2; }
name=$1 bam=$2 ref=$3 contig=$4 from=$5 to=$6 flank=${7:-80000}
places=${PLACES:-$(cd "$(dirname "$0")/../../.." && pwd)/places}
sam=${SAMTOOLS:-samtools}
[ ! -e "$places/$name" ] || { echo "$places/$name is there already" >&2; exit 1; }
size=$("$sam" view -H "$bam" | awk -F'\t' -v c="SN:$contig" '$1 == "@SQ" && $2 == c {print substr($3, 4)}')
[ -n "$size" ] || { echo "$contig is not in $bam" >&2; exit 1; }
a=$((from - flank)); b=$((to + flank)); [ $a -ge 1 ] || a=1; [ $b -le "$size" ] || b=$size
new=$places/.$name.$$; mkdir -p "$new"; trap 'rm -rf "${new:?}"' EXIT
"$sam" view "$bam" "$contig:$a-$b" | cut -f1 | sort -u > "$new/names"
"$sam" view -u -F 0x900 -N "$new/names" "$bam" | "$sam" collate -u -O - "$new/tmp" | "$sam" fastq -n -1 "$new/1" -2 "$new/2" -0 /dev/null -s /dev/null - 2> /dev/null
for r in 1 2; do     # the names of the reads tell the machine and the run: numbers instead
    awk -v r=$r 'NR % 4 == 1 {print "@p" (NR + 3) / 4 "/" r; next} NR % 4 == 3 {print "+"; next} {print}' "$new/$r" | gzip -9n > "$new/R$r.fastq.gz"
done
"$sam" faidx "$ref" "$contig:$a-$b" | awk -v n="$name" 'NR == 1 {print ">" n; next} {print}' > "$new/ref.fa"
rm -f "$new/names" "$new/1" "$new/2"
mv "$new" "$places/$name"; trap - EXIT
printf '%s\t%d\t%d\n' "$name" $((from - a + 1)) $((to - a + 1))
