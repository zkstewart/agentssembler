#!/bin/bash
# Run in PBS on the system holding the reads. Keep the resulting reads in the project.
# bash recruit.sh WORK UNITIGS.fa READS.fq.gz INPUT_DIRECTORY NEW_DIRECTORY
set -euo pipefail
umask 077
work=$1
inputs=$4
out=$5
mkdir "$out"
seqkit grep -j 3 -f "$inputs/units.txt" "$2" > "$out/units.fa"
test "$(grep -c '^>' "$out/units.fa")" = 18
select_names() {
    pigz -p 3 -dc "$1" | LC_ALL=C awk 'NR==FNR{a[$1]=1; next} $6 in a {print $1}' "$2" -
}
{
    select_names "$work/02_ont_map/ont_vs_unitigs.paf.gz" "$inputs/units.txt"
    select_names "$work/11_ont_chains/ont_vs_chains.paf.gz" "$inputs/chains.txt"
} | LC_ALL=C sort -u > "$out/names.txt"
test -s "$out/names.txt"
pigz -p 3 -dc "$3" | seqkit grep -j 2 -f "$out/names.txt" | seqkit fq2fa -j 1 > "$out/reads.fa"
seqkit seq -j 1 -n -i "$out/reads.fa" | LC_ALL=C sort > "$out/found.txt"
cmp "$out/names.txt" "$out/found.txt"
