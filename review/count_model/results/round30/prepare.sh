#!/bin/bash
# From the repository root, bash review/count_model/results/round30/prepare.sh WORK NEW_DIRECTORY
# Use the same unsplit human_v2 stage 06 assembly as rounds 28 and 29.
set -euo pipefail
D=review/count_model
V=$D/results/round30
S=$1/12_broken/chains.fasta
O=$2
mkdir "$O"
mkdir "$O/inputs"
cp "$D/results/round28/human_v2.tsv" "$O/inputs/breaks.tsv"
cp "$D/results/round29/routes.tsv" "$O/inputs/routes.tsv"
awk '$NF=="check_pair" {print $1}' "$O/inputs/breaks.tsv" > "$O/inputs/chains.txt"
awk '$NF=="check_pair" {for (i=8; i<=19; i++) if (i==8 || i==9 || i>=18)
    print substr($i,1,length($i)-1)}' "$O/inputs/breaks.tsv" | LC_ALL=C sort -u > "$O/inputs/units.txt"
test "$(wc -l < "$O/inputs/chains.txt")" = 6
test "$(wc -l < "$O/inputs/units.txt")" = 18
python3 "$V/focus.py" "$S" "$O/inputs/breaks.tsv" > "$O/focus.fa"
c++ -O3 -pthread -std=c++17 "$D/unique_markers.cpp" -o "$O/unique"
for k in 31 21; do
    "$O/unique" "$O/focus.fa" "$S" "$k" 1 "$O/focus.fa" |
        awk 'NR>1 {print $1,$2,$3,$4,$5}' | gzip > "$O/inputs/$k.pos.gz"
done
