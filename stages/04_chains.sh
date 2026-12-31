#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Non-redundant unitigs, then chains: first round, redundancy and dovetails, join verification, rule-based breaks. Writes 04_copynumber/copy_number.tsv, 05_nonredundant, 06_chains, 07_chains2, 08_final_chains. Stops for D03.
source "$AS_REPO/stages/lib.sh"
mkdir -p 05_nonredundant 06_chains 07_chains2 08_final_chains
U=00_inputs/unitigs.fasta; F=00_inputs/unitigs.fasta.fai; G=00_inputs/unitigs.gfa; R="$AS_READS_LINK"
step 04_copynumber/copy_number.tsv python3 "$S/copy_number.py" 04_copynumber/class_depth.tsv 03_unitig_align/unitigs_self.paf.gz 04_copynumber/copy_number --fai "$F" --hap "$AS_HAP" --repeat "$AS_REPEAT"
[ -s 05_nonredundant/kept.txt ] || awk -F'\t' '!/^#/ && $10=="keep"{print $1}' 04_copynumber/copy_number.tsv > 05_nonredundant/kept.txt
step 06_chains/chains.agp python3 "$S/build_chains.py" --keep 05_nonredundant/kept.txt --gfa "$G" --fai "$F" --out 06_chains/chains --unitigs "$U"
[ -s 06_chains/chains.fasta ] || agp2fa 06_chains/chains.agp "$U" 06_chains/chains.fasta
[ -s 06_chains/chains.fasta.fai ] || "$AS_SAMTOOLS" faidx 06_chains/chains.fasta
map_paf 06_chains/chains_self.paf.gz -x asm5 -c -t "$AS_THREADS" -K 200M -D --dual=no --secondary=yes -N 20 -p 0.3 06_chains/chains.fasta 06_chains/chains.fasta
map_paf 06_chains/ont_vs_chains.paf.gz -x "$AS_READ_PRESET" -t "$AS_THREADS" --secondary=no 06_chains/chains.fasta "$R"
step 06_chains/depth.windows.tsv python3 "$S/unitig_depth.py" 06_chains/ont_vs_chains.paf.gz 06_chains/chains.fasta.fai 06_chains/depth
step 07_chains2/kept2.txt python3 "$S/round2.py" 06_chains/chains.agp 06_chains/chains.fasta.fai 06_chains/depth.windows.tsv 06_chains/chains_self.paf.gz 05_nonredundant/kept.txt 07_chains2 --hap "$AS_HAP" --repeat "$AS_REPEAT"
[ -s 07_chains2/links.gfa ] || cat <(grep '^L' "$G") 07_chains2/dovetails.gfa > 07_chains2/links.gfa
step 07_chains2/chains.agp python3 "$S/build_chains.py" --keep 07_chains2/kept2.txt --gfa 07_chains2/links.gfa --fai "$F" --out 07_chains2/chains --unitigs "$U"
[ -s 07_chains2/chains.fasta ] || agp2fa 07_chains2/chains.agp "$U" 07_chains2/chains.fasta
[ -s 07_chains2/chains.fasta.fai ] || "$AS_SAMTOOLS" faidx 07_chains2/chains.fasta
map_paf 07_chains2/ont_vs_chains.paf.gz -x "$AS_READ_PRESET" -c -t "$AS_THREADS" --secondary=no 07_chains2/chains.fasta "$R"
step 07_chains2/joins.verify.tsv python3 "$S/verify_joins.py" 07_chains2/ont_vs_chains.paf.gz 07_chains2/chains.joins.tsv 07_chains2/joins.verify.tsv --links 07_chains2/links.gfa --inferred 07_chains2/dovetails.gfa
# Joins inside ribosomal DNA: an alignment there fits any copy, so a join the graph does not have rests on nothing (D03)
[ -e 07_chains2/joins.rdna.tsv ] || { python3 "$S/review/rdna_edges.py" 07_chains2/joins.verify.tsv 07_chains2/chains.fasta --window 100000 > 07_chains2/joins.rdna.tsv.part && mv 07_chains2/joins.rdna.tsv.part 07_chains2/joins.rdna.tsv; } || echo "rdna_edges.py failed"
if collapsed; then step 07_chains2/restored_arms.tsv python3 "$S/restore_arms.py" 04_copynumber/copy_number.tsv 07_chains2/kept2.txt 07_chains2/repeat_chains.txt "$G" 07_chains2/restored_arms.tsv --lo "$AS_RESTORE_LO" --hi "$AS_RESTORE_HI" --hap "$AS_HAP"; fi
# Does each join keep to one haplotype? Where the overlap is the same in both, reads that reach past it decide if there are any; the rest go to
# stage 05's trial grouping and D04. The reads are read once: about 1 min for 54 GB of FASTA, 26 min for 114 GB of FASTQ.gz.
PJ=""
if [ "$AS_PLOIDY" -ge 2 ]; then
  PJ=07_chains2/joins.phase.tsv
  step $PJ python3 "$S/join_phase.py" 07_chains2/chains.joins.tsv "$U" 03_unitig_align/unitigs_self.paf.gz $PJ --keep 07_chains2/kept2.txt --ploidy "$AS_PLOIDY" \
    --mapped 07_chains2/ont_vs_chains.paf.gz --agp 07_chains2/chains.agp --reads "$R" --seqkit "$AS_SEQKIT"
fi
# rule: under 3 spanning reads breaks the join, and so do reads that change haplotype there. edits/join_breaks.txt adds breaks, and `keep END END<TAB>reason` holds a join the rule would break.
[ -s 08_final_chains/chains.agp ] || rm -f 08_final_chains/breaks.txt
[ -e 08_final_chains/breaks.txt ] || { awk -F'\t' '!/^#/ && (FILENAME ~ /phase/ ? $6=="reads_switch" : $6<3) {print $3, ($4 ~ /\+$/ ? substr($4,1,length($4)-1)"-" : substr($4,1,length($4)-1)"+")}' 07_chains2/joins.verify.tsv $PJ > 08_final_chains/breaks.txt; }
if has_rows edits/join_breaks.txt && [ ! -s 08_final_chains/chains.agp ]; then
  awk -F'\t' -v OFS='\t' 'function k(s,  a){split(s, a, " "); return a[1] < a[2] ? a[1] " " a[2] : a[2] " " a[1]}
    NR==FNR {if (/^[ \t]*#/ || $0 !~ /[^ \t]/) next; sub(/^[ \t]+/, ""); if (sub(/^[Kk][Ee][Ee][Pp][ \t]+/, "")) $1 = "keep " $1; gsub(/ +/, " ", $1); sub(/ $/, "", $1)
      if ($1 !~ /^(keep )?[^ ]+[+-] [^ ]+[+-]$/) {print "ERROR: edits/join_breaks.txt: not two unitig ends with a space between and a tab after them: " $0 > "/dev/stderr"; bad=1; exit}
      if ($1 !~ /^keep /) {B[++n]=$1; next}; if ($2 !~ /[^ ]/) {print "ERROR: edits/join_breaks.txt: no reason for: " $1 > "/dev/stderr"; bad=1; exit}; K[k(substr($1, 6))]=$1; next}
    k($0) in K {used[k($0)]=1; next} !seen[$0]++ {print}
    END {if (bad) exit 1; for (i=1; i<=n; i++) if (!seen[B[i]]++) print B[i]; for (x in K) if (!(x in used)) print "edits/join_breaks.txt: the rule breaks no such join, so this row does nothing: " K[x] > "/dev/stderr"}' edits/join_breaks.txt 08_final_chains/breaks.txt > 08_final_chains/breaks.txt.part
  mv 08_final_chains/breaks.txt.part 08_final_chains/breaks.txt
fi
step 08_final_chains/chains.agp python3 "$S/build_chains.py" --keep 07_chains2/kept2.txt --gfa 07_chains2/links.gfa --fai "$F" --out 08_final_chains/chains --breaks 08_final_chains/breaks.txt --unitigs "$U"
[ -s 08_final_chains/chains.fasta ] || agp2fa 08_final_chains/chains.agp "$U" 08_final_chains/chains.fasta
[ -s 08_final_chains/chains.fasta.fai ] || "$AS_SAMTOOLS" faidx 08_final_chains/chains.fasta
