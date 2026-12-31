#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Hi-C to the final chains (09_hic_map), and the chimera table for D04 (10_groups/chain_breaks.tsv). This is the only Hi-C mapping (01_genes/ is compleasm on the unitigs, not Hi-C). About 1-2 h. Filters: MAPQ >= 1, NM < 3.
source "$AS_REPO/stages/lib.sh"
mkdir -p 09_hic_map 10_groups
cd 09_hic_map
ln -sfn ../08_final_chains/chains.fasta chains.fasta; ln -sfn ../08_final_chains/chains.fasta.fai chains.fasta.fai
# Decoys: unitigs of the high-copy chains that stage 04 set aside (07_chains2/repeat_chains.txt), organelles among them.
# Without them, chloroplast Hi-C reads land on nuclear plastid insertions as if unique: on 13Q010, 21,394 pairs at one
# point joined a chr9 and a chr5 chain and changed the grouping. Pairs touching a decoy are dropped.
[ -s pairs.tsv.gz ] && check_target pairs.tsv.gz chains.fasta
if [ ! -s pairs.tsv.gz ]; then
  guard
  [ -s targets.fasta ] || {
    awk '!/^#/{n=split($3,u,","); for(i=1;i<=n;i++){x=u[i]; sub(/[+-]$/,"",x); print x}}' ../07_chains2/repeat_chains.txt 2>/dev/null | sort -u > decoys.all.txt
    awk -F'\t' '!/^#/ && $5=="W"{print $6}' ../08_final_chains/chains.agp | sort -u | comm -23 decoys.all.txt - > decoys.txt
    cp chains.fasta targets.fasta.part
    if [ -s decoys.txt ]; then "$AS_SAMTOOLS" faidx ../00_inputs/unitigs.fasta -r decoys.txt | sed 's/^>/>decoy_/' >> targets.fasta.part; fi
    mv targets.fasta.part targets.fasta; rm -f decoys.all.txt
  }
  "$AS_BWA" index targets.fasta > bwa_index.log 2>&1
  "$AS_BWA" mem -5SP -t "$AS_THREADS" targets.fasta "../$AS_HIC_R1_LINK" "../$AS_HIC_R2_LINK" 2> bwa.log | "$AS_SAMBLASTER" 2> samblaster.log | "$AS_SAMTOOLS" view - -@ 4 -S -h -b -F 3340 -o HiC.bam.part
  mv HiC.bam.part HiC.bam
  # both ends MAPQ >= 1 and NM < 3, no decoy end, read 1's coordinates: HapHiC's filter_bam and the extraction in one pass
  "$AS_SAMTOOLS" view -@ 4 HiC.bam | python3 "$S/hic_pairs.py" --minMapq 1 --maxNM 3 2> pairs.log | gzip -1 > pairs.tsv.gz.part
  mv pairs.tsv.gz.part pairs.tsv.gz; target_sum chains.fasta > pairs.tsv.gz.target
fi
# Pairs with an allele-ambiguous end (MAPQ 0, every other hit on an allele partner), for settings.hic_allele_rescue. Made whatever the
# setting, at about 10 min for 50 M pairs, so that D04 can see whether grouping will need them (rescue_signal.txt) and turning the
# rescue on later costs no Hi-C pass. Alleles of these chains first.
if [ ! -s pairs.rescued.tsv.gz ]; then
  [ -s alleles08.pairs.tsv ] || python3 "$S/allele_table.py" ../08_final_chains/chains.agp ../03_unitig_align/unitigs_self.paf.gz alleles08 "${CLIP[@]}"
  "$AS_SAMTOOLS" view -@ 2 HiC.bam | python3 "$S/rescue/hic_rescue_pairs.py" alleles08.pairs.tsv pairs.rescued.tsv.gz.part 2> rescue.log
  mv pairs.rescued.tsv.gz.part pairs.rescued.tsv.gz
fi
cd ..
G=(); has_genes && G=(--genes "$GENES" --agp 08_final_chains/chains.agp)
python3 "$S/rescue/rescue_signal.py" 09_hic_map/pairs.tsv.gz 09_hic_map/pairs.rescued.tsv.gz 08_final_chains/chains.fasta.fai 09_hic_map/alleles08.pairs.tsv 09_hic_map/rescue_signal.tsv "${G[@]}" > 09_hic_map/rescue_signal.txt
# Collapsed hubs before D04, from stage 04's read mapping, so that their breaks go in with the chimera breaks and cost no remap at D06
if hubs_on; then
  step 07_chains2/depth.windows.tsv python3 "$S/unitig_depth.py" 07_chains2/ont_vs_chains.paf.gz 07_chains2/chains.fasta.fai 07_chains2/depth
  step 10_groups/hub_cores.d04.tsv python3 "$S/review/hub_cores.py" 07_chains2/depth.windows.tsv 07_chains2/chains.agp - 10_groups/hub_cores.d04.tsv --sharedLo "$AS_SHARED_LO" --liftAgp 08_final_chains/chains.agp --sharedHi "$AS_SHARED_HI" --gfa 00_inputs/unitigs.gfa $NOINSIDE
  # Edges with satellite beyond, where a fall of corrected reads is no end of the two copies; the raw reads of settings.raw_depth_early decide if they are there
  step 10_groups/chain_repeat.d04.windows.tsv python3 "$S/chain_repeat.py" 08_final_chains/chains.fasta 10_groups/chain_repeat.d04.tsv 20000 --windows 10_groups/chain_repeat.d04.windows.tsv
  HE=(); [ -s 02_ont_map/raw.windows.tsv ] && HE=(--raw 02_ont_map/raw.windows.tsv --agp 08_final_chains/chains.agp)
  step 10_groups/hub_edges.d04.tsv python3 "$S/review/hub_edges.py" 10_groups/hub_cores.d04.tsv 10_groups/chain_repeat.d04.windows.tsv 10_groups/hub_edges.d04.tsv "${HE[@]}"
  # What each break would leave out of the other haplotype, up to where its own unitig begins
  step 10_groups/break_holes.d04.tsv python3 "$S/review/break_holes.py" 10_groups/hub_cores.d04.tsv 08_final_chains/chains.agp 03_unitig_align/unitigs_self.paf.gz 10_groups/break_holes.d04.tsv --genes "$GENES"
fi
# Joins that change haplotype, for D04: every join the overlap and the reads left open is broken on a scratch layout and the pieces are
# grouped. Breaks taken from here go in with the chimera breaks and cost no remap; found at D06 they cost one.
if [ -s 07_chains2/joins.phase.tsv ]; then
  step 10_groups/chain_repeat.d04.tsv python3 "$S/chain_repeat.py" 08_final_chains/chains.fasta 10_groups/chain_repeat.d04.tsv 20000
  PT=(--chroms "$AS_CHROMS" --ploidy "$AS_PLOIDY" --repeat 10_groups/chain_repeat.d04.tsv "${CLIP[@]}")
  has_rows edits/join_breaks.txt && PT+=(--keep edits/join_breaks.txt)
  collapsed && PT+=(--depth 04_copynumber/depth.windows.tsv --sharedLo "$AS_SHARED_LO" --sharedHi "$AS_SHARED_HI")
  step 10_groups/phase_breaks.d04.tsv python3 "$S/phase_trial.py" 07_chains2/joins.phase.tsv 08_final_chains/chains.agp 09_hic_map/pairs.tsv.gz \
    03_unitig_align/unitigs_self.paf.gz 00_inputs/unitigs.fasta 00_inputs/unitigs.gfa 10_groups/phase_breaks.d04 "${PT[@]}"
fi
step 10_groups/chain_breaks.tsv python3 "$S/chain_breaks.py" 09_hic_map/pairs.tsv.gz 08_final_chains/chains.agp 10_groups/chain_breaks.tsv --dist "$AS_BREAK_DIST" --flank "$AS_BREAK_FLANK" --minSide "$AS_BREAK_MIN_SIDE"
# Joins that passed a longer overlap by, because it leads through a dropped unitig, and which way Hi-C leans there (D04). At ploidy 1 the second
# allele is dropped on purpose, and to pass it by means nothing.
if [ "$AS_PLOIDY" -ge 2 ]; then
  step 10_groups/join_routes.d04.tsv python3 "$S/join_routes.py" 08_final_chains/chains.agp 08_final_chains/chains.joins.tsv 07_chains2/links.gfa 09_hic_map/pairs.tsv.gz 10_groups/join_routes.d04.tsv \
    --repeat 07_chains2/repeat_chains.txt --contained 08_final_chains/chains.contained.tsv --window "$AS_BREAK_DIST"
fi
# Joins on a short overlap where a dropped unitig links the same two with longer ones and another length: the reads of stage 04 say which length is right (D04)
if [ -s 07_chains2/ont_vs_chains.paf.gz ]; then
  step 10_groups/join_skips.d04.tsv python3 "$S/join_skips.py" 08_final_chains/chains.agp 08_final_chains/chains.joins.tsv 07_chains2/links.gfa 00_inputs/unitigs.fasta.fai 07_chains2/chains.joins.tsv 07_chains2/ont_vs_chains.paf.gz 10_groups/join_skips.d04.tsv \
    --repeat 07_chains2/repeat_chains.txt --contained 08_final_chains/chains.contained.tsv
fi
