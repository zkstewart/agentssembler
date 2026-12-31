#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Names, arms at bridges, a pre-build, one-sided tails and their tests, and the lost-route fork scan for D16's tangle check. Writes into 12_shared and 13_scaffold. Stops for D17, D15 (both only if collapsed) and D16: nothing is placed without edits/accepted_tails.tsv.
source "$AS_REPO/stages/lib.sh"
D=12_shared; T=13_scaffold; mkdir -p $T $D/pre
O=$D/order.tsv; GRP=$D/groups.tsv; [ -s $D/groups.edited.tsv ] && GRP=$D/groups.edited.tsv
# Hand names must end in _h<k> and be unique: stages 12-15 find each scaffold's haplotype and its homologs by that suffix
A=(--groups "$GRP" --chroms 10_groups/final.chroms.tsv --out $T/names.tsv --order "$O")
has_ref && A+=(--agp 12_broken/chains.agp --paf "$UREF")
if has_rows edits/names.tsv; then
  awk -F'\t' '$1!~/^#/ && NF{ if ($2 !~ /_h[0-9]+$/) { print "ERROR: edits/names.tsv: " $2 " does not end in _h<k> (a haplotype number)"; e=1 } if (n[$2]++) { print "ERROR: edits/names.tsv: " $2 " is used twice"; e=1 } } END{exit e}' edits/names.tsv >&2
  python3 "$S/auto_names.py" "${A[@]}" --pinned edits/names.tsv --check $D/names.check.tsv   # flip follows the order if it is written from its other end now
else
  rm -f $D/names.check.tsv; [ -s $T/names.tsv ] || python3 "$S/auto_names.py" "${A[@]}"
fi
# not a step: with no chain set aside as a repeat the file is empty, and right
if [ ! -e $T/repeat_chains.fasta ]; then python3 "$S/extract_repeat_chains.py" 07_chains2/repeat_chains.txt 06_chains/chains.fasta $T/repeat_chains.fasta.part; mv $T/repeat_chains.fasta.part $T/repeat_chains.fasta; fi
if collapsed; then
  AE=(); if has_rows edits/arms.tsv; then AE=(--edits edits/arms.tsv); fi   # arms chosen by hand (D15)
  step $D/choices.tsv python3 "$S/assign_arms2.py" --order "$O" --bridges $D/graph.bridges.tsv --ranked $T/bridges/choices.tsv --groups "$GRP" --links 12_broken/links.tsv --agp 12_broken/chains.agp --gfa "$UGFA" --paf 11_ont_chains/ont_vs_chains.paf.gz --out $D/choices.tsv --report $D/arm_report.tsv --depth $D/arm_depth.tsv --unused $D/arm_usage.tsv --twoX "$AS_TWO_X" --hap "$AS_HAP" --ploidy "$AS_PLOIDY" --minAllele "$AS_MIN_ALLELE" --maxPair "$AS_MAX_PAIR" --repeat 10_groups/chain_repeat.tsv "${AE[@]}"
else
  if has_rows edits/arms.tsv; then echo "ERROR: edits/arms.tsv is read only for collapsed samples: without collapsed, stage 10 takes the arm most reads go through" >&2; exit 1; fi
  [ -s $D/choices.tsv ] || cp $T/bridges/choices.tsv $D/choices.tsv
fi
BA=(--order "$O" --agp $D/chains.agp --links $D/end_links.tsv --choices $D/choices.tsv --stats $D/chain_stats.tsv --names $T/names.tsv --telomeres $D/telomeres.tsv --unitigs "$UFA" --extraUnplaced $T/repeat_chains.fasta --minWithin "$AS_MIN_WITHIN")
[ "${AS_ORDER_METHOD:-count}" = "count" ] && BA+=(--minConf 20)   # its confidences are on their own scale (D09)
[ -s 12_broken/connector_chains.tsv ] && BA+=(--connectors 12_broken/connector_chains.tsv)
grep -q $'\toverlap:' $D/order_links.tsv 2>/dev/null && BA+=(--curated $D/order_links.tsv)   # hand-made overlap joins (D10)
has_rows $D/order_homolog_junctions.tsv && BA+=(--homologJunctions $D/order_homolog_junctions.tsv)   # gaps placed by an accepted stage 3 proposal (D09)
if [ -s 12_broken/cut_links.tsv ]; then BA+=(--cutLinks 12_broken/cut_links.tsv); fi
printf '%s\n' "${BA[@]}" > $D/build_args.txt
step $D/pre/$AS_SAMPLE.junctions.tsv python3 "$S/build_scaffolds.py" "${BA[@]}" --out $D/pre/$AS_SAMPLE
# Hi-C gaps a swap of two chains between homologs would close, on the pre-build: a swap is a group edit and `reset 08_bridges`, cheapest now (D16, D13)
RS=(); [ -s 10_groups/groups.rescued.tsv ] && RS=(--rescued 10_groups/groups.rescued.tsv)
# Homologs written in opposite directions, on the pre-build: listed in edits/flip.txt at D16, stage 12 applies the flip before it maps reads (D12)
step $D/homolog_direction.tsv python3 "$S/review/homolog_direction.py" $D/pre/$AS_SAMPLE.agp "$USELF" $D/homolog_direction.tsv
# Ploidy 1: sequence the pre-build writes twice in one scaffold where the reads support one copy (both arms of a bubble): listed, never changed (D09, D16)
if [ "$AS_PLOIDY" -eq 1 ] && [ -n "${AS_HAP:-}" ]; then
  python3 "$S/review/placed_copies.py" $D/pre/$AS_SAMPLE.agp "$USELF" 12_broken/chains.agp 11_ont_chains/depth.windows.tsv --hap "$AS_HAP" > $D/placed_copies.tsv
else rm -f $D/placed_copies.tsv; fi
# Any ploidy: sequence the pre-build holds twice, both times at a gap (an overlap no link names, both arms of a bubble): listed, never changed (D16, D10)
DP=(); [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/depth.windows.tsv ] && DP=(--chains 12_broken/chains.agp --depth 11_ont_chains/depth.windows.tsv --hap "$AS_HAP"); { [ -z "${DP[*]}" ] || [ ! -s 11_ont_chains/raw_depth.windows.tsv ]; } || DP+=(--rawDepth 11_ont_chains/raw_depth.windows.tsv); GC=(--d04 08_final_chains/chains.agp --cuts 12_broken/unitig_cuts.tsv)
if [ ! -s $D/gap_copies.tsv ]; then "$AS_SAMTOOLS" faidx $D/pre/$AS_SAMPLE.fasta; python3 "$S/review/gap_copies.py" $D/pre/$AS_SAMPLE.agp $D/pre/$AS_SAMPLE.fasta "${DP[@]}" "${GC[@]}" > $D/gap_copies.tsv.tmp; mv $D/gap_copies.tsv.tmp $D/gap_copies.tsv; fi
# overlap:N rows: do the two chains' copies of the overlap differ, and which of them do the reads fit (D09, D10)
if has_rows $D/pre/$AS_SAMPLE.overlap_joins.tsv; then
  [ -s $D/overlap_copies.tsv ] || [ ! -s 11_ont_chains/ont_vs_chains.paf.gz ] || { python3 "$S/review/overlap_copies.py" $D/pre/$AS_SAMPLE.overlap_joins.tsv 12_broken/chains.fasta 11_ont_chains/ont_vs_chains.paf.gz "$AS_READS_LINK" --minimap2 "$AS_MINIMAP2" --seqkit "$AS_SEQKIT" --preset "$AS_READ_PRESET" --threads "$AS_THREADS" > $D/overlap_copies.tsv.part && mv $D/overlap_copies.tsv.part $D/overlap_copies.tsv || echo "overlap_copies.py failed"; }
else rm -f $D/overlap_copies.tsv; fi
step $D/rescue_swaps.tsv python3 "$S/review/rescue_swaps.py" $D/pre/$AS_SAMPLE.junctions.tsv $D/end_links.tsv $D/graph.bridges.tsv $D/rescue_swaps.tsv "${RS[@]}"
step $D/tails.tsv python3 "$S/make_tails.py" --order "$O" --junctions $D/pre/$AS_SAMPLE.junctions.tsv --placement $D/pre/$AS_SAMPLE.placement.tsv --links $D/end_links.tsv $CL --groups "$GRP" --chroms 10_groups/final.chroms.tsv --choices $D/choices.tsv --telomeres $D/telomeres.tsv --hic 12_broken/links.tsv --class 11_ont_chains/chain_class.tsv --agp 12_broken/chains.agp --gfa "$UGFA" --paf 11_ont_chains/ont_vs_chains.paf.gz --exclude 12_broken/connector_chains.tsv --out $D/tails.tsv --report $D/tail_report.tsv --twoX "$AS_TWO_X" --hap "$AS_HAP" --ploidy "$AS_PLOIDY" --maxDepth "$AS_MAX_DEPTH"
# Genes on each tail (D16): what a tail would add, from compleasm on the unitigs (stage 01)
if has_genes && [ -s $D/tails.tsv ] && [ ! -s $D/tail_genes.tsv ]; then python3 "$S/review/tail_genes.py" --genes "$GENES" --agp 12_broken/chains.agp --placement $D/pre/$AS_SAMPLE.placement.tsv --tails $D/tails.tsv --ploidy "$AS_PLOIDY" --out $D/tail_genes.tsv > $D/tail_genes.txt; fi
[ -s $D/pre/target.fasta ] || cat $D/pre/$AS_SAMPLE.fasta $D/pre/$AS_SAMPLE.unplaced.fasta > $D/pre/target.fasta
# D16 tangle check: placed or tail chains running through a 2x fork whose other exit reaches an unplaced 1x chain (a lost haplotype route).
if collapsed && [ ! -s $D/chain_forks.tsv ]; then
  python3 "$S/review/chain_forks.py" 12_broken/chains.agp "$UGFA" "$UCN" 10_groups/final.tsv 10_groups/final.chroms.tsv --hap "$AS_HAP" --windows 11_ont_chains/depth.windows.tsv --placement $D/pre/$AS_SAMPLE.placement.tsv --chainClass 11_ont_chains/chain_class.tsv --oneLo "$AS_ONE_LO" --oneHi "$AS_SHARED_LO" --tails $D/tails.tsv --scaffolds $D/pre/$AS_SAMPLE.agp --self "$USELF" > $D/chain_forks.tsv.tmp && mv $D/chain_forks.tsv.tmp $D/chain_forks.tsv
fi
# settings.raw_phase_early: do raw reads phase the arbitrary arms (D15)? The stage 13 test, run on the pre-build so that D15 can use it:
# raw reads >= 5 kb mapped to each haplotype's pre-build (shared sequence masked), then deleted. Costs a raw mapping (about 2.5 h on 292).
if collapsed && has_raw && [ "${AS_RAW_PHASE_EARLY:-false}" = "true" ] && [ ! -s $D/phase_reads.pre.tsv ] \
   && awk -F'\t' '$5=="bridge" && $11 ~ /^arbitrary/{f=1} END{exit !f}' $D/pre/$AS_SAMPLE.junctions.tsv; then
  python3 "$S/mask_shared.py" $D/pre/$AS_SAMPLE.agp $D/pre/target.fasta $D/pre/rawmask
  PP=(); SF=()
  for h in $(haps_of $D/pre/$AS_SAMPLE.agp); do map_stream $D/pre/raw.$h.paf.gz $D/pre/rawmask.$h.fasta -; PP+=($D/pre/raw.$h.paf.gz); SF+=(_$h); done
  python3 "$S/review/phase_reads.py" $D/pre/$AS_SAMPLE.agp 12_shared/chains.agp $D/pre/$AS_SAMPLE.junctions.tsv 12_shared/groups.tsv $D/phase_reads.pre.tsv.tmp --paf "${PP[@]}" --suffix "${SF[@]}"
  mv $D/phase_reads.pre.tsv.tmp $D/phase_reads.pre.tsv; rm -f $D/pre/raw.h*.paf.gz* $D/pre/rawmask.*
fi
# Genes on chains left unplaced and off every tail, with the lost routes leading to them (D16): what leaving them out costs
if has_genes && [ ! -s $D/unplaced_genes.tsv ]; then
  python3 "$S/review/tail_genes.py" --genes "$GENES" --agp 12_broken/chains.agp --placement $D/pre/$AS_SAMPLE.placement.tsv --ploidy "$AS_PLOIDY" --unplacedOut $D/unplaced_genes.tsv \
    $([ -s $D/tails.tsv ] && echo "--tails $D/tails.tsv") $([ -s $D/chain_forks.tsv ] && echo "--forks $D/chain_forks.tsv") > $D/unplaced_genes.txt
fi
if [ -s $D/tails.tsv ] && [ "$(grep -vc '^#' $D/tails.tsv)" -gt 0 ]; then
  step $D/tail_checks.tsv python3 "$S/rawreads/tail_checks.py" --tails $D/tails.tsv --chains 12_broken/chains.fasta --target $D/pre/target.fasta --names $T/names.tsv --class 11_ont_chains/chain_class.tsv --report $D/tail_report.tsv --junctions $D/pre/$AS_SAMPLE.junctions.tsv --hapDepth "$AS_HAP" --ploidy "$AS_PLOIDY" --minimap2 "$AS_MINIMAP2" --threads "$AS_THREADS" --out $D/tail_checks.tsv
fi
