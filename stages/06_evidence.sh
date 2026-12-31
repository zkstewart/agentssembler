#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Writes 12_broken, 11_ont_chains, 10_groups and one file in 16_validate; there is no 06_evidence directory (06_chains belongs to stage 04).
# Apply D04 breaks, restore arms if collapsed, then gather per-chain evidence: reads, alleles, Hi-C density, repeats, telomeres, end links, depth class.
source "$AS_REPO/stages/lib.sh"
mkdir -p 11_ont_chains 12_broken 10_groups 16_validate
[ -e 12_broken/breaks.txt ] || { if has_rows edits/chain_breaks.txt; then cp edits/chain_breaks.txt 12_broken/breaks.txt; else : > 12_broken/breaks.txt; fi; }
# D04 breaks marked inside fall inside a unitig: cut those unitigs into pieces first (split_unitigs.py), so every break is a junction.
# From here on the stages read the unitig-level files with the pieces (unitig_files in lib.sh).
BA=08_final_chains/chains.agp; BB=12_broken/breaks.txt
if awk '!/^#/ && $3=="inside"{f=1} END{exit !f}' 12_broken/breaks.txt; then
  if [ "$AS_PLOIDY" != 2 ]; then echo "ERROR: edits/chain_breaks.txt has inside breaks, which are for ploidy 2 only (ploidy $AS_PLOIDY): take them out (D04)" >&2; exit 1; fi
  [ -s 12_broken/unitig_cuts.tsv ] || python3 "$S/split_unitigs.py" 12_broken/breaks.txt 08_final_chains/chains.agp 00_inputs/unitigs.fasta 00_inputs/unitigs.gfa \
    03_unitig_align/unitigs_self.paf.gz 04_copynumber/copy_number.tsv 04_copynumber/depth.unitigs.tsv 04_copynumber/depth.windows.tsv \
    12_broken/unitigs 12_broken/unitig_cuts.tsv 12_broken/chains.split.agp 12_broken/breaks.split.txt --hap "$AS_HAP" \
    --refPaf 03_unitig_align/unitigs_vs_ref.paf.gz --genes "$GENES" > 12_broken/split_unitigs.log
  if [ -s 12_broken/unitig_cuts.tsv ]; then unitig_files; BA=12_broken/chains.split.agp; BB=12_broken/breaks.split.txt; fi
fi
U=$UFA; F=$UFA.fai
if [ ! -s 12_broken/chains.agp ]; then
  python3 "$S/break_chain.py" "$BB" "$BA" 09_hic_map/pairs.tsv.gz 12_broken "$U"
  if collapsed && [ -s 07_chains2/restored_arms.tsv ]; then
    python3 "$S/add_restored_arms.py" 07_chains2/restored_arms.tsv "$F" 12_broken/chains.agp 12_broken/restored_chains.tsv
    agp2fa 12_broken/chains.agp "$U" 12_broken/chains.fasta
  fi
  if [ "$AS_CONNECTORS" = "true" ]; then
    python3 "$S/restore_connectors.py" 12_broken/chains.agp "$UGFA" "$UCN" 07_chains2/repeat_chains.txt 12_broken/connectors.tsv --repeat "$AS_REPEAT"
    python3 "$S/add_restored_arms.py" 12_broken/connectors.tsv "$F" 12_broken/chains.agp 12_broken/connector_chains.tsv chain8
    agp2fa 12_broken/chains.agp "$U" 12_broken/chains.fasta
  fi
fi
if [ -s 12_broken/unitig_cuts.tsv ] && [ ! -s 12_broken/cut_links.tsv ]; then
  python3 "$S/cut_links.py" 12_broken/chains.agp 12_broken/unitig_cuts.tsv 12_broken/cut_links.tsv >> 12_broken/split_unitigs.log; unitig_files
fi
# The allele-ambiguous Hi-C pairs through the same breaks, whatever settings.hic_allele_rescue: stage 07 previews the rescue when it is off
if [ -s 09_hic_map/pairs.rescued.tsv.gz ] && [ ! -s 12_broken/pairs.rescued.tsv.gz ]; then
  python3 "$S/break_chain.py" "$BB" "$BA" 09_hic_map/pairs.rescued.tsv.gz 12_broken/rescue_lift "$U" --pairsOnly > /dev/null
  mv 12_broken/rescue_lift/pairs.tsv.gz 12_broken/pairs.rescued.tsv.gz; rm -rf 12_broken/rescue_lift
fi
[ -s 12_broken/chains.fasta.fai ] || "$AS_SAMTOOLS" faidx 12_broken/chains.fasta
map_paf 11_ont_chains/ont_vs_chains.paf.gz -x "$AS_READ_PRESET" -t "$AS_THREADS" --secondary=no 12_broken/chains.fasta "$AS_READS_LINK"
step 11_ont_chains/depth.windows.tsv python3 "$S/unitig_depth.py" 11_ont_chains/ont_vs_chains.paf.gz 12_broken/chains.fasta.fai 11_ont_chains/depth
step 10_groups/alleles.pairs.tsv python3 "$S/allele_table.py" 12_broken/chains.agp "$USELF" 10_groups/alleles "${CLIP[@]}"
step 10_groups/chain_stats.tsv python3 "$S/chain_stats.py" 12_broken/pairs.tsv.gz 12_broken/chains.fasta.fai 10_groups/alleles.pairs.tsv - 10_groups/chain_stats.tsv
step 10_groups/chain_repeat.tsv python3 "$S/chain_repeat.py" 12_broken/chains.fasta 10_groups/chain_repeat.tsv 20000 --windows 10_groups/chain_repeat.windows.tsv
[ -s 16_validate/telomeres.chains.tsv ] || python3 "$S/telomeres.py" 12_broken/chains.fasta --motif "$AS_MOTIF" --window "${AS_TEL_WINDOW:-20000}" --minCopies "${AS_TEL_MIN:-50}" > 16_validate/telomeres.chains.tsv
step 10_groups/end_links.tsv python3 "$S/chain_end_links.py" 12_broken/chains.agp "$UGFA" 11_ont_chains/ont_vs_chains.paf.gz 12_broken/chains.fasta.fai 10_groups/end_links.tsv
# Chain ends that are the same sequence with no graph link between them: listed for D06, D09 and D10; stage 09 reads it for neighbours written twice
if [ -n "${AS_HAP:-}" ] && [ ! -s 10_groups/unlinked_overlaps.tsv ]; then
  python3 "$S/review/unlinked_overlaps.py" 12_broken/chains.fasta 10_groups/end_links.tsv 11_ont_chains/depth.windows.tsv --hap "$AS_HAP" > 10_groups/unlinked_overlaps.tsv.tmp && mv 10_groups/unlinked_overlaps.tsv.tmp 10_groups/unlinked_overlaps.tsv || echo "unlinked_overlaps.py failed; only a list, so continuing"
fi
step 11_ont_chains/chain_class.tsv python3 "$S/chain_class.py" 11_ont_chains/depth.windows.tsv 12_broken/chains.fasta.fai 10_groups/chain_repeat.tsv 11_ont_chains/chain_class.tsv --oneLo "$AS_ONE_LO" --sharedLo "$AS_SHARED_LO" --sharedHi "$AS_SHARED_HI" --sharedOut 10_groups/shared.candidates.txt --agp 12_broken/chains.agp --gfa "$UGFA" --coreOut 10_groups/shared.core.tsv
# Collapsed hubs by unique-read depth, independent of groups (D06): a 2x core inside a chain whose median reads 1x
hubs_on && step 10_groups/hub_cores.tsv python3 "$S/review/hub_cores.py" 11_ont_chains/depth.windows.tsv 12_broken/chains.agp 11_ont_chains/chain_class.tsv 10_groups/hub_cores.tsv --sharedLo "$AS_SHARED_LO" --sharedHi "$AS_SHARED_HI" --gfa "$UGFA" $NOINSIDE
RW=02_ont_map/raw.windows.tsv; HE=(); [ -s $RW ] && HE=(--raw $RW --agp 12_broken/chains.agp --cuts 12_broken/unitig_cuts.tsv)
hubs_on && [ -s 10_groups/chain_repeat.windows.tsv ] && step 10_groups/hub_edges.tsv python3 "$S/review/hub_edges.py" 10_groups/hub_cores.tsv 10_groups/chain_repeat.windows.tsv 10_groups/hub_edges.tsv "${HE[@]}"
# The same for the breaks D04 made, on the chains before them: sequence and genes that a break beside a hub leaves out of one haplotype
if hubs_on && [ -s 12_broken/breaks.txt ] && [ -s 10_groups/hub_cores.d04.tsv ]; then
  step 10_groups/break_holes.tsv python3 "$S/review/break_holes.py" 10_groups/hub_cores.d04.tsv 08_final_chains/chains.agp 03_unitig_align/unitigs_self.paf.gz 10_groups/break_holes.tsv --breaks 12_broken/breaks.txt --genes "01_genes/${AS_LINEAGE:-none}/full_table_busco_format.tsv"
fi
# Copies of each chain by raw reads, for D14 (settings.raw_depth_early)
if [ -s $RW ] && [ -n "${AS_HAP:-}" ] && [ ! -s 11_ont_chains/raw_depth.tsv ]; then
  python3 "$S/rawreads/raw_depth.py" 12_broken/chains.agp 11_ont_chains/chain_class.tsv 11_ont_chains/depth.windows.tsv 11_ont_chains/raw_depth $RW --hap "$AS_HAP" --ploidy "$AS_PLOIDY" --cuts 12_broken/unitig_cuts.tsv > 11_ont_chains/raw_depth.log || { rm -f 11_ont_chains/raw_depth.tsv; echo "raw_depth.py failed; only a table, so continuing"; }
fi
# Connectors are candidates for bridges only. Their depth can look shared, and they have no Hi-C.
if [ -s 12_broken/connector_chains.tsv ]; then for f in shared.candidates.txt shared.core.tsv; do
  [ -e 10_groups/$f ] || continue
  { grep -vwFf <(cut -f1 12_broken/connector_chains.tsv) 10_groups/$f || true; } > 10_groups/$f.tmp; mv 10_groups/$f.tmp 10_groups/$f
done; fi
