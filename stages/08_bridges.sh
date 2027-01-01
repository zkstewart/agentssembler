#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Apply group edits, write shared copies when collapsed, find graph bridges (up to `hops` steps) and rank them. Stops for D07.
source "$AS_REPO/stages/lib.sh"
D=12_shared; mkdir -p "$D" 13_scaffold/bridges
# only a collapsed sample gets shared copies: without them such a row would take the chain out of every group
if ! collapsed && has_rows edits/group_edits.tsv && awk -F'\t' '!/^#/ && ($2=="shared" || $2=="shared_in") {print "  " $1 "\t" $2 "\t" $3; e=1} END{exit !e}' edits/group_edits.tsv >&2; then
  echo "ERROR: edits/group_edits.tsv: these rows share a chain, and collapsed is false (D01), so no shared copies are made. Leave a chain with graph links at both ends unassigned: this stage can use it as the path in each haplotype. Give one linked at one end, such as a telomeric tip, to one haplotype with a \`group\` row; the other lacks it (D14)" >&2; exit 1
fi
if has_rows edits/group_edits.tsv; then python3 "$S/apply_group_edits.py" 10_groups/groups edits/group_edits.tsv 10_groups/final 12_broken/chains.agp --alleles 10_groups/alleles.pairs.tsv --repeat 10_groups/chain_repeat.tsv --depth 10_groups/alleles.blocks.tsv 11_ont_chains/depth.windows.tsv $CL; else for x in tsv chroms.tsv; do cp 10_groups/groups.$x 10_groups/final.$x; done; for x in shared dosage; do [ -s 10_groups/groups.$x.tsv ] && cp 10_groups/groups.$x.tsv 10_groups/final.$x.tsv || true; done; rm -f 10_groups/final.edit_conflicts.tsv 10_groups/final.with_moved.tsv 10_groups/final.edit_cores.tsv 10_groups/final.dropped.txt; fi
if collapsed; then
  [ -s $D/groups.tsv ] || python3 "$S/make_shared_copies.py" 10_groups/final 12_broken/chains.agp 12_broken/chains.fasta.fai 12_broken/pairs.tsv.gz 10_groups/end_links.tsv 10_groups/chain_stats.tsv 16_validate/telomeres.chains.tsv $D $CL $([ -s 10_groups/groups.cores.tsv ] && echo --cores 10_groups/groups.cores.tsv) $(has_rows edits/group_edits.tsv && echo --edits edits/group_edits.tsv) > $D/copies.log 2>&1
else
  cp 10_groups/final.tsv $D/groups.tsv
  ln -sfn ../12_broken/chains.agp $D/chains.agp; ln -sfn ../12_broken/chains.fasta.fai $D/chains.fasta.fai; ln -sfn ../12_broken/pairs.tsv.gz $D/pairs.tsv.gz
  ln -sfn ../10_groups/end_links.tsv $D/end_links.tsv; ln -sfn ../10_groups/chain_stats.tsv $D/chain_stats.tsv; ln -sfn ../16_validate/telomeres.chains.tsv $D/telomeres.tsv
fi
# chains a `drop` row takes out altogether (D06): without graph links they are no bridge, tip or tail
if [ -s 10_groups/final.dropped.txt ]; then
  awk -F'\t' 'NR==FNR{d[$1]=1; next} /^#/ || !(substr($1,1,length($1)-1) in d || substr($2,1,length($2)-1) in d)' 10_groups/final.dropped.txt $D/end_links.tsv > $D/end_links.tsv.part && mv $D/end_links.tsv.part $D/end_links.tsv
fi
# settings.hic_allele_rescue: rescued pairs for ordering the chains rescue_groups.py placed. Kept apart from pairs.tsv.gz, which holds
# unique pairs only: stage 09 orders on both, and stage 15 validates on unique pairs alone.
if hic_rescue && [ -s 10_groups/groups.rescued.tsv ] && [ ! -s $D/pairs.rescue_order.tsv.gz ]; then
  python3 "$S/rescue/project_rescued.py" $D/groups.tsv 12_broken/pairs.rescued.tsv.gz 10_groups/alleles.blocks.tsv 10_groups/groups.rescued.tsv $D/pairs.rescue_order.tsv.gz 2> $D/projected.log
fi
# again after the group edits (D06, D14), shared copies included: listed for D07 and D09
if [ "$AS_PLOIDY" -ge 2 ] && [ -s 10_groups/alleles.blocks.tsv ]; then
  python3 "$S/review/group_copies.py" $D/groups.tsv 10_groups/alleles.blocks.tsv $([ -s 10_groups/alleles.clipped.tsv ] && echo 10_groups/alleles.clipped.tsv) $([ -s 10_groups/groups.rescued.tsv ] && echo --rescued 10_groups/groups.rescued.tsv) > $D/group_copies.tsv
else rm -f $D/group_copies.tsv
fi
step $D/graph.bridges.tsv python3 "$S/chain_bridges.py" $D/end_links.tsv $D/groups.tsv $D/graph --hops "$AS_HOPS" $CL
if collapsed; then step $D/base.bridges.tsv python3 "$S/assign_arms.py" prepare $D/graph.bridges.tsv $D/base.bridges.tsv; B=$D/base.bridges.tsv; else B=$D/graph.bridges.tsv; fi
BR=13_scaffold/bridges
BR_INPUTS=("$B" 10_groups/end_links.tsv 12_broken/chains.fasta 11_ont_chains/ont_vs_chains.paf.gz "$AS_READS_LINK")
BR_TOOLS=(--preset "$AS_READ_PRESET" --minimap2 "$AS_MINIMAP2" --seqkit "$AS_SEQKIT" --threads "$AS_THREADS")
step "$BR/choices.tsv" python3 "$S/choose_bridges.py" "${BR_INPUTS[@]}" "$BR" "${BR_TOOLS[@]}" --agp 12_broken/chains.agp
rm -f "$BR/reads.fasta"
# Extending overlaps changes the competing targets and read pool. Keep
# the independent remap out of the observation counts used by stage 10.
if [ "${AS_GROUP_METHOD:-cluster}" = joint ] || [ "${AS_ORDER_METHOD:-count}" = count ]; then
  step "$BR/outer/anchors.tsv" python3 "$S/choose_bridges.py" "${BR_INPUTS[@]}" "$BR/outer" "${BR_TOOLS[@]}" --auditChoices "$BR/choices.tsv" --agp 12_broken/chains.agp
  rm -f "$BR/outer/reads.fasta"
fi
# Two ends with a graph link of 5 kb or more and a path too: the builder takes the link. The reads for each way, for the reports of stages 09 to 11 (D09)
if [ ! -s "$BR/direct.tsv" ]; then
  python3 "$S/direct_or_path.py" "${BR_INPUTS[@]}" "$BR/direct" --ranked "$BR/choices.tsv" --out "$BR/direct.tsv" $CL "${BR_TOOLS[@]}" || echo "direct_or_path.py failed: $BR/direct.tsv, if there, names the pairs without their reads"
  rm -f "$BR/direct/reads.fasta"
fi
