#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Group chains by Hi-C under the allele conflict constraint. Reference check is an alarm only. Stops for D05, D06, D14.
source "$AS_REPO/stages/lib.sh"
ARGS=(--chroms "$AS_CHROMS" --ploidy "$AS_PLOIDY" --seedLen "$AS_SEED_LEN" --minWithin "$AS_MIN_WITHIN" --stats 10_groups/chain_stats.tsv --repeat 10_groups/chain_repeat.tsv --hemiDensity "${AS_HEMI_DENSITY:-5}" --flatGate "${AS_FLAT_GATE:-1.7}")
[ "$AS_HAP_FIRST" = "true" ] && ARGS+=(--hapFirst)
# a shared core broken out of a chain lends its Hi-C to the rest of that chain for clustering (hic_group.py --breaks)
[ -s 12_broken/breaks.txt ] && ARGS+=(--breaks 12_broken/breaks.txt $CL)
# settings.refine_chroms (D05): re-score the chains of oversized or unpaired groups by observed/expected Hi-C against each chromosome
if [ "${AS_REFINE_CHROMS:-false}" = "true" ]; then
  if [ "$AS_HAP_FIRST" = "true" ]; then ARGS+=(--refineChroms); else echo "refine_chroms is set but hap_first is not: it applies to haplotype-first grouping only, so it is ignored" >&2; fi
fi
# settings.allele_repair (D05, D06): with hap_first at ploidy 2, parts of groups whose alleles lie in another set are moved where Hi-C
# does not hold them, unpaired groups join the set their alleles name, and a set holding two chromosomes is split; final warnings either way
[ "${AS_ALLELE_REPAIR:-true}" = "true" ] || ARGS+=(--noAlleleRepair)
# depth keeps collapsed (2x) chains out of the hemizygous-like call; when collapsed it also sets shared chains' dosage
[ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/chain_class.tsv ] && ARGS+=(--classDepth 11_ont_chains/chain_class.tsv --hap "$AS_HAP")
if collapsed; then
  [ -s 10_groups/shared.txt ] || { if has_rows edits/shared.txt; then cp edits/shared.txt 10_groups/shared.txt; else cp 10_groups/shared.candidates.txt 10_groups/shared.txt; fi; }
  ARGS+=(--shared 10_groups/shared.txt --endLinks 10_groups/end_links.tsv)
  # settings.found_sets: a graph component with no seed and no Hi-C to any set becomes a chromosome set (D05)
  [ "${AS_FOUND_SETS:-true}" = "true" ] && ARGS+=(--foundSets)
fi
# Chains that are probably another organism's (D05): a report, which changes no group
if [ ! -f 10_groups/foreign.tsv ] && [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/chain_class.tsv ]; then
  FA=(12_broken/chains.fasta 11_ont_chains/chain_class.tsv 10_groups/chain_repeat.tsv 10_groups/alleles.pairs.tsv 10_groups/foreign.tsv --hap "$AS_HAP" --ploidy "$AS_PLOIDY" $CL)
  [ -s 10_groups/end_links.tsv ] && FA+=(--endLinks 10_groups/end_links.tsv); [ -s 10_groups/alleles.dovetails.tsv ] && FA+=(--dovetails 10_groups/alleles.dovetails.tsv)
  python3 "$S/review/foreign_chains.py" "${FA[@]}" > 10_groups/foreign.txt || { rm -f 10_groups/foreign.tsv; exit 1; }
fi
# settings.group_method: joint runs group_joint.py in its place, with the same outputs; the settings above are hic_group.py's. Above ploidy 2
# it takes the depth too, for the dosage of shared chains, and has been run on made-up genomes and one real build only: its log says so
IN=(12_broken/links.tsv 10_groups/alleles.pairs.tsv 12_broken/chains.fasta.fai 10_groups/groups)
if [ ! -s 10_groups/groups.tsv ]; then
  if [ "${AS_GROUP_METHOD:-cluster}" = "joint" ]; then
    JA=(--chroms "$AS_CHROMS" --ploidy "$AS_PLOIDY" --repeat 10_groups/chain_repeat.tsv); collapsed && JA+=(--shared 10_groups/shared.txt)
    [ -s 12_broken/chains.agp ] && [ -s 12_broken/pairs.tsv.gz ] && JA+=(--phaseJoins 12_broken/chains.agp 12_broken/pairs.tsv.gz --phaseBreaks .)
    [ -s 10_groups/alleles.blocks.tsv ] && JA+=(--alleleBlocks 10_groups/alleles.blocks.tsv)
    [ -s 10_groups/end_links.tsv ] && JA+=(--endLinks 10_groups/end_links.tsv)
    [ -s 12_broken/connector_chains.tsv ] && JA+=(--connectors 12_broken/connector_chains.tsv)
    [ -n "$CL" ] && JA+=($CL)   # the two sides of a unitig cut are a graph link (cut_links.py). No --breaks: shared cores take part in this grouping
    [ "$AS_PLOIDY" != 2 ] && [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/chain_class.tsv ] && JA+=(--classDepth 11_ont_chains/chain_class.tsv --hap "$AS_HAP")
    # one stretch assembled twice does not go on two haplotypes: the reads of all its places together say how many copies there are (D06)
    if [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/depth.windows.tsv ] && [ -s 10_groups/alleles.blocks.tsv ] && [ -s 10_groups/end_links.tsv ]; then
      JA+=(--copyDepth 11_ont_chains/depth.windows.tsv 10_groups/alleles.blocks.tsv $([ -s 10_groups/alleles.clipped.tsv ] && echo 10_groups/alleles.clipped.tsv) --hap "$AS_HAP")
    fi
    rm -f 10_groups/groups.dosage.tsv   # written only when a shared chain is in fewer haplotypes than its chromosome has
    python3 "$S/group_joint.py" "${IN[@]}" "${JA[@]}" | tee 10_groups/hic_group.log
  else
    python3 "$S/hic_group.py" "${IN[@]}" "${ARGS[@]}" | tee 10_groups/hic_group.log
  fi
fi
if [ "${AS_GROUP_METHOD:-cluster}" = "joint" ] && { [ ! -s 10_groups/groups.decisions.tsv ] || [ ! -s 10_groups/groups.review.tsv ]; }; then
  echo "Missing joint review tables. Reset 07_group before reusing this grouping." >&2
  exit 1
fi
# Compare physical ends before rescue or manual edits. Rebuild the case
# index even on a restart. Only the grouping-independent counts are cached.
if [ "${AS_GROUP_METHOD:-cluster}" = "joint" ] && [ -s 10_groups/end_links.tsv ] && [ -s 11_ont_chains/ont_vs_chains.paf.gz ] && [ -s 12_broken/pairs.tsv.gz ]; then
  JE=10_groups/groups.end_evidence.tsv
  JI=(12_broken/chains.fasta.fai 12_broken/pairs.tsv.gz 11_ont_chains/ont_vs_chains.paf.gz)
  for input in "${JI[@]}"; do
    if [ ! -s "$JE" ] || [ "$input" -nt "$JE" ]; then
      python3 "$S/junction_evidence.py" "${JI[@]}" "$JE"
      break
    fi
  done
  python3 "$S/group_junctions.py" 10_groups/groups 10_groups/end_links.tsv 10_groups/alleles.pairs.tsv "$JE" $CL
fi
# settings.hic_allele_rescue: chains left unassigned, placed by allele-ambiguous Hi-C; calls in 10_groups/groups.rescued.tsv (D04, D05).
# When it is off, the same step runs on a copy (10_groups/rescue_preview/) so that D05 sees what turning it on would place:
# that costs `reset 07_group`, since stages 05-06 made the pairs either way.
RP=(12_broken/pairs.rescued.tsv.gz 12_broken/pairs.tsv.gz 10_groups/alleles.pairs.tsv 10_groups/chain_repeat.tsv --blocks 10_groups/alleles.blocks.tsv --endLinks 10_groups/end_links.tsv); RT=""
[ -f 10_groups/alleles.dovetails.tsv ] && RP+=(--dovetails 10_groups/alleles.dovetails.tsv)   # work dirs from before 0.3.7 have none
[ -s 12_broken/connector_chains.tsv ] && RP+=(--connectors 12_broken/connector_chains.tsv)   # only for the column graph_to
[ -s 10_groups/alleles.clipped.tsv ] && RP+=(--clipped 10_groups/alleles.clipped.tsv)   # an arbitrary call beside the chain's own copy: a ready row in groups.near_copies.edits.tsv
[ -s 11_ont_chains/depth.windows.tsv ] && [ -n "$AS_HAP" ] && RP+=(--depthWindows 11_ont_chains/depth.windows.tsv --hap "$AS_HAP")   # copy call
# chains with a breakable 2x unique-read core get no haplotype; with collapsed sharing off there is no shared class to send them to
collapsed && [ -s 10_groups/hub_cores.tsv ] && RP+=(--hubCores 10_groups/hub_cores.tsv)
[ -n "$CL" ] && RP+=($CL)   # the two sides of a unitig cut count as a graph link (cut_links.py)
# pieces of a chain broken around a collapsed core: one chromosome for the unit, the core shared in it (rescue_groups.py --breaks)
[ -s 12_broken/breaks.txt ] && RP+=(--breaks 12_broken/breaks.txt)
# chains the D14 edits make shared are left to those edits (applied at stage 08); a shared row added later needs `reset 07_group` to reach the rescue
has_rows edits/group_edits.tsv && RP+=(--groupEdits edits/group_edits.tsv)
if hic_rescue; then
  [ -s 10_groups/groups.rescued.tsv ] || python3 "$S/rescue/rescue_groups.py" 10_groups/groups "${RP[@]}" | tee -a 10_groups/hic_group.log
  RT=10_groups/groups.rescued.tsv; GB=10_groups/groups.hic.tsv
elif [ -s 12_broken/pairs.rescued.tsv.gz ]; then
  if [ ! -s 10_groups/rescue_preview/groups.rescued.tsv ]; then
    mkdir -p 10_groups/rescue_preview; cp 10_groups/groups.tsv 10_groups/groups.chroms.tsv 10_groups/rescue_preview/
    python3 "$S/rescue/rescue_groups.py" 10_groups/rescue_preview/groups "${RP[@]}" > 10_groups/rescue_preview.txt
  fi
  RT=10_groups/rescue_preview/groups.rescued.tsv; GB=10_groups/groups.tsv
fi
# Short hubs (10_groups/shared.core.tsv) that miss a haplotype, judged against the finished groups: those where the graph forks to both haplotypes are shared
# here, the others get ready D14 rows. settings.place_cores: off shares none, all shares also those in no group. After the rescue, and at ploidy 2 only: above it a short hub's dosage has not been tested (D14)
if collapsed && [ "$AS_PLOIDY" = 2 ] && [ -s 10_groups/shared.core.tsv ] && [ ! -s 10_groups/groups.cores.tsv ]; then
  PC=(--propose --forks); case "${AS_PLACE_CORES:-forks}" in off) PC=(--propose);; all) PC=(--forks);; esac
  for x in edits:group_edits orderEdits:order_edits orderLinks:order_links tails:accepted_tails; do has_rows edits/${x#*:}.tsv && PC+=(--${x%:*} edits/${x#*:}.tsv); done
  [ -s 12_broken/chains.agp ] && PC+=(--agp 12_broken/chains.agp)
  python3 "$S/place_cores.py" 10_groups/groups 12_broken/links.tsv 10_groups/end_links.tsv 10_groups/shared.core.tsv 10_groups/chain_repeat.tsv --alleles 10_groups/alleles.pairs.tsv "${PC[@]}" $CL | tee -a 10_groups/hic_group.log
fi
# A chain held twice in one group (one haplotype's sequence twice): listed for D06 and D14, never changed here
if [ "$AS_PLOIDY" -ge 2 ] && [ -s 10_groups/alleles.blocks.tsv ]; then
  python3 "$S/review/group_copies.py" 10_groups/groups.tsv 10_groups/alleles.blocks.tsv $([ -s 10_groups/alleles.clipped.tsv ] && echo 10_groups/alleles.clipped.tsv) ${RT:+--rescued "$RT"} $([ -s 10_groups/groups.shared.tsv ] && echo --shared 10_groups/groups.shared.tsv) > 10_groups/group_copies.tsv
else rm -f 10_groups/group_copies.tsv   # a table from an earlier run at ploidy 2 is not this build's
fi
# Genes short of a copy in the groups, and how many the rescue places (D05); needs compleasm on the unitigs (stage 01)
if has_genes && [ ! -s 10_groups/genes_placed.txt ]; then
  python3 "$S/review/genes_placed.py" --genes "$GENES" --agp 12_broken/chains.agp --groups "${GB:-10_groups/groups.tsv}" --ploidy "$AS_PLOIDY" --out 10_groups/genes_placed.tsv ${RT:+--rescued "$RT"} $([ -s 10_groups/groups.cores.tsv ] && echo --cores 10_groups/groups.cores.tsv) $([ -s 10_groups/groups.shared.tsv ] && echo --shared 10_groups/groups.shared.tsv) > 10_groups/genes_placed.txt
fi
# Unplaced parts of the graph whose hubs hold two copies: what each carries, its chromosome, and ready D14 rows. Changes no group
if collapsed && [ "$AS_PLOIDY" -ge 2 ] && [ -s 10_groups/shared.core.tsv ] && [ ! -s 10_groups/groups.unplaced_hubs.tsv ]; then
  UH=(--ploidy "$AS_PLOIDY" $CL); [ -s 12_broken/connector_chains.tsv ] && UH+=(--connectors 12_broken/connector_chains.tsv); has_genes && UH+=(--genes "$GENES" --agp 12_broken/chains.agp)
  python3 "$S/review/unplaced_hubs.py" 10_groups/groups 10_groups/end_links.tsv 12_broken/links.tsv 10_groups/shared.core.tsv 10_groups/chain_repeat.tsv "${UH[@]}" | tee -a 10_groups/hic_group.log
fi
if has_ref; then
  B="${AS_BASELINE_AGP:-/dev/null}"
  python3 "$S/eval_groups.py" 10_groups/groups.tsv 12_broken/chains.agp "$UREF" "$B" > 10_groups/eval_groups.txt || { : > 10_groups/eval_groups.txt; echo "eval_groups.py failed; only an alarm, so continuing"; }   # empty: the report says so
fi
# Chains running through a collapsed fork cannot be seen until groups exist. A break costs a read mapping, so read this before spending time on order (D06).
if collapsed && [ -s 10_groups/groups.chroms.tsv ]; then python3 "$S/review/chain_forks.py" 12_broken/chains.agp "$UGFA" "$UCN" 10_groups/groups.tsv 10_groups/groups.chroms.tsv --hap "$AS_HAP" --windows 11_ont_chains/depth.windows.tsv > 10_groups/chain_forks.txt; fi
