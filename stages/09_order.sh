#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Order each chromosome's groups in parallel by Hi-C with graph links and telomeres as near-hard constraints; then stage 3 proposes orders
# from the homologs where Hi-C is blind. Reference check is an alarm. Writes into 12_shared. Stops for D09, D10.
source "$AS_REPO/stages/lib.sh"
D=12_shared
# Chains that edits/order_edits.tsv unplaces or adds by hand are out of the groups before the search (D09): one that stays in holds a place, and its
# neighbours' confidences rest on it. GS: the groups the search gets. An order made from other groups is made again.
GS=$D/groups.tsv
if has_rows edits/order_edits.tsv && awk -F'\t' '!/^#/ && $2 ~ /^(unplace|append|prepend)$/{f=1} END{exit !f}' edits/order_edits.tsv; then
  GS=$D/order_groups.tsv; python3 "$S/apply_order_edits.py" --takeOut edits/order_edits.tsv $D/groups.tsv $GS.new
  cmp -s $GS.new $GS || rm -rf $D/order.raw.tsv $D/order_links.base.tsv $D/order_junctions.tsv $D/by_chrom/c*
  mv $GS.new $GS
elif [ -e $D/order_groups.tsv ]; then rm -rf $D/order_groups.tsv $D/order.raw.tsv $D/order_links.base.tsv $D/order_junctions.tsv $D/by_chrom/c*; fi
step $D/order_links.base.tsv python3 "$S/make_order_links.py" $GS $D/end_links.tsv $D/graph.bridges.tsv $D/order_links.base.tsv $CL $([ -s 10_groups/alleles.pairs.tsv ] && echo --alleles 10_groups/alleles.pairs.tsv)
{ cat $D/order_links.base.tsv; if has_rows edits/order_links.tsv; then python3 "$S/resolve_utg.py" 12_broken/chains.agp edits/order_links.tsv --keep 3; fi; } > $D/order_links.tsv
# hand links written before D04 broke a chain can name the wrong piece, and they outrank the true link: listed for D09
if has_rows edits/order_links.tsv; then python3 "$S/review/hand_links.py" edits/order_links.tsv 12_broken/chains.agp $D/groups.tsv $D/end_links.tsv 12_broken/breaks.txt $CL > $D/hand_links.tsv
else rm -f $D/hand_links.tsv; fi
mkdir -p $D/by_chrom; CH=10_groups/final.chroms.tsv
# hic_order.py's C scoring kernel, built once here (by_chrom/order_kernel.TAG.so, TAG from the source): same orders and logs, several
# times faster on large groups. If it cannot be built, every run scores in Python with identical results and says so in its log.
[ "${AS_ORDER_METHOD:-count}" = "count" ] || python3 "$S/order_kernel.py" $D/by_chrom > $D/by_chrom/order_kernel.log 2>&1 || echo "WARNING: hic_order.py's C kernel was not built ($D/by_chrom/order_kernel.log): ordering runs in Python, same results, much slower on large groups" >&2
KD="--kernelDir $D/by_chrom"
PAIRS=$D/pairs.tsv.gz; [ -s $D/pairs.rescue_order.tsv.gz ] && PAIRS+=",$D/pairs.rescue_order.tsv.gz"   # rescued pairs order, never validate
# settings.order_method: count (the default) runs order_count.py for every group at once, proposals from the homologs included, in place of all
# the hic_order.py runs below (decay, cross-check, search, calibration, stage 3). What an agent has to look at is in order_flags.tsv (D09).
CO=(--endLinks $D/order_links.tsv --telomeres $D/telomeres.tsv $KD --threads "$AS_THREADS")
# chain ends in ribosomal DNA: two that could be the sides of one array are also tried as neighbours with 1 to 8 Mb missing between them; an order that joins them and scores higher is proposed (D09)
if [ "${AS_ORDER_METHOD:-count}" = "count" ] && [ -s 12_broken/chains.fasta ]; then
  python3 "$S/review/rdna_edges.py" --ends $GS 12_broken/chains.fasta > $D/order_rdna_ends.tsv.part && mv $D/order_rdna_ends.tsv.part $D/order_rdna_ends.tsv && CO+=(--rdnaEnds $D/order_rdna_ends.tsv --rdnaJoins $D/order_rdna_joins.tsv) || echo "rdna_edges.py --ends failed"
fi
if [ "${AS_ORDER_METHOD:-count}" = "count" ] && [ ! -s $D/order.raw.tsv ]; then
  [ "${AS_HOMOLOG_ORDER:-true}" = "true" ] && [ "$AS_PLOIDY" -ge 2 ] && [ -s 10_groups/alleles.blocks.tsv ] && CO+=(--alleleBlocks 10_groups/alleles.blocks.tsv --repeat 10_groups/chain_repeat.tsv)
  python3 "$S/order_count.py" $GS "$PAIRS" $D/chains.fasta.fai $D/order.raw.tsv "${CO[@]}" \
    --runsOut $D/order_runs.tsv --junctionsOut $D/order_junctions.tsv --proposalsOut $D/order_proposals.tsv --flagsOut $D/order_flags.tsv --decisionsOut $D/order_decisions.tsv > $D/order_count.log 2>&1 || { tail -5 $D/order_count.log >&2; exit 1; }
  awk -F'\t' 'BEGIN{OFS="\t"; print "#chain","action","group","where","orientation","reason"} !/^#/{print ".","order",$1,$9,".","D09: homolog proposal, moved runs "$3", homolog-supported junctions "$4" -> "$5"; created "$6}' $D/order_proposals.tsv > $D/order_proposals.edits.tsv
  [ ! -s $D/order_rdna_joins.tsv ] || awk -F'\t' 'BEGIN{OFS="\t"} !/^#/&&$5>=10{print ".","order",$1,$6,".","D09: joins "$2" and "$3" as the two sides of one ribosomal DNA array, "$4/1e6" Mb missing between them; scores "$5" more"}' $D/order_rdna_joins.tsv >> $D/order_proposals.edits.tsv
fi
if [ "${AS_ORDER_METHOD:-count}" = "count" ] && [ ! -s $D/order_decisions.tsv ]; then
  echo "Missing count decisions. Reset 09_order before reusing this order." >&2
  exit 1
fi
if [ ! -s $D/order.raw.tsv ]; then
  # the decay model comes from pairs within chains, the same for every chromosome: build it once
  step $D/by_chrom/decay.tsv python3 "$S/hic_order.py" $GS "$PAIRS" $D/chains.fasta.fai - --decayOut $D/by_chrom/decay.tsv
  # Cross-check (collapsed builds with shared copies): a second search per chromosome with shared-shared pairs at half weight, run first.
  # The real search then also climbs from its order under the real objective (--seedFrom) and keeps it if it scores higher: on a
  # past build that order escaped the real search's local optima in two groups. review/order_crosscheck.py still scores both under
  # the real objective and lists where they differ (D09).
  XC=""; collapsed && grep -q '^chain[^[:space:]]*\.' $GS && XC=1
  OPT=(--endLinks $D/order_links.tsv --linkBonus "$AS_LINK_BONUS" --telBonus "$AS_TEL_BONUS" --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin "$AS_MIN_WITHIN" --decayIn $D/by_chrom/decay.tsv $KD)
  pids=()
  for c in $(cut -f2 $CH | sort -u); do
    if [ ! -s $D/by_chrom/$c.order.tsv ] || { [ -n "$XC" ] && [ ! -s $D/by_chrom/$c.xcheck.order.tsv ]; }; then awk -v c="$c" 'NR==FNR{if($2==c)k[$1]=1;next} /^#/{print;next} ($3 in k)' $CH $GS > $D/by_chrom/$c.groups.tsv; fi
    if [ -s $D/by_chrom/$c.order.tsv ] && { [ -z "$XC" ] || [ -s $D/by_chrom/$c.xcheck.order.tsv ]; }; then continue; fi
    while [ "$(jobs -rp | wc -l)" -ge "$AS_THREADS" ]; do wait -n || true; done   # at most AS_THREADS jobs; each pid's status is checked below
    (
      if [ -n "$XC" ] && [ ! -s $D/by_chrom/$c.xcheck.order.tsv ]; then
        python3 "$S/hic_order.py" $D/by_chrom/$c.groups.tsv "$PAIRS" $D/chains.fasta.fai $D/by_chrom/$c.xcheck.order.tsv "${OPT[@]}" --sharedPairWeight 0.5 > $D/by_chrom/$c.xcheck.log 2>&1 || exit 1
      fi
      if [ ! -s $D/by_chrom/$c.order.tsv ]; then
        SEED=(); [ -n "$XC" ] && SEED=(--seedFrom $D/by_chrom/$c.xcheck.order.tsv)
        python3 "$S/hic_order.py" $D/by_chrom/$c.groups.tsv "$PAIRS" $D/chains.fasta.fai $D/by_chrom/$c.order.tsv "${OPT[@]}" ${SEED[@]+"${SEED[@]}"} > $D/by_chrom/$c.log 2>&1
      fi
    ) &
    pids+=($!)
  done
  for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p"; done
  { head -n 1 $D/by_chrom/$(cut -f2 $CH | sort -u | head -1).order.tsv; for c in $(cut -f2 $CH | sort -u); do grep -v '^#' $D/by_chrom/$c.order.tsv || true; done; } | LC_ALL=C sort -s -t$'\t' -k1,1 > $D/order.raw.tsv
  if [ -n "$XC" ]; then
    { head -n 1 $D/order.raw.tsv; for c in $(cut -f2 $CH | sort -u); do grep -v '^#' $D/by_chrom/$c.xcheck.order.tsv || true; done; } | LC_ALL=C sort -s -t$'\t' -k1,1 > $D/order.xcheck.tsv
    python3 "$S/review/order_edit_check.py" $D/order.raw.tsv $D/order.xcheck.tsv $D/order_links.tsv $GS $D/by_chrom/xcheck
    if [ -s $D/by_chrom/xcheck.orders.tsv ]; then
      python3 "$S/hic_order.py" $D/by_chrom/xcheck.groups.tsv "$PAIRS" $D/chains.fasta.fai $D/by_chrom/xcheck.scores.tsv --endLinks $D/order_links.tsv --linkBonus "$AS_LINK_BONUS" --telBonus "$AS_TEL_BONUS" --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin "$AS_MIN_WITHIN" --decayIn $D/by_chrom/decay.tsv $KD --scoreOrders $D/by_chrom/xcheck.orders.tsv
    else : > $D/by_chrom/xcheck.scores.tsv; fi
    python3 "$S/review/order_crosscheck.py" $D/by_chrom/xcheck.tsv $D/by_chrom/xcheck.scores.tsv $D/order.xcheck.tsv $D/order_crosscheck $D/order.raw.tsv
  fi
fi
# Stage 3 (settings.homolog_order, ploidy >= 2): where Hi-C cannot see a junction between runs, or the runs themselves, the homologs'
# graph-joined sequence may propose the order. Proposals only: D09 accepts one by copying its row from order_proposals.edits.tsv into
# edits/order_edits.tsv. Every junction a homolog contradicts is listed for D09 and D12, whether or not Hi-C confirms it.
if [ "${AS_ORDER_METHOD:-count}" = "search" ] && [ "${AS_HOMOLOG_ORDER:-true}" = "true" ] && [ "$AS_PLOIDY" -ge 2 ] && [ -s 10_groups/alleles.blocks.tsv ] && [ ! -s $D/order_junctions.tsv ]; then
  step $D/by_chrom/hic_calibration.tsv python3 "$S/hic_calibrate.py" $D/order.raw.tsv $D/pairs.tsv.gz $D/chains.fasta.fai $D/order_links.tsv $D/by_chrom/hic_calibration.tsv
  pids=()
  for c in $(cut -f2 $CH | sort -u); do
    while [ "$(jobs -rp | wc -l)" -ge "$AS_THREADS" ]; do wait -n || true; done
    python3 "$S/hic_order.py" $D/by_chrom/$c.groups.tsv "$PAIRS" $D/chains.fasta.fai $D/by_chrom/$c.stage3.order.tsv --orderIn $D/order.raw.tsv --endLinks $D/order_links.tsv --linkBonus "$AS_LINK_BONUS" --telBonus "$AS_TEL_BONUS" --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin "$AS_MIN_WITHIN" --decayIn $D/by_chrom/decay.tsv $KD \
      --alleleBlocks 10_groups/alleles.blocks.tsv --repeat 10_groups/chain_repeat.tsv --calibration $D/by_chrom/hic_calibration.tsv --blindLLR "$AS_BLIND_LLR" \
      --runsOut $D/by_chrom/$c.runs.tsv --junctionsOut $D/by_chrom/$c.junctions.tsv --proposalsOut $D/by_chrom/$c.proposals.tsv > $D/by_chrom/$c.stage3.log 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p"; done
  for x in runs proposals junctions; do
    { head -n 1 $D/by_chrom/$(cut -f2 $CH | sort -u | head -1).$x.tsv; for c in $(cut -f2 $CH | sort -u); do grep -v '^#' $D/by_chrom/$c.$x.tsv || true; done; } > $D/order_$x.tsv.part
    mv $D/order_$x.tsv.part $D/order_$x.tsv
  done
  grep -h -E '^# (CONTRADICTED|ALARM|\S+: stage 3 |\S+: [0-9]+ homolog-supported candidate)' $D/by_chrom/c*.stage3.log > $D/order_stage3.txt || true
  # ready-made edit rows, one per proposal: copy a row into edits/order_edits.tsv and give the D09 reason
  awk -F'\t' 'BEGIN{OFS="\t"; print "#chain","action","group","where","orientation","reason"} !/^#/{print ".","order",$1,$9,".","D09: stage 3 proposal, moved runs "$3", homolog-supported junctions "$4" -> "$5"; created "$6}' $D/order_proposals.tsv > $D/order_proposals.edits.tsv
fi
if has_rows edits/order_edits.tsv; then
  python3 "$S/apply_order_edits.py" edits/order_edits.tsv $D/order.raw.tsv $D/groups.tsv $D/order.tsv $D/groups.edited.tsv $D/order_homolog_junctions.tsv
  # what the edits did, against the search's order (which had none of the chains they take out): links lost and gained, neighbours joined at the wrong ends, and the score change (D09)
  python3 "$S/review/order_edit_check.py" $D/order.raw.tsv $D/order.tsv $D/order_links.tsv $GS $D/order_edit_check $([ -s $D/order_rdna_joins.tsv ] && echo $D/order_rdna_joins.tsv)
  if [ -s $D/order_edit_check.orders.tsv ] && [ "${AS_ORDER_METHOD:-count}" = "count" ]; then
    python3 "$S/order_count.py" $GS "$PAIRS" $D/chains.fasta.fai $D/order_edit_check.scores.tsv "${CO[@]}" --scoreOrders $D/order_edit_check.orders.tsv >> $D/order_count.log 2>&1
  elif [ -s $D/order_edit_check.orders.tsv ]; then
    python3 "$S/hic_order.py" $D/order_edit_check.groups.tsv "$PAIRS" $D/chains.fasta.fai $D/order_edit_check.scores.tsv --endLinks $D/order_links.tsv --linkBonus "$AS_LINK_BONUS" --telBonus "$AS_TEL_BONUS" --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin "$AS_MIN_WITHIN" --decayIn $D/by_chrom/decay.tsv $KD --scoreOrders $D/order_edit_check.orders.tsv
  fi
else cp $D/order.raw.tsv $D/order.tsv; rm -f $D/groups.edited.tsv $D/order_homolog_junctions.tsv $D/order_edit_check.*; fi
# Which chains the builder will leave out of this order, by its own rules (D09); stages 10 and 11 say it again of the build
LO=(--order $D/order.tsv --agp $D/chains.agp --links $D/end_links.tsv --choices $D/graph.bridges.tsv --stats $D/chain_stats.tsv --telomeres $D/telomeres.tsv --minWithin "$AS_MIN_WITHIN" $CL); [ "${AS_ORDER_METHOD:-count}" = "count" ] && LO+=(--minConf 20)
python3 "$S/build_scaffolds.py" "${LO[@]}" --curated $D/order_links.tsv --leftOutOnly $D/order.left_out.tsv.part && mv $D/order.left_out.tsv.part $D/order.left_out.tsv || { rm -f $D/order.left_out.tsv*; echo "the list of chains left out failed"; }
# Chains that close on themselves in the graph: they have no ends to be placed or joined by (D09)
RC=(); [ -s $D/order.left_out.tsv ] && RC=(--left_out $D/order.left_out.tsv)
python3 "$S/review/ring_chains.py" 12_broken/chains.agp "$UGFA" $D/order.tsv "${RC[@]}" > $D/ring_chains.tsv.part && mv $D/ring_chains.tsv.part $D/ring_chains.tsv || echo "ring_chains.py failed"
if has_ref; then python3 "$S/eval_order.py" $D/order.tsv $D/chains.agp "$UREF" > $D/eval_order.txt || { : > $D/eval_order.txt; echo "eval_order.py failed; only an alarm, so continuing"; }; fi   # empty: the report says so
python3 "$S/review/unhonoured.py" $D/order.tsv $D/end_links.tsv $D/graph.bridges.tsv $D/telomeres.tsv 10_groups/final.chroms.tsv $CL > $D/unhonoured.txt 2>&1 || echo "unhonoured.py failed: see $D/unhonoured.txt"
WT=(--groups $D/groups.tsv --bridges $D/graph.bridges.tsv --turns $D/order_turns.tsv); rm -f $D/overlap_joins.edits.tsv $D/short_links.tsv; [ -s 10_groups/alleles.dovetails.tsv ] && WT+=(--dovetails 10_groups/alleles.dovetails.tsv --proposals $D/overlap_joins.edits.tsv)   # rows to copy into edits/order_links.tsv (D10)
[ -s 10_groups/unlinked_overlaps.tsv ] && WT+=(--unlinked 10_groups/unlinked_overlaps.tsv --proposals $D/overlap_joins.edits.tsv)
[ -s 12_broken/chains.fasta ] && WT+=(--short $D/short_links.tsv --fasta 12_broken/chains.fasta --proposals $D/overlap_joins.edits.tsv)
[ -s 08_final_chains/breaks.txt ] && WT+=(--broken 08_final_chains/breaks.txt --agp 12_broken/chains.agp)
python3 "$S/review/written_twice.py" $D/order.tsv $D/order_links.tsv $D/end_links.tsv $D/chains.fasta.fai "${WT[@]}" > $D/written_twice.tsv || echo "written_twice.py failed"
# Chains left out whose near-identical twin is placed on one haplotype, with the gap on the other where they would fit (D09)
if [ "$AS_PLOIDY" -ge 2 ] && [ -n "${AS_HAP:-}" ] && [ -s 13_scaffold/bridges/choices.tsv ]; then
  python3 "$S/review/left_out_twins.py" $D/order.tsv 13_scaffold/bridges/choices.tsv 10_groups/alleles.pairs.tsv 11_ont_chains/chain_class.tsv 10_groups/final.chroms.tsv --hap "$AS_HAP" --connectors 12_broken/connector_chains.tsv --endLinks $D/end_links.tsv > $D/left_out_twins.tsv.part && mv $D/left_out_twins.tsv.part $D/left_out_twins.tsv || echo "left_out_twins.py failed"
fi
# Ribosomal DNA at both sides of a junction, or at two ends of a group that are not joined: pairs and reads mislead there (D09)
python3 "$S/review/rdna_edges.py" $D/order.tsv 12_broken/chains.fasta > $D/order_rdna.tsv.part && mv $D/order_rdna.tsv.part $D/order_rdna.tsv || echo "rdna_edges.py failed"
