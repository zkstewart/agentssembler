#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Everything measured on the final files. Corrected reads are remapped to final coordinates. Stops for D12, D13: the human Juicebox review and SV calls.
source "$AS_REPO/stages/lib.sh"
V=16_validate; F=15_final; [ -s 15_final_raw/$AS_SAMPLE.final.agp ] && F=15_final_raw
AGP=$F/$AS_SAMPLE.final.agp; FA=$F/$AS_SAMPLE.final.fasta; UN=$F/$AS_SAMPLE.final.unplaced.fasta; D=12_shared
mkdir -p $V/maps/specific $V/maps/scaffold $V/juicebox $V/sv/inv $V/reads $V/compleasm
python3 "$S/agp_stats.py" $AGP | tee $V/stats.txt
# Ploidy 1: stage 10's check for sequence written twice, on the final scaffolds: what the edits and read filling left (D09, D13)
if [ "$AS_PLOIDY" -eq 1 ] && [ -n "${AS_HAP:-}" ]; then
  python3 "$S/review/placed_copies.py" $AGP "$USELF" 12_broken/chains.agp 11_ont_chains/depth.windows.tsv --hap "$AS_HAP" > $V/placed_copies.tsv
else rm -f $V/placed_copies.tsv; fi
# The same at gaps, at any ploidy (stages 10 and 11 checked the build): what is left for D13
DP=(); [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/depth.windows.tsv ] && DP=(--chains 12_broken/chains.agp --depth 11_ont_chains/depth.windows.tsv --hap "$AS_HAP"); { [ -z "${DP[*]}" ] || [ ! -s 17_raw_reads/raw_depth.windows.tsv ]; } || DP+=(--rawDepth 17_raw_reads/raw_depth.windows.tsv); GC=(--d04 08_final_chains/chains.agp --cuts 12_broken/unitig_cuts.tsv)
[ -s $FA.fai ] || "$AS_SAMTOOLS" faidx $FA
python3 "$S/review/gap_copies.py" $AGP $FA "${DP[@]}" "${GC[@]}" > $V/gap_copies.tsv
# The two tables the agent fills by hand (D12, D13, D17). Headers only; never replaced once present.
[ -e $V/sv/sv_calls.tsv ] || cp "$AS_REPO/config/handover_templates/sv_calls.tsv" $V/sv/sv_calls.tsv
[ -e $V/curation_targets.tsv ] || cp "$AS_REPO/config/handover_templates/curation_targets.tsv" $V/curation_targets.tsv
python3 "$S/telomeres.py" $FA --motif "$AS_MOTIF" --window "${AS_TEL_WINDOW:-20000}" --minCopies "${AS_TEL_MIN:-50}" > $V/telomeres.final.tsv
has_ref && python3 "$S/dosage.py" $AGP "$UREF" 00_inputs/reference.fasta.fai --ploidy "$AS_PLOIDY" --bin "$AS_DOSAGE_BIN" > $V/dosage.txt 2>&1 || true
has_ref && python3 "$S/sv_candidates.py" $AGP "$UREF" $V/sv_candidates.tsv > /dev/null 2>&1 || true
awk 'BEGIN{OFS="\t"}{print $1,1,$2,1,"W",$1,1,$2,"+"}' $FA.fai > $V/identity.agp
python3 "$S/lift_pairs.py" $D/pairs.tsv.gz $D/chains.agp $AGP $D/groups.tsv 13_scaffold/names.tsv $V/pairs.scaffold.tsv.gz $V/pairs.specific.tsv.gz > $V/lift.log 2>&1
cut -f1 $FA.fai | awk '{c=$1; sub(/_h[0-9]+$/,"",c); a[c]=a[c]","$1; if(!(c in s)){s[c]=1; o[++n]=c}} END{for(i=1;i<=n;i++) print o[i]"\t"substr(a[o[i]],2)}' > $V/homolog_groups.tsv
if [ -n "${AS_PLOT_PYTHON:-}" ]; then for t in specific scaffold; do "$AS_PLOT_PYTHON" "$S/contact_map.py" --pairs $V/pairs.$t.tsv.gz --agp $V/identity.agp --groups $V/homolog_groups.tsv --bin "$AS_MAP_BIN" --out $V/maps/$t > $V/maps/$t.log 2>&1 || echo "contact_map $t failed: see log"; done; fi
python3 "$S/validate/phase_scan.py" $V/pairs.specific.tsv.gz $AGP > $V/phase_scan.txt 2>&1
python3 "$S/review/unplaced_components.py" 13_scaffold/$AS_SAMPLE.graph.placement.tsv 12_broken/chains.agp "$UGFA" 12_broken/links.tsv > $V/unplaced_components.txt
# Repeat unitigs that look like a plastid or a plant mitochondrion: by size, GC and depth, or by inputs.organelles (D13)
if [ -n "${AS_HAP:-}" ] && [ -s 07_chains2/repeat_chains.txt ] && [ -s 06_chains/chains.fasta ]; then
  [ -s $UN.fai ] || "$AS_SAMTOOLS" faidx $UN; OG=(); [ -n "${AS_ORGANELLES:-}" ] && OG=(--fasta "$AS_ORGANELLES")
  python3 "$S/review/organelles.py" 07_chains2/repeat_chains.txt 06_chains/chains.fasta 04_copynumber/depth.unitigs.tsv 07_chains2/links.gfa --hap "$AS_HAP" --ploidy "$AS_PLOIDY" --unplaced $UN "${OG[@]}" > $V/organelles.tsv.part && mv $V/organelles.tsv.part $V/organelles.tsv || echo "organelles.py failed; only a table, so continuing"
fi
# corrected reads to the final coordinates
cat $FA $UN > $V/reads/all.fasta; PAFS=()
if collapsed; then
  python3 "$S/mask_shared.py" $AGP $V/reads/all.fasta $V/reads/target > $V/reads/mask.log 2>&1; HAPS=$(haps_of $AGP)
  for h in $HAPS; do other=$(other_haps "$h" $HAPS)
    map_paf $V/reads/all.$h.paf.gz -x "$AS_READ_PRESET" -t "$AS_THREADS" --secondary=no $V/reads/target.$h.fasta "$AS_READS_LINK"
    [ -s $V/reads/ont.$h.paf.gz ] || zcat $V/reads/all.$h.paf.gz | awk -F'\t' -v o="$other" '$6 !~ o' | gzip -1 > $V/reads/ont.$h.paf.gz; PAFS+=($V/reads/ont.$h.paf.gz); done
  rm -f $V/reads/target.h*.fasta*
  python3 "$S/validate/depth_classes.py" $AGP $V/reads/target.masked.tsv "${PAFS[@]}" $V/depth.windows.tsv --chainsAgp 12_broken/chains.agp > $V/depth_classes.log 2>&1
  # windows at 2x that a shared chain's end or a satellite explains (the 2x alarm)
  [ -s 10_groups/final.shared.tsv ] && python3 "$S/validate/two_x_notes.py" $V/depth.2x_chains.tsv $AGP 12_broken/chains.agp 10_groups/end_links.tsv 10_groups/final.shared.tsv $([ -s 10_groups/chain_repeat.windows.tsv ] && echo 10_groups/chain_repeat.windows.tsv) || echo "no notes on the 2x windows; only a column, so continuing"
else
  map_paf $V/reads/ont.paf.gz -x "$AS_READ_PRESET" -t "$AS_THREADS" --secondary=no $V/reads/all.fasta "$AS_READS_LINK"; PAFS+=($V/reads/ont.paf.gz)
  "$AS_SAMTOOLS" faidx $V/reads/all.fasta
  python3 "$S/depth_flat.py" $V/reads/ont.paf.gz $V/reads/all.fasta.fai > $V/depth_flat.txt 2>&1
fi
rm -f $V/reads/all.fasta $V/reads/all.fasta.fai
# homologs against each other: inverted blocks are SV candidates, and a wholly inverted scaffold is a direction flag to fix (edits/flip.txt).
# At ploidy 1 (or wherever a chromosome has one haplotype) there is nothing to align, and merged.tsv is left empty.
python3 - "$FA.fai" "$V" "$FA" "$AS_MINIMAP2" "$AS_THREADS" "$AS_SAMTOOLS" <<'PY'
import sys, collections, subprocess, os
fai, V, fa, mm, t, st = sys.argv[1:7]; H = collections.defaultdict(list)
for l in open(fai):
    n = l.split("\t")[0]; c, _, h = n.rpartition("_h")
    if c: H[c].append(n)
for c, ns in H.items():
    if len(ns) < 2: continue
    ns.sort(); ref = ns[0]; r = f"{V}/sv/inv/{c}.ref.fa"
    open(r, "w").write(subprocess.run([st, "faidx", fa, ref], capture_output=True, text=True, check=True).stdout)
    for q in ns[1:]:
        qf = f"{V}/sv/inv/{c}.q.fa"; open(qf, "w").write(subprocess.run([st, "faidx", fa, q], capture_output=True, text=True, check=True).stdout)
        with open(f"{V}/sv/inv/{q}_vs_{ref}.paf", "w") as o: subprocess.run([mm, "-x", "asm20", "-t", t, "--secondary=no", r, qf], stdout=o, stderr=subprocess.DEVNULL, check=True)
        os.remove(qf)
    os.remove(r)
PY
shopt -s nullglob; INV=($V/sv/inv/*_vs_*.paf); shopt -u nullglob   # without nullglob an unmatched pattern is passed as it stands
python3 "$S/merge_inverted.py" --small $V/sv/inv/small.tsv ${INV[@]+"${INV[@]}"} > $V/sv/inv/merged.tsv
if [ -s $V/sv/inv/merged.tsv ]; then
  B=$(cut -f1,2 $V/sv/inv/merged.tsv | tr '\t' ' ' | tr '\n' ' ')
  python3 "$S/inversion_test.py" $V/identity.agp $V/pairs.scaffold.tsv.gz $B > $V/sv/inversion_test.txt 2>&1 || true
  SP=$(IFS=,; echo "${PAFS[*]}")
  python3 "$S/bp_reads.py" $AGP "$SP" $B > $V/sv/bp_reads.tsv 2>&1 || true
fi
# settings.reference_dotplot: the whole assembly against the reference, for a dot plot by hand; no script reads it
if has_ref && [ "${AS_REF_DOTPLOT:-true}" = "true" ]; then "$AS_MINIMAP2" "${ONE_INDEX[@]}" -x asm20 -K 100M -t "$AS_THREADS" --secondary=no 00_inputs/reference.fasta $FA 2>/dev/null > $V/sv/final_vs_ref.paf || echo "reference alignment failed; only an alarm, so continuing"; fi
OJ=(); has_rows 13_scaffold/$AS_SAMPLE.graph.overlap_joins.tsv && OJ=(--overlaps 13_scaffold/$AS_SAMPLE.graph.overlap_joins.tsv --overlapsOut $V/overlap_join_reads.tsv)   # joins made by an overlap:N row (D10)
step $V/join_reads.tsv python3 "$S/validate/join_reads.py" $AGP $V/join_reads.tsv "${PAFS[@]}" "${OJ[@]}"
# joins without a gap whose two sides give the overlap different lengths, so that bases are missing or stand twice
[ -s "$UFA.fai" ] && python3 "$S/validate/join_bases.py" $AGP "$UFA" > $V/join_bases.tsv.part && mv $V/join_bases.tsv.part $V/join_bases.tsv || echo "join_bases.py failed; only a table, so continuing"
if [ -s $D/tails.tsv ] && has_rows edits/accepted_tails.tsv; then python3 "$S/rawreads/tail_joins.py" --tails edits/accepted_tails.tsv --chainsAgp $D/chains.agp --agp $AGP --names 13_scaffold/names.tsv --paf "${PAFS[@]}" --out $V/tail_joins.tsv > $V/tail_joins.log 2>&1 || true; fi
if [ -n "${AS_JUICER_TOOLS:-}" ] && [ ! -e $V/juicebox/done.ok ]; then
 ( cd $V/juicebox; python3 "$S/pairs_to_jbat.py" "$AS_WORK/$AGP" ../pairs.scaffold.tsv.gz out_JBAT && java -Djava.awt.headless=true -Xmx"${AS_JUICER_GB:-8}g" -jar "$AS_JUICER_TOOLS" pre out_JBAT.txt out_JBAT.hic.part out_JBAT.sizes > juicer_tools.log 2>&1 && mv out_JBAT.hic.part out_JBAT.hic && rm -f out_JBAT.txt && touch done.ok )
fi
if [ -n "${AS_COMPLEASM:-}" ]; then
 ( cd $V/compleasm
   for h in $(haps_of "$AS_WORK/$AGP"); do [ -e $h/summary.txt ] && continue; "$AS_SEQKIT" grep -r -p "_$h\$" "$AS_WORK/$FA" > $h.fasta 2>/dev/null; "$AS_COMPLEASM" run -a $h.fasta -o $h -l "$AS_LINEAGE" -L "$AS_BUSCO_LIB" -t "$AS_THREADS" > $h.log 2>&1 || { echo "ERROR: compleasm failed for $h: see $V/compleasm/$h.log" >&2; exit 1; }; rm -f $h.fasta; done
   [ -e unplaced/summary.txt ] || "$AS_COMPLEASM" run -a "$AS_WORK/$UN" -o unplaced -l "$AS_LINEAGE" -L "$AS_BUSCO_LIB" -t "$AS_THREADS" > unplaced.log 2>&1 || { echo "ERROR: compleasm failed for unplaced: see $V/compleasm/unplaced.log" >&2; exit 1; } ) || exit 1
fi
# Unlocalized scaffolds, part of the assembly handed over (leaving them out is the user's call, D13): chains with a known chromosome and no position
if [ "$AS_PLOIDY" = 2 ] && [ -n "${AS_HAP:-}" ]; then
  mkdir -p $V/unloc
  python3 "$S/validate/unloc_scaffolds.py" $AGP $UN $V/unloc --hap "$AS_HAP" --purge "$AS_UNLOC_PURGE" --components $V/unplaced_components.txt \
    --placement 13_scaffold/$AS_SAMPLE.graph.placement.tsv --repeat 10_groups/chain_repeat.tsv --depth "$UDEPTH" --chainsAgp 12_broken/chains.agp --alleles 10_groups/alleles.pairs.tsv > $V/unloc/unloc.txt 2>&1 || echo "unloc_scaffolds failed: see $V/unloc/unloc.txt; only a suggestion, so continuing"
  if [ -n "${AS_COMPLEASM:-}" ] && [ -s $V/unloc/$AS_SAMPLE.unloc.fasta ]; then
   ( cd $V/compleasm
     for h in $(haps_of "$AS_WORK/$AGP"); do [ -e ${h}_unloc/summary.txt ] && continue
       { "$AS_SEQKIT" grep -r -p "_$h\$" "$AS_WORK/$FA"; "$AS_SEQKIT" grep -r -p "_${h}_unloc_[0-9]+\$" "$AS_WORK/$V/unloc/$AS_SAMPLE.unloc.fasta"; } > ${h}_unloc.fasta 2>/dev/null
       "$AS_COMPLEASM" run -a ${h}_unloc.fasta -o ${h}_unloc -l "$AS_LINEAGE" -L "$AS_BUSCO_LIB" -t "$AS_THREADS" > ${h}_unloc.log 2>&1 || { echo "ERROR: compleasm failed for ${h}_unloc: see $V/compleasm/${h}_unloc.log" >&2; exit 1; }; rm -f ${h}_unloc.fasta; done ) || exit 1
  fi
fi
if [ -n "${AS_COMPLEASM:-}" ]; then
  python3 "$S/validate/complement_genes.py" "$AS_PLOIDY" $(for h in $(haps_of $AGP); do echo $V/compleasm/$h/"$AS_LINEAGE"/full_table_busco_format.tsv; done) --unplaced $V/compleasm/unplaced/"$AS_LINEAGE"/full_table_busco_format.tsv > $V/compleasm/complement.txt
fi
