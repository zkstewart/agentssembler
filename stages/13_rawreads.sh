#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Optional, with raw basecalled reads (BAM, CRAM, or FASTQ or FASTA, gzipped or not). Streams reads >= 5 kb to minimap2: never write a raw FASTA. Compares raw with corrected reads at gaps and control sites, re-fills from raw reads near gaps, audits every read-derived join. Stops for D18.
source "$AS_REPO/stages/lib.sh"
has_raw || { log "no raw reads: nothing to do"; exit 0; }
A=17_raw_reads; T=13_scaffold; R=14_readfill; F=15_final; mkdir -p $A/fill; AGP=$T/$AS_SAMPLE.graph.agp; MM="$AS_MINIMAP2"
IFS=: read -r -a RAWS <<< "$AS_RAW_READS"
[ -s $A/corrected.lens.tsv.gz ] || "$AS_SEQKIT" fx2tab -n -i -l "$AS_READS_LINK" | cut -f1,2 | gzip -1 > $A/corrected.lens.tsv.gz
SETS=(); tab=$A/reads.tsv.gz; [ -s $tab ] && tab=-
if collapsed; then
  for h in $(haps_of $AGP); do
    map_stream $A/raw_vs_target.$h.paf.gz $R/target.$h.fasta "$tab"; tab=-
    "$AS_SAMTOOLS" faidx $R/$h/in.fasta
    SETS+=("$R/$h/in.agp,$R/$h/in.fasta.fai,$A/raw_vs_target.$h.paf.gz,$R/$h/ont.paf.gz")
  done
  for h in $(haps_of $AGP); do [ -s $A/raw.$h.paf.gz ] || { other=$(other_haps "$h" $(haps_of $AGP)); zcat $A/raw_vs_target.$h.paf.gz | awk -F'\t' -v o="$other" '$6 !~ o' | gzip -1 > $A/raw.$h.paf.gz; }; done
else
  map_stream $A/raw_vs_target.paf.gz $T/target.fasta "$tab"
  SETS+=("$AGP,$T/$AS_SAMPLE.graph.fasta.fai,$A/raw_vs_target.paf.gz,$R/ont_vs_target.paf.gz")
fi
# Joins made by an overlap:N row (D10): raw reads through each, and raw reads that turn away at its edges. Stage 15 counts corrected reads,
# which end where the chains end and so cannot turn away.
OJ=$T/$AS_SAMPLE.graph.overlap_joins.tsv
if has_rows $OJ && [ ! -s $A/overlap_join_reads.tsv ]; then
  # raw.hN: each haplotype's own scaffolds only. A read is in every raw_vs_target.hN, so there it would count once per haplotype.
  if collapsed; then OP=($A/raw.h*.paf.gz); for h in $(haps_of $AGP); do cat $R/$h/in.agp; done > $A/overlap_joins.agp; else OP=($A/raw_vs_target.paf.gz); cp $AGP $A/overlap_joins.agp; fi
  python3 "$S/validate/join_reads.py" $A/overlap_joins.agp $A/overlap_joins.merged.tsv "${OP[@]}" --overlaps $OJ --overlapsOut $A/overlap_join_reads.tsv > $A/overlap_joins.log 2>&1 || echo "join_reads.py failed for the overlap joins: $A/overlap_joins.log"
fi
# Scaffold ends, gap edges and unplaced chains that raw reads join (D18): read filling looks across one gap only, and Hi-C is too thin in satellite
if collapsed; then EP=($A/raw.h*.paf.gz); else EP=($A/raw_vs_target.paf.gz); fi
step $A/end_joins.tsv python3 "$S/rawreads/end_joins.py" $AGP $A/end_joins.tsv "${EP[@]}" --chains 12_shared/chains.agp --names $T/names.tsv
# Copies of each chain by raw reads against the copies in the build (D14, D18): corrected reads cannot count them in satellite. No mapping of its own
if [ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/chain_class.tsv ] && [ ! -s $A/raw_depth.tsv ]; then
  python3 "$S/rawreads/raw_depth.py" 12_broken/chains.agp 11_ont_chains/chain_class.tsv 11_ont_chains/depth.windows.tsv $A/raw_depth "${EP[@]}" --hap "$AS_HAP" --ploidy "$AS_PLOIDY" --scaffolds $AGP > $A/raw_depth.log || { rm -f $A/raw_depth.tsv; echo "raw_depth.py failed; only a table, so continuing"; }
fi
[ -s $A/cmp.by_length.tsv ] || python3 "$S/rawreads/compare_reads.py" $A/cmp $A/reads.tsv.gz $A/corrected.lens.tsv.gz "${SETS[@]}" > $A/compare.log 2>&1
# reads near gaps only, in a small FASTA
if [ ! -s $A/neargap.fasta ]; then
  python3 - "$AGP" $A/neargap.ids $A/raw_vs_target*.paf.gz <<'PY'
import sys, gzip, collections
agp, out, *pafs = sys.argv[1:]; G = collections.defaultdict(list)
for l in open(agp):
    if l[0] == "#": continue
    s = l.split("\t")
    if s[4] in "NU": G[s[0]].append((int(s[1]) - 1, int(s[2])))
ids = set()
for p in pafs:
    for l in gzip.open(p, "rt"):
        s = l.split("\t", 10)
        if s[5] in G and any(int(s[7]) < b + 60000 and int(s[8]) > a - 60000 for a, b in G[s[5]]): ids.add(s[0])
open(out, "w").write("\n".join(sorted(ids)) + "\n")
PY
  for b in "${RAWS[@]}"; do raw_records "$b" $A/neargap.ids | awk -F'\t' '{print ">"$1"\n"$2}'; done > $A/neargap.part; mv $A/neargap.part $A/neargap.fasta
fi
# re-fill the current final AGP from raw reads, then map to the candidate with CIGARs for the audit
cat $F/$AS_SAMPLE.final.fasta $F/$AS_SAMPLE.final.unplaced.fasta > $A/fill/in.fasta; "$AS_SAMTOOLS" faidx $A/fill/in.fasta
RF=(--seqkit "$AS_SEQKIT" --minimap2 "$MM" --preset "$AS_RAW_PRESET" --fillTag raw --consensus --assembly $A/fill/in.fasta); AUD=(); REPORTS=()
# depth of the reads on the chains, as in stage 12
[ -n "${AS_HAP:-}" ] && [ -s 11_ont_chains/depth.windows.tsv ] && RF+=(--depth 11_ont_chains/depth.windows.tsv --chains 12_broken/chains.agp --hap "$AS_HAP" --maxDepth "$(awk "BEGIN{print $AS_REPEAT/$AS_HAP}")")
if collapsed; then
  python3 "$S/mask_shared.py" $F/$AS_SAMPLE.final.agp $A/fill/in.fasta $A/fill/target
  HAPS=$(haps_of $AGP)
  for h in $HAPS; do
    "$AS_SAMTOOLS" faidx $A/fill/target.$h.fasta
    map_paf $A/fill/raw.$h.paf.gz -x "$AS_RAW_PRESET" -t "$AS_THREADS" --secondary=no $A/fill/target.$h.fasta $A/neargap.fasta
    other=$(other_haps "$h" $HAPS)
    d=$A/fill/$h; mkdir -p $d; awk -F'\t' -v h=_$h '$1~/^#/||$1 ~ h"$"' $F/$AS_SAMPLE.final.agp > $d/in.agp
    grep '^>' $A/fill/in.fasta | sed 's/^>//' | awk '{print $1}' | grep -Ev "$other" > $d/names.txt
    "$AS_SEQKIT" grep -f $d/names.txt $A/fill/in.fasta -w 0 > $d/in.fasta 2>/dev/null; "$AS_SAMTOOLS" faidx $d/in.fasta
    zcat $A/fill/raw.$h.paf.gz | awk -F'\t' -v o="$other" '$6 !~ o' | gzip -1 > $d/raw.paf.gz
    python3 "$S/readfill.py" --agp $d/in.agp --fasta $d/in.fasta --paf $d/raw.paf.gz --reads $A/neargap.fasta --out $d/fill "${RF[@]}" --threads "$AS_THREADS" > $d/fill.log 2>&1
    REPORTS+=(--report raw=$d/fill.report.tsv,$d/in.fasta --report corrected=$R/$h/fill.$h.report.tsv,$R/$h/in.fasta)
    # D11 fill_retry joins live in their own report (same gap IDs and in.fasta as the haplotype's fill); audit them too
    for rr in $R/retry_*_$h/fill.report.tsv; do [ -s "$rr" ] && REPORTS+=(--report corrected=$rr,$R/$h/in.fasta); done
  done
  for h in $HAPS; do grep -v '^#' $A/fill/$h/fill.agp; done > $A/fill/candidate.agp; cat $A/fill/h*/fill.fills.fasta > $A/fill/fills.fasta
else
  map_paf $A/fill/raw.paf.gz -x "$AS_RAW_PRESET" -t "$AS_THREADS" --secondary=no $A/fill/in.fasta $A/neargap.fasta
  python3 "$S/readfill.py" --agp $F/$AS_SAMPLE.final.agp --fasta $A/fill/in.fasta --paf $A/fill/raw.paf.gz --reads $A/neargap.fasta --out $A/fill/fill --target $A/fill/in.fasta "${RF[@]}" --threads "$AS_THREADS" > $A/fill/fill.log 2>&1
  cp $A/fill/fill.agp $A/fill/candidate.agp; cp $A/fill/fill.fills.fasta $A/fill/fills.fasta
  REPORTS+=(--report raw=$A/fill/fill.report.tsv,$A/fill/in.fasta --report corrected=$R/$AS_SAMPLE.graph.report.tsv,$T/$AS_SAMPLE.graph.fasta)
fi
agp2fa $A/fill/candidate.agp "$UFA",$R/fills.fasta,$A/fill/fills.fasta $A/fill/candidate.fasta
cat $A/fill/candidate.fasta $F/$AS_SAMPLE.final.unplaced.fasta > $A/fill/audit.fasta
if collapsed; then
  python3 "$S/mask_shared.py" $A/fill/candidate.agp $A/fill/audit.fasta $A/fill/audit
  for h in $(haps_of $AGP); do map_paf $A/fill/audit.$h.paf.gz -x "$AS_RAW_PRESET" -c --eqx -t "$AS_THREADS" --secondary=no $A/fill/audit.$h.fasta $A/neargap.fasta; AUD+=($A/fill/audit.$h.paf.gz); done
else
  map_paf $A/fill/audit.paf.gz -x "$AS_RAW_PRESET" -c --eqx -t "$AS_THREADS" --secondary=no $A/fill/audit.fasta $A/neargap.fasta; AUD+=($A/fill/audit.paf.gz)
fi
python3 "$S/rawreads/audit_joins.py" --agp $A/fill/candidate.agp --paf "${AUD[@]}" "${REPORTS[@]}" --minimap2 "$MM" --hapDepth "$AS_HAP" --out $A/audit.tsv
# Raw reads past each gap edge: correction loses reads near gaps, so these often say more than 14_readfill/gap_tails.tsv
if collapsed; then TP=($A/fill/raw.h*.paf.gz); else TP=($A/fill/raw.paf.gz); fi
step $A/gap_tails.tsv python3 "$S/review/gap_tails.py" $F/$AS_SAMPLE.final.agp $A/neargap.fasta $A/fill/in.fasta $A/gap_tails.tsv --paf "${TP[@]}" --minimap2 "$MM" --seqkit "$AS_SEQKIT" --preset "$AS_RAW_PRESET" --threads "$AS_THREADS"
# Do raw reads phase the arms labelled arbitrary (D15)? Same mapping, so this costs minutes.
if collapsed; then
  HS=$(haps_of $AGP); PP=(); SF=(); for h in $HS; do PP+=($A/raw_vs_target.$h.paf.gz); SF+=(_$h); done
  step $A/phase_reads.tsv python3 "$S/review/phase_reads.py" $AGP 12_shared/chains.agp $T/$AS_SAMPLE.graph.junctions.tsv 12_shared/groups.tsv $A/phase_reads.tsv --paf "${PP[@]}" --suffix "${SF[@]}"
fi
rm -f $A/fill/target.h*.fasta* $A/fill/audit.h*.fasta* $A/fill/audit.fasta
