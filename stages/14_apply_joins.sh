#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Apply D18: the raw candidate (without raw reads, the 15_final files), less every join in edits/join_decisions.tsv, then with every sequence of
# edits/manual_fills.tsv put into its gap. Without raw reads and without rows in either file, the 15_final files stand.
# 15_final_raw/ is built beside its place and moved there whole: later stages take it for the assembly as soon as it holds an AGP, so a refused row may leave nothing there.
source "$AS_REPO/stages/lib.sh"
A=17_raw_reads; F=15_final; O=15_final_raw.part; J=edits/join_decisions.tsv; M=edits/manual_fills.tsv; MF=edits/manual_fills.fasta
rm -rf $O
if has_raw; then C=$A/fill/candidate.agp; SEQ="$UFA",14_readfill/fills.fasta,$A/fill/fills.fasta
elif has_rows $J || has_rows $M; then C=$F/$AS_SAMPLE.final.agp; SEQ="$UFA",14_readfill/fills.fasta
elif [ -e 15_final_raw ]; then echo "ERROR: 15_final_raw/ is left from rows since taken out of $J or $M, and would be read as the assembly: agentssembler reset WORK 14_apply_joins" >&2; exit 1
else log "no raw reads and no join or fill edits: final files stand"; exit 0; fi
trap 'rm -rf $O' EXIT
mkdir -p $O
if has_rows $J; then
  # a join may be reversed against the pre-fill AGP when closed in an earlier step, or the current final AGP
  { grep -v '^#' 13_scaffold/$AS_SAMPLE.graph.agp; } > $O/pre.agp
  python3 "$S/apply_join_decisions.py" $C $O/pre.agp $J $O/$AS_SAMPLE.final.agp $O/join_decisions.applied.tsv; rm -f $O/pre.agp
else cp $C $O/$AS_SAMPLE.final.agp; fi
if has_rows $M; then
  [ -s $MF ] && SEQ=$SEQ,$MF
  python3 "$S/apply_manual_fills.py" $O/$AS_SAMPLE.final.agp $M $MF $SEQ $O/filled.agp --report $O/manual_fills.applied.tsv
  mv $O/filled.agp $O/$AS_SAMPLE.final.agp
fi
agp2fa $O/$AS_SAMPLE.final.agp $SEQ $O/$AS_SAMPLE.final.fasta
cp $F/$AS_SAMPLE.final.unplaced.fasta $F/$AS_SAMPLE.final.unplaced.fasta.fai $O/
python3 "$S/agp_stats.py" $O/$AS_SAMPLE.final.agp | sed "s/^$O/15_final_raw/" | tee $O/stats.txt
rm -rf 15_final_raw; mv $O 15_final_raw
