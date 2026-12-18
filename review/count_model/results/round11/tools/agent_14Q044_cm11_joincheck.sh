#!/bin/bash -l
#PBS -N agent_14Q044_cm11_joincheck
#PBS -P PROJECT_CODE
#PBS -l walltime=03:00:00
#PBS -l ncpus=24
#PBS -l mem=16G
#PBS -j oe
# Round 11, D10 checks of the 7 overlap:N rows in trial_count_model_workdir/12_shared/overlap_joins.edits.tsv.
# 1. The joined sequence (150 kb each side) and the overlap alone, aligned to all chains (asm10 / asm20, secondaries kept):
#    does the other haplotype hold the stretch once, and is the overlap a repeat? Minutes, under 8 GB (a 600 Mb index).
# 2. Raw reads >= 35 kb streamed from the BAM to the 7 joined sequences: do reads run through each join?
#    Reading the whole BAM dominates; stage 13's full stream took about 1.5 h, so 3 h is ample. Small target, small memory.
# Writes only under workdir/diag/count_model/r11/joincheck. Nothing in the build is changed.

set -euo pipefail

P=SCRATCH/projects/14Q044
W=$P/workdir
B=$W/trial_count_model_workdir
O=$W/diag/count_model/r11/joincheck
MM=HOME/minimap2
ST=PKG/samtools
mkdir -p "$O"
cd "$O"
echo "[$(date -Is)] job ${PBS_JOBID:-local} on $(hostname)"
cp "$B/12_shared/overlap_joins.edits.tsv" rows.tsv
python3 "$W/diag/count_model/r11/joincheck.py" rows.tsv "$B/12_broken/chains.fasta" "$ST" . 150000
"$ST" faidx joined.fa
"$MM" -x asm10 -c -N 20 -p 0.3 -t 24 "$B/12_broken/chains.fasta" joined.fa > joined_vs_chains.paf 2> joined_vs_chains.log
"$MM" -x asm20 -N 100 -p 0.3 -t 24 "$B/12_broken/chains.fasta" overlap.fa > overlap_vs_chains.paf 2> overlap_vs_chains.log
echo "[$(date -Is)] chains done"
"$ST" view -@ 8 "$P/data/nanopore/14Q044.sup.bam" | awk -F'\t' 'length($10) >= 35000 {print ">"$1"\n"$10}' \
  | "$MM" -x lr:hq -t 24 --secondary=no joined.fa - 2> raw_vs_joined.log | gzip -1 > raw_vs_joined.paf.gz
echo "[$(date -Is)] done"
