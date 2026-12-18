#!/bin/bash -l
#PBS -N agent_14Q044_cm14_cmp
#PBS -P PROJECT_CODE
#PBS -l walltime=02:00:00
#PBS -l ncpus=1
#PBS -l mem=24G
#PBS -j oe
# Count model round 14: compare_reads.py from e4a0994 on round 13's main copy of 14Q044, with stage 13's arguments,
# writing to a new prefix outside 17_raw_reads. Single-threaded Python reading a 0.7 GB and a 0.4 GB PAF plus 5.8 M corrected
# read lengths held in a dict: one cpu, 24 GB to be safe, 2 h.

set -euo pipefail

W=SCRATCH/projects/14Q044/workdir/diag/count_model
CODE=SCRATCH/projects/14Q044/workdir/tools/agentssembler_e4a0994
OUT=$W/r14/cmp
mkdir -p $W/r14
cd $W/r13/main
echo "[$(date -Is)] job ${PBS_JOBID:-local} on $(hostname); code $(cat $CODE/agentssembler.commit)"
A=17_raw_reads; T=13_scaffold; R=14_readfill
python3 "$CODE/scripts/rawreads/compare_reads.py" $OUT $A/reads.tsv.gz $A/corrected.lens.tsv.gz \
  "$T/14Q044.graph.agp,$T/14Q044.graph.fasta.fai,$A/raw_vs_target.paf.gz,$R/ont_vs_target.paf.gz" > $W/r14/compare.log 2>&1
ls -la $W/r14
echo "[$(date -Is)] done"
