#!/bin/bash -l
#PBS -N agent_14Q044_cm13_branch
#PBS -P PROJECT_CODE
#PBS -l walltime=10:00:00
#PBS -l ncpus=24
#PBS -l mem=32G
#PBS -j oe
# Count model round 13: is the default path unchanged? A copy of the adopted build (agentssembler_workdir, 40 GB, default grouping
# and order) is reset to stage 09 with --keepDecision and run to D12 on main (38998e0, 0.3.33); a twin job does the same on
# count-model (b74c639, 0.3.36). The adopted build is only read.
# Resources: round 11's stages 11-15 on this genome peaked at 14.4 GB (stage 13) and took about 5 h in all; 24 cpus = compute.threads.

set -euo pipefail

SIDE=branch
CODE=tools/agentssembler_b74c639
P=SCRATCH/projects/14Q044
cd "$P/workdir"
W=diag/count_model/r13/$SIDE
CLI=$CODE/bin/agentssembler
echo "[$(date -Is)] job ${PBS_JOBID:-local} on $(hostname); agentssembler $(cat $CODE/agentssembler.commit); work $W"
if [ ! -f "$W/config.yaml" ]; then
  mkdir -p diag/count_model/r13
  cp -a agentssembler_workdir "$W.part"
  mv "$W.part" "$W"
  # data/relative_reference/murcott_hap1.fasta was restored on 2026-12-16 with CRLF and 15 more scaffolds; use the byte-identical copy the trial uses
  sed -i 's#  reference: SCRATCH/projects/14Q044/data/relative_reference/murcott_hap1.fasta#  reference: SCRATCH/projects/14Q044/workdir/reference_copy/murcott_hap1.fasta#' "$W/config.yaml"
  ln -sfn "$P/workdir/reference_copy/murcott_hap1.fasta" "$W/00_inputs/reference.fasta"
  grep -n "reference:" "$W/config.yaml"
  echo "[$(date -Is)] copied"
  python3 $CLI reset "$W" 09_order --keepDecision
fi
/usr/bin/time -v python3 diag/count_model/r13/replay.py $CLI "$W"
python3 $CLI status "$W"
echo "[$(date -Is)] done"
