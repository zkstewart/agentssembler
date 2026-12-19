#!/bin/bash -l
#PBS -N agent_14Q044_cm13_compare
#PBS -P PROJECT_CODE
#PBS -l walltime=01:00:00
#PBS -l ncpus=1
#PBS -l mem=8G
#PBS -j oe
# Count model round 13: byte comparison of the main and count-model copies' stage 09+ outputs (a few GB of reads and compares; one cpu).

set -euo pipefail

cd SCRATCH/projects/14Q044/workdir/diag/count_model/r13
echo "[$(date -Is)] job ${PBS_JOBID:-local} on $(hostname)"
python3 compare.py main branch compare.main_vs_branch.tsv
echo "[$(date -Is)] done"
