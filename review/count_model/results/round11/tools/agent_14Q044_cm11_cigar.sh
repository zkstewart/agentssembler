#!/bin/bash -l
#PBS -N agent_14Q044_cm11_cigar
#PBS -P PROJECT_CODE
#PBS -l walltime=02:00:00
#PBS -l ncpus=8
#PBS -l mem=8G
#PBS -j oe
# Round 11: the 26 raw reads that run through 3 of the 7 overlap joins, realigned with CIGARs (minimap2 -c --cs) to the joined
# sequences, to see how they treat the 207 bp repeat stub at chain0035's start. Picking 26 reads by name streams the whole BAM
# (the joincheck stream took 32 min), so 2 h; 8 cpus for samtools decompression, small memory.
set -euo pipefail
O=SCRATCH/projects/14Q044/workdir/diag/count_model/r11/joincheck
MM=HOME/minimap2
ST=PKG/samtools
cd "$O"
echo "[$(date -Is)] job ${PBS_JOBID:-local}"
"$ST" view -@ 6 -N through.ids SCRATCH/projects/14Q044/data/nanopore/14Q044.sup.bam | awk -F'\t' '{print ">"$1"\n"$10}' > through.fa
grep -c '>' through.fa
"$MM" -x lr:hq -c --cs -t 4 joined.fa through.fa > through_vs_joined.paf 2> through_vs_joined.log
echo "[$(date -Is)] done"
