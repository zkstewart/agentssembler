#!/bin/bash
# run_s3.sh OUTDIR CHROMS "extra args": hic_order with stage 3 on 17Q015 live inputs, outputs to OUTDIR only
OUT=$1; CH=$2; shift 2
W=/home/stewarz2/research/genomes/17Q015/agentssembler_workdir; D=$W/12_shared; T=/tmp/claude-1000/-home-stewarz2-research-genomes-292/92fb7f42-8df5-4ca6-a107-1fdf169b17ff/scratchpad/trials
mkdir -p $OUT
for c in $CH; do
  python3 /home/stewarz2/github/agentssembler_review/scripts/hic_order.py $D/by_chrom/$c.groups.tsv $D/pairs.tsv.gz,$D/pairs.rescue_order.tsv.gz $D/chains.fasta.fai $OUT/$c.order.tsv --endLinks $D/order_links.tsv --linkBonus 20000 --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin 366 --decayIn $D/by_chrom/decay.tsv --alleleBlocks $W/10_groups/alleles.blocks.tsv --repeat $W/10_groups/chain_repeat.tsv --runsOut $OUT/$c.runs.tsv --junctionsOut $OUT/$c.junctions.tsv --proposalsOut $OUT/$c.proposals.tsv "$@" > $OUT/$c.log 2>&1 &
done
wait
