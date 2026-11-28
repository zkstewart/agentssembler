#!/bin/bash
# run_order.sh OUTDIR SCRIPTDIR [extra hic_order args...]: stage 09 hic_order on all 17Q015 chromosomes, reading the live inputs, writing OUTDIR only
OUT=$1; SC=$2; shift 2
W=/home/stewarz2/research/genomes/17Q015/agentssembler_workdir; D=$W/12_shared
PAIRS=$D/pairs.tsv.gz,$D/pairs.rescue_order.tsv.gz
mkdir -p "$OUT"
for c in c0 c1 c2 c3 c4 c5 c6 c7 c8; do
  python3 $SC/hic_order.py $D/by_chrom/$c.groups.tsv "$PAIRS" $D/chains.fasta.fai $OUT/$c.order.tsv --endLinks $D/order_links.tsv --linkBonus 20000 --telomeres $D/telomeres.tsv --stats $D/chain_stats.tsv --minWithin 366 --decayIn $D/by_chrom/decay.tsv "$@" > $OUT/$c.log 2>&1 &
done
wait
echo done
