#!/usr/bin/env bash
# Stage 08 on two reads over long overlaps, twice (the second run uses its cache). Run from the repository root with minimap2 and seqkit on PATH.
# Each overlap exceeds the normal 30 kb flank. Only read r spans both outer anchors.
set -eu
export AS_REPO="$PWD" AS_WORK="$(mktemp -d)"
export AS_MINIMAP2="$(command -v minimap2)" AS_SEQKIT="$(command -v seqkit)" AS_SAMTOOLS=samtools
export AS_COLLAPSED=false AS_GROUP_METHOD=joint AS_PLOIDY=2 AS_HOPS=3 AS_READ_PRESET=lr:hq AS_THREADS=2
export AS_READS_LINK="$AS_WORK/reads.fa"
echo "Smoke test outputs in $AS_WORK"
cd "$AS_WORK"
mkdir 10_groups 12_broken 11_ont_chains
python3 - <<'PY'
from pathlib import Path
import gzip,random
seq="".join(random.Random(2026).choices("ACGT",k=120000))
Path("12_broken/chains.fasta").write_text(f">a\n{seq[:55000]}\n>x\n{seq[20000:100000]}\n>b\n{seq[65000:]}\n")
Path("10_groups/end_links.tsv").write_text("a+\tx-\t0\tNA\t35000\nx+\tb-\t0\tNA\t35000\n")
Path("10_groups/groups.tsv").write_text("a\t55000\tg01\nb\t55000\tg01\nx\t80000\tunassigned\n")
Path("10_groups/groups.chroms.tsv").write_text("g01\tc0\n")
Path("reads.fa").write_text(f">r\n{seq}\n>s\n{seq[30000:110000]}\n")
with gzip.open("11_ont_chains/ont_vs_chains.paf.gz","wt") as f:
 for name in ("r","s"):
  f.write(f"{name}\t120000\t0\t20000\t+\ta\t55000\t30000\t50000\t20000\t20000\t60\n")
PY
bash "$AS_REPO/stages/08_bridges.sh"
bash "$AS_REPO/stages/08_bridges.sh"
cd 13_scaffold/bridges
cat choices.tsv outer/anchors.tsv
awk -F'\t' 'NR==2 && $7==2 {ok=1} END{exit !ok}' choices.tsv
awk -F'\t' 'NR==2 && $7==20000 && $8==20000 && $12==2 && $13==1 {ok=1} END{exit !ok}' outer/anchors.tsv
