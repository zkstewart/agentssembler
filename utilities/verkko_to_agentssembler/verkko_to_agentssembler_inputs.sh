#!/usr/bin/env bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Convert a Verkko assembly into the unitig FASTA + GFA pair that agentssembler expects.
# This reproduces the input conversion used for the HG002 agentssembler build (2026-12-01).
#
# What it does
#   1. Splits each Verkko contig at its scaffold gaps ([N..N] tokens in the scfmap). Each gap-free stretch becomes
#      one "piece": a contig with no gap keeps its name, otherwise the pieces are named <contig>_p1, _p2, ...
#      This undoes Verkko's own scaffolding, so agentssembler has to find those joins again from Hi-C.
#   2. Lists candidate links: pairs of piece ends whose terminal utig4 nodes are adjacent in Verkko's
#      homopolymer-compressed (HPC) graph, or that end in the same node. Only the graph's topology is used.
#      Its HPC overlap lengths cannot be converted to bases, because Verkko's contig ends do not sit on node boundaries.
#   3. Measures each candidate in base space: the 3' end window of one piece is aligned to the 5' start window
#      of the other (minimap2 asm5, one call per pair). A link is kept only when the alignment is a dovetail
#      (within 1 kb of both ends), spans at least 1 kb, and has at least 99% identity.
#      Kept links are written as GFA L lines in both directions, with the measured overlap as the CIGAR.
#
# Inputs (all from one Verkko run)
#   assembly.fasta                                   contigs (haplotype1-*, haplotype2-*, unassigned-*)
#   assembly.homopolymer-compressed.scfmap           contig -> Rukki path, with [N..N] gap tokens
#   assembly.homopolymer-compressed.trio.paths.tsv   Rukki paths (node lists; trio label, recorded but not used)
#   assembly.homopolymer-compressed.gfa              utig4 graph (HPC sequence and overlaps)
#
# Outputs, in OUTDIR
#   pieces.fasta, pieces.fasta.fai    the agentssembler unitigs_fasta
#   pieces.gfa                        the agentssembler unitigs_gfa (measured links)
#   pieces_map.tsv                    piece -> contig, index, length, Rukki path, trio label, terminal nodes
#   links_report.tsv                  every candidate link with its HPC overlap
#   measured/links_measured.tsv       every candidate with its alignment result and whether it was kept
#   ends_report.tsv                   graph successors of every piece end
#   pieces.hpc_runcount.gfa           first, superseded attempt (HPC overlaps converted by homopolymer-run counting,
#                                     which kept only 12 links); retained for the record, not used
#
# Expected for HG002 (the T2T Consortium's working Verkko trio assembly of 2022-08-12, used here)
#   2,043 contigs; 15 scfmap gaps in 13 contigs (11 split in two, 2 in three) -> 2,058 pieces, 6,061 Mb (21 Mb of N removed)
#   2,515 candidate piece-end pairs -> 1,564 kept dovetails (3,128 L lines), overlaps 1.5-168 kb, median 29 kb
#
# Tools used for the HG002 build: python 3.11, minimap2 2.29-r1283, samtools 1.18.
# Resources: step 1 is single-threaded and holds 2 Mb of each piece end in memory (about 48 GB for a 6 Gb diploid;
# about 3 h); step 2 took under 2 h on 8 threads with 32 GB.
#
# Usage: verkko_to_agentssembler_inputs.sh VERKKO_DIR OUTDIR [THREADS]
#   MINIMAP2 and SAMTOOLS may be set in the environment; otherwise they are taken from PATH.

set -euo pipefail

if [ $# -lt 2 ]; then
  sed -n '4,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
  exit 1
fi
VERKKO=$(readlink -f "$1")
OUT=$2
THREADS=${3:-8}
HERE=$(dirname "$(readlink -f "$0")")
MINIMAP2=${MINIMAP2:-minimap2}
SAMTOOLS=${SAMTOOLS:-samtools}

FASTA=$VERKKO/assembly.fasta
SCFMAP=$VERKKO/assembly.homopolymer-compressed.scfmap
PATHS=$VERKKO/assembly.homopolymer-compressed.trio.paths.tsv
GFA=$VERKKO/assembly.homopolymer-compressed.gfa
for f in "$FASTA" "$SCFMAP" "$PATHS" "$GFA" "$HERE/verkko_to_unitigs.py" "$HERE/measure_links.py"; do
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
done
command -v "$MINIMAP2" >/dev/null || { echo "minimap2 not found (set MINIMAP2)" >&2; exit 1; }
command -v "$SAMTOOLS" >/dev/null || { echo "samtools not found (set SAMTOOLS)" >&2; exit 1; }

mkdir -p "$OUT"
cd "$OUT"
echo "[$(date -Is)] versions"
python3 --version
"$MINIMAP2" --version
"$SAMTOOLS" --version | head -1

# 1. Pieces, piece map, candidate links. The script checks every contig's N runs against its scfmap gaps and its
#    Rukki path segments, and stops on any mismatch.
echo "[$(date -Is)] step 1: split contigs at scfmap gaps, list graph-adjacent piece ends"
python3 "$HERE/verkko_to_unitigs.py" "$FASTA" "$SCFMAP" "$PATHS" "$GFA" .
mv pieces.gfa pieces.hpc_runcount.gfa
"$SAMTOOLS" faidx pieces.fasta
"$SAMTOOLS" faidx "$FASTA" -o assembly.fasta.fai 2>/dev/null || "$SAMTOOLS" faidx "$FASTA"

# 2. Measure every candidate pair in base space.
echo "[$(date -Is)] step 2: measure candidate links with minimap2 ($THREADS threads)"
python3 "$HERE/measure_links.py" pieces.fasta links_report.tsv "$MINIMAP2" "$THREADS" measured

# 3. Install the measured graph as the agentssembler GFA.
cp measured/pieces.gfa pieces.gfa

# 4. Summary, to compare with the expected figures above.
echo "[$(date -Is)] summary"
CONTIG_FAI=assembly.fasta.fai; [ -s "$CONTIG_FAI" ] || CONTIG_FAI=$FASTA.fai
awk '{n++; s+=$2} END {printf "contigs %d, %.1f Mb\n", n, s/1e6}' "$CONTIG_FAI"
awk '{n++; s+=$2} END {printf "pieces %d, %.1f Mb\n", n, s/1e6}' pieces.fasta.fai
awk -F'\t' 'NR>1 && $4>1 {c[$2]=$4} END {for (k in c) {n[c[k]]++; g+=c[k]-1}
            printf "split contigs %d, gaps %d;", length(c), g; for (k in n) printf " %d contigs in %d pieces;", n[k], k; print ""}' pieces_map.tsv
awk -F'\t' 'NR>1 {n++; k+=$13} END {printf "candidate pairs %d, kept dovetails %d\n", n, k}' measured/links_measured.tsv
printf "GFA L lines (both directions) %s\n" "$(grep -c '^L' pieces.gfa)"
awk -F'\t' 'NR>1 && $13==1 {print $12}' measured/links_measured.tsv | sort -n |
  awk '{v[NR]=$1} END {if (NR) printf "kept overlaps: min %d, median %d, max %d bp\n", v[1], v[int((NR+1)/2)], v[NR]}'
echo "[$(date -Is)] done: use $OUT/pieces.fasta and $OUT/pieces.gfa as unitigs_fasta and unitigs_gfa"
