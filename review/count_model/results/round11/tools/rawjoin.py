#!/usr/bin/env python3
"""Round 11: raw reads at the 7 proposed overlap joins, from minimap2 (lr:hq) of raw reads >= 35 kb to joined.fa.

joined.tsv gives the overlap at [ova, ovb) of each joined sequence. Counted per pair, alignments with MAPQ >= 20 and
>= 75% matching bases of the aligned length:
  through   : one alignment from >= 10 kb before the overlap to >= 10 kb after it (the read holds the stretch once,
              with both chains' own sequence around it)
  stop_left : an alignment that starts >= 10 kb before the overlap and ends within 3 kb of its far end (ovb), with >= 10 kb
              of the read clipped there: the read goes on, but not into chain b
  stop_right: the mirror, from chain b's side, starting within 3 kb of ova with >= 10 kb clipped
  into      : alignments that reach >= 5 kb into the overlap from one side (any outcome), for context
Usage: rawjoin.py joined.tsv raw_vs_joined.paf.gz > rawjoin.tsv
"""
import gzip, sys, collections

J = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l[0] != "#"}
C = collections.defaultdict(collections.Counter); reads = collections.defaultdict(list)
for l in gzip.open(sys.argv[2], "rt"):
    s = l.split("\t")
    if s[5] not in J: continue
    ql, qs, qe, st, ts, te, nm, al, mq = int(s[1]), int(s[2]), int(s[3]), s[4], int(s[7]), int(s[8]), int(s[9]), int(s[10]), int(s[11])
    if mq < 20 or nm < 0.75 * al: continue
    ova, ovb = int(J[s[5]][5]), int(J[s[5]][6])
    lclip, rclip = (qs, ql - qe) if st == "+" else (ql - qe, qs)   # read bases beyond the alignment, left and right in target order
    c = C[s[5]]
    if ts <= ova - 10000 and te >= ovb + 10000: c["through"] += 1; reads[s[5]].append((s[0], ql, ts, te))
    elif ts <= ova - 10000 and abs(te - ovb) <= 3000 and rclip >= 10000: c["stop_left"] += 1
    elif te >= ovb + 10000 and abs(ts - ova) <= 3000 and lclip >= 10000: c["stop_right"] += 1
    if (ts <= ova and te >= ova + 5000) or (te >= ovb and ts <= ovb - 5000): c["into"] += 1
print("#pair\tend_a\tend_b\toverlap\tthrough\tstop_left\tstop_right\tinto\tlongest_through_read")
for p, j in J.items():
    c = C[p]; lr = max((r[1] for r in reads[p]), default=0)
    print(p, j[1], j[2], j[3], c["through"], c["stop_left"], c["stop_right"], c["into"], lr, sep="\t")
