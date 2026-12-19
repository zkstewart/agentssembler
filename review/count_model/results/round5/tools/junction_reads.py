#!/usr/bin/env python3
"""Raw-read support at each chain junction of a build (diagnostic, not part of agentssembler).

Usage: junction_reads.py JUNCTIONS_TSV RAW_PAF_GZ OUT_TSV

For each row of 13_scaffold/*.graph.junctions.tsv, take the window [pos, pos+100]
(100 bp covers the gap of a hic junction). Count, among alignments with MAPQ >= 20 and matching bases >= 0.75 x block length
(raw reads with fold-backs or junk give long blocks of a few % identity):
  span    reads whose alignment covers pos-2000 .. pos+100+2000
  clip_L  alignments ending within 1 kb left of the window with >= 5 kb of the read unaligned past the end
  clip_R  the same on the right side (alignment starting within 1 kb right of the window)
  depth   alignments overlapping pos-20 kb .. pos-10 kb (a flank depth reference)
call: support if span >= 3; contradict if span == 0 and max(clip) >= 3; else weak.
"""
import bisect
import gzip
import sys

FLANK, WIN, CLIPD, CLIPMIN, MINQ, MINID = 2000, 100, 1000, 5000, 20, 0.75


def main():
    junc_path, paf_path, out_path = sys.argv[1:4]
    rows, by_seq = [], {}
    with open(junc_path) as fh:
        header = None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = f
                continue
            pos = int(f[1])
            rows.append(f + [0, 0, 0, 0])
            by_seq.setdefault(f[0], []).append((pos, len(rows) - 1))
    for k in by_seq:
        by_seq[k].sort()
    keys = {k: [p for p, _ in v] for k, v in by_seq.items()}
    with gzip.open(paf_path, "rt") as fh:
        for line in fh:
            f = line.split("\t", 12)
            t = f[5]
            if t not in by_seq or int(f[11]) < MINQ or int(f[9]) < MINID * int(f[10]):
                continue
            qlen, qs, qe, strand = int(f[1]), int(f[2]), int(f[3]), f[4]
            ts, te = int(f[7]), int(f[8])
            # unaligned read beyond the target end / before the target start
            if strand == "+":
                tail_r, tail_l = qlen - qe, qs
            else:
                tail_r, tail_l = qs, qlen - qe
            pl = keys[t]
            lo = bisect.bisect_left(pl, ts - 20000 - WIN)
            hi = bisect.bisect_right(pl, te + 20000)
            for i in range(lo, hi):
                pos, ri = by_seq[t][i]
                r = rows[ri]
                if ts <= pos - FLANK and te >= pos + WIN + FLANK:
                    r[-4] += 1
                if pos - CLIPD <= te <= pos + WIN and tail_r >= CLIPMIN:
                    r[-3] += 1
                if pos <= ts <= pos + WIN + CLIPD and tail_l >= CLIPMIN:
                    r[-2] += 1
                if ts < pos - 10000 and te > pos - 20000:
                    r[-1] += 1
    with open(out_path, "w") as out:
        out.write("\t".join(header + ["span", "clip_L", "clip_R", "depth", "call"]) + "\n")
        for r in rows:
            span, cl, cr = r[-4], r[-3], r[-2]
            call = "support" if span >= 3 else ("contradict" if span == 0 and max(cl, cr) >= 3 else "weak")
            out.write("\t".join(str(x) for x in r) + "\t" + call + "\n")


if __name__ == "__main__":
    main()
