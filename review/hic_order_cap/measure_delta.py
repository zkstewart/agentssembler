#!/usr/bin/env python3
"""For each group's order: over every candidate of one full climb() scan (block moves and reversals), the Hi-C pair terms a
full total() looks up (all chain pairs with pairs) against those a delta update needs (pairs whose separation or orientation
changes: block x rest, plus the skipped-over segment x everything outside the moved span). Also the index checks (loop work).
Full-scan model only; the real-climb counts in PLAN.md came from a counting copy of order_kernel.c.
Usage: measure_delta.py groups.tsv pairs.tsv.gz[,..] order.tsv stats.tsv minWithin label"""
import sys, gzip, collections, numpy as np
groups, pairs, order_f, stats, minw, label = sys.argv[1:7]; minw = float(minw)
of = {}
for l in open(groups):
    if l[0] == "#": continue
    c, _, g = l.rstrip().split("\t")
    if g != "unassigned": of[c] = g
low = { l.split("\t")[0] for l in open(stats) if l[0] != "#" and l.strip() and float(l.split("\t")[2]) < minw }
nb = set()
for f in pairs.split(","):
    for l in gzip.open(f, "rt"):
        x, _, y, _ = l.split("\t", 3)
        if x != y and x in of and y in of and of[x] == of[y]: nb.add((x, y) if x < y else (y, x))
O = collections.defaultdict(list)
for l in open(order_f):
    r = l.split("\t")
    if l[0] != "#" and r[1] != ".": O[r[0]].append(r[2])
def rect(S, a, b, c, d):   # sum of Z[a:b, c:d] from 2D prefix sums
    if a >= b or c >= d: return 0
    return S[b, d] - S[a, d] - S[b, c] + S[a, c]
for g, ch in sorted(O.items()):
    n = len(ch)
    if n < 3: continue
    for stage in (0, 1):
        Z = np.zeros((n, n), dtype=np.int64)
        for a_ in range(n):
            for b_ in range(a_ + 1, n):
                k = (ch[a_], ch[b_]) if ch[a_] < ch[b_] else (ch[b_], ch[a_])
                if k in nb and (stage or (ch[a_] not in low and ch[b_] not in low)): Z[a_, b_] = Z[b_, a_] = 1
        S = np.zeros((n + 1, n + 1), dtype=np.int64); S[1:, 1:] = Z.cumsum(0).cumsum(1)
        P = int(Z.sum() // 2); full = dl = full_idx = dl_idx = cands = 0
        for size in range(1, n):
            for x in range(0, n - size + 1):
                bz = rect(S, x, x + size, 0, n) - rect(S, x, x + size, x, x + size)   # block x rest
                pos = np.arange(0, n - size + 1)
                m0 = np.where(pos < x, pos, np.where(pos > x, x + size, x)); m1 = np.where(pos < x, x, np.where(pos > x, pos + size, x))
                lo = np.minimum(m0, x); hi = np.maximum(m1, x + size)
                R = lambda a, b, c, d: np.where((a < b) & (c < d), S[b, d] - S[a, d] - S[b, c] + S[a, c], 0)
                mz = R(m0, m1, 0, lo) + R(m0, m1, hi, n)
                nw = np.where(pos != x, 2, 1)
                cands += int(nw.sum()); full += int(nw.sum()) * P; dl += int((nw * (bz + mz)).sum())
                full_idx += int(nw.sum()) * n * (n - 1) // 2; dl_idx += int((nw * (size * (n - size) + (m1 - m0) * (n - (hi - lo)))).sum())
        print(f"{label}\t{g}\t{n}\tstage{stage + 1}\tpairs {P}\tdensity {P / (n * (n - 1) / 2):.2f}\tcandidates {cands}\t"
              f"lookups full/delta {full / max(dl, 1):.1f}x\tindex work full/delta {full_idx / max(dl_idx, 1):.1f}x", flush=True)
