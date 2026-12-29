#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Sequence that stands twice on one scaffold, both times at a gap, read from the built scaffolds (D16, D10). Chains that share a stretch and are not
joined there are written one after the other: an overlap that no graph link names, a tail that repeats the chain across the gap, or both arms of
a bubble. Other checks read alignments between unitigs, which can lack the pair or lose it where an overlap was trimmed; this one compares the bases.
The first and last --window bp between gaps are cut into 31-mers. Those found exactly twice at the gaps of a scaffold are anchors, so a repeat
array gives none. Windows of 4 and 16 times that, by a sample of the 31-mers, then look for copies too long for the first: up to about 8 Mb.
Copies that differ by more than about 2.5% (alike under 0.4), or that are mostly repeat, are not found. A row needs --minBp in line, --minLike of the 31-mers in common, and each copy within --maxEdge of a gap or a scaffold end, and a gap between them.
Column kind, for what the two copies are:
  same    nearly identical (alike >= 0.97): one overlap, written on both sides
  alike   more differences, up to about 2.5%: often the two arms of a bubble; as far as this test goes also a real tandem copy
  array   the two facing ends of one gap agree end to end, but inside a repeat, where equal ends need not be one copy
alike is the share of anchors in the non-repeat 31-mers of the first copy (0.97 is about 1 difference in 1,000 bp); for array, of 100-mers found in place.
edge_a and edge_b are bp from each copy to its nearest gap or scaffold end; between is the sequence between the copies, gaps left out.
With --chains, --depth and --hap: the reads on each copy, as multiples of one haplotype's depth. Reads of one sequence are shared between its
copies, so two halves are one copy; two full copies are two alleles, or a real duplication. Corrected reads run low in satellite: figures, not a verdict.
Usage: gap_copies.py scaffolds.agp scaffolds.fasta (with .fai) [--chains chains.agp --depth depth.windows.tsv --hap H] > gap_copies.tsv'''
import argparse, collections, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_agp, ChainDepth
from kmerlib import Fasta, kmers
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "agp fasta".split(): p.add_argument(x)
for x in "chains depth".split(): p.add_argument("--" + x)
p.add_argument("--hap", type=float); p.add_argument("--window", type=int, default=500000); p.add_argument("--minBp", type=int, default=10000)
p.add_argument("--minLike", type=float, default=0.4); p.add_argument("--maxEdge", type=int, default=25000)
a = p.parse_args(); K = 31
F = Fasta(a.fasta); get = F.get; size = F.size
def in_place(L, R):
    """longest stretch that ends L and starts R, with 90% or more of its 100-mers in place: (bp, share)"""
    best = (0, 0); tried = set()
    for o in range(0, 2000, 200):
        q = L.find(R[o:o + 100])
        while q != -1:
            m = len(L) - q + o
            if a.minBp <= m <= len(R) and m // 20 not in tried:
                tried.add(m // 20); ok = n = s = 0
                for x in range(0, m - 100, 100):
                    n += 1; c = len(L) - m + x + s; z = L.find(R[x:x + 100], max(0, c - 60), c + 160)
                    if z != -1: ok += 1; s += z - c
                    elif n >= 20 and ok < n / 2: break
                if ok / n >= 0.9: best = max(best, (m, ok / n))
            q = L.find(R[o:o + 100], q + 1)
    return best
def copies(c, run, near, w, f):
    """rows of scaffold c from the first and last w bp of each run, by one in f of their 31-mers; and where the repeat ones stand"""
    piece = []; mine = []; V = []; starts = np.array([x for x, _ in run])
    for x, y in run: piece += [(x, y)] if y - x <= 2 * w else [(x, x + w), (y - w, y)]
    for x, y in ((u, min(u + 1000000 + K - 1, y)) for x, y in piece for u in range(x, max(x + 1, y - K + 1), 1000000)):
        k, fw, ok = kmers(get(c, x, y)); m = np.nonzero(ok & (k * np.uint64(0x9E3779B97F4A7C15) <= np.uint64(2 ** 64 // f - 1)))[0]; V.append((k[m], fw[m], m + x))
    k, fw, pos = (np.concatenate(v) for v in zip(*V)); o = np.argsort(k, kind="stable"); k, fw, pos = k[o], fw[o], pos[o]
    if not len(k): return mine, pos
    at = np.nonzero(np.concatenate([[True], k[1:] != k[:-1]]))[0]; cnt = np.diff(np.append(at, len(k))); t = at[cnt == 2]
    rep = np.sort(pos[np.repeat(cnt, cnt) > 2]); X, Y, same = pos[t], pos[t + 1], fw[t] == fw[t + 1]   # stable sort: X < Y
    m = np.searchsorted(starts, X, "right") != np.searchsorted(starts, Y, "right"); X, Y, same = X[m], Y[m], same[m]   # a gap between the two
    for st in "+-":
        m = same == (st == "+"); x, y = X[m], Y[m]; o = np.argsort(x); x, y = x[o], y[o]; loci = []
        if not len(x): continue
        cut = np.nonzero((np.abs(np.diff(y - x if st == "+" else y + x)) > 50) | (np.diff(x) > 5000))[0] + 1
        for s, e in zip([0, *cut], [*cut, len(x)]):
            if e - s < 20: continue
            i, j, u, v = int(x[s]), int(x[e - 1]) + K, int(y[s:e].min()), int(y[s:e].max()) + K; off = u - i if st == "+" else v + i
            for z in reversed(loci):
                if i - z[1] <= 50000 and max(u - z[3], z[2] - v) <= 50000 and abs(off - z[6]) <= 20000: z[1] = max(z[1], j); z[2] = min(z[2], u); z[3] = max(z[3], v); z[4] += e - s; z[5] += j - i; z[6] = off; break
            else: loci.append([i, j, u, v, e - s, j - i, off])
        for i, j, u, v, n, bp, _ in loci:
            r = (np.searchsorted(rep, j) - np.searchsorted(rep, i)) * f / (j - i); n *= f; like = min(1.0, n / max(1.0, bp - (j - i) * r)); ea, eb = near(i, j), near(u, v)
            if bp >= a.minBp and n / bp >= 0.3 and like >= a.minLike and max(ea, eb) <= a.maxEdge and j <= u: mine.append((c, i, j, u, v, st, bp, "same" if like >= 0.97 else "alike", like, r, ea, eb))
    return mine, rep
P, _ = read_agp(a.agp); S = collections.defaultdict(list); G = collections.defaultdict(list); DP = ChainDepth(a.chains, a.depth) if a.depth else None
for l in open(a.agp):
    s = l.split("\t")
    if l[0] != "#" and s[4] in "NU": G[s[0]].append((int(s[1]) - 1, int(s[2])))
for u, ps in P.items():
    for c, cs, x, y, o in ps: S[c].append((cs, cs + y - x, u, x, y, o))
def reads(c, x, y):
    n = d = 0; ch = collections.Counter()
    for s, e, u, f, t, o in S[c]:
        i, j = max(x, s), min(y, e)
        if i < j: m, q, k = DP.over(u, *((f + i - s, f + j - s) if o == "+" else (t - j + s, t - i + s))); n += m; d += q; ch.update(k)
    return (f"{d / n / a.hap:.2f}" if n else "."), ",".join(k for k, m in ch.most_common() if m >= 1000) or "."
print("#scaffold\tstart_a\tend_a\tstart_b\tend_b\tstrand\tbp\tkind\talike\trepeat\tedge_a\tedge_b\tbetween\treads_a\treads_b\tchains_a\tchains_b"); rows = []
for c, gaps in G.items():
    gaps.sort(); run = [(x, y) for x, y in zip([0] + [e for _, e in gaps], [g for g, _ in gaps] + [size[c]]) if y > x]; mine = []; last = 0
    edges = [0, size[c]] + [z for g in gaps for z in g]; near = lambda x, y: min(min(abs(z - x), abs(z - y)) for z in edges)
    for w, f in ((a.window, 1), (4 * a.window, 4), (16 * a.window, 16)):    # wider windows, for longer copies only: a wide window alone would lose a short copy whose k-mers recur
        if last and max(y - x for x, y in run) <= 2 * last: break          # the window before took in the whole scaffold
        found, rp = copies(c, run, near, w, f); rep = rep if last else rp
        for z in found:
            same = [m for m in mine if m[5] == z[5] and m[1] < z[2] and z[1] < m[2] and m[3] < z[4] and z[3] < m[4]]
            if not last or max(z[2] - z[1], z[4] - z[3]) > last - a.maxEdge and z[6] > 1.05 * max((m[6] for m in same), default=0): mine = [m for m in mine if not last or m not in same] + [z]
        last = w
    for (x, g), (e, y) in zip(run, run[1:]):
        if any(z[2] > g - a.maxEdge and z[2] <= g and e <= z[3] < e + a.maxEdge for z in mine): continue
        m, f = in_place(get(c, max(x, g - 200000), g), get(c, e, min(y, e + 200000)))
        if m: r = (np.searchsorted(rep, g) - np.searchsorted(rep, g - m)) / m; mine.append((c, g - m, g, e, e + m, "+", m, "array" if r >= 0.5 else "same", f, r, 0, 0))
    rows += [(*z, z[3] - z[2] - sum(e - g for g, e in gaps if z[2] <= g and e <= z[3])) for z in mine]
for z in sorted(rows, key=lambda z: (z[7] == "array", -z[6])):
    (ra, ca), (rb, cb) = (reads(z[0], *z[1:3]), reads(z[0], *z[3:5])) if DP else ((".", "."), (".", "."))
    print(*z[:8], f"{z[8]:.2f}", f"{z[9]:.2f}", *z[10:], ra, rb, ca, cb, sep="\t")
