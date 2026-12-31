#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Sequence that stands twice on one scaffold, both times at a gap, read from the built scaffolds (D16, D10). Chains that share a stretch and are not
joined there are written one after the other: an overlap that no graph link names, a tail that repeats the chain across the gap, or both arms of
a bubble. Other checks read alignments between unitigs, which can lack the pair or lose it where an overlap was trimmed; this one compares the bases.
The first and last --window bp between gaps are cut into 31-mers. Those found exactly twice at the gaps of a scaffold are anchors, so a repeat
array gives none. Windows of 4 and 16 times that, by a sample of the 31-mers, then look for copies too long for the first: up to about 8 Mb.
Copies that differ by more than about 2.5% (alike under 0.4), or that are mostly repeat, are not found. A row needs --minBp in line, --minLike of the 31-mers in common, and each copy within --maxEdge of a gap or a scaffold end, and a gap between them.
The facing ends of each gap are also laid on each other base for base, in a repeat too: up to 200 kb, at most --maxDiff percent apart (what gap filling takes as one overlap).
So are the two ends of each run between gaps. Away from a gap's own two ends a repeat hides a copy still.
Column kind, for what the two copies are:
  same    nearly identical (alike >= 0.97): one overlap, written on both sides
  alike   more differences, up to about 2.5%: often the two arms of a bubble; as far as this test goes also a real tandem copy
  array   the two facing ends of one gap agree end to end, but inside a repeat, or at more than one length: equal ends need not be one copy there
  ring    a run between gaps or scaffold ends begins and ends with the same stretch: a ring in the graph, cut open anywhere (D09), where it is one chain (chains_a and
          chains_b) and depth_says is not two_copies; otherwise a real copy at each end, or two chains that share a stretch
alike is the share of anchors in the non-repeat 31-mers of the first copy (0.97 is about 1 difference in 1,000 bp); for ends laid on each other, of all 31-mers, found in place.
diff is the differences between the copies in percent, counted for ends laid on each other, from alike for the others (about); lengths: at how many lengths the ends agree within --maxDiff,
the one listed being the best (. where not tried). More than 1: an array, whose units fit each other, so the length is not known.
edge_a and edge_b are bp from each copy to its nearest gap or scaffold end; between is the sequence between the copies, gaps left out.
With --chains, --depth and --hap: the reads on each copy, as multiples of one haplotype's depth. Reads of one sequence are shared between its
copies, so two halves are one copy; two full copies are two alleles, or a real duplication. Corrected reads run low in satellite: figures, not a verdict.
With --rawDepth too, a table of the raw reads like --depth's: raw_a and raw_b, the same by raw reads, which satellite does not lose.
  depth_says   what the two add up to: one_copy, two_copies, or not_told. In a repeat corrected reads can show two copies (1.5 or more) but not one, and raw ones show one at 0.5 to 1.2,
             since a single copy of satellite reads 0.6 to 1.2. Elsewhere one copy is 0.5 to 1.5. Reads that cross are counted by gap_consensus.py --reads raw (D18)
The homologs (the same name with another _h<k>) are searched for the stretch too, for all kinds but array:
  written    times it stands on this scaffold and its homologs; reads_all: the reads on all of them, with --depth
  homolog_a, homolog_b   the share of each copy's non-repeat 31-mers that the homolog's copy has. The higher value over the homologs
  odd        a or b, for alike only: the copy that is the homolog's allele (0.97 or more, and the other copy under that), where the stretch is written more often
             than its reads allow (reads_all under written - 0.5). The other copy is then this haplotype's own
  cut        what goes with the odd copy, up to the gap or the end of the scaffold beside it: chain:from-to (0-based, within some kb), or chain:whole where under
             5 kb of a chain would stay, for each chain
  break_at   with --d04, the same cuts as rows of edits/chain_breaks.txt take them, chain:position on the unbroken chains of stage 08; ? if the base is not in them
The verdict rests on depth: three real copies read as two where corrected reads run low.
Usage: gap_copies.py scaffolds.agp scaffolds.fasta (with .fai) [--chains chains.agp --depth depth.windows.tsv --hap H [--rawDepth raw_depth.windows.tsv]] [--d04 08_final_chains/chains.agp --cuts unitig_cuts.tsv] > gap_copies.tsv'''
import argparse, collections, os, re, statistics, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_agp, lift, ChainDepth, UnitigCuts
from kmerlib import Fasta, kmers
from gaplib import edit_distance
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "agp fasta".split(): p.add_argument(x)
for x in "chains depth rawDepth d04 cuts".split(): p.add_argument("--" + x)
p.add_argument("--hap", type=float); p.add_argument("--window", type=int, default=500000); p.add_argument("--minBp", type=int, default=10000)
p.add_argument("--minLike", type=float, default=0.4); p.add_argument("--maxEdge", type=int, default=25000); p.add_argument("--maxDiff", type=float, default=2)
a = p.parse_args(); K = 31
F = Fasta(a.fasta); get = F.get; size = F.size
def in_place(L, R):
    """the stretch that ends L and starts R, at most --maxDiff percent apart: (bp, share of its 31-mers in place, percent apart, lengths that fit), or None.
    Of several lengths the one with most sequence left once each difference is paid for: at --maxDiff a stretch is worth nothing."""
    fit = {}
    for o in range(0, 2000, 100):
        q = L.find(R[o:o + K])
        while q != -1:
            m = len(L) - q + o
            if a.minBp <= m <= len(R) and not any(m // 20 + d in fit for d in (-1, 0, 1)):
                ok = n = s = 0; hit = [(0, 0)]                             # hit: bases of the stretch in L and in R that lie on each other
                for x in range(0, m - K, 97):
                    n += 1; c = len(L) - m + x + s; z = L.find(R[x:x + K], max(0, c - 40), c + 40 + K)
                    if z != -1:
                        ok += 1; s += z - c
                        if x - hit[-1][1] >= 3000: hit.append((z - len(L) + m, x))
                    elif n >= 40 and ok < 0.4 * n: break
                fit[m // 20] = (m, ok / max(n, 1), hit)
            q = L.find(R[o:o + K], q + 1)
    fit = [z for z in fit.values() if z[1] >= (1 - a.maxDiff / 100) ** K]     # what is left of 31-mers at that many differences; they lie in clusters, so more are counted for the best
    for m, f, hit in sorted(fit, key=lambda z: -z[0] * (1 - 100 * (1 - z[1] ** (1 / K)) / a.maxDiff))[:3]:
        A, B = L[len(L) - m:], R[:m]; d = 100 * sum(edit_distance(A[x:u], B[y:v]) for (x, y), (u, v) in zip(hit, hit[1:] + [(m, m)])) / m
        if d <= a.maxDiff: return m, f, d, len(fit)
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
P, _ = read_agp(a.agp); CH, CL = read_agp(a.chains) if a.chains else ({}, {}); OLD = read_agp(a.d04)[0] if a.d04 and os.path.exists(a.d04) else None; CUT = UnitigCuts(a.cuts or ""); S = collections.defaultdict(list); G = collections.defaultdict(list); DP = ChainDepth(a.chains, a.depth) if a.depth else None
RW = ChainDepth(a.chains, a.rawDepth) if DP and a.rawDepth else None; hapRaw = 0
if RW:     # what the raw reads read where the corrected ones show one copy
    one = {(c, x): d for c, v in DP.W.items() for x, _, d in v if 0.8 <= d / a.hap <= 1.2}; at1 = [d for c, v in RW.W.items() for x, _, d in v if (c, x) in one]; hapRaw = statistics.median(at1) if at1 else 0
for l in open(a.agp):
    s = l.split("\t")
    if l[0] != "#" and s[4] in "NU": G[s[0]].append((int(s[1]) - 1, int(s[2])))
for u, ps in P.items():
    for c, cs, x, y, o in ps: S[c].append((cs, cs + y - x, u, x, y, o))
def reads(c, x, y, DP=DP, hap=a.hap):
    n = d = 0; ch = collections.Counter()
    for s, e, u, f, t, o in S[c]:
        i, j = max(x, s), min(y, e)
        if i < j: m, q, k = DP.over(u, *((f + i - s, f + j - s) if o == "+" else (t - j + s, t - i + s))); n += m; d += q; ch.update(k)
    return (f"{d / n / hap:.2f}" if n else "."), ",".join(k for k, m in ch.most_common() if m >= 1000) or "."
def depth_says(rep_, cor, raw):
    s, r = (sum(map(float, v)) if "." not in v else None for v in (cor, raw))
    if not rep_: s = s if r is None else r; return "." if s is None else "one_copy" if 0.5 <= s < 1.5 else "two_copies" if s >= 1.5 else "not_told"
    if r is None: return "." if s is None else "two_copies" if s >= 1.5 else "not_told"
    return "one_copy" if 0.5 <= r <= 1.2 else "two_copies" if r >= 1.5 else "not_told"
def once(s):
    k, _, ok = kmers(s); k, n = np.unique(k[ok], return_counts=True); return k[n == 1]
def on_homologs(c, A, B):
    """copies of a stretch on the homologs of scaffold c: (scaffold, start, end, share of A's single 31-mers there, share of B's)"""
    m = re.fullmatch(r"(.+)_h\d+", c); out = []
    for h in (x for x in size if m and x != c and re.fullmatch(re.escape(m[1]) + r"_h\d+", x)):
        U = np.union1d(A, B); hit = []; got = []
        for x in range(0, size[h], 1000000):
            k, _, ok = kmers(get(h, x, x + 1000000 + K - 1)); i = np.nonzero(ok)[0]; i = i[np.isin(k[i], U)]; hit.append(i + x); got.append(k[i])
        hit, got = np.concatenate(hit), np.concatenate(got)
        for i in np.split(np.arange(len(hit)), np.nonzero(np.diff(hit) > 20000)[0] + 1):
            if not len(i): continue
            la, lb = (float(np.isin(X, got[i]).mean()) for X in (A, B))
            if max(la, lb) >= a.minLike: out.append((h, int(hit[i[0]]), int(hit[i[-1]]) + K, la, lb))
    return out
def leave_out(c, x, y):
    """bases x to y of scaffold c on their chains: (cut, break_at)"""
    part = {}                                                   # chain -> [first, last + 1]
    for s, e, u, f, t, o in S[c]:
        i, j = max(x, s), min(y, e)
        if i >= j: continue
        v, w = (f + i - s, f + j - s) if o == "+" else (t - j + s, t - i + s)
        for h, cs, y0, y1, co in CH.get(u, ()):
            m, n = max(v, y0), min(w, y1)
            if m < n: q = (cs + m - y0, cs + n - y0) if co == "+" else (cs + y1 - n, cs + y1 - m); z = part.setdefault(h, [*q]); z[0] = min(z[0], q[0]); z[1] = max(z[1], q[1])
    whole = {h for h, (m, n) in part.items() if m + CL[h] - n < 5000}      # split_unitigs.py makes no shorter piece
    def old(h, x):                                              # base x of chain h, on the unbroken chains
        for u, L in CH.items():
            for k, cs, y0, y1, co in L:
                if k == h and cs <= x < cs + y1 - y0: v = y0 + x - cs if co == "+" else y1 - 1 - x + cs; z = lift(OLD, CUT.of.get(u, (u,))[0], CUT.position(u, v)); return "?" if z[0] is None else f"{z[0]}:{z[1]}"
        return "?"
    at = [old(h, z) for h, (m, n) in part.items() if h not in whole for z in (m, n) if 5000 <= z <= CL[h] - 5000] if OLD is not None else []
    return ",".join(f"{h}:whole" if h in whole else f"{h}:{m}-{n}" for h, (m, n) in part.items()) or ".", ",".join(at) or "."
print("#scaffold\tstart_a\tend_a\tstart_b\tend_b\tstrand\tbp\tkind\talike\trepeat\tedge_a\tedge_b\tbetween\treads_a\treads_b\tchains_a\tchains_b\twritten\treads_all\thomolog_a\thomolog_b\todd\tcut\tbreak_at\tdiff\tlengths\traw_a\traw_b\tdepth_says"); rows = []; edges_of = {}; laid = {}
for c, gaps in G.items():
    gaps.sort(); run = [(x, y) for x, y in zip([0] + [e for _, e in gaps], [g for g, _ in gaps] + [size[c]]) if y > x]; mine = []; last = 0
    edges = [0, size[c]] + [z for g in gaps for z in g]; edges_of[c] = edges; near = lambda x, y: min(min(abs(z - x), abs(z - y)) for z in edges)
    for w, f in ((a.window, 1), (4 * a.window, 4), (16 * a.window, 16)):    # wider windows, for longer copies only: a wide window alone would lose a short copy whose k-mers recur
        if last and max(y - x for x, y in run) <= 2 * last: break          # the window before took in the whole scaffold
        found, rp = copies(c, run, near, w, f); rep = rep if last else rp
        for z in found:
            same = [m for m in mine if m[5] == z[5] and m[1] < z[2] and z[1] < m[2] and m[3] < z[4] and z[3] < m[4]]
            if not last or max(z[2] - z[1], z[4] - z[3]) > last - a.maxEdge and z[6] > 1.05 * max((m[6] for m in same), default=0): mine = [m for m in mine if not last or m not in same] + [z]
        last = w
    for (x, g), (e, y) in zip(run, run[1:]):
        if any(z[2] > g - a.maxEdge and z[2] <= g and e <= z[3] < e + a.maxEdge for z in mine): continue
        z = in_place(get(c, max(x, g - 200000), g), get(c, e, min(y, e + 200000)))
        if z: m, f, d, n = z; r = (np.searchsorted(rep, g) - np.searchsorted(rep, g - m)) / m; mine.append((c, g - m, g, e, e + m, "+", m, "array" if r >= 0.5 or n > 1 else "same" if f >= 0.97 else "alike", f, r, 0, 0)); laid[c, g - m, e] = d, n
    for x, y in run if gaps else ():
        z = in_place(get(c, max((x + y) // 2, y - 200000), y), get(c, x, min((x + y) // 2, x + 200000)))
        if z and z[3] == 1: m, f, d, n = z; r = (np.searchsorted(rep, x + m) - np.searchsorted(rep, x)) / m; mine.append((c, x, x + m, y - m, y, "+", m, "ring", f, r, 0, 0)); laid[c, x, y - m] = d, n
    rows += [(*z, z[3] - z[2] - sum(e - g for g, e in gaps if z[2] <= g and e <= z[3])) for z in mine]
def homologs(z, ra, rb):
    c, i, j, u, v = z[:5]
    if z[7] in ("array", "ring"): return (".",) * 7
    A, B = once(get(c, i, j)), once(get(c, u, v)); H = on_homologs(c, A, B); n = 2 + len(H); la, lb = (max((h[q] for h in H), default=0) for q in (3, 4)); odd = cut = at = "."
    R = [ra, rb] + [reads(*h[:3])[0] for h in H] if DP else ["."]; total = "." if "." in R else sum(map(float, R))
    if z[7] == "alike" and total != "." and total < n - 0.5 and max(la, lb) >= 0.97 > min(la, lb):
        odd = "a" if la > lb else "b"; x, y = (i, j) if odd == "a" else (u, v)
        lo, hi = max(q for q in edges_of[c] if q <= x), min(q for q in edges_of[c] if q >= y)
        cut, at = leave_out(c, x, hi) if hi - y <= x - lo else leave_out(c, lo, y)     # with what lies between it and the gap
    return n, total if total == "." else f"{total:.2f}", f"{la:.2f}", f"{lb:.2f}", odd, cut, at
for z in sorted(rows, key=lambda z: (z[7] == "array", -z[6])):
    d, n = laid.get((z[0], z[1], z[3]), (100 * (1 - z[8] ** (1 / K)), "."))
    (ra, ca), (rb, cb) = (reads(z[0], *z[1:3]), reads(z[0], *z[3:5])) if DP else ((".", "."), (".", "."))
    raw = [reads(z[0], *z[k:k + 2], RW, hapRaw)[0] for k in (1, 3)] if hapRaw else [".", "."]
    print(*z[:8], f"{z[8]:.2f}", f"{z[9]:.2f}", *z[10:], ra, rb, ca, cb, *homologs(z, ra, rb), f"{d:.2f}", n, *raw, depth_says(z[9] >= 0.5, (ra, rb), raw), sep="\t")
