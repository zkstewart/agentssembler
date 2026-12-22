#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Sequence held twice in one scaffold of a ploidy 1 build, where the reads support one copy (D09, D16). At ploidy 1 both haplotypes' chains
fall in one group and nothing separates them, so where the sample is heterozygous both arms of a bubble can be written one after the other.
Unitig self-alignments (stage 02's unitigs_self.paf.gz) are cut to the sequence the scaffold AGP writes and lifted through it, so chains
inside bridges and overlaps written on both sides of a gap count too; a unitig written twice needs no alignment. Pieces >= --minPiece at
de <= --maxDe that follow each other on both sides (within --maxGap) are one locus, so a copy made of several chains is seen whole; a locus needs
--minCover bp on both sides. Alignments within one placed unitig are left out: the reads assembled those.
Depth is that of the reads on the chains (stage 06), where each read lies once: two copies of one sequence share its reads.
  one_copy    the two sides sum to <= --maxSum x --hap: one copy's reads, written twice
  two_copies  more than that: a real duplication, as far as depth can tell
  repeat      the first side has, on average, over --maxPartners copies in the scaffolds, or the two sides overlap (an array): depth says little
Column between is gap where a gap and under 1 kb of sequence lie between the two sides: an overlap written on both sides of it, which read filling (stages 12-13)
can trim if it is short enough; otherwise it is the bp between them.
Lists only. The fix is an unplace row at D09 (or a join, if it is one overlap on both sides of a gap): check the graph and the reads first.
Usage: placed_copies.py scaffolds.agp unitigs_self.paf.gz chains.agp depth.windows.tsv --hap H > placed_copies.tsv'''
import argparse, collections, gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_agp, clip_blocks
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "agp paf chains depth".split(): p.add_argument(x)
p.add_argument("--hap", type=float, required=True, help="read depth of one copy"); p.add_argument("--maxDe", type=float, default=0.01)
p.add_argument("--minPiece", type=int, default=5000); p.add_argument("--minCover", type=int, default=20000); p.add_argument("--maxGap", type=int, default=50000)
p.add_argument("--maxSum", type=float, default=1.5); p.add_argument("--maxPartners", type=float, default=2.0)
a = p.parse_args()
P, L = read_agp(a.agp); C, _ = read_agp(a.chains)
W = collections.defaultdict(list)                                       # chain -> [(start, end, depth)]
for l in open(a.depth):
    if l[0] != "#": s = l.split("\t"); W[s[0]].append((int(s[1]), int(s[2]), float(s[3])))
N = collections.defaultdict(set)                                        # scaffold -> its gaps, (start, end)
for l in open(a.agp):
    s = l.split("\t")
    if l[0] != "#" and s[4] in "NU": N[s[0]].add((int(s[1]) - 1, int(s[2])))
S = collections.defaultdict(list)                                       # scaffold -> [(start, end, unitig, from, to, strand)]
for u, ps in P.items():
    for c, cs, x, y, o in ps: S[c].append((cs, cs + y - x, u, x, y, o))
for v in S.values(): v.sort()
def merge(iv):
    out = []
    for x, y in sorted(iv):
        if out and x <= out[-1][1]: out[-1][1] = max(y, out[-1][1])
        else: out.append([x, y])
    return out
size = lambda iv: sum(y - x for x, y in iv)
def reads(c, iv):
    """mean depth and the chains (bp) over intervals of scaffold c"""
    n = d = 0; ch = collections.Counter()
    for x, y in iv:
        for s, e, u, f, t, o in S[c]:
            i, j = max(x, s), min(y, e)
            if i >= j: continue
            p0, p1 = (f + i - s, f + j - s) if o == "+" else (t - (j - s), t - (i - s))
            for k, cs, g, h, o2 in C.get(u, ()):
                i, j = max(p0, g), min(p1, h)
                if i >= j: continue
                q0, q1 = (cs + i - g, cs + j - g) if o2 == "+" else (cs + h - j, cs + h - i); ch[k] += j - i
                for ws, we, w in W.get(k, ()):
                    m = min(q1, we) - max(q0, ws)
                    if m > 0: n += m; d += m * w
    return (d / n if n else float("nan")), ",".join(k for k, m in ch.most_common() if m >= 1000)
def apart(c, x, y):
    n = sum(f - e for e, f in N[c] if x <= e and f <= y)
    return "gap" if n and y - x - n < 1000 else max(0, y - x)
T = []                                                                  # (scaffold a, start, end, scaffold b, start, end, strand, de)
for l in gzip.open(a.paf, "rt"):
    s = l.rstrip("\n").split("\t")
    if int(s[10]) < a.minPiece or s[0] not in P or s[5] not in P: continue
    de = next((float(x[5:]) for x in s[12:] if x.startswith("de:f:")), 1.0)
    if de > a.maxDe: continue
    for c, x, y, d, u, v, st, i, j in clip_blocks(P, s):
        if min(y - x, v - u) >= a.minPiece and not (s[0] == s[5] and i == j): T.append((c, x, y, d, u, v, st, de))
for u, ps in P.items():
    for i, (c, cs, x0, x1, o1) in enumerate(ps):
        for d, ds, y0, y1, o2 in ps[i + 1:]:
            x, y = max(x0, y0), min(x1, y1)
            if y - x < a.minPiece: continue
            f = lambda k, g, h, o: (k + x - g, k + y - g) if o == "+" else (k + h - y, k + h - x)
            T.append((c, *f(cs, x0, x1, o1), d, *f(ds, y0, y1, o2), "+" if o1 == o2 else "-", 0.0))
part = collections.defaultdict(list)                                    # scaffold -> every span that has a partner, once per partner
one = set()
for c, x, y, d, u, v, st, de in T:
    if c == d and (x, y) > (u, v): x, y, u, v = u, v, x, y
    if (c, x, y, d, u, v, st) in one or (c == d and y > u and min(y, v) - u > 0.5 * min(y - x, v - u)): continue
    one.add((c, x, y, d, u, v, st)); part[c].append((x, y)); part[d].append((u, v))
    if c == d: part[(c, st)].append((x, y, u, v, de))
R = []
for k in [k for k in part if isinstance(k, tuple)]:
    c, st = k; loci = []
    for x, y, u, v, de in sorted(part[k]):
        for z in reversed(loci):
            if x - z["y"] <= a.maxGap and (abs(u - z["v"]) if st == "+" else abs(z["u"] - v)) <= a.maxGap or (x < z["y"] and u < z["v"] and v > z["u"] and abs((u - x) - z["off"] if st == "+" else (v + x) - z["off"]) <= a.maxGap):
                z["a"].append((x, y)); z["b"].append((u, v)); z["d"].append((y - x, de)); z["y"] = max(z["y"], y); z["u"] = min(z["u"], u); z["v"] = max(z["v"], v); break
        else: loci.append(dict(a=[(x, y)], b=[(u, v)], d=[(y - x, de)], y=y, u=u, v=v, off=(u - x) if st == "+" else (v + x)))
    for z in loci:
        A, B = merge(z["a"]), merge(z["b"]); na, nb = size(A), size(B)
        if min(na, nb) < a.minCover: continue
        da, ca = reads(c, A); db, cb = reads(c, B); tot = (da + db) / a.hap
        near = sum(max(0, min(y, f) - max(x, e)) for x, y in A for e, f in part[c]) / na
        call = "repeat" if near > a.maxPartners or A[-1][1] > B[0][0] else "one_copy" if tot <= a.maxSum else "two_copies"
        R.append((c, A[0][0], A[-1][1], B[0][0], B[-1][1], st, min(na, nb), f"{sum(n * e for n, e in z['d']) / sum(n for n, _ in z['d']):.4f}", f"{da:.1f}", f"{db:.1f}", f"{tot:.2f}", f"{near:.1f}", apart(c, A[-1][1], B[0][0]), call, ca or ".", cb or "."))
print("#scaffold\tstart_a\tend_a\tstart_b\tend_b\tstrand\tbp\tde\tdepth_a\tdepth_b\tcopies_by_depth\tpartners\tbetween\tcall\tchains_a\tchains_b")
for r in sorted(R, key=lambda r: (r[13] != "one_copy", -r[6])): print(*r, sep="\t")
