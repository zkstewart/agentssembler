#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Chain ends that are the same sequence, tip to tip, with no graph link between them (D06, D09, D10). The assembler drops some overlaps, and the unitig
alignments (alleles.*.tsv) can lack them too, so this compares the ends themselves: the last --window bp at each end, by a sample of their 31-mers (one in 16; fewer where chain ends add up to over 640 Mb, to bound the memory).
A row: one chain runs --minBp or more into the other, with --minLike of the sampled 31-mers in place. Lists only; nothing groups by it.
Such chains are the next piece of one haplotype, or chains of two haplotypes that are the same here. Copies of one sequence share its reads, so the
reads on every chain that holds it (column copies, in haplotypes; holders is how many places hold it) say how far that is known:
  one_haplotype   copies <= --one: only one haplotype has this sequence, so the two chains are neighbours on it, or one is spare
  both            copies >= --two: both haplotypes have it. Either pairing is possible: phase (Hi-C, D06) decides, not this overlap
  unclear         between the two, or over half of it is repeat, where depth and equal ends say little
written_twice.py reads the table (stage 09): neighbours in the order whose ends are such a pair are written twice unless an overlap:N row joins them.
Usage: unlinked_overlaps.py chains.fasta (with .fai) end_links.tsv depth.windows.tsv --hap H > unlinked_overlaps.tsv'''
import argparse, collections, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from kmerlib import Fasta, kmers
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "fasta links depth".split(): p.add_argument(x)
p.add_argument("--hap", type=float, required=True, help="read depth of one haplotype"); p.add_argument("--window", type=int, default=250000); p.add_argument("--minBp", type=int, default=10000)
p.add_argument("--minLike", type=float, default=0.9); p.add_argument("--one", type=float, default=1.3); p.add_argument("--two", type=float, default=1.6)
p.add_argument("--most", type=float, default=4e7, help="31-mers of chain ends to hold at once: one in 16 is sampled, and fewer where that would be more")
a = p.parse_args(); F = Fasta(a.fasta); L = F.size; C = sorted(c for c in L if L[c] >= a.minBp); K = 31; BIN = 100; MANY = 6
linked = {frozenset(l.split("\t")[:2]) for l in open(a.links) if l[0] != "#" and int(l.rstrip("\n").split("\t")[4]) > 0}
D = collections.defaultdict(list)
for l in open(a.depth):
    if l[0] != "#": s = l.split("\t"); D[s[0]].append((int(s[1]), float(s[3]) / a.hap))
ends = []; inner = []
for i, c in enumerate(C):
    w = a.window
    if L[c] <= 2 * w: ends.append((i, 0, L[c]))
    else: ends += [(i, 0, w), (i, L[c] - w, L[c])]; inner += [(i, x, min(x + 1000000, L[c] - w)) for x in range(w, L[c] - w, 1000000)]
ONE = 16
while sum(y - x for _, x, y in ends) / ONE > a.most and ONE < 256: ONE *= 2   # memory goes with the 31-mers kept: up to 130 bytes each
def sampled(i, x, y):
    """one in ONE of the 31-mers of chain i that start in x to y: (k-mer, chain, position, strand, reads)"""
    k, fw, ok = kmers(F.get(C[i], x, y + K - 1)); m = np.nonzero(ok & (k * np.uint64(0x9E3779B97F4A7C15) < np.uint64(2 ** 64 // ONE)))[0]; w = D[C[i]] or [(0, 0.0)]
    return k[m], np.full(len(m), i, np.int32), m + x, fw[m], np.array([d for _, d in w], np.float32)[np.maximum(0, np.searchsorted([s for s, _ in w], m + x, "right") - 1)]
k, ch, pos, fw, dep = (np.concatenate(v) for v in zip(*(sampled(*e) for e in ends))); o = np.lexsort((pos, ch, k)); k, ch, pos, fw, dep = k[o], ch[o], pos[o], fw[o], dep[o]
at = np.nonzero(np.concatenate([[True], k[1:] != k[:-1]]))[0]; cnt = np.diff(np.append(at, len(k))); S = np.array([L[c] for c in C])
H = []                                              # (chain x, chain y, ends, overlap) of every anchor pair that could be a tip-to-tip overlap
for c in range(2, MANY + 1):
    t = at[cnt == c]
    for i in range(c):
        for j in range(i + 1, c):
            x, y, X, Y, st = ch[t + i], ch[t + j], pos[t + i], pos[t + j], fw[t + i] == fw[t + j]
            # ends 0: x+ into y-, 1: x- into y+ (same strand); 2: x+ into y+, 3: x- into y- (opposite). n: bp from tip to tip
            for e, (m, n) in enumerate(((st, S[x] - X + Y), (st, X + S[y] - Y), (~st, S[x] - X + S[y] - Y - K), (~st, X + Y + K))):
                m = m & (x != y) & (n >= a.minBp) & (n <= np.minimum(a.window, np.minimum(S[x], S[y])))
                if m.any(): H.append(np.stack([x[m], y[m], np.full(m.sum(), e), n[m]], 1))
print("#end_a\tend_b\tbp\talike\trepeat\tholders\treads_a\treads_b\tcopies\tcall\tlength_a\tlength_b"); R = []
if H:
    U = k[at]; places = cnt.copy(); total = np.add.reduceat(dep, at).astype(float)   # per 31-mer: places and reads, over whole chains
    for e in inner:
        q = sampled(*e); z = np.minimum(np.searchsorted(U, q[0]), len(U) - 1); m = U[z] == q[0]; np.add.at(places, z[m], 1); np.add.at(total, z[m], q[4][m])
    idx = np.repeat(np.arange(len(at)), cnt); o = np.lexsort((pos, ch)); pos, ch, idx, dep = pos[o], ch[o], idx[o], dep[o]; first = np.searchsorted(ch, np.arange(len(C) + 1))
    def tip(i, end, n):
        """the sampled 31-mers in the last n bp of an end"""
        v = pos[first[i]:first[i + 1]]; return first[i] + np.nonzero(v >= S[i] - n if end == "+" else v <= n - K)[0]
    H = np.concatenate(H); key, num = np.unique(np.concatenate([np.c_[H[:, :3], H[:, 3] // BIN + d] for d in (0, 1)]), axis=0, return_counts=True); best = {}
    ok = num * ONE >= 0.5 * a.minBp
    for (x, y, e, b), n in zip(key[ok].tolist(), num[ok].tolist()):
        if n > best.get((x, y, e), (0, 0))[0]: best[x, y, e] = (n, b)
    o = np.lexsort((H[:, 2], H[:, 1], H[:, 0])); H = H[o]; code = (H[:, 0] * len(C) + H[:, 1]) * 4 + H[:, 2]
    for (x, y, e), (n, b) in best.items():
        A, B = C[x] + "+-+-"[e], C[y] + "-++-"[e]; q = (x * len(C) + y) * 4 + e; v = H[np.searchsorted(code, q):np.searchsorted(code, q, "right"), 3]; v = v[np.abs(v - b * BIN) <= 3 * BIN]; bp = int(np.median(v))
        t, u = tip(x, A[-1], bp), tip(y, B[-1], bp); one = t[places[idx[t]] <= MANY]; like = min(1.0, len(v) / max(1, len(one))); rep = 1 - len(one) / max(1, len(t))
        if rep > 0.8 or like < a.minLike or frozenset((A, B)) in linked: continue
        c = float(np.median(total[idx[one]])); call = "unclear" if rep > 0.5 or a.one < c < a.two else "one_haplotype" if c <= a.one else "both"
        R.append((A, B, bp, f"{like:.2f}", f"{rep:.2f}", int(np.median(places[idx[one]])), f"{np.mean(dep[t]):.2f}", f"{np.mean(dep[u]):.2f}", f"{c:.2f}", call, L[A[:-1]], L[B[:-1]]))
for r in sorted(R, key=lambda r: -r[2]): print(*r, sep="\t")
