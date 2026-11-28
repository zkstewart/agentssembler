#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Genome-wide numbers for hic_order.py stage 3, from measured pairs only (never projected ones).
  ratio_q10, ratio_q50, ratio_q90: cross / sqrt(self_L * self_R) at graph-linked junctions (both sides >= 100 self pairs), windows of
    --window bp at each side kept inside the run (chains joined by links), the same measure stage 3 applies to its own junctions.
  bg_inter, bg_hom: background contact as a fraction of the cis scale, in the units of the decay curve: pairs between chains of different
    chromosomes (bg_inter) or of different groups of one chromosome (bg_hom), per product of bin coverages, divided by the cis scale fitted
    on within-chain pairs of chains >= 5 Mb at >= 2 Mb. Coverage is a bin's measured pair ends whose mate lies on another chain.
Shared chains (names with a '.') are left out of the background, because their pairs mix both haplotypes.
The cis scale uses the length-normalised decay curve, the one stage 3's veto uses, whatever stage 1 used.
Usage: hic_calibrate.py order.tsv pairs.tsv.gz chains.fai order_links.tsv groups.chroms.tsv decay.tsv out.tsv
'''
import argparse, collections, gzip, math, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hic_order import decay_model

BIN = 1_000_000

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("order", "pairs", "fai", "links", "chroms", "decay", "out"): p.add_argument(x)
    p.add_argument("--window", type=int, default=500000); p.add_argument("--gap", type=int, default=20000)
    a = p.parse_args()
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai)}
    chromOf = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(a.chroms) if l[0] != "#"}
    O = collections.defaultdict(list)
    for l in open(a.order):
        r = l.rstrip("\n").split("\t")
        if r[0][0] != "#" and r[1] != ".": O[r[0]].append((r[2], r[3]))
    grp = {c: g for g, v in O.items() for c, _ in v}
    lk = set()
    for l in open(a.links):
        if l[0] != "#" and l.strip(): s = l.split(); lk.add(frozenset(((s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1]))))
    flip1 = lambda o: "-" if o == "+" else "+"
    # scaffold coordinates and runs
    pos = {}; runOf = {}; junc = []
    for g, v in O.items():
        p0 = 0; ri = 0
        for k, (c, o) in enumerate(v):
            if k:
                pc, po = v[k - 1]
                if frozenset(((pc, po), (c, flip1(o)))) in lk: junc.append((g, p0 - a.gap // 2, ri))
                else: ri += 1
            pos[c] = (g, p0, o); runOf[c] = (g, ri); p0 += L[c] + a.gap
    def sp(c, u):
        g, s, o = pos[c]; return s + (u if o == "+" else L[c] - u)
    W = a.window; J = collections.defaultdict(list)
    for g, j, ri in junc: J[g].append((j, ri))
    cnt = collections.defaultdict(lambda: [0, 0, 0])
    cov = collections.Counter(); within = collections.defaultdict(list)
    shared = {c for c in L if "." in c}
    Ninter = 0; Nhom = 0; NhomC = collections.Counter()
    bidx = lambda c, u: min(u // BIN, max(0, (L[c] - 1) // BIN))
    with gzip.open(a.pairs, "rt") as fh:
        for l in fh:
            x, u, y, v = l.split("\t"); u = int(u); v = int(v)
            if x != y:
                if x in L: cov[(x, bidx(x, u))] += 1
                if y in L: cov[(y, bidx(y, v))] += 1
                if x not in shared and y not in shared and x in grp and y in grp:
                    if chromOf[grp[x]] != chromOf[grp[y]]: Ninter += 1
                    elif grp[x] != grp[y]: Nhom += 1; NhomC[chromOf[grp[x]]] += 1
            elif L.get(x, 0) >= 5_000_000 and x not in shared: within[x].append((u, v))
            if x not in pos or y not in pos: continue
            rx, ry = runOf[x], runOf[y]
            if rx != ry: continue                         # windows stay inside the run
            g = rx[0]; P, Q = sp(x, u), sp(y, v)
            if P > Q: P, Q = Q, P
            for j, ri in J[g]:
                if ri != rx[1]: continue
                if j - W <= P < j and j - W <= Q < j: cnt[(g, j)][0] += 1
                elif j <= P < j + W and j <= Q < j + W: cnt[(g, j)][1] += 1
                elif j - W <= P < j <= Q < j + W: cnt[(g, j)][2] += 1
    rat = sorted(x / math.sqrt(s1 * s2) for s1, s2, x in cnt.values() if s1 >= 100 and s2 >= 100)
    q = lambda f: float(np.quantile(rat, f)) if rat else float("nan")
    # cis scale from within-chain pairs of long chains
    H = None; wc = []
    for l in open(a.decay):
        k, *vv = l.rstrip("\n").split("\t")
        if k == "hist": H = [int(z) for z in vv]
        elif k == "chain": wc.append(vv[0])
    logp = decay_model([], hist=H, lengths=[L[c] for c in wc])
    num = 0.0; den = 0.0
    for c, uv in within.items():
        nb = max(1, (L[c] - 1) // BIN + 1); N = np.zeros((nb, nb))
        arr = np.minimum(np.asarray(uv) // BIN, nb - 1)
        np.add.at(N, (np.minimum(arr[:, 0], arr[:, 1]), np.maximum(arr[:, 0], arr[:, 1])), 1)
        m = np.array([cov[(c, b)] for b in range(nb)], float)
        for i in range(nb):
            for k in range(i + 2, nb):
                num += N[i, k]; den += m[i] * m[k] * math.exp(logp((k - i) * BIN))
    C = num / den if den else float("nan")
    T = collections.Counter(); Tg = collections.Counter()
    for (c, b), n in cov.items():
        if c in shared or c not in grp: continue
        T[chromOf[grp[c]]] += n; Tg[grp[c]] += n
    tot = sum(T.values()); inter = (tot ** 2 - sum(t * t for t in T.values())) / 2
    byChrom = collections.defaultdict(list)
    for g, t in Tg.items(): byChrom[chromOf[g]].append((g, t))
    hom = sum((sum(t for _, t in v) ** 2 - sum(t * t for _, t in v)) / 2 for v in byChrom.values())
    bg_inter = (Ninter / inter) / C if (inter > 0 and C > 0) else 0.0
    bg_hom = (Nhom / hom) / C if (hom > 0 and C > 0) else 0.0
    with open(a.out, "w") as o:
        o.write(f"ratio_q10\t{q(.1):.5f}\nratio_q50\t{q(.5):.5f}\nratio_q90\t{q(.9):.5f}\nlinked_junctions\t{len(rat)}\n")
        o.write(f"cis_scale\t{C:.6g}\nbg_inter\t{bg_inter:.6g}\nbg_hom\t{bg_hom:.6g}\n")
        o.write(f"pairs_inter\t{Ninter}\npairs_hom\t{Nhom}\n")
        # per-chromosome between-homolog background (keyed by group for hic_order.py, falling back to bg_hom when sparse)
        for ch in sorted(byChrom):
            v = byChrom[ch]
            if len(v) < 2 or NhomC[ch] < 500 or not (C > 0): continue
            hc = (sum(t for _, t in v) ** 2 - sum(t * t for _, t in v)) / 2
            if hc <= 0: continue
            bhc = (NhomC[ch] / hc) / C
            for g, _ in sorted(v):
                o.write(f"bg_hom:{g}\t{bhc:.6g}\n")

if __name__ == "__main__":
    main()
