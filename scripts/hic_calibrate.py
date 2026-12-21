#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
How many Hi-C pairs cross a real adjacency in this library, for hic_order.py stage 3's test of whether Hi-C can see a junction.
From measured pairs only (never projected ones): at every graph-linked junction with >= 100 self pairs on both sides, cross /
sqrt(self_L * self_R) (cut_skip links left out: sequence is missing between the two), with windows of --window bp at each side kept inside the run (chains joined by links), the same measure stage 3
applies to its own junctions. Writes ratio_q10, ratio_q50, ratio_q90 and linked_junctions. The median differs by library: 0.021 and 0.081 on the two genomes it was tested on.
Usage: hic_calibrate.py order.tsv pairs.tsv.gz chains.fai order_links.tsv out.tsv
'''
import argparse, collections, gzip, math
import numpy as np

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("order", "pairs", "fai", "links", "out"): p.add_argument(x)
    p.add_argument("--window", type=int, default=500000); p.add_argument("--gap", type=int, default=20000)
    a = p.parse_args()
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai)}
    O = collections.defaultdict(list)
    for l in open(a.order):
        r = l.rstrip("\n").split("\t")
        if r[0][0] != "#" and r[1] != ".": O[r[0]].append((r[2], r[3]))
    lk = set()
    for l in open(a.links):
        if l[0] != "#" and l.strip() and l.split()[2:3] != ["cut_skip"]: s = l.split(); lk.add(frozenset(((s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1]))))
    flip1 = lambda o: "-" if o == "+" else "+"
    pos = {}; runOf = {}; J = collections.defaultdict(list)
    for g, v in O.items():
        p0 = 0; ri = 0
        for k, (c, o) in enumerate(v):
            if k:
                pc, po = v[k - 1]
                if frozenset(((pc, po), (c, flip1(o)))) in lk: J[g].append((p0 - a.gap // 2, ri))
                else: ri += 1
            pos[c] = (p0, o); runOf[c] = (g, ri); p0 += L[c] + a.gap
    sp = lambda c, u: pos[c][0] + (u if pos[c][1] == "+" else L[c] - u)
    W = a.window; cnt = collections.defaultdict(lambda: [0, 0, 0])
    with gzip.open(a.pairs, "rt") as fh:
        for l in fh:
            x, u, y, v = l.split("\t")
            if x not in pos or y not in pos or runOf[x] != runOf[y]: continue      # windows stay inside the run
            g, ri = runOf[x]; P, Q = sorted((sp(x, int(u)), sp(y, int(v))))
            for j, rj in J[g]:
                if rj != ri: continue
                if j - W <= P < j and j - W <= Q < j: cnt[(g, j)][0] += 1
                elif j <= P < j + W and j <= Q < j + W: cnt[(g, j)][1] += 1
                elif j - W <= P < j <= Q < j + W: cnt[(g, j)][2] += 1
    rat = sorted(x / math.sqrt(s1 * s2) for s1, s2, x in cnt.values() if s1 >= 100 and s2 >= 100)
    q = lambda f: float(np.quantile(rat, f)) if rat else float("nan")
    with open(a.out, "w") as o:
        o.write(f"ratio_q10\t{q(.1):.5f}\nratio_q50\t{q(.5):.5f}\nratio_q90\t{q(.9):.5f}\nlinked_junctions\t{len(rat)}\n")

if __name__ == "__main__":
    main()
