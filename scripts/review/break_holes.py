#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''What does a break at a hub's edge leave out? The core goes to both haplotypes and the arm to one. The other haplotype goes on with its own unitig, and where that
one begins some way beyond the break, the stretch between them is missing from it. For each break: the nearest kept unitig of another chain that aligns to the arm
(--minLen bp or more, at --minId without the gaps, half or more of the stretch matching: alleles differ by long insertions, so matches over the whole block
are under 0.9 in half of the long alignments between unitigs), or that aligns to the core up to the break and runs on; how far from the core's end (the break, less the overlap that a break
gives back to the core's unitig) it begins, and the genes in between (compleasm on the unitigs).
state: covered (it reaches the break), dropped (only a unitig that stage 04 dropped does: stage 06 may bring it back as a connector, or it is a copy of this same arm),
hole (it begins --minHole bp or more beyond), or none (nothing within --reach: the arm has no equal among the unitigs, or both haplotypes go on in this chain).
Breaks: the rows of hub_cores.py's table that are breakable, or with --breaks the lines of edits/chain_breaks.txt within 100 kb of the edge of a run in that table.
Usage: break_holes.py hub_cores.tsv chains.agp unitigs_self.paf.gz out.tsv [--breaks chain_breaks.txt] [--genes full_table_busco_format.tsv]'''
import argparse, collections, gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import gene_hits, read_agp
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "hubs agp paf out".split(): p.add_argument(x)
p.add_argument("--breaks"); p.add_argument("--genes"); p.add_argument("--minLen", type=int, default=20000); p.add_argument("--minId", type=float, default=.9)
p.add_argument("--minHole", type=int, default=1000); p.add_argument("--reach", type=int, default=500000); a = p.parse_args()
tab = lambda f: (l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#")
P, _ = read_agp(a.agp); H = [r for r in tab(a.hubs)]; Q = []            # (chain, break, side the arm is on)
if a.breaks:
    for l in open(a.breaks):
        if l[0] == "#" or not l.strip(): continue
        c, b = l.split()[:2]; e = sorted((abs(int(b) - int(r[k])), d) for r in H if r[0] == c for k, d in ((4, -1), (5, 1)))
        if e and e[0][0] <= 100000: Q.append((c, int(b), e[0][1]))
else: Q = [(r[0], int(r[k]), d) for r in H if r[-1] == "yes" for k, d in ((10, -1), (11, 1)) if r[k] != "."]
want = {c for c, _, _ in Q}; size = {}; A = collections.defaultdict(list)          # chain -> [(start, end, unitig, bp of it left over beyond start, beyond end, kept)] of unitigs in no part of it
for l in gzip.open(a.paf, "rt"):
    s = l.rstrip("\n").split("\t"); size[s[0]] = int(s[1]); size[s[5]] = int(s[6])
    if int(s[10]) < a.minLen or next((1 - float(x[5:]) for x in s[12:] if x[:5] == "de:f:"), int(s[9]) / int(s[10])) < a.minId: continue
    q, t = (int(s[2]), int(s[3]), s[0], int(s[1])), (int(s[7]), int(s[8]), s[5], int(s[6]))
    for (x, y, u, _), (vx, vy, v, vl) in ((q, t), (t, q)):
        if 2 * int(s[9]) < y - x: continue
        there = {c for c, *_ in P.get(v, ())}; lo, hi = (vx, vl - vy) if s[4] == "+" else (vl - vy, vx)
        for c, cs, i, j, o in P.get(u, ()):
            x0, y0 = max(x, i), min(y, j)
            if c in want and y0 > x0 and c not in there: A[c].append((cs + x0 - i, cs + y0 - i, v, lo, hi, bool(there)) if o == "+" else (cs + j - y0, cs + j - x0, v, hi, lo, bool(there)))
G = collections.defaultdict(list)
if a.genes and os.path.exists(a.genes):
    for g, st, c, x in gene_hits(a.genes, P):
        if c in want and st != "Fragmented": G[c].append((x, g))
n = collections.Counter()
back = {(c, cs): i if o == "+" else size.get(u, j) - j for u, v in P.items() for c, cs, i, j, o in v}   # a chain's row -> bp trimmed off where it begins
with open(a.out, "w") as o:
    o.write("#chain\tbreak\tarm\tstate\tunitig\tbp\tgenes\n")
    for c, b, d in Q:
        # how far beyond the break the alignment begins, on the arm's side; under 0 it reaches into the core
        at = b; b -= back.get((c, b), 0) if d < 0 else 0
        near = sorted((max(0, x - b if d > 0 else b - y), not kept, v) for x, y, v, lo, hi, kept in A[c]
                      if (y > b + a.minHole or y >= b - a.minHole and hi >= a.minHole if d > 0 else x < b - a.minHole or x <= b + a.minHole and lo >= a.minHole))
        k, drop, u = near[0] if near and near[0][0] <= a.reach else (None, 0, ".")
        if drop and k >= a.minHole: k, drop, u = next(((x, 0, v) for x, no, v in near if not no and x <= a.reach), (None, 0, "."))   # a dropped one counts only if it closes the hole
        state = "none" if k is None else "dropped" if drop else "covered" if k < a.minHole else "hole"; n[state] += 1
        gs = sorted({g for x, g in G[c] if state == "hole" and (b <= x < b + k if d > 0 else b - k <= x < b)})
        o.write(f"{c}\t{at}\t{'right' if d > 0 else 'left'}\t{state}\t{u}\t{'.' if k is None else k}\t{','.join(gs) or '.'}\n")
print(f"{len(Q)} breaks at hubs: " + ", ".join(f"{v} {k}" for k, v in n.most_common()))
