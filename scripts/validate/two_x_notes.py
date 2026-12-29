#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 15: why a window of depth.2x_chains.tsv (depth_classes.py) may read 2x without holding a collapse. Adds a column to the table, in place:
  overlap:CHAIN  half the window or more lies where the graph lets this chain overlap a shared chain that the build writes on two scaffolds or more.
                 The sequence is the shared chain's end, so the reads of both haplotypes lie there, though the build writes it from this
                 chain. A shared chain on one scaffold only explains nothing: its other copy is missing, and the 2x end is a collapse
  satellite      half of it or more is repeated within the chain (chain_repeat.py --windows). Depth counts no copies there
  .              neither
Usage: two_x_notes.py depth.2x_chains.tsv scaffolds.agp chains.agp end_links.tsv final.shared.tsv [chain_repeat.windows.tsv]'''
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_agp, lift
tab, agp, cagp, links, shared, *rep = sys.argv[1:]; W = 50000; STEP = 1000
def rows(f): return [l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()]
P, L = read_agp(cagp); S = {r[0] for r in rows(shared)}; ends = collections.defaultdict(list); D = collections.defaultdict(list)
for x, y, _, _, ov in (r[:5] for r in rows(links)):
    for u, v in ((x, y), (y, x)):
        if v[:-1] in S and u[:-1] not in S and int(ov) > 0: ends[u[:-1]].append(((0, int(ov)) if u[-1] == "-" else (L[u[:-1]] - int(ov), L[u[:-1]]), v[:-1]))
for c, s, e, f in rows(rep[0]) if rep else (): D[c].append((int(s), int(e), float(f)))
A = collections.defaultdict(list)
for r in rows(agp):
    if r[4] == "W": A[r[0]].append((int(r[1]) - 1, int(r[2]), r[5], int(r[6]) - 1, int(r[7]), r[8]))
on = collections.defaultdict(set)   # shared chain -> scaffolds that hold it
for sc, v in A.items():
    for s, e, u, i, j, o in v:
        c = lift(P, u, (i + j) // 2)[0]
        if c in S: on[c].add(sc)
def places(sc, a, chain):
    """positions on the chain of every STEP-th base of the window"""
    for x in range(a + STEP // 2, a + W, STEP):
        for s, e, u, i, j, o in A[sc]:
            if s <= x < e:
                c, y = lift(P, u, i + x - s if o == "+" else j - 1 - (x - s))
                if c == chain: yield y
def note(sc, a, chain):
    at = list(places(sc, a, chain)); half = W // STEP / 2
    n = collections.Counter(v for (s, e), v in ends[chain] if len(on[v]) > 1 for y in at if s <= y < e)
    if n and n.most_common(1)[0][1] >= half: return "overlap:" + n.most_common(1)[0][0]
    return "satellite" if sum(any(s <= y < e and f >= 0.5 for s, e, f in D[chain]) for y in at) >= half else "."
R = [(r[:5], note(r[0], int(r[1]), r[4])) for r in rows(tab)]
with open(tab + ".part", "w") as o: o.write("#scaffold\tstart\tdepth\tx_specific_median\tchain\tnote\n" + "".join("\t".join(r + [n]) + "\n" for r, n in R))
os.replace(tab + ".part", tab)
