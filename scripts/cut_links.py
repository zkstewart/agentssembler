#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Chain ends that meet at a unitig cut (split_unitigs.py): the end holding one piece's 3' end and the end holding the next
piece's 5' end. The two were one unitig in the assembly graph, so the adjacency is as certain as the unitig itself, whatever
the reads say. Reads give no help there: a hub's arms read mostly at MAPQ 0, so chain_end_links.py can find no read link
(minneola trial1: a 100 kb arm cut off its core went unplaced for want of one). The link has no overlap to trim.

Ends are written as in end_links.tsv: chain+ is the chain's right end, chain- its left end. make_order_links.py,
make_shared_copies.py and build_scaffolds.py read this table (--cutLinks); a shared chain's copies (chain.gNN) match their chain.

Usage: cut_links.py chains.agp unitig_cuts.tsv out.tsv
'''
import collections, sys
agp, cuts, out = sys.argv[1:4]
nxt = {}; L = {}                                                  # piece -> next piece of the same unitig; piece lengths
for l in open(cuts):
    if l[0] == "#" or not l.strip(): continue
    u, pc, s, e = l.split("\t")[:4]; L[pc] = int(e) - int(s)
prev = None
for l in open(cuts):
    if l[0] == "#" or not l.strip(): continue
    u, pc = l.split("\t")[:2]
    if prev and prev[0] == u: nxt[prev[1]] = pc
    prev = (u, pc)
rows = collections.defaultdict(list)
for l in open(agp):
    if l[0] == "#": continue
    s = l.rstrip("\n").split("\t")
    if s[4] not in "NU": rows[s[0]].append(s)
end = {}                                                          # (piece, 5 or 3) -> chain end
for c, rs in rows.items():
    f, z = rs[0], rs[-1]
    if f[5] in L:
        if f[8] == "+" and int(f[6]) == 1: end[(f[5], 5)] = c + "-"
        if f[8] == "-" and int(f[7]) == L[f[5]]: end[(f[5], 3)] = c + "-"
    if z[5] in L:
        if z[8] == "+" and int(z[7]) == L[z[5]]: end[(z[5], 3)] = c + "+"
        if z[8] == "-" and int(z[6]) == 1: end[(z[5], 5)] = c + "+"
n = 0
with open(out, "w") as o:
    o.write("#end_a\tend_b\tpieces\n")
    for x, y in nxt.items():
        a, b = end.get((x, 3)), end.get((y, 5))
        if a and b: o.write(f"{a}\t{b}\t{x}|{y}\n"); n += 1
print(f"{n} of {len(nxt)} cuts are chain ends")
