#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Placed chains with no link to either order neighbour: pairs to their group and to the neighbours, and where the contacts lie.
Collapsed builds write a shared chain's copies as <chain>.<group>; lengths, links and Hi-C are read for the chain itself, and the copy name is kept in the output.
Chains of a group that have no place in the order (rank ".") are neither tested nor taken for a neighbour.
Usage: weak_placed.py 12_shared/order.tsv 12_shared/end_links.tsv 12_shared/choices.tsv 12_shared/groups.tsv 12_broken/pairs.tsv.gz
(the pairs of 12_broken: those of 12_shared name copies, and repeat pairs between shared chains in every haplotype)'''
import sys, gzip, collections
od, el, ch, gr, pa = sys.argv[1:6]
fl = {"+": "-", "-": "+"}
B = lambda c: c.split(".")[0]   # chain0131.g06 -> chain0131
E = lambda e: B(e[:-1]) + e[-1]   # an end: chain0131.g06+ -> chain0131+
lk = set()
for f in (el, ch):
    for l in open(f):
        if l[0] != "#":
            s = l.split("\t"); a, b = E(s[0]), E(s[1]); lk.add((a, b)); lk.add((b, a))
g = {}; L = {}
for l in open(gr):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t"); L[B(s[0])] = int(s[1]); g[s[0]] = s[2]   # 12_shared/groups.edited.tsv names copies x.gNN
rows = collections.defaultdict(list)
for l in open(od):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t")
        if s[1] != ".": rows[s[0]].append(s)
Q = {}
for gg, rs in rows.items():
    for i, r in enumerate(rs):
        c, o = r[2], r[3]; left = right = False
        if i: p = rs[i - 1]; left = (B(p[2]) + p[3], B(c) + fl[o]) in lk
        if i + 1 < len(rs): n = rs[i + 1]; right = (B(c) + o, B(n[2]) + fl[n[3]]) in lk
        if not left and not right: Q[c] = (gg, i, rs)
cnt = {B(c): collections.Counter() for c in Q}
for l in gzip.open(pa, "rt"):
    s = l.split("\t"); a, b = s[0], s[2]
    if "." in a or "." in b: sys.exit(f"{pa} names copies of shared chains ({a if '.' in a else b}): give 12_broken/pairs.tsv.gz, or their pairs would count as none")
    if a == b: continue
    if a in cnt: cnt[a][b] += 1
    if b in cnt: cnt[b][a] += 1
print("#chain\tgroup\trank\tkb\tpairs_group\tpairs_other\tnbr_density_per_Mb\ttop_density_ranks")
for q, (gg, i, rs) in sorted(Q.items(), key=lambda kv: sum(cnt[B(kv[0])][B(r[2])] for r in kv[1][2])):
    c = B(q); order = [B(r[2]) for r in rs]; pg = sum(cnt[c][x] for x in order if x != c); po = sum(cnt[c].values()) - pg
    nb = [order[j] for j in (i - 1, i + 1) if 0 <= j < len(order)]
    nd = sum(cnt[c][x] for x in nb) / max(sum(L[x] for x in nb) / 1e6, 1e-6)
    top = sorted(((cnt[c][x] / (L[x] / 1e6), k + 1) for k, x in enumerate(order) if x != c), reverse=True)[:3]
    print(f"{q}\t{gg}\t{i+1}/{len(order)}\t{L[c]//1000}\t{pg}\t{po}\t{nd:.0f}\t" + " ".join(f"#{k}:{d:.0f}" for d, k in top))
