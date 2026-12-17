#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Overlaps that an order would write twice (D09). Two chains of one scaffold whose facing ends are the same sequence, by a graph overlap, are
neighbours; where the order does not join them by a link, with a chain between them or a Hi-C gap, the builder writes the overlap once for each.
Ends that overlap the two ends of a short chain by more than its length overlap each other as well: a pair joined in the graph only through it.
Usage: written_twice.py order.tsv order_links.tsv end_links.tsv chains.fai [--minOverlap 5000] > written_twice.tsv'''
import argparse, collections
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "order links ends fai".split(): p.add_argument(x)
p.add_argument("--minOverlap", type=int, default=5000)
a = p.parse_args(); fl = {"+": "-", "-": "+"}
rows = lambda f: (l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#")
L = {r[0]: int(r[1]) for r in rows(a.fai)}; ov = {}; by = collections.defaultdict(list); G = collections.defaultdict(list)
for x, y, _, _, n, *_ in rows(a.ends):
    if int(n) >= a.minOverlap and x[:-1] != y[:-1]: ov[frozenset((x, y))] = max(int(n), ov.get(frozenset((x, y)), 0)); by[x].append((y, int(n))); by[y].append((x, int(n)))
for c, n in L.items():
    for x, v in by.get(c + "+", []):
        for y, w in by.get(c + "-", []):
            if x[:-1] != y[:-1] and v + w - n >= a.minOverlap: ov.setdefault(frozenset((x, y)), v + w - n)
linked = {frozenset(r[:2]) for r in rows(a.links)}
for r in rows(a.order):
    if r[1] != ".": G[r[0]].append(r[2] + r[3])
print("#group\tleft\tright\toverlap\tchains_between\tbp_between")
for g, v in G.items():
    at = {x[:-1]: i for i, x in enumerate(v)}; out = []
    for k, n in ov.items():
        x, y = sorted(k, key=lambda e: at.get(e[:-1], -1)); i, j = at.get(x[:-1]), at.get(y[:-1])
        if i is None or j is None or v[i] != x or v[j] != y[:-1] + fl[y[-1]] or (j == i + 1 and k in linked): continue
        out.append((i, j, n))
    for i, j, n in sorted(out): print(g, v[i], v[j], n, j - i - 1, sum(L.get(x[:-1], 0) for x in v[i + 1:j]), sep="\t")
