#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Chains left out whose near-identical twin is placed on one haplotype, and the gap on another haplotype of that chromosome where they would fit (D09).
Where both haplotypes' arms are nearly the same, Hi-C has almost no unique pair to group either with. One set gets in as a path between placed chains, the other
stays out, and one haplotype lacks the stretch with its genes. A row is a chain that is
  - in no group's order and on no path chosen for a bridge, not a connector, and --minBp or longer;
  - covered over --minCover of its length by a chain at de <= --maxDe that is in an order, or on a chosen path between two neighbours of an order;
  - read as a sequence of its own: its depth and its twin's together make --minReads haplotypes or more. Under that, the twin is the same copy.
gap: a junction with no link, in another group of that chromosome, beside the chain that the twin follows or leads to (a shared chain's other copy, or an allele of it);
"." if there is none. graph: whether the chain's graph links lead there, through at most --hops chains that are in no order: left, right, both or none (--endLinks). Which of the two twins belongs on which haplotype is not decided here.
Usage: left_out_twins.py order.tsv choices.tsv alleles.pairs.tsv chain_class.tsv groups.chroms.tsv --hap H [--connectors connector_chains.tsv] [--endLinks end_links.tsv] > left_out_twins.tsv
Output: chain length depth twin twin_group twin_between twin_and de gap_group gap_left gap_right graph'''
import argparse, collections, os
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "order choices alleles cls chroms".split(): p.add_argument(x)
p.add_argument("--hap", type=float, required=True); p.add_argument("--connectors"); p.add_argument("--endLinks"); p.add_argument("--hops", type=int, default=8); p.add_argument("--minBp", type=int, default=100000)
p.add_argument("--minCover", type=float, default=0.8); p.add_argument("--maxDe", type=float, default=0.002); p.add_argument("--minReads", type=float, default=1.5); a = p.parse_args()
def rows(f): return [l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()] if f and os.path.exists(f) else []
base = lambda c: c.split(".")[0]
way = {}; O = collections.defaultdict(list)                                       # group -> [(chain, linked to the one before)]
for r in rows(a.order):
    if r[1] != ".": O[r[0]].append((r[2], r[8] == "yes")); way[(r[0], r[2])] = r[3]
chrom = dict(r[:2] for r in rows(a.chroms)); C = {r[0]: (int(r[1]), float(r[2])) for r in rows(a.cls)}; conn = {r[0] for r in rows(a.connectors)}
at = collections.defaultdict(list)                                      # chain -> [(group, chain before, chain after)]
beside = {}                                                             # (group, two neighbours) -> their names in the order
for g, v in O.items():
    n = [c for c, _ in v]
    for i, c in enumerate(n): at[base(c)].append((g, n[i - 1] if i else ".", n[i + 1] if i + 1 < len(n) else "."))
    for x, y in zip(n, n[1:]): beside[(g, frozenset((base(x), base(y))))] = (x, y)
for r in rows(a.choices):
    if r[2] != "yes": continue
    for (g, k), (x, y) in beside.items():
        if k == frozenset((base(r[0][:-1]), base(r[1][:-1]))):
            for z in r[3].split(","): at[base(z[:-1])].append((g, x, y))
A = collections.defaultdict(dict)
for r in rows(a.alleles): A[r[0]][r[1]] = (int(r[2]), float(r[4])); A[r[1]][r[0]] = (int(r[3]), float(r[4]))
FLIP = {"+": "-", "-": "+"}; N = collections.defaultdict(set); placed = {base(c) for v in O.values() for c, _ in v}
for r in rows(a.endLinks):
    if int(r[4]) > 0: x, y = (base(e[:-1]) + e[-1] for e in r[:2]); N[x].add(y); N[y].add(x)     # a chain copied into several groups is chain.gNN there
def leads(end, u):
    """does the graph lead from a chain end to u through chains in no order?"""
    seen = {end}; now = [end]
    for _ in range(a.hops + 1):
        nxt = []
        for x in now:
            for y in N[x]:
                if y[:-1] == u: return True
                z = y[:-1] + FLIP[y[-1]]
                if y[:-1] not in placed and z not in seen: seen.add(z); nxt.append(z)
        now = nxt
    return False
print("#chain\tlength\tdepth\ttwin\ttwin_group\ttwin_between\ttwin_and\tde\tgap_group\tgap_left\tgap_right\tgraph")
for u in sorted(C, key=lambda c: -C[c][0]):
    n, d = C[u]
    if n < a.minBp or u in at or u in conn: continue
    T = [(bp, -de, v) for v, (bp, de) in A[u].items() if v in at and v in C and bp >= a.minCover * n and de <= a.maxDe and d + C[v][1] >= a.minReads * a.hap]
    if not T: continue
    bp, de, v = max(T); inn = {g for g, _, _ in at[v]}; g, x, y = at[v][0]; ends = {base(x), base(y)} - {"."}; hit = []
    for h in O:
        if h in inn or chrom.get(h) != chrom.get(g): continue
        for (l, _), (r, linked) in zip(O[h], O[h][1:]):
            if not linked: hit += [(base(q) in ends, h, l, r) for q in (l, r) if base(q) in ends or ends & set(A[base(q)])]
    gap = max(hit, key=lambda t: t[0])[1:] if hit else (".",) * 3
    h, l, q = gap; sides = [s for s, c, f in (("left", l, "+"), ("right", q, "-")) if h != "." and leads(base(c) + (f if way[(h, c)] == "+" else FLIP[f]), u)]
    print(u, n, f"{d:.1f}", v, g, x, y, f"{-de:g}", *gap, ("both" if len(sides) == 2 else sides[0] if sides else "none") if h != "." else ".", sep="\t")
