#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Graph or read links from an end facing a gap to a specific chain of the homolog: possible phase switches. For each, Hi-C counts between the
chains of the two possible pairings. A link may also run through one chain that is in no group, such as a one-unitig connector chain (chain8xxx) or a
bubble of two: 17Q015 chr7 had chain0030+ -> chain8017/chain8034 -> chain0043+, a phase switch that direct links missed. Those rows say "via".
An end is marked ALT where Hi-C to the alternative is at least --minAlt (20) and at least Hi-C to its current neighbour; the last line counts them.
Usage: cross_links.py order.tsv junctions.tsv end_links.tsv chroms.tsv links.tsv'''
import sys, collections
od, jt, el, ch, hl = sys.argv[1:6]
fl = {"+": "-", "-": "+"}
chrom = dict(l.rstrip().split("\t")[:2] for l in open(ch))
G = {}; O = collections.defaultdict(list)
for l in open(od):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t"); G[s[2]] = s[0]
        if s[1] != ".": O[s[0]].append((s[2], s[3]))  # skip unplaced_in_group rows
nx = {}
for g, r in O.items():
    for u, v in zip(r, r[1:]):
        x, y = u[0] + u[1], v[0] + fl[v[1]]; nx[x] = y; nx[y] = x
H = collections.Counter()
for l in open(hl):
    a, b, n = l.rstrip().split("\t")
    if b != ".": H[frozenset((a, b))] = int(n)
fl1 = lambda e: e[:-1] + fl[e[-1]]
direct = []; via = collections.defaultdict(list)   # via: end of an ungrouped chain -> grouped ends touching it
for l in open(el):
    if l[0] == "#": continue
    x, y, r, q, o = l.rstrip().split("\t")
    a, b = x[:-1], y[:-1]
    if a in G and b in G: direct.append((x, y, f"reads={r} mq={q} overlap={o}"))
    elif a in G and b not in G: via[y].append(x)
    elif b in G and a not in G: via[x].append(y)
hop = collections.defaultdict(set)
for k, xs in via.items():
    for x in xs:
        for y in via.get(fl1(k), ()):
            if x[:-1] != y[:-1]: hop[tuple(sorted((x, y)))].add(k[:-1])
seen = {tuple(sorted((x, y))) for x, y, _ in direct}
rows = direct + [(x, y, "via " + ",".join(sorted(v))) for (x, y), v in sorted(hop.items()) if (x, y) not in seen]
minAlt = 20; nrow = nvia = 0; alt = []
for x, y, info in rows:
    a, b = x[:-1], y[:-1]
    if a not in G or b not in G or G[a] == G[b] or chrom[G[a]] != chrom[G[b]]: continue
    if ".g" in a and ".g" in b: continue
    print(f"{G[a]} {x} ~ {G[b]} {y} {info}"); nrow += 1; nvia += info.startswith("via")
    for e, f in ((x, y), (y, x)):
        n = nx.get(e); ha = H[frozenset((e[:-1], f[:-1]))]; hc = H[frozenset((e[:-1], n[:-1]))] if n else 0
        mark = "  ALT" if ha >= minAlt and ha >= hc else ""
        if mark: alt.append(f"{e}~{f}")
        if n: print(f"   {e} currently next to {n}; Hi-C {e[:-1]}-{n[:-1]} {hc}, {e[:-1]}-{f[:-1]} {ha}{mark}")
        else: print(f"   {e} is a scaffold end; Hi-C to {f[:-1]} {ha}{mark}")
print(f"# {nrow} links between homologs ({nvia} via one ungrouped chain); ends where Hi-C to the alternative beats the current neighbour (ALT): {len(alt)}" + (f" ({', '.join(alt)})" if alt else ""))
