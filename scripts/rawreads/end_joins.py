#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Pairs of ends that raw reads join: scaffold ends and gap edges, with each other and with the ends of unplaced chains. Hi-C is too thin in satellite to place such
chains, and read filling looks across one gap at a time, so without this nobody is told. The two edges of one gap are left out (compare_reads.py, readfill.py).
A read counts with --minAnchor bp aligned on each side at MAPQ >= --minQ, each alignment within 3 kb of its end. MAPQ is low here because satellite has few seeds, so
5 is enough: what tells a join from a repeat is that the reads agree on the spacing (agree: within 1 kb of the median) and that neither end has another partner.
call: join (3 or more agree, at least half of the reads, and no other partner of either end has a third as many reads), rival, or spacing.
spacing: bp of read between the two ends; negative where they overlap. chain_a, chain_b (with --chains): the ends as edits/order_links.tsv names them.
Give each haplotype's mapping without the other's scaffolds (raw.hN.paf.gz).
Usage: end_joins.py scaffolds.agp out.tsv reads.paf.gz [more.paf.gz ...] [--chains 12_shared/chains.agp --names 13_scaffold/names.tsv]'''
import argparse, collections, gzip, statistics as st
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("agp"); p.add_argument("out"); p.add_argument("paf", nargs="+"); p.add_argument("--chains"); p.add_argument("--names")
p.add_argument("--minAnchor", type=int, default=4000); p.add_argument("--minQ", type=int, default=5); p.add_argument("--reach", type=int, default=3000); a = p.parse_args()
rows = collections.defaultdict(list)
for l in open(a.agp):
    if l[0] != "#": s = l.rstrip("\n").split("\t"); rows[s[0]].append(s)
E = {}; comp = {}   # scaffold -> [(position, the sequence lies to its left (R) or right (L), label)]; label -> the component there and whether the end is its 3' end
for t, r in rows.items():
    n = int(r[-1][2]); E[t] = [(0, "L", f"{t}:START"), (n, "R", f"{t}:END")]
    for s in r:
        if s[4] in "UN": E[t] += [(int(s[1]) - 1, "R", f"{t}:gap{s[1]}:left"), (int(s[2]), "L", f"{t}:gap{s[1]}:right")]
    for q, side, nm in E[t]:
        w = next((s for s in r if s[4] == "W" and (int(s[2]) if side == "R" else int(s[1]) - 1) == q), None)
        if w: comp[nm] = (t, w[5], (w[8] != "-") == (side == "R"))
C = collections.defaultdict(list); G = {}   # (unitig, 3' end) -> chain ends that finish there
if a.chains:
    ch = collections.defaultdict(list)
    for l in open(a.chains):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and s[4] == "W": ch[s[0]].append(s)
    for c, r in ch.items(): C[r[-1][5], r[-1][8] != "-"].append(c + "+"); C[r[0][5], r[0][8] == "-"].append(c + "-")
    if a.names: G = {s[1]: s[0] for s in (l.rstrip("\n").split("\t") for l in open(a.names) if l[0] != "#")}
def chain_end(nm):
    if nm not in comp:
        t, e = nm.rsplit(":", 1); return t.split("_", 1)[-1] + "+-"[e == "START"]
    t, u, three = comp[nm]; v = C.get((u, three), []); own = [x for x in v if x[:-1].endswith("." + G.get(t, "?"))]; v = own or [x for x in v if ".g" not in x]
    return v[0] if len(v) == 1 else "."
P = collections.defaultdict(dict)
gap = lambda e: e.rsplit(":", 1)[0] if ":gap" in e else e
for f in a.paf:
    rd = collections.defaultdict(list)
    for l in gzip.open(f, "rt"):
        s = l.split("\t", 12); L, q0, q1 = int(s[1]), int(s[2]), int(s[3])
        if q1 - q0 < a.minAnchor or L - (q1 - q0) < a.reach or int(s[11]) < a.minQ: continue
        t, n, x, y = s[5], int(s[6]), int(s[7]), int(s[8])
        for q, side, nm in E.get(t) or ((0, "L", t + ":START"), (n, "R", t + ":END")):
            d = q - y if side == "R" else x - q   # how far the alignment stops short of the end
            if -300 <= d <= a.reach:
                out = (s[4] == "+") == (side == "R")   # the read, as it runs forward, leaves the sequence here; otherwise it enters it
                if (L - q1 if out else q0) >= a.reach: rd[s[0]].append((q0, q1, out, nm, int(s[11]), d))
    for r, v in rd.items():
        for i in v:
            for j in v:
                if i[3] < j[3] and i[2] != j[2] and gap(i[3]) != gap(j[3]):
                    o, b = (i, j) if i[2] else (j, i)
                    if b[1] > o[1] and b[0] > o[0]: P[i[3], j[3]][r] = (b[0] - o[1] - o[5] - b[5], min(i[4], j[4]))
best = collections.defaultdict(list)
for k, v in P.items():
    for e in k: best[e].append((len(v), k))
N = collections.Counter()
with open(a.out, "w") as o:
    o.write("#end_a\tend_b\treads\tagree_1kb\tmapq20\tspacing\trival_a\trival_b\tchain_a\tchain_b\tcall\n")
    for k, v in sorted(P.items(), key=lambda z: (-len(z[1]), z[0])):
        if len(v) < 3: continue
        s = [z[0] for z in v.values()]; m = int(st.median(s)); g = sum(abs(z - m) <= 1000 for z in s); rv = [max((n for n, q in best[e] if q != k), default=0) for e in k]
        c = "spacing" if g < 3 or 2 * g < len(v) else "rival" if 3 * max(rv) >= len(v) else "join"; N[c] += 1
        o.write("\t".join(map(str, (*k, len(v), g, sum(z[1] >= 20 for z in v.values()), m, *rv, chain_end(k[0]), chain_end(k[1]), c))) + "\n")
print(f"{sum(N.values())} pairs of ends with 3 or more reads" + "".join(f", {k} {v}" for k, v in N.most_common()))
