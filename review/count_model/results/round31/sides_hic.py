#!/usr/bin/env python3
"""Hi-C haplotype preference either side of each join, from the bordering unitigs, against the adopted groups. sides_hic.py NAME WORK PAIRS JOIN_PHASE VERDICTS"""
import sys, gzip, collections, bisect
ROOT = __import__("os").path.abspath(__file__).split("/review/")[0] + "/"; sys.path.insert(0, ROOT+"scripts")
from phase_breaks import boundaries, flip, rows
from phase_switch import strength
name, W, pairs, table = sys.argv[1:5]; M = 3.
V = {}
for r in rows(table): V[r[2], r[3]] = r[5]; V[flip(r[3]), flip(r[2])] = r[5]
ch = {r[0]: r[1] for r in rows(W+"/10_groups/final.chroms.tsv")}; g = {r[0]: r[2] for r in rows(W+"/10_groups/final.tsv") if r[2] in ch}
omit = collections.defaultdict(set)
for a, b, *_ in rows(W+"/10_groups/alleles.pairs.tsv"): omit[a].add(b); omit[b].add(a)
seg = collections.defaultdict(list); end = {}
for r in rows(W+"/12_broken/chains.agp"): end[r[0]] = int(r[2])
CUT = sys.argv[5].split(",")
J = {}
for (c, p), (l, r, *_) in boundaries(W+"/12_broken/chains.agp"):
    if c in g and (l, flip(r)) in V: J[c, p] = V[l, flip(r)]
for (c, p), v in J.items():
    if v in CUT: seg[c].append(p)
for c in end: seg[c] = sorted(seg[c])+[end[c]]
J = {k: v for k, v in J.items() if v in CUT}
use = {c for c, _ in J}; n = collections.defaultdict(collections.Counter)
with gzip.open(pairs, "rt") as f:
    for l in f:
        s = l.split("\t", 4); a, b = s[0], s[2]
        if a == b or a not in g or b not in g or ch[g[a]] != ch[g[b]] or b in omit[a]: continue
        if a in use: n[a, bisect.bisect_left(seg[a], int(s[1]))][b] += 1
        if b in use: n[b, bisect.bisect_left(seg[b], int(s[3]))][a] += 1
def pref(c, i):
    by = collections.defaultdict(dict)
    for w, k in n[c, i].items(): by[g[w]][w] = k
    o = sorted(by, key=lambda h: -sum(by[h].values()))
    if not o: return None
    return o[0] if strength(by[o[0]], by[o[1]] if len(o) > 1 else {}) >= M else None
T = collections.defaultdict(collections.Counter)
for (c, p), v in J.items():
    i = seg[c].index(p); a, b = pref(c, i), pref(c, i+1)
    if a and b and a != b: print("   ", name, c, p, v, "sides", p-([0]+seg[c])[i], seg[c][i+1]-p, "prefer", a, b, "placed in", g[c], dict(collections.Counter({h: sum(k for w, k in n[c, i].items() if g[w] == h) for h in (a, b)})), dict(collections.Counter({h: sum(k for w, k in n[c, i+1].items() if g[w] == h) for h in (a, b)})))
    T[v]["unclear" if not a or not b else "same" if a == b else "switch"] += 1
print(name, *(f"{v}: {T[v]['same']} same {T[v]['switch']} switch {T[v]['unclear']} unclear" for v in CUT), sep="\t")
