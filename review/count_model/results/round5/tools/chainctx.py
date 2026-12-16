#!/usr/bin/env python3
"""chainctx.py DIR CHAIN...: for each chain, its graph/read end links and its alleles, with the trial group (and adopted group) of each partner.
DIR holds trial/10_groups and adopted/10_groups (this folder's layout)."""
import sys, collections
d = sys.argv[1]
def rows(f):
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"]
T = {r[0]: r[2] for r in rows(f"{d}/trial/10_groups/groups.tsv")}
A = {r[0]: r[2] for r in rows(f"{d}/adopted/10_groups/final.tsv")}
L = {r[0]: int(r[1]) for r in rows(f"{d}/trial/chains.fasta.fai")}
M = {r[0]: r for r in rows(f"{d}/trial/10_groups/groups.margins.tsv")}
E = rows(f"{d}/trial/10_groups/end_links.tsv")
P = rows(f"{d}/trial/10_groups/alleles.pairs.tsv")
def g(c): return f"{T.get(c,'-')}/{A.get(c,'-')}"
for c in sys.argv[2:]:
    m = M.get(c)
    print(f"== {c} {L.get(c,0)/1e3:.0f} kb  trial/adopted {g(c)}  margins {m[3:8] if m else ''}")
    for r in E:
        a, b = r[0][:-1], r[1][:-1]
        if c in (a, b):
            o = b if a == c else a
            print(f"   link {r[0]} {r[1]} reads={r[2]} q_gap={r[3]} overlap={r[4]}  partner {o} {L.get(o,0)/1e3:.0f} kb {g(o)}")
    for r in P:
        if c in (r[0], r[1]):
            o = r[1] if r[0] == c else r[0]
            bp = r[2] if r[0] == c else r[3]
            print(f"   allele {o} {L.get(o,0)/1e3:.0f} kb {g(o)}  bp_on_{c}={int(bp)/1e3:.0f} kb de={r[4]}")
