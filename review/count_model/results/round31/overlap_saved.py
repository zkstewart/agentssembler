#!/usr/bin/env python3
"""join_phase on a saved build whose unitigs.fasta is gone: unitig sequence is read back out of 07_chains2/chains.fasta (a trimmed start is the
chain sequence just before it, since the two unitigs spell the overlap alike). overlap_saved.py WORK OUT"""
import sys, collections
ROOT = __import__("os").path.abspath(__file__).split("/review/")[0] + "/"; sys.path.insert(0, ROOT+"scripts")
from join_phase import *
W, out = sys.argv[1:3]
class FromChains:
    def __init__(self):
        self.c = Fasta(W+"/07_chains2/chains.fasta"); self.p = {}
        self.n = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(W+"/00_inputs/unitigs.fasta.fai")}
        for l in open(W+"/07_chains2/chains.agp"):
            s = l.rstrip("\n").split("\t")
            if l[0] != "#" and s[4] == "W": self.p[s[5]] = (s[0], int(s[1])-1, int(s[2]), int(s[6])-1, int(s[7]), s[8])
    def length(self, u): return self.n[u]
    def get(self, u, lo, hi):
        c, s, e, a, b, st = self.p[u]; lo, hi = max(0, lo), min(self.n[u], hi)
        x, y = (s+lo-a, s+hi-a) if st == "+" else (s+b-hi, s+b-lo)
        q = b"N"*max(0, -x)+self.c.get(c, max(0, x), y); q += b"N"*(hi-lo-len(q))
        return q if st == "+" else q.translate(COMP)[::-1]
fa = FromChains(); keep = set(fa.p); J = [j for j in read_joins(W+"/07_chains2/chains.joins.tsv") if j[2][:-1] in keep and j[3][:-1] in keep]
wanted = collections.defaultdict(list)
for i, j in enumerate(J):
    for side, (u, lo, hi) in enumerate(zones(j, fa.length)):
        if hi > lo: wanted[u].append((lo, hi, (i, side)))
found = alignments(W+"/03_unitig_align/unitigs_self.paf.gz", wanted, keep); T = collections.Counter()
with open(out, "w") as o:
    for i, j in enumerate(J):
        r = compare(j, {s: found.get((i, s), ()) for s in (0, 1)}, fa, 1000, .5); v = verdict(r, 3); T[v] += 1
        s, d, c, u = r[0] if r else (".", ".", 0, ".")
        print(*j, v, s, d, f"{-c:.2f}", u, len(r), sep="\t", file=o)
print(W.split("/")[-2], len(J), dict(T))
