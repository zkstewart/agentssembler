#!/usr/bin/env python3
"""Trio-panel phase either side of every human_v2 join, from the bordering unitigs only. trio_truth.py GENOMES > truth.tsv"""
import sys, gzip, collections, bisect
ROOT = __import__("os").path.abspath(__file__).split("/tests/grouping/")[0] + "/"
sys.path[:0] = [ROOT+"scripts", ROOT+"tests/grouping"]
from pathlib import Path
from marker_phase import components, labelled
from phase_breaks import rows
G = Path(sys.argv[1]); W = G/"human_v2/adopted_build"
ln = {r[0]: int(r[1]) for r in rows(W/"12_broken/chains.fasta.fai")}
U = {r[0]: int(r[1]) for r in rows(W/"04_copynumber/copy_number.tsv")}
panel = components(G/"human/adopted_build/12_broken/chains.agp", ("haplotype1-", "haplotype2-"))
hits = {}
for k in (31, 21):
    h = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
    with gzip.open(G/f"agentssembler-markers-round27/{k}.tsv.gz", "rt") as f:
        for c, x, _, ph in labelled(f, panel, ln): h[c][x//5000][ph] += 1
    hits[k] = {c: sorted((i, *v) for i, v in d.items()) for c, d in h.items()}
def side(c, lo, hi, near_right, k, want=20):
    b = [v for v in hits[k].get(c, []) if v[0]*5000 >= lo and (v[0]+1)*5000 <= hi]
    b = b[-want:] if near_right else b[:want]
    a = sum(x > y for _, x, y in b); z = sum(y > x for _, x, y in b)
    lab = "." if len(b) < 4 else "A" if a >= .8*len(b) else "B" if z >= .8*len(b) else "m"
    return lab, a, z
prev = {}
print("#chain pos truth L31 a b R31 a b L21 a b R21 a b".replace(" ", "\t"))
segs = collections.defaultdict(list)
for c, s, e, _, kind, u, lo, hi, sg in (r for r in rows(W/"12_broken/chains.agp") if r[4] == "W"):
    segs[c].append((int(s)-1, int(e), u, sg, int(lo), int(hi)))
for c, v in segs.items():
    for (s, p, *_), (q, e, u, sg, lo, hi) in zip(v, v[1:]):
        if q != p: continue
        o = lo-1 if sg == "+" else U[u]-hi
        out = [x for k in (31, 21) for x in (side(c, s, p-o, True, k), side(c, p, e, False, k))]
        l, r, l2, r2 = (x[0] for x in out)
        t = "?" if not {l, r} <= {"A", "B"} else "same" if l == r else "switch"
        if (l2 in "AB" and l2 != l) or (r2 in "AB" and r2 != r): t = "?"
        print(c, p, t, *(y for x in out for y in x), sep="\t")
