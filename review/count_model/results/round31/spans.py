#!/usr/bin/env python3
"""Reads across each chain join: usual test (p-A..p+A), whole-overlap test (p-O-A..p+A),
and same-length control intervals well inside unitigs of the same chain. Primary alignments. spans.py WORK NAME
Columns: name, source of the link, overlap, joins, median reads by the usual test, by the whole-overlap test and per control; joins with no
whole-overlap read, controls with none, joins with 3 or more, controls with 3 or more, and whole-overlap reads over control reads."""
import sys, gzip, subprocess, bisect, collections, random, statistics as st
W, name = sys.argv[1], sys.argv[2]
A = 2000; random.seed(1)
def gfa(p):
    e = set()
    for l in open(p):
        if l[0] != "L": continue
        _, a, x, b, y, *_ = l.split("\t")
        x, y = x.strip(), y.strip(); f = {"+": "-", "-": "+"}
        e.add((a+x, b+y)); e.add((b+f[y], a+f[x]))
    return e
dov = gfa(f"{W}/07_chains2/dovetails.gfa"); graph = gfa(f"{W}/07_chains2/links.gfa")
ln = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{W}/07_chains2/chains.fasta.fai")}
joins = collections.defaultdict(list)
for l in open(f"{W}/07_chains2/joins.verify.tsv"):
    if l[0] == "#": continue
    c, p, a, b, o, *_ = l.split("\t"); joins[c].append((int(p), a, b, int(o)))
iv = collections.defaultdict(list); rec = []
for c, js in joins.items():
    ps = [0] + sorted(j[0] for j in js) + [ln[c]]
    for p, a, b, o in js:
        src = "dovetail_only" if (a, b) in dov and (a, b) not in graph else "graph" if (a, b) in graph else "other"
        r = dict(c=c, p=p, o=o, src=src, usual=0, outer=0, ctl=[0]*4, q=0); rec.append(r)
        iv[c].append((p-A, p+A, r, "usual", None)); iv[c].append((p-o-A, p+A, r, "outer", None))
        L = o+2*A; ok = []
        for s, e in zip(ps, ps[1:]):
            lo, hi = s+60000, e-60000-L
            if e != ln[c]: hi = min(hi, e-o-60000-L)
            if hi > lo: ok.append((lo, hi))
        r["n"] = 0
        if ok:
            for k in range(4):
                lo, hi = random.choices(ok, [y-x for x, y in ok])[0]; x = random.randint(lo, hi)
                iv[c].append((x, x+L, r, "ctl", k)); r["n"] += 1
for v in iv.values(): v.sort(key=lambda x: x[0])
starts = {c: [x[0] for x in v] for c, v in iv.items()}
z = subprocess.Popen(f"gzip -dc {W}/07_chains2/ont_vs_chains.paf.gz | grep -F tp:A:P | cut -f 6,8,9,12", shell=True, stdout=subprocess.PIPE, text=True)
N = 0
for l in z.stdout:
    N += 1
    c, x, y, q = l.split("\t")
    if c not in iv: continue
    x, y = int(x), int(y); v = iv[c]
    for i in range(bisect.bisect_left(starts[c], x), len(v)):
        s, e, r, what, k = v[i]
        if s > y: break
        if e <= y:
            if what == "ctl": r["ctl"][k] += 1
            else:
                r[what] += 1
                if what == "outer" and int(q) >= 20: r["q"] += 1
if z.wait() or N < 10000: sys.exit(f"{name}: read {N} alignments")
for src in ("graph", "dovetail_only", "other"):
    for lo, hi in ((0, 10000), (10000, 25000), (25000, 50000), (50000, 10**9)):
        R = [r for r in rec if r["src"] == src and r["n"] and lo <= r["o"] < hi]
        if not R: continue
        ctl = [sum(r["ctl"])/r["n"] for r in R]
        print(name, src, f"{lo//1000}-{hi//1000 if hi < 10**9 else ''}kb", len(R), st.median(r["usual"] for r in R), st.median(r["outer"] for r in R),
              round(st.median(ctl), 1), sum(r["outer"] == 0 for r in R), sum(x == 0 for x in ctl), sum(r["outer"] >= 3 for r in R), sum(x >= 3 for x in ctl),
              round(sum(r["outer"] for r in R)/max(1, sum(ctl)), 3), sep="\t", flush=True)
