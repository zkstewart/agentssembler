# Per chain-pair Hi-C log-likelihood difference between two orders of one group (same model as hic_order.py, lowinfo pairs excluded).
import sys, gzip, collections, numpy as np
sys.path.insert(0, sys.argv[1]); import hic_order as ho
grp, pairfiles, fai, decay, stats, ordA, ordB, g = sys.argv[2:10]
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
H = [int(x) for x in open(decay).readline().rstrip("\n").split("\t")[1:]]
wc = [l.rstrip("\n").split("\t")[1] for l in open(decay) if l.startswith("chain\t")]
import os
logp = ho.decay_model([], hist=H, lengths=[L[c] for c in wc] if os.environ.get("NORM") else None)
low = {l.split("\t")[0] for l in open(stats) if l[0] != "#" and float(l.split("\t")[2]) < 366}
def rd(f): return [(r[2], r[3]) for r in (l.rstrip("\n").split("\t") for l in open(f)) if r[0] == g and r[1] != "."]
A, B = rd(ordA), rd(ordB); ch = {c for c, _ in A}
P = {}
for f in pairfiles.split(","):
    tag = "rescue" if "rescue" in f else "pairs"
    for l in gzip.open(f, "rt"):
        x, u, y, v = l.split("\t")
        if x == y or x not in ch or y not in ch or x in low or y in low: continue
        k = (x, y) if x < y else (y, x); uv = (int(u), int(v)) if x < y else (int(v), int(u))
        P.setdefault((tag, k), []).append(uv)
def score(order):
    st = {}; pos = 0; o = {}
    for c, oo in order: st[c] = pos; o[c] = oo; pos += L[c] + 20000
    out = collections.Counter()
    for (tag, (i, j)), arr in P.items():
        key = (tag, i, j); arr = np.asarray(arr, float)
        if st[i] > st[j]: i, j = j, i; arr = arr[:, ::-1]
        xi, xj = arr[:, 0], arr[:, 1]
        di = L[i] - xi if o[i] == "+" else xi; dj = xj if o[j] == "+" else L[j] - xj
        out[key] = float(logp(di + dj + st[j] - st[i] - L[i]).sum())
    return out
sa, sb = score(A), score(B)
tot = collections.Counter()
for k in sa: tot[k[0]] += sb[k] - sa[k]
print("total B - A by source:", dict(tot))
d = sorted(((sb[k] - sa[k], k) for k in sa), key=lambda x: x[0])
[print(f"ROW\t{k[0]}\t{k[1]}\t{k[2]}\t{v:.2f}\t{len(P[(k[0], tuple(sorted(k[1:])))])}") for v, k in d]
