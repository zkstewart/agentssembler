#!/usr/bin/env python3
"""region_maps.py WORK OUTDIR LABEL: zoomed Hi-C contact maps of a few regions of one build, for a person to look at before D13.

Each region is a list of segments; a segment is named by anchor chains and covers the span of their unitigs on the final
scaffold (15_final/<sample>.final.agp, unitigs of each chain from 12_shared/chains.agp), padded, or to the nearest scaffold
end when 'toend' is set. Segments are drawn side by side in one matrix (so two haplotypes' ends can be compared), with
chain boundaries and names marked. Contacts: 16_validate/pairs.scaffold.tsv.gz (scaffold, pos, scaffold, pos), the pairs
stage 15 lifts to the final scaffolds. Also writes OUTDIR/LABEL.regions.tsv with each segment's coordinates, for Juicebox.
No build names are hard-coded: regions are given by chain names below and found in each build."""
import sys, gzip, collections, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

W, OUT, LABEL = sys.argv[1:4]
REGIONS = [  # name, [(anchor chains, pad bp, toend)], bin bp
    ("chr2_h1_g03", [(["chain0100", "chain0067", "chain0077", "chain0075", "chain0135"], 1500000, False)], 25000),
    ("chr9_h1_chain0060", [(["chain0060"], 2500000, False)], 25000),
    ("chr6_end_both_haps", [(["chain0152", "chain0157"], 3000000, True), (["chain0156", "chain0190"], 3000000, True)], 25000),
]
def rows(f):
    for l in open(f):
        if l.strip() and l[0] != "#": yield l.rstrip("\n").split("\t")
agp = glob.glob(f"{W}/15_final/*.final.agp")[0]
U = collections.defaultdict(list)      # unitig -> [(scaffold, start, end)]
S = collections.defaultdict(list)      # scaffold -> [(start, end, unitig)]
for r in rows(agp):
    if r[4] == "W": U[r[5]].append((r[0], int(r[1]), int(r[2]))); S[r[0]].append((int(r[1]), int(r[2]), r[5]))
SL = {r[0]: int(r[1]) for r in rows(glob.glob(f"{W}/15_final/*.final.fasta.fai")[0])}
C = collections.defaultdict(list)      # chain -> unitigs
for r in rows(f"{W}/12_shared/chains.agp"):
    if len(r) > 5 and r[4] == "W": C[r[0]].append(r[5])
UC = collections.defaultdict(set)
for c, us in C.items():
    for u in us: UC[u].add(c)
def span(chain):
    """the chain's extent on the scaffold holding most of its unitigs' bp"""
    by = collections.defaultdict(list)
    for u in C.get(chain, []):
        for s, a, b in U.get(u, []): by[s].append((a, b))
    if not by: return None
    s = max(by, key=lambda k: sum(b - a for a, b in by[k]))
    return s, min(a for a, _ in by[s]), max(b for _, b in by[s])
def chain_runs(s, a, b):
    """runs of consecutive unitigs with the same single chain, within [a, b]: (start, end, chain)"""
    out = []
    for x, y, u in sorted(S[s]):
        if y < a or x > b: continue
        cs = UC.get(u, set()); c = next(iter(cs)) if len(cs) == 1 else "+".join(sorted(cs)) or u
        if out and out[-1][2] == c and x - out[-1][1] < 200000: out[-1][1] = y
        else: out.append([x, y, c])
    return out
segs = {}; tsv = []
for name, sl, bp in REGIONS:
    L = []
    for anchors, pad, toend in sl:
        sp = [span(c) for c in anchors]; sp = [x for x in sp if x]
        if not sp: L.append(None); continue
        sc = collections.Counter(x[0] for x in sp).most_common(1)[0][0]; a = min(x[1] for x in sp if x[0] == sc); b = max(x[2] for x in sp if x[0] == sc)
        a, b = max(1, a - pad), min(SL[sc], b + pad)
        if toend:
            if a < SL[sc] - b: a = 1
            else: b = SL[sc]
        L.append((sc, a, b)); tsv.append((name, sc, a, b, ",".join(anchors), ",".join(c for c in anchors if span(c) and span(c)[0] == sc)))
    segs[name] = (L, bp)
need = {s for L, _ in segs.values() for x in L if x for s in [x[0]]}
P = collections.defaultdict(list)
with gzip.open(f"{W}/16_validate/pairs.scaffold.tsv.gz", "rt") as f:
    for l in f:
        s1, p1, s2, p2 = l.split("\t")[:4]
        if s1 in need and s2 in need: P[(s1, s2)].append((int(p1), int(p2)))
P = {k: np.array(v) for k, v in P.items()}
for name, (L, bp) in segs.items():
    L = [x for x in L if x]
    if not L: continue
    off = []; n = 0
    for s, a, b in L: off.append(n); n += (b - a) // bp + 1
    M = np.zeros((n, n))
    def gbin(sc, pos):
        """global bin of positions on scaffold sc, -1 outside every segment"""
        g = np.full(len(pos), -1)
        for i, (s, a, b) in enumerate(L):
            if s == sc:
                m = (pos >= a) & (pos <= b); g[m] = off[i] + (pos[m] - a) // bp
        return g
    for (s1, s2), v in P.items():
        g1, g2 = gbin(s1, v[:, 0]), gbin(s2, v[:, 1]); m = (g1 >= 0) & (g2 >= 0)
        np.add.at(M, (g1[m], g2[m]), 1); np.add.at(M, (g2[m], g1[m]), 1)
    M[np.diag_indices(n)] /= 2
    fig, ax = plt.subplots(figsize=(11, 11))
    ax.imshow(np.log1p(M), cmap="Reds", interpolation="nearest", vmax=np.percentile(np.log1p(M[M > 0]), 99) if (M > 0).any() else 1)
    ticks, labels = [], []
    for i, (s, a, b) in enumerate(L):
        if i: ax.axvline(off[i] - 0.5, color="k", lw=1.2); ax.axhline(off[i] - 0.5, color="k", lw=1.2)
        for x, y, c in chain_runs(s, a, b):
            x0 = off[i] + (max(x, a) - a) / bp; x1 = off[i] + (min(y, b) - a) / bp
            ax.axvline(x0 - 0.5, color="b", lw=0.4, alpha=0.6); ax.axhline(x0 - 0.5, color="b", lw=0.4, alpha=0.6)
            if (min(y, b) - max(x, a)) >= 80000: ticks.append((x0 + x1) / 2); labels.append(f"{c} {(min(y, b) - max(x, a)) / 1e6:.2f}")
        ax.text(off[i], -1, f"{s}:{a / 1e6:.2f}-{b / 1e6:.2f} Mb", fontsize=8, va="bottom")
    ax.set_xticks(ticks); ax.set_xticklabels(labels, rotation=90, fontsize=6); ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=6)
    ax.set_title(f"{LABEL}: {name} ({bp // 1000} kb bins, log counts, 16_validate/pairs.scaffold.tsv.gz)", fontsize=10, pad=18)
    fig.tight_layout(); fig.savefig(f"{OUT}/{LABEL}.{name}.png", dpi=130); plt.close(fig)
with open(f"{OUT}/{LABEL}.regions.tsv", "w") as o:
    o.write("#region\tscaffold\tstart\tend\tanchors\tanchors_on_this_scaffold\n")
    for r in tsv: o.write("\t".join(map(str, r)) + "\n")
print("done", LABEL)
