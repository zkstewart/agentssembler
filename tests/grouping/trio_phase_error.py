#!/usr/bin/env python3
"""Trio phase error of a grouping. trio_phase_error.py GENOMES AGP PREFIX [AGP PREFIX...]  (human_v2 unitig markers, 10 kb bins, lifted through unitigs)"""
import sys, gzip, collections, pickle, os
ROOT = __import__("os").path.abspath(__file__).split("/tests/grouping/")[0] + "/"
sys.path[:0] = [ROOT+"scripts", ROOT+"tests/grouping"]
from phase_breaks import rows
from chainlib import read_agp
from marker_phase import components, labelled
G = sys.argv[1]+"/"; cache = "human_v2.bins.pkl"
if not os.path.exists(cache):
    # label every 10 kb unitig bin once, so that every layout is scored on the same bins
    seg = collections.defaultdict(list)
    for r in rows(G+"human_v2/adopted_build/12_broken/chains.agp"):
        if r[4] == "W": seg[r[0]].append((int(r[1])-1, int(r[2]), r[5], int(r[6])-1, int(r[7]), r[8]))
    import bisect
    ln = {r[0]: int(r[1]) for r in rows(G+"human_v2/adopted_build/12_broken/chains.fasta.fai")}
    from pathlib import Path
    panel = components(Path(G+"human/adopted_build/12_broken/chains.agp"), ("haplotype1-", "haplotype2-"))
    n = collections.defaultdict(lambda: [0, 0])
    for k in (31, 21):
        with gzip.open(G+f"agentssembler-markers-round27/{k}.tsv.gz", "rt") as f:
            for c, x, size, ph in labelled(f, panel, ln):
                v = seg[c]; i = bisect.bisect_right([s[0] for s in v] if len(v) < 4 else [s[0] for s in v], x)-1
                s, e, u, a, b, st = v[i]
                p = a+x-s if st == "+" else b-1-(x-s); n[u, p//10000][ph] += 1
    bins = {k: 0 if a >= .8*(a+b) else 1 for k, (a, b) in n.items() if a+b >= 2 and max(a, b) >= .8*(a+b)}
    pickle.dump(bins, open(cache, "wb"))
bins = pickle.load(open(cache, "rb"))
def score(agp, pre):
    P, _ = read_agp(agp); g = {r[0]: r[2] for r in rows(pre+".tsv")}; ch = {r[0]: r[1] for r in rows(pre+".chroms.tsv")}
    t = collections.defaultdict(lambda: [0, 0]); un = tot = 0; per = collections.defaultdict(lambda: [0, 0])
    for (u, b), lab in bins.items():
        tot += 1; x = b*10000+5000; c = next((c for c, cs, a, e, st in P.get(u, ()) if a <= x < e), None)
        if c is None: c = next((q[0] for q in P.get(u, ())), None)
        if g.get(c) in ch: t[ch[g[c]], g[c]][lab] += 1; per[c][lab] += 1
        else: un += 1
    sets = collections.defaultdict(dict)
    for (k, h), v in t.items(): sets[k][h] = v
    err = hom = placed = 0; worst = []
    for k, v in sets.items():
        n = sum(map(sum, v.values())); placed += n
        w = sorted(v.values(), key=sum, reverse=True)
        if len(w) >= 2: e = min(w[0][0]+w[1][1], w[0][1]+w[1][0])+sum(min(x) for x in w[2:])
        else: e = min(w[0])
        err += e; worst.append((e, k, n))
    inner = sum(min(v) for v in per.values())
    return tot, placed, un, err, inner, sorted(worst, reverse=True)[:4]
print("grouping\tplaced_Mb\tunplaced_Mb\twrong_phase_Mb\twrong_%\twithin_chain_Mb\tworst sets (Mb wrong/placed)")
a = sys.argv[2:]
for agp, pre in zip(a[::2], a[1::2]):
    tot, pl, un, err, inner, w = score(agp, pre)
    print("/".join(pre.split("/")[-2:]), pl/100, un/100, err/100, f"{100*err/pl:.2f}", inner/100, " ".join(f"{k}:{e/100:.1f}/{n/100:.0f}" for e, k, n in w), sep="\t")
