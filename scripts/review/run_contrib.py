#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''What a run's hic_orientation_llr (12_shared/order_runs.tsv) is made of, for the 09 report's run-orientation alarm (D09).
Recomputes hic_order.py's hic() for the search's order (order.raw.tsv) and for that order with the run flipped in place, with the
stage 09 inputs (pairs.tsv.gz and pairs.rescue_order.tsv.gz, by_chrom/decay.tsv, the 20 kb gap, its score tables' interpolation and the same
subsampling generator), so the total matches the table. Then splits the difference by chain pair and by pair class:
measured (pairs.tsv.gz, unique) or projected (pairs.rescue_order.tsv.gz, allele-ambiguous ends moved by project_rescued.py), and
informative or low-information (either chain's within-chain density under min_within, from reports/06_evidence.md).
delta = built - flipped: negative favours the flip. Rows are sorted most negative first.

Read it with D09, "Runs Hi-C would flip": a negative value carried by measured (unique) pairs is direct evidence; one carried by
projected pairs at a few rescued chains is a lead, and project_rescued.py keeps a pair only if it touches a rescued chain, so compare
like with like (the same partners for every chain) before trusting a contrast between rescued and other chains.
Usage: run_contrib.py WORK MIN_WITHIN group:run [group:run ...]'''
import sys, os, gzip, glob, collections, importlib.util
import numpy as np
sp = importlib.util.spec_from_file_location("ho", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "hic_order.py"))
ho = importlib.util.module_from_spec(sp); sp.loader.exec_module(ho)
if len(sys.argv) < 4: sys.exit(__doc__)
W, minW, targets = sys.argv[1], float(sys.argv[2]), sys.argv[3:]
D = f"{W}/12_shared"; MAXP, GAP = 3000, 20000    # hic_order.py defaults, as stage 09 runs it
want = {t.split(":")[0] for t in targets}
if not os.path.exists(f"{D}/by_chrom/decay.tsv"): sys.exit("run_contrib.py reads hic_order.py's decay model; this build was ordered by order_count.py (order_method: count). Compare whole orders with order_count.py --scoreOrders")
gfile = {}                                        # group -> the by_chrom groups file it was ordered with (pair subsampling follows it)
for f in sorted(glob.glob(f"{D}/by_chrom/c*.groups.tsv")):
    for l in open(f):
        if l[0] != "#" and l.strip(): gfile.setdefault(l.rstrip("\n").split("\t")[2], f)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{D}/chains.fasta.fai")}
H = [int(x) for x in open(f"{D}/by_chrom/decay.tsv").readline().rstrip("\n").split("\t")[1:]]
logp = ho.decay_model([], hist=H)
low = {l.split("\t")[0] for l in open(f"{D}/chain_stats.tsv") if l[0] != "#" and l.strip() and float(l.split("\t")[2]) < minW}
files = [f"{D}/pairs.tsv.gz"] + ([f"{D}/pairs.rescue_order.tsv.gz"] if os.path.exists(f"{D}/pairs.rescue_order.tsv.gz") else [])
runs = {(r[0], r[1]): r for r in (l.rstrip("\n").split("\t") for l in open(f"{D}/order_runs.tsv") if l[0] != "#" and l.strip())}
order = collections.defaultdict(list)
for l in open(f"{D}/order.raw.tsv"):
    r = l.rstrip("\n").split("\t")
    if l[0] != "#" and r[1] != ".": order[r[0]].append((r[2], r[3]))
fl = {"+": "-", "-": "+"}
bad = [t for t in targets if t.count(":") != 1 or tuple(t.split(":")) not in runs or t.split(":")[0] not in gfile]
if bad: sys.exit(f"not a group:run in 12_shared/order_runs.tsv and by_chrom/c*.groups.tsv: {', '.join(bad)}")
for gf in sorted({gfile[g] for g in want}):
    of = {}
    for l in open(gf):
        if l[0] != "#" and l.strip():
            c, n, g = l.rstrip("\n").split("\t")
            if g != "unassigned": of[c] = g
    P = collections.defaultdict(list)             # in hic_order.py's insertion order; third column: 0 measured, 1 projected
    for fi, f in enumerate(files):
        for l in gzip.open(f, "rt"):
            x, u, y, v = l.split("\t")
            if x == y or x not in of or y not in of or of[x] != of[y]: continue
            if x < y: P[(x, y)].append((int(u), int(v), fi))
            else: P[(y, x)].append((int(v), int(u), fi))
    rng = np.random.default_rng(1); A = {}; Wt = {}
    for k, v in P.items():
        arr = np.asarray(v, dtype=float); Wt[k] = 1.0
        if len(arr) > MAXP: Wt[k] = len(arr) / MAXP; arr = arr[rng.choice(len(arr), MAXP, replace=False)]
        A[k] = arr
    def contrib(o):
        pos = {}; s = 0
        for c, oo in o: pos[c] = (s, oo); s += L[c] + GAP
        res = {}
        for (i, j), arr in A.items():
            if i not in pos or j not in pos: continue
            a, b = (i, j) if pos[i][0] < pos[j][0] else (j, i)
            xa, xb = (arr[:, 0], arr[:, 1]) if a == i else (arr[:, 1], arr[:, 0])
            da = L[a] - xa if pos[a][1] == "+" else xa
            db = xb if pos[b][1] == "+" else L[b] - xb
            k, r, sh = ho.knot_index(max(pos[b][0] - pos[a][0] - L[a] + ho.TOFF, 0)); f = r / (1 << sh)   # as hic_order.py's ps()
            lp = Wt[(i, j)] * ((1 - f) * logp(da + db + ho.knot_sep(k)) + f * logp(da + db + ho.knot_sep(k + 1)))
            for fi in (0, 1):
                m = arr[:, 2] == fi
                if m.any(): res[(i, j, fi)] = (float(lp[m].sum()), int(m.sum() * Wt[(i, j)] + 0.5))
        return res
    for t in targets:
        g, k = t.split(":")
        if gfile.get(g) != gf: continue
        r = runs[(g, k)]; o = order[g]; nm = [c + x for c, x in o]
        a, b = nm.index(r[2]), nm.index(r[3])
        flipped = o[:a] + [(c, fl[x]) for c, x in reversed(o[a:b + 1])] + o[b + 1:]
        inside = {c for c, _ in o[a:b + 1]}
        cb, cf = contrib(o), contrib(flipped)
        rows = sorted((cb[q][0] - cf[q][0], q, cb[q][1]) for q in cb if abs(cb[q][0] - cf[q][0]) > 1e-6)
        tot = sum(x[0] for x in rows)
        print(f"## {g} run {k}: {r[2]}..{r[3]}, {int(r[5]) / 1e6:.2f} Mb; order_runs.tsv hic_orientation_llr {r[6]}; recomputed {tot:.1f}")
        by = collections.Counter(); n = collections.Counter()
        for d, (i, j, fi), m in rows:
            key = (("measured", "projected")[fi], "low" if (i in low or j in low) else "informative"); by[key] += d; n[key] += m
        print("# by class: " + ", ".join(f"{c}/{x} {v:+,.1f} ({n[(c, x)]} pairs)" for (c, x), v in sorted(by.items())))
        if rows and rows[0][0] < 0 and tot < 0: print(f"# largest row: {rows[0][0]:+,.1f} = {rows[0][0] / tot:.0%} of the total")
        print("chain_in_run\tchain_outside\tclass\tlow_information\tpairs\tdelta_built_minus_flipped\tshare_of_total")
        for d, (i, j, fi), m in rows:
            ci, co = (i, j) if i in inside else (j, i)
            lo = ",".join(c for c in (ci, co) if c in low) or "-"
            print(f"{ci}\t{co}\t{('measured', 'projected')[fi]}\t{lo}\t{m}\t{d:.1f}\t{d / tot if tot else 0:.3f}")
        print()
