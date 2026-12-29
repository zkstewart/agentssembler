#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Does the two-copy stretch of a hub really end at the edge hub_cores.py gives? One row per proposed break of a hub. Where satellite lies beyond the edge, corrected
reads cannot say: correction loses them there, unevenly, so two copies fall to the depth of one, or wave above and below it. On ten builds raw reads went on at
two copies beyond 20 of the 24 such edges, and beyond 1 of the 22 edges inside a unitig that have no satellite beyond.
beyond is the share of repeated words in the 100 kb outside the edge (chain_repeat.py --windows), satellite_to where the satellite ends (a window under half repeated,
three in a row). call: satellite (half or more: unsure), or ends. With --raw, the raw reads decide: raw is their depth in the 100 kb outside over that in the
50 kb inside, which holds two copies: goes_on (0.77 or more), ends (under 0.6), else unsure.
Usage: hub_edges.py hub_cores.tsv chain_repeat.windows.tsv out.tsv [--raw raw.windows.tsv --agp chains.agp [--cuts unitig_cuts.tsv]]
       --raw: unitig_depth.py's windows of the raw reads on the unitigs; --agp: the chains the breaks are on'''
import argparse, collections, os, statistics as st, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import UnitigCuts
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("hubs"); p.add_argument("repeat"); p.add_argument("out"); p.add_argument("--raw"); p.add_argument("--agp"); p.add_argument("--cuts", default=""); a = p.parse_args()
if bool(a.raw) != bool(a.agp): p.error("--raw and --agp go together")
W = 10000; tab = lambda f: (l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#")
REP = collections.defaultdict(dict); RAW = collections.defaultdict(dict); ROWS = collections.defaultdict(list)
for c, x, _, r in tab(a.repeat): REP[c][int(x) // W] = float(r)
if a.raw:
    for s in tab(a.raw): RAW[s[0]][int(s[1]) // W] = float(s[3])
    of = UnitigCuts(a.cuts).of if a.cuts else {}
    for s in tab(a.agp):
        if s[4] == "W": u, k = of.get(s[5], (s[5], 0)); ROWS[s[0]].append((int(s[1]) - 1, int(s[2]), u, int(s[6]) - 1 + k, int(s[7]) + k, s[8]))
def raw(c, x):
    for x0, x1, u, u0, u1, o in ROWS[c]:
        if x0 <= x < x1: return RAW[u].get((u0 + x - x0 if o == "+" else u1 - 1 - (x - x0)) // W)
with open(a.out, "w") as o:
    o.write("#chain\tside\tbreak\tkind\tbreakable\tbeyond\tsatellite_to\traw\tcall\n")
    for r in tab(a.hubs):
        c, L = r[0], int(r[1])
        for side, b, kind, d in (("left", r[10], r[12].split("/")[0], -1), ("right", r[11], r[12].split("/")[1], 1)):
            if b == ".": continue
            b = int(b); at = lambda n, s: [x for x in (b + s * (W * k + W // 2) for k in range(n)) if 0 <= x < L]
            v = [REP[c][x // W] for x in at(10, d) if x // W in REP[c]]; beyond = st.median(v) if v else 0.; to = "."; q = "."
            if beyond >= .5:
                low = 0; to = b
                for x in at(L // W + 1, d):
                    low = low + 1 if REP[c].get(x // W, 0) < .5 else 0
                    if low == 3: break
                    if not low: to = min(max(x + d * W // 2, 0), L)
            call = "satellite" if beyond >= .5 else "ends"
            if a.raw:
                i, e = ([z for z in (raw(c, x) for x in at(n, s)) if z is not None] for n, s in ((5, -d), (10, d)))
                if i and e and st.median(i): q = st.median(e) / st.median(i); call = "goes_on" if q >= .77 else "ends" if q < .6 else "unsure"; q = f"{q:.2f}"
            o.write(f"{c}\t{side}\t{b}\t{kind}\t{r[-1]}\t{beyond:.2f}\t{to}\t{q}\t{call}\n")
