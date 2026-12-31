#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Depth class per chain, from a unitig_depth.py windows file. shared: median depth in [--sharedLo, --sharedHi). high: at or above --sharedHi. specific: below.
Reads in a graph overlap are split with the unitigs that share it, so at a chain's ends a stretch both haplotypes hold reads near 1x, and over a short chain
the median of all windows does too. With --agp and --gfa the median of the core, the windows clear of the overlaps at both ends, stands beside it (core_kb,
core_depth). The class does not use it. --coreOut lists the chains that are specific by all their windows and shared by their core, where the overlaps leave
--minCore bp or more: with the windows the core has, few of which say little, and how much of it reads under two copies (a 1x arm, or loss in correction).
Also writes the shared chains to --sharedOut. Candidate lists only: see docs/decisions/D14_shared_chains.md.
Usage: chain_class.py depth.windows.tsv chains.fai chain_repeat.tsv out.tsv --oneLo L --sharedLo A --sharedHi B [--sharedOut shared.txt]
       [--agp chains.agp --gfa unitigs.gfa --coreOut shared.core.tsv [--minCore 15000]]
'''
import argparse, collections
import numpy as np
from chainlib import chain_interior, end_overlaps
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("win", "fai", "rep", "out"): p.add_argument(x)
p.add_argument("--oneLo", type=float, required=True); p.add_argument("--sharedLo", type=float, required=True); p.add_argument("--sharedHi", type=float, required=True); p.add_argument("--sharedOut")
p.add_argument("--agp"); p.add_argument("--gfa"); p.add_argument("--coreOut"); p.add_argument("--minCore", type=int, default=15000)
a = p.parse_args()
W = collections.defaultdict(list); at = collections.defaultdict(list)
for l in open(a.win):
    if l[0] != "#":
        s = l.split("\t"); W[s[0]].append(float(s[3])); at[s[0]].append((int(s[1]), int(s[2])))
L = {l.split()[0]: int(l.split()[1]) for l in open(a.fai)}
R = {l.split("\t")[0]: float(l.split("\t")[2]) for l in open(a.rep) if l[0] != "#"}
parts = collections.defaultdict(list)
if a.agp and a.gfa:
    for l in open(a.agp):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and s[4] == "W": parts[s[0]].append((s[5], s[8]))
iv = chain_interior(parts, L, end_overlaps(a.gfa), parts) if parts else {}
def cls(m): return "shared" if a.sharedLo <= m < a.sharedHi else "high" if m >= a.sharedHi else "specific"
sh = []; new = []
with open(a.out, "w") as o:
    o.write("#chain\tlength\tmedian_depth\tfrac_2x\tfrac_1x\trepeat\tclass\tcore_kb\tcore_depth\n")
    for c, v in W.items():
        v = np.array(v); m = float(np.median(v)); f2 = float(((v >= a.sharedLo) & (v < a.sharedHi)).mean()); f1 = float(((v >= a.oneLo) & (v < a.sharedLo)).mean())
        k = cls(m); x, y = iv.get(c, (0, L[c])); q = [d for (s, e), d in zip(at[c], v) if s >= x and e <= y]
        core = float(np.median(q)) if q else None
        if iv and k == "specific" and q and y - x >= a.minCore and cls(core) == "shared": new.append((c, L[c], f"{m:.1f}", (y - x) // 1000, f"{core:.1f}", len(q), sum(e - s for (s, e), d in zip(at[c], v) if s >= x and e <= y and d < a.sharedLo) // 1000))
        o.write(f"{c}\t{L[c]}\t{m:.1f}\t{f2:.2f}\t{f1:.2f}\t{R.get(c, 0):.2f}\t{k}\t{max(y - x, 0) // 1000}\t{'.' if core is None else f'{core:.1f}'}\n")
        if k == "shared": sh.append(c)
if a.sharedOut: open(a.sharedOut, "w").write("\n".join(sh) + "\n")
if a.coreOut:
    with open(a.coreOut, "w") as o:
        o.write("#chain\tlength\tmedian_depth\tcore_kb\tcore_depth\tcore_windows\tcore_under_2x_kb\n")
        for r in sorted(new, key=lambda r: -r[1]): o.write("\t".join(map(str, r)) + "\n")
print(f"shared {len(sh)} chains, {sum(L[c] for c in sh) / 1e6:.1f} Mb; specific, but shared by the core alone: {len(new)}, {sum(r[1] for r in new) / 1e6:.1f} Mb")
