#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Depth class per chain, from a unitig_depth.py windows file. shared: median depth in [--sharedLo, --sharedHi). high: at or above --sharedHi. specific: below.
Reads in a graph overlap are split with the unitigs that share it, so at a chain's ends a stretch both haplotypes hold reads near 1x, and over a short chain
the median of all windows does too. With --agp and --gfa the median of the core, the windows clear of the overlaps at both ends, stands beside it (core_kb,
core_depth), and a chain that is specific by all its windows but shared by its core is classed shared, if the overlaps leave --minCore bp or more between them.
Also writes the shared chains to --sharedOut. A candidate list only: see docs/decisions/D14_shared_chains.md.
Usage: chain_class.py depth.windows.tsv chains.fai chain_repeat.tsv out.tsv --oneLo L --sharedLo A --sharedHi B [--sharedOut shared.txt]
       [--agp chains.agp --gfa unitigs.gfa [--minCore 15000]]
'''
import argparse, collections
import numpy as np
from chainlib import chain_interior, end_overlaps
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("win", "fai", "rep", "out"): p.add_argument(x)
p.add_argument("--oneLo", type=float, required=True); p.add_argument("--sharedLo", type=float, required=True); p.add_argument("--sharedHi", type=float, required=True); p.add_argument("--sharedOut")
p.add_argument("--agp"); p.add_argument("--gfa"); p.add_argument("--minCore", type=int, default=15000)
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
        if iv and k == "specific" and q and y - x >= a.minCore and cls(core) == "shared": k = "shared"; new.append(c)
        o.write(f"{c}\t{L[c]}\t{m:.1f}\t{f2:.2f}\t{f1:.2f}\t{R.get(c, 0):.2f}\t{k}\t{max(y - x, 0) // 1000}\t{'.' if core is None else f'{core:.1f}'}\n")
        if k == "shared": sh.append(c)
if a.sharedOut: open(a.sharedOut, "w").write("\n".join(sh) + "\n")
print(f"shared {len(sh)} chains, {sum(L[c] for c in sh) / 1e6:.1f} Mb; {len(new)} of them, {sum(L[c] for c in new) / 1e6:.1f} Mb, by the core alone")
