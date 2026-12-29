#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''How many copies of each chain the raw reads show, against the copies in the build. Uses a mapping that is there already.
Correction loses reads in satellite, and not evenly: one copy reads 0.13 to 0.92 of the haplotype depth there, two copies 0.16 to 1.39, so corrected
reads cannot count them (D14). Raw reads mostly can.
With stage 13's mapping (--scaffolds) each window of a chain is found on the scaffolds by its unitigs, or as unplaced_CHAIN. Places in one mapping share
the chain's reads, so their depths are added; for a collapsed sample each haplotype has its own mapping (raw.hN.paf.gz, without the other's scaffolds),
with all the reads at each copy, so the mean is taken over the mappings. Without --scaffolds the last argument is unitig_depth.py's window table of the raw reads on the unitigs (settings.raw_depth_early, stage 03).
OUT.windows.tsv: the table of unitig_depth.py; a window under half of which is on a target is left out.
OUT.tsv: per chain of --minLen or more its repeat fraction, corrected (core depth over --hap), raw (median over the raw depth of one copy), copies (raw, for a chain
over half repeat divided by what one copy of satellite reads), placed (haplotypes that hold it, with --scaffolds: the median over the same windows) and call:
  few     more copies by raw reads than haplotypes that hold it, by 0.54 or more (at least 1.54 copies), and not every haplotype of --ploidy holds it
  many    fewer copies than the haplotypes that hold it, by over 0.7 (under 1.3 copies for two)
  high    over --ploidy (at least 2) + 0.68: a repeat
  fits    none of these. Without --scaffolds: two or one, by the same bounds, or between
One copy reads what the long unique chains read where corrected reads show one copy; one copy of satellite, the lower quartile of the satellite chains of 500 kb or
more (at least four of them; else as unique sequence). Raw satellite reads 0.6 to 1.2 of unique sequence, differently in every genome.
Usage: raw_depth.py 12_broken/chains.agp chain_class.tsv depth.windows.tsv OUT reads.paf.gz [more.paf.gz ...] --hap H --scaffolds scaffolds.agp [--ploidy 2]
       raw_depth.py 12_broken/chains.agp chain_class.tsv depth.windows.tsv OUT raw.windows.tsv --hap H [--cuts unitig_cuts.tsv]
       [--window 10000] [--minLen 100000]'''
import argparse, collections, gzip, re, statistics
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import UnitigCuts
BIN = 1000
def bins(paf):
    '''target -> bp of primary alignment in each BIN: (all, MAPQ >= 20)'''
    C = {}
    for l in gzip.open(paf, "rt"):
        s = l.split("\t", 12)
        if "tp:A:P" not in s[12]: continue
        t, n, x, y = s[5], int(s[6]), int(s[7]), int(s[8])
        if t not in C: C[t] = np.zeros((2, 2, n // BIN + 2))     # bp from the ends of alignments; +1 and -1 where whole bins begin and end
        for k in (0, 1) if int(s[11]) >= 20 else (0,):
            e, d = C[t][k]; i, j = x // BIN, (y - 1) // BIN
            if i == j: e[i] += y - x
            else: e[i] += (i + 1) * BIN - x; e[j] += y - j * BIN; d[i + 1] += 1; d[j] -= 1
    return {t: c[:, 0] + np.cumsum(c[:, 1], axis=1) * BIN for t, c in C.items()}
def spread(windows):
    '''the same from a window table'''
    W = collections.defaultdict(list); C = {}
    for l in open(windows):
        if l[0] != "#": s = l.split("\t"); W[s[0]].append((int(s[1]), int(s[2]), float(s[3]), float(s[4])))
    for t, v in W.items():
        c = C[t] = np.zeros((2, max(e for _, e, *_ in v) // BIN + 1))
        for s, e, *d in v:
            for k in (0, 1): c[k, s // BIN:-(-e // BIN)] = d[k] * BIN
    return C
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    [p.add_argument(x) for x in ("chains", "cls", "corrected", "out")]; p.add_argument("paf", nargs="+"); p.add_argument("--hap", type=float, required=True); p.add_argument("--scaffolds"); p.add_argument("--ploidy", type=int, default=2); p.add_argument("--cuts", default=""); p.add_argument("--window", type=int, default=10000); p.add_argument("--minLen", type=int, default=100000); a = p.parse_args()
    def agp(f):
        for l in open(f):
            s = l.rstrip("\n").split("\t")
            if l[0] != "#" and s[4] == "W": yield s[0], int(s[1]) - 1, int(s[2]), s[5], int(s[6]) - 1, int(s[7]), s[8]
    at = collections.defaultdict(list); rows = collections.defaultdict(list)   # unitig -> its places on the scaffolds
    cut = UnitigCuts(a.cuts).of if a.cuts else {}                                # a piece of a unitig that D04 cut -> (unitig, start)
    for c, x, y, u, i, j, o in agp(a.chains):
        if not a.scaffolds and u in cut: u, k = cut[u]; i += k; j += k
        rows[c].append((c, x, y, u, i, j, o))
    if a.scaffolds:
        for t, x, y, u, i, j, o in agp(a.scaffolds): at[u].append((t, x, y, i, j, o))
    M = [bins(f) if a.scaffolds else spread(f) for f in a.paf]; raw = collections.defaultdict(dict); held = collections.defaultdict(list)
    if not a.scaffolds: at = {u: [(u, 0, c.shape[1] * BIN, 0, c.shape[1] * BIN, "+")] for m in M for u, c in m.items()}
    def hap(t): h = re.search(r"_h(\d+)$", t); return h[1] if h else t
    def cover(t, x, y):
        '''(the first mapping that has target t, bp covered in [x, y) of it)'''
        for f, m in enumerate(M):
            if t in m:
                i, j = x // BIN, (y - 1) // BIN; w = np.full(j - i + 1, float(BIN)); w[0] -= x - i * BIN; w[-1] -= (j + 1) * BIN - y
                return f, m[t][:, i:j + 1] @ w / BIN
        return None, np.zeros(2)
    with open(a.out + ".windows.tsv", "w") as o:
        o.write("#chain\tstart\tend\ttotal\tunique\tsecondary\n")
        for c, rs in rows.items():
            n = rs[-1][2]
            for x in range(0, n, a.window):
                y = min(n, x + a.window); got = np.zeros(2); bp = 0; on = collections.Counter()
                if y - x < a.window / 2 and x: continue
                for _, r0, r1, u, i, j, st in rs:
                    p0, p1 = max(x, r0), min(y, r1)
                    if p0 >= p1: continue
                    u0, u1 = (i + p0 - r0, i + p1 - r0) if st == "+" else (j - (p1 - r0), j - (p0 - r0)); v = collections.defaultdict(float); hs = set()
                    for t, s0, _, k, l, so in at.get(u, ()):
                        q0, q1 = max(u0, k), min(u1, l)
                        if q1 - q0 > (u1 - u0) / 2: f, d = cover(t, *((s0 + q0 - k, s0 + q1 - k) if so == "+" else (s0 + l - q1, s0 + l - q0))); v[f] += d / (q1 - q0); hs.add(hap(t))
                    if not v and "unplaced_" + c in M[0]: v[0] = cover("unplaced_" + c, p0, p1)[1] / (p1 - p0)
                    if v: got += np.mean(list(v.values()), axis=0) * (p1 - p0); bp += p1 - p0; on.update({h: p1 - p0 for h in hs})
                if bp >= (y - x) / 2: raw[c][x] = got[0] / bp; held[c].append(sum(n >= bp / 2 for n in on.values())); o.write(f"{c}\t{x}\t{y}\t{got[0] / bp:.1f}\t{got[1] / bp:.1f}\t0\n")
    tab = lambda f: (l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#")
    C = {s[0]: s for s in tab(a.cls)}; one = []
    for s in tab(a.corrected):
        k = C.get(s[0])
        if k and k[6] == "specific" and float(k[5]) < .1 and int(k[1]) >= 500000 and .85 * a.hap < float(s[3]) < 1.15 * a.hap and int(s[1]) in raw[s[0]]: one.append(raw[s[0]][int(s[1])])
    if not one: raise SystemExit("raw_depth.py: no long unique chain at one copy to compare with: is --hap right?")
    one = statistics.median(one); depth = {c: statistics.median(v.values()) / one for c, v in raw.items() if v and c in C}
    sat = sorted(d for c, d in depth.items() if float(C[c][5]) >= .5 and int(C[c][1]) >= 500000); level = sat[len(sat) // 4] if len(sat) > 3 else 1.
    top = max(2, a.ploidy) + .68            # over this it is a repeat, as in chain_class.py
    with open(a.out + ".tsv", "w") as o:
        o.write("#chain\tlength\trepeat\tcorrected\traw\tcopies\tplaced\tcall\n")
        for c, d in sorted(depth.items(), key=lambda x: -int(C[x[0]][1])):
            if int(C[c][1]) < a.minLen: continue
            n = d / level if float(C[c][5]) >= .5 else d; k = statistics.median_high(held[c]); core = C[c][8] if len(C[c]) > 8 and C[c][8] != "." else C[c][2]
            call = "high" if n > top else ("two" if n >= 1.54 else "one" if n < 1.3 else "between") if not a.scaffolds else "few" if n >= max(k, 1) + .54 and k < max(2, a.ploidy) else "many" if k > 1 and n < k - .7 else "fits"
            o.write(f"{c}\t{C[c][1]}\t{C[c][5]}\t{float(core) / a.hap:.2f}\t{d:.2f}\t{n:.2f}\t{k if a.scaffolds else '.'}\t{call}\n")
    print(f"one copy: {one:.1f}x raw in unique sequence, {level:.2f} of that in satellite ({len(sat)} chains)")
if __name__ == "__main__": main()
