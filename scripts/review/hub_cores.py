#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Collapsed hubs found by read depth alone, without groups. A chain classed specific by its median depth (chain_class.py) that holds a run
of >= --minRun bp where unique-read depth (MAPQ >= 20) is >= --sharedLo (a dip of one or two windows does not end it): both haplotypes' reads land on the core, and the arms around it, which
read 1x with reads that are mostly MAPQ 0, pull the chain's median down. chain_forks.py finds a hub only when its other exit reaches a homolog's
chain, which depends on the groups, so with the Hi-C allele rescue on, hubs surfaced one round of breaks at a time (292). This test does not.
break_left and break_right are D04 breaks (1-based last base of the left part, for edits/chain_breaks.txt): the unitig boundary nearest each end
of the core's unitigs, those lying at least half inside the run (292: the 2x run's edges in 10 kb windows fell 25-90 kb inside them).
A run with no such unitig has kind inside: hifiasm collapsed the hub within one unitig. Its breaks are the run's own edges, to
the depth window (about +-1 window: a break too far out puts some 1x arm on both haplotypes, too far in leaves some core on one),
and go in edits/chain_breaks.txt with the word inside as the third field: stage 06 then cuts the unitig there (split_unitigs.py),
and joins each arm back to the core across the cut (cut_links.py). An edge at the chain's end needs no break (kind end). Each edge is then walked outward, unitig by unitig, and the graph decides
first (--gfa; positions in chain coordinates, net of the overlap a row was trimmed by against its neighbour):
  overlap  two or more unitigs overlap the row's outer end, and the longest covers the row's arm (to one window). Both haplotypes'
           unitigs go through the hub and this is the part they overlap: 2x reads split over the copies, so it reads about 1x, often at
           MAPQ 0, without being 1x, whatever its unique depth. It stays with the core, and the break is at the unitig's far end: also
           when the unitig lies mostly outside the run (292's chain0090: utg000710l, 58 kb, overlapped by 56 and 47 kb). Only the
           unitig at the run's edge is tested: one further out that overlaps a fork beyond it is 1x sequence (292's chain0115: utg000633l).
  short    an arm under --minArm (3 windows) stays with the core: a contig end's droop, or a window's error, is not worth a cut.
  else     a unitig that starts inside the run, lies mostly outside it and holds under --minArm of it is the arm's: break before
           it (kind unitig), as for the core's own unitigs. Otherwise cut inside the edge's unitig at the run's edge (kind inside) only
           when each piece (to the unitig's ends) is longer than every overlap at its end, so no graph link is lost
           (split_unitigs.py refuses such a cut), and at least half the arm's depth is unique (one haplotype's sequence; its last window
           at a chain end left out). When that fails, a unitig that starts inside the run and lies mostly outside it is broken off whole
           (kind unitig: some core stays on one haplotype; 292's chain0104, whose 1x arm reads at MAPQ 0), one that lies mostly inside
           the run is kept whole with the core (kind unitig at its far end; core_2x_frac shows the arm it brings),
           and a unitig that holds the whole run is unclear, not cut. If the breaks would free under half the run (a run across the junction of two such unitigs), both edges are
           tested again for an inside cut.
           Before the last two: a unitig whose part of the run is no more than its overlap with the core's last unitig is the arm's, and the
           break goes between them (kind unitig). The chain gives that overlap to only one of the two, and stage 06 hands it back to the core
           at the break, so it counts as freed (on one build a break a unitig further out put 149 kb of one haplotype's arm on both).
breakable is yes when every inner edge has a break, no edge is unclear, and the piece the breaks free reads 2x unique in >= --minCore2x of its
windows outside the overlap arms (core_2x_frac); share when the same holds and there is nothing to break (the whole chain is the hub: mark it
shared at D14); check when an edge is unclear, or the breaks free under half the run (most of the core would stay on one haplotype);
no otherwise. After the breaks the core
is its own chain, classed shared (D14). A freed piece with long 1x arms would put them on both haplotypes (292's chain0119 break did). A core that is not breakable stays in its chain; the choice
is then the chain on one haplotype (its core missing from the other) or the whole chain shared (its arms duplicated), at D14.
A chain that chain_class.py calls shared by its core alone is listed only when breakable: shared whole, its 1x arm goes on both haplotypes too.
High-class chains are repeat arrays, not hubs, and are left out. So is a run whose median unique depth is over --sharedHi (the shared class's
upper bound): two runs of 180 and 50 kb at 10x haploid in one diploid build were a high-copy collapse, not two haplotypes (TESTING).
Allele bubbles do not pass: both alleles are separate chains at about 1x each. Connector chains (chain8*, chain9*) are left out.
Stage 05 runs it before D04, so that hub breaks go in with the chimera breaks: on stage 04's chains (07_chains2, with class "-": the class
is then the windows' median depth against --sharedLo), with --liftAgp lifting chains and positions onto the chains D04 breaks
(08_final_chains, which D03's breaks may have split). A break that lifts onto a chain end is no longer needed (both sides of the boundary are lifted, so a
chain stored reversed lifts exactly); a core whose breaks are all gone is already its own chain and is not breakable. Stage 06 runs it again on the
broken chains, as a check.
Inside cuts are for diploids only: a shared core is copied to both haplotypes, and above ploidy 2 the dosage call cannot see the arm-core
links; with --noInside (stages 05 and 06 above ploidy 2) such an edge is unclear. At ploidy 1 the stages do not run this.
Usage: hub_cores.py depth.windows.tsv chains.agp chain_class.tsv|- out.tsv --sharedLo A [--minRun 50000] [--minArm 3 windows] [--sharedHi B] [--liftAgp chains.agp] [--gfa unitigs.gfa] [--noInside]'''
import argparse, gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_windows, core_runs, read_agp, lift
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "win agp cls out".split(): p.add_argument(x)
p.add_argument("--sharedLo", type=float, required=True); p.add_argument("--sharedHi", type=float, help="unique depth over this is not 2x: such windows do not count as core, and a run whose median is over it is no hub (a high-copy collapse)"); p.add_argument("--minRun", type=int, default=50000); p.add_argument("--liftAgp"); p.add_argument("--gfa"); p.add_argument("--minCore2x", type=float, default=0.75)
p.add_argument("--minArm", type=int, help="shortest arm worth a cut, bp (default 3 windows)")
p.add_argument("--noInside", action="store_true", help="propose no cut inside a unitig (ploidy other than 2): such an edge is unclear"); a = p.parse_args()
W = read_windows(a.win)
if a.cls == "-":   # class from the windows alone: median depth against --sharedLo
    cls = {}
    for c, ws in W.items():
        m = sorted(w[2] for w in ws)[len(ws) // 2]; cls[c] = [c, str(ws[-1][1]), f"{m:.1f}", "", "", "", "specific" if m < a.sharedLo else "shared"]
else: cls = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(a.cls) if l[0] != "#"}
ROWS = {}                                                 # chain -> AGP components (chain start, end, unitig, unitig start, end, strand)
for l in open(a.agp):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t")
        if s[4] not in "NU": ROWS.setdefault(s[0], []).append((int(s[1]) - 1, int(s[2]), s[5], int(s[6]) - 1, int(s[7]), s[8]))
OV, LEN = {}, {}                                          # (unitig, end 5|3) -> {neighbour: longest overlap}; unitig -> length
if a.gfa:
    for l in gzip.open(a.gfa, "rt") if a.gfa.endswith(".gz") else open(a.gfa):
        if l[0] == "S":
            s = l.rstrip("\n").split("\t"); ln = [x[5:] for x in s[3:] if x.startswith("LN:i:")]
            LEN[s[1]] = int(ln[0]) if ln else len(s[2]) if s[2] != "*" else 0; continue
        if l[0] != "L": continue
        s = l.rstrip("\n").split("\t")
        if not s[5][:-1].isdigit() or s[5][-1] != "M" or s[5] == "0M": continue
        for u, end, v in ((s[1], "3" if s[2] == "+" else "5", s[3]), (s[3], "5" if s[4] == "+" else "3", s[1])):
            d = OV.setdefault((u, end), {}); d[v] = max(d.get(v, 0), int(s[5][:-1]))
if a.liftAgp: P2, L2 = read_agp(a.liftAgp)
def to2(c, x):
    """0-based position x on chain c of the input AGP -> (chain, position) on --liftAgp's chains, or (None, None)"""
    for c0, c1, u, u0, u1, st in ROWS.get(c, ()):
        if c0 <= x < c1: return lift(P2, u, u0 + (x - c0) if st == "+" else u1 - 1 - (x - c0))
    return None, None
def frac2x(ws, f0, f1):
    fw = [w for w in ws if w[0] >= f0 and w[1] <= f1]
    return sum(a.sharedLo <= w[3] <= (a.sharedHi or w[3]) for w in fw) / len(fw) if fw else 0.0
def med(v):
    v = sorted(v); n = len(v)
    return (v[(n - 1) // 2] + v[n // 2]) / 2
def walk(rows, ws, L, s0, e0, minArm, armUnitig=True):
    """the right edge of run (s0, e0) on a chain given left to right (the left edge: called on the mirrored chain).
    -> (break or None, kind, [overlap arms (start, end)], bp of the core's last unitig that a break there gives back to it)"""
    win = ws[0][1] - ws[0][0]; ol = []
    if e0 >= L: return None, "end", ol, 0
    def reach(r):                       # (neighbours overlapping the row's right end, longest overlap, how much of the row it covers)
        x0, x1, u, u0, u1, st = r
        end, tail = ("3", LEN.get(u, u1) - u1) if st == "+" else ("5", u0)
        o = OV.get((u, end), {}); m = max(o.values()) if o else 0
        return len(o), m, max(0, m - tail), tail
    def inner(r):                       # (longest overlap at the row's left end, the unitig sequence trimmed off there)
        x0, x1, u, u0, u1, st = r
        end, tail = ("5", u0) if st == "+" else ("3", LEN.get(u, u1) - u1)
        o = OV.get((u, end), {}); return (max(o.values()) if o else 0), tail
    i = next((k for k, r in enumerate(rows) if r[0] <= e0 - 1 < r[1]), None)
    if i is None: return None, "unclear", ol, 0                                    # no unitig at the edge (not expected)
    x0, x1 = rows[i][:2]; n, m, cov, tail = reach(rows[i]); P = x1 - e0
    if P < minArm or (n >= 2 and cov >= P - win):
        if P and n >= 2 and cov >= P - win: ol.append((e0, x1))
        b = x1
    else:
        inrun = min(x1, e0) - max(x0, s0); outer = s0 <= x0 < e0 and inrun < 0.5 * (x1 - x0)   # starts in the run, lies mostly outside
        if armUnitig and outer and inrun < minArm: return x0, "unitig", ol, 0     # little of the run in it: the arm's unitig, break before it
        fw = [w for w in ws if w[0] >= e0 and w[1] <= x1]
        if x1 >= L and len(fw) > 1: fw = fw[:-1]                                   # a contig end's last window droops: leave it out
        mi, ti = inner(rows[i])                                                    # both pieces must be longer than the overlaps at their ends
        if not (m and P + tail <= m) and not (mi and e0 - x0 + ti <= mi) and fw and med([w[3] for w in fw]) >= 0.5 * med([w[2] for w in fw]):
            return e0, "inside", ol, 0                                             # a 1x arm, and no graph link is lost
        back = reach(rows[i - 1])[3] if i and s0 < x0 else 0                       # its overlap with the core's last unitig, trimmed off that one: all it has of the run?
        if back and inrun <= back + win: return x0, "unitig", ol, back             # then it is the arm's, and the core gets the overlap back at the break
        if outer: return x0, "unitig", ol, 0                                       # no clean cut inside: break before the unitig, mostly arm,
        if inrun >= 0.5 * (x1 - x0): b = x1                                        # or after it, mostly core (core_2x_frac judges the arm it brings)
        else: return None, "unclear", ol, 0                                        # one unitig holds the whole run: nothing to fall back on
    return (None, "end", ol, 0) if b >= L else (b, "unitig", ol, 0)
def mirror_rows(rows, L): return [(L - x1, L - x0, u, u0, u1, "-" if st == "+" else "+") for x0, x1, u, u0, u1, st in reversed(rows)]
def mirror_ws(ws, L): return [(L - b, L - a_, t, q) for a_, b, t, q in reversed(ws)]
out = []
for c, ws in W.items():
    if c.startswith(("chain8", "chain9")) or c not in cls: continue
    byCore = cls[c][6] == "shared" and float(cls[c][2]) < a.sharedLo               # shared by its core alone (chain_class.py)
    if cls[c][6] != "specific" and not byCore: continue
    L = int(cls[c][1]); rows = sorted(ROWS.get(c, ())); minArm = a.minArm or 3 * (ws[0][1] - ws[0][0])
    for s0, e0, u, t in core_runs(ws, a.sharedLo, a.minRun):
        for au in (True, False) if not a.noInside else (True,):   # the run between two unitigs that each lie mostly outside it: breaking before both frees nothing, so cut inside
            br, kr, olr, gr = walk(rows, ws, L, s0, e0, minArm, au)
            bl, kl, oll, gl = walk(mirror_rows(rows, L), mirror_ws(ws, L), L, L - e0, L - s0, minArm, au)
            bl = L - bl if bl is not None else None; ol = olr + [(L - y, L - x) for x, y in oll]
            f0, f1 = bl or 0, br or L                                               # the freed piece in the chain
            back = (gl, gr) if f0 < f1 else (0, 0)                                  # and what the breaks give back to it
            if min(f1 + back[1], e0) - max(f0 - back[0], s0) >= 0.5 * (e0 - s0): break   # it holds at least half the run
        f2 = frac2x([w for w in ws if not any(w[0] >= x and w[1] <= y for x, y in ol)], f0, f1)   # of the piece the breaks free
        arm = [w for w in ws if w[1] <= s0 or w[0] >= e0]
        tu = sum(w[3] for w in arm) / max(sum(w[2] for w in arm), 1e-9) if arm else float("nan")
        if a.noInside:
            if kl == "inside": bl, kl = None, "unclear"
            if kr == "inside": br, kr = None, "unclear"
        held = min((br or L) + back[1], e0) - max((bl or 0) - back[0], s0) >= 0.5 * (e0 - s0) and any(w[0] >= f0 and w[1] <= f1 for w in ws)   # the freed piece holds at least half the run, and a window of it is the chain's own
        row = (c, L, cls[c][6], cls[c][2], s0, e0, (e0 - s0) // 1000, u, t, tu, bl if bl else ".", br if br else ".", f"{kl}/{kr}", round(f2, 2), "no" if a.sharedHi and u > a.sharedHi else "check" if "unclear" in (kl, kr) or not held else "no" if f2 < a.minCore2x else "share" if bl is None and br is None else "yes")
        if not byCore or row[-1] == "yes": out.append(row)                       # a chain shared already needs a row only for a 1x arm that a break takes off
if a.liftAgp:
    lifted = []
    for r in out:
        r = list(r); c = r[0]
        cs, xs = to2(c, r[4]); ce, xe = to2(c, r[5] - 1)
        if cs is None or cs != ce: continue                  # the core was split or dropped by D03's breaks
        r[0], r[1] = cs, L2[cs]; r[4], r[5] = min(xs, xe), max(xs, xe) + 1
        bk = r[12].split("/")
        for i, k in ((10, 0), (11, 1)):
            if r[i] == ".": continue
            b = int(r[i])                                    # boundary between bases b-1 and b (0-based): lift both sides
            cl, xl = to2(c, b - 1); cr, xr = to2(c, b)
            if cl != cs or cr != cs: r[i] = "."; bk[k] = "end"; continue  # already a chain end after D03
            r[i] = min(xl, xr) + 1                           # 1-based last base of the left part, either strand
        if xs > xe:                                          # the chain lies reversed in the lifted AGP: swap sides
            r[10], r[11] = r[11], r[10]; bk.reverse()
        r[12] = "/".join(bk)
        if r[10] == "." and r[11] == "." and r[14] == "yes": r[14] = "no"      # D03 already freed the core (or nothing is left to break)
        lifted.append(tuple(r))
    out = lifted
out.sort(key=lambda r: -r[6])
with open(a.out, "w") as o:
    o.write("#chain\tlength\tclass\tmedian_depth\trun_start\trun_end\trun_kb\trun_unique\trun_total\tarms_unique_frac\tbreak_left\tbreak_right\tbreak_kind\tcore_2x_frac\tbreakable\n")
    for r in out: o.write("\t".join(f"{x:.2f}" if isinstance(x, float) and i in (9, 13) else f"{x:.0f}" if isinstance(x, float) else str(x) for i, x in enumerate(r)) + "\n")
print(f"hub cores: {len(out)} runs in {len({r[0] for r in out})} chains, {sum(r[5] - r[4] for r in out) / 1e6:.2f} Mb; breakable {sum(r[-1] == 'yes' for r in out)}")
