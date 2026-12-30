#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Is the overlap that each graph link gives there in the sequence? A join cuts the overlap off one of the two unitigs as a copy of the other's,
so a link between two different sequences deletes one of them. The overlap is taken from both ends and compared: equal letter by letter, or
by the 31-mers that occur once in it. Those tell two arrays of one satellite apart, which share their other 31-mers in any order.
Calls: exact; same (--minShare or more of them are in the other end too, seen from either side); failed (fewer); unjudged (not equal, but
under --minKmers such 31-mers: a short overlap, or an array of one short unit; the link stays); none (the graph gives no overlap).
With --out, writes the GFA without the failed links, and only if there are any.

Usage: link_check.py unitigs.gfa unitigs.fasta out.tsv [--out checked.gfa]   (the FASTA with its .fai)
Output: unitig_a end_a unitig_b end_b overlap compared single_copy_kmers share call; end + is the 3' end.
'''
import argparse, collections
import numpy as np
from chainlib import FLIP, gfa_overlap
from kmerlib import Fasta, kmers
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("gfa"); p.add_argument("fasta"); p.add_argument("table"); p.add_argument("--out")
p.add_argument("--minShare", type=float, default=0.5, help="0.5 is about 2.2%% of bases different: more than two haplotypes differ by, or a consensus errs")
p.add_argument("--minKmers", type=int, default=2000)
a = p.parse_args()
F = Fasta(a.fasta); comp = bytes.maketrans(b"ACGT", b"TGCA")
def oriented(u, o, x, y):   # bases x to y of u, read in orientation o
    return F.get(u, x, y) if o == "+" else F.get(u, F.size[u] - y, F.size[u] - x).translate(comp)[::-1]
ends = lambda s: frozenset(((s[1], s[2]), (s[3], FLIP[s[4]])))
def check(u, uo, v, vo, n):
    '''the end of u against the start of v: (bases compared, single-copy 31-mers, share of them in the other, call)'''
    x, y = max(0, n - F.size[u]), min(n, F.size[v])           # an overlap can be longer than a unitig
    if n == 0 or x >= y: return 0, 0, "NA", "none"
    A, B = oriented(u, uo, F.size[u] - n + x, F.size[u] - n + y), oriented(v, vo, x, y)
    if A == B: return y - x, "NA", 1, "exact"
    K = [k[ok] for k, _, ok in (kmers(A), kmers(B))]; one = []; share = []
    for k, other in (K, K[::-1]):
        k, c = np.unique(k, return_counts=True); k = k[c == 1]; one.append(len(k)); share.append(np.isin(k, other).mean() if len(k) else 0)
    m, s = min(one), max(share)
    return y - x, m, f"{s:.3f}", "unjudged" if m < a.minKmers else "same" if s >= a.minShare else "failed"
call = {}
with open(a.table, "w") as o:
    o.write("#unitig_a\tend_a\tunitig_b\tend_b\toverlap\tcompared\tsingle_copy_kmers\tshare\tcall\n")
    for l in open(a.gfa):
        if l[0] != "L": continue
        s = l.rstrip("\n").split("\t"); k = ends(s)
        if k in call: continue                                # the graph gives each link from both sides, and an indel makes the two lengths differ
        n = gfa_overlap(s[5]); r = check(s[1], s[2], s[3], s[4], n); call[k] = r[3]
        o.write("\t".join(map(str, (s[1], s[2], s[3], FLIP[s[4]], n, *r))) + "\n")
C = collections.Counter(call.values())
print(f"graph links {len(call)}: " + ", ".join(f"{C[x]} {x}" for x in ("exact", "same", "unjudged", "none", "failed")))
if a.out and C["failed"]:
    with open(a.out, "w") as o: o.writelines(l for l in open(a.gfa) if l[0] != "L" or call[ends(l.rstrip("\n").split("\t"))] != "failed")
