#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Is the overlap that each graph link gives there in the sequence? A join cuts the overlap off one of the two unitigs as a copy of the other's,
so a link between two different sequences deletes one of them. The overlap is taken from both ends and compared: equal letter by letter, or
by the 31-mers that occur once in each. They count where they are in place: on the same strand and within 5% of the overlap's length (indels). Those
tell two arrays of one satellite apart, which share their other 31-mers in any order.
Calls: exact; same (--minShare or more of them are in place, in each quarter of the overlap that has 500); failed (fewer); unjudged (not equal, but
under --minKmers such 31-mers: a short overlap, or an array of one short unit; the link stays); none (the graph gives no overlap).
In a uniform array only the errors make 31-mers that occur once, so a true overlap can have few in place. A link with too few is therefore aligned
(minimap2), and is same if 90% or more of the overlap aligns in one piece with --maxDe or fewer differences. A length that is wrong by more than 5% fails.
With --out, writes the GFA without the failed links, and only if there are any.

Usage: link_check.py unitigs.gfa unitigs.fasta out.tsv [--out checked.gfa] [--minimap2 minimap2]   (the FASTA with its .fai)
Output: unitig_a end_a unitig_b end_b overlap compared single_copy_kmers share call aligned differences; end + is the 3' end. share: in place, in the
worst quarter. aligned (share of the overlap) and differences (per base): "." for a link that was not aligned.
'''
import argparse, collections, subprocess, tempfile
import numpy as np
from chainlib import FLIP, gfa_overlap
from kmerlib import Fasta, kmers
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("gfa"); p.add_argument("fasta"); p.add_argument("table"); p.add_argument("--out")
p.add_argument("--minimap2", default="minimap2")
p.add_argument("--minShare", type=float, default=0.5, help="0.5 is about 2.2%% of bases different outside repeats: more than two haplotypes differ by, or a consensus errs")
p.add_argument("--minKmers", type=int, default=2000); p.add_argument("--maxDe", type=float, default=0.01, help="for the alignment of a link that has too few 31-mers in place")
a = p.parse_args()
F = Fasta(a.fasta); comp = bytes.maketrans(b"ACGT", b"TGCA")
def oriented(u, o, x, y):   # bases x to y of u, read in orientation o
    return F.get(u, x, y) if o == "+" else F.get(u, F.size[u] - y, F.size[u] - x).translate(comp)[::-1]
ends = lambda s: frozenset(((s[1], s[2]), (s[3], FLIP[s[4]])))
def once(s):
    k, f, ok = kmers(s); k, i, c = np.unique(k, return_index=True, return_counts=True); m = (c == 1) & ok[i]; return k[m], i[m], f[i[m]]
def align(A, B):
    '''(share of the overlap in its longest alignment on the same strand, differences per base), or (0, None); -w 50: a satellite has too many shared minimizers else (26 s for 92 kb)'''
    with tempfile.NamedTemporaryFile() as q, tempfile.NamedTemporaryFile() as t:
        q.write(b">q\n" + A + b"\n"); q.flush(); t.write(b">t\n" + B + b"\n"); t.flush()
        r = subprocess.run([a.minimap2, "-cx", "asm20", "-w", "50", "-f", "100000", "-t1", t.name, q.name], capture_output=True, text=True, check=True).stdout.splitlines()
    r = max((z for z in (l.split("\t") for l in r) if z[4] == "+"), key=lambda z: int(z[9]), default=None)
    return (min(int(r[3]) - int(r[2]), int(r[8]) - int(r[7])) / len(A), float(next(z for z in r if z[:3] == "de:")[5:])) if r else (0, None)
def check(u, uo, v, vo, n):
    '''the end of u against the start of v: (bases compared, single-copy 31-mers, share of them in place, call, share aligned, differences)'''
    x, y = max(0, n - F.size[u]), min(n, F.size[v])           # an overlap can be longer than a unitig
    if n == 0 or x >= y: return 0, 0, "NA", "none", ".", "."
    A, B = oriented(u, uo, F.size[u] - n + x, F.size[u] - n + y), oriented(v, vo, x, y); m = y - x
    if A == B: return m, "NA", 1, "exact", ".", "."
    (k, i, f), (l, j, g) = once(A), once(B); _, p, q = np.intersect1d(k, l, return_indices=True); ok = (f[p] == g[q]) & (np.abs(i[p] - j[q]) <= 100 + 0.05 * m); share = []
    for at, z in ((i, p[ok]), (j, q[ok])):
        h = np.zeros(len(at), bool); h[z] = True; w = at * 4 // m; share.append(min((h[w == c].mean() for c in range(4) if (w == c).sum() >= 500), default=h.mean() if len(h) else 0.0))
    c, s = min(len(k), len(l)), max(share)
    if c < a.minKmers or s >= a.minShare: return m, c, f"{s:.3f}", "unjudged" if c < a.minKmers else "same", ".", "."
    cover, de = align(A, B); return m, c, f"{s:.3f}", "same" if cover >= 0.9 and de <= a.maxDe else "failed", f"{cover:.3f}", "." if de is None else f"{de:.4f}"
call = {}
with open(a.table, "w") as o:
    o.write("#unitig_a\tend_a\tunitig_b\tend_b\toverlap\tcompared\tsingle_copy_kmers\tshare\tcall\taligned\tdifferences\n")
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
