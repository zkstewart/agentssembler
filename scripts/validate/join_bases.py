#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Joins without a gap where bases are missing or stand twice, from the sequence alone. Where two unitigs overlap, one is written to its end and the other from the base that
follows. The part cut off the second has to end as the first one does: if it runs further, the bases between are in neither (lost); if it stops short, they are in both (twice).
A shift is looked for as chainlib.overlap_cut does, within 1% of the overlap (300 bp at least), so an unclear place in a repeat is not listed.
One row per join that does not fit. what: lost or twice, with bp; differs: the two do not match at 98% there or anywhere near, so nothing is known.
The first line says how many joins were looked at; one with nothing cut off (the two sides of a unitig cut) or with a read-derived fill beside it has nothing to compare.
Usage: join_bases.py final.agp unitigs.fasta (with .fai) > join_bases.tsv'''
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import TIP, cut_reach, overlap_cut
from kmerlib import Fasta
if len(sys.argv) != 3: sys.exit(__doc__)
F = Fasta(sys.argv[2]); comp = bytes.maketrans(b"ACGTN", b"TGCAN"); R = collections.OrderedDict()
for l in open(sys.argv[1]):
    if l[0] != "#": s = l.rstrip("\n").split("\t"); R.setdefault(s[0], []).append(s)
def piece(r, turned):
    '''(unitig, reversed, first base kept, bases kept to), counted along the direction of reading'''
    n = F.size[r[5]]; a, b = int(r[6]) - 1, int(r[7]); rev = (r[8] == "-") != turned; return (r[5], rev, n - b, n - a) if rev else (r[5], rev, a, b)
def seq(p, x, y):
    n = F.size[p[0]]; x, y = max(0, x), min(n, y); s = F.get(p[0], n - y, n - x) if p[1] else F.get(p[0], x, y); return (s.translate(comp)[::-1] if p[1] else s).decode()
def shift(p, q):
    '''p is written up to its last base kept, q from its first: bp by which the part cut off q misses p's end (> 0 twice, < 0 lost), None if they differ'''
    n = q[2]; tip = seq(p, max(p[2], p[3] - TIP), p[3]); k = min(len(tip), n)
    if k < 100: return "nothing"
    e, bad = overlap_cut(tip, seq(q, 0, n + cut_reach(n)), n, fit=True); return e - n if bad is not None and bad <= k // 50 else None
rows = []; looked = 0
for sc, v in R.items():
    for x, y in zip(v, v[1:]):
        if x[4] in "NU" or y[4] in "NU" or x[5] not in F.size or y[5] not in F.size: continue
        p, q = piece(x, False), piece(y, False); d = shift(p, q)
        if d in ("nothing", None):                          # a scaffold may be written from its other end: then the left one is cut
            e = shift(piece(y, True), piece(x, True)); d = e if e != "nothing" else d
        if d == "nothing": continue
        looked += 1
        if d != 0: rows.append((sc, x[2], x[5] + x[8], y[5] + y[8], "differs" if d is None else "lost" if d < 0 else "twice", "." if d is None else abs(d)))
print(f"# {looked} joins looked at"); print("#scaffold\tpos\tleft\tright\twhat\tbp")
for r in rows: print(*r, sep="\t")
