#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''How many copies of a chain's sequence the sample has, by corrected reads (group_joint.py --copyDepth).

Reads of identical sequence fall on any of the chains that hold it, so one chain's depth cannot say whether two chains are two copies or one copy assembled twice. For
each 10 kb of the chain its own depth is added to that of every other place with the same sequence: aligned blocks at --de or less, and the ends of
neighbours that overlap it in the graph (which the allele tables leave out). Only the part that the chains in question share counts. Its median, in haplotype
depths, is near 1 for one copy and near 2 for two. Satellites are no use here: corrected reads undercount them (D14).

chains.txt: chain, and the chains it shares sequence with, comma-separated.
Usage: identical_copies.py chains.txt chains.fai depth.windows.tsv end_links.tsv HAP_DEPTH alleles.blocks.tsv [alleles.clipped.tsv]     (chain, copies)'''
import collections, statistics, sys
DE = 0.002; W = 10000


def rows(p):
    with open(p) as f:
        for l in f:
            if l.strip() and l[0] != "#": yield l.rstrip("\n").split("\t")


def copies(want, length, windows, links, hap, blocks, de=DE):
    """{chain: copies} for want = {chain: the chains it shares sequence with}, where three windows or more lie in what they share"""
    at = collections.defaultdict(list); need = set(want)
    def add(c, s1, e1, d, s2, e2, turned):
        if c in want: at[c].append((s1, e1, d, s2, e2, turned)); need.add(d)
    for f in blocks:
        for r in rows(f):
            if float(r[6]) > de: continue
            a, b = (r[0], int(r[1]), int(r[2])), (r[3], int(r[4]), int(r[5])); t = r[7] == "-"; add(*a, *b, t); add(*b, *a, t)
    for r in rows(links):
        n = int(r[4])
        for x, y in ((r[0], r[1]), (r[1], r[0])):
            if n > 0 and x[:-1] in length and y[:-1] in length:
                p, q = ((length[e[:-1]] - n, length[e[:-1]]) if e[-1] == "+" else (0, n) for e in (x, y)); add(x[:-1], *p, y[:-1], *q, x[-1] == y[-1])
    D = collections.defaultdict(dict)
    for r in rows(windows):
        if r[0] in need: D[r[0]][int(r[1]) // W] = float(r[3])
    out = {}
    for c in want:
        T = []
        for k, own in D[c].items():
            x = k * W + W // 2; seen = []; shared = False
            if x >= length[c]: continue
            for s1, e1, d, s2, e2, turned in at[c]:
                if not s1 <= x < e1: continue
                shared |= d in want[c]
                f = (x - s1) / (e1 - s1); y = e2 - f * (e2 - s2) if turned else s2 + f * (e2 - s2)
                if any(d == d2 and abs(y - y2) < 2 * W for d2, y2 in seen): continue            # one place in two tables, or in two blocks
                seen.append((d, y)); own += D[d].get(int(y) // W, 0.0)
            if shared: T.append(own / hap)
        if len(T) >= 3: out[c] = statistics.median(T)
    return out


if __name__ == "__main__":
    ch, fai, win, lk, hap, *bl = sys.argv[1:]; L = {r[0]: int(r[1]) for r in rows(fai)}
    for c, v in sorted(copies({r[0]: set(r[1].split(",")) for r in rows(ch)}, L, win, lk, float(hap), bl).items()): print(f"{c}\t{v:.2f}")
