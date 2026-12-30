#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Chains held twice in one group: a placed chain covered >= --minCover, or >= half and --minBp, by interior allele blocks (alleles.blocks.tsv, not dovetails)
at de <= --maxDe with one other chain of the same group, shared copies included. That is one haplotype's sequence twice, which no phase
or Hi-C argument can make right. Lists only; the fix (unassign the shorter copy, or move it to the homolog) is D06/D09/D14's.

Stage 07 runs it on 10_groups/groups.tsv, where a shared chain's groups come from --shared (groups.shared.tsv); stage 08 on
12_shared/groups.tsv after the group edits, where shared copies are named chain.gNN. On the first-pass 12_shared groups of a 2026-12 build (RECORD) it
listed chain0507, chain0552, chain0563 and chain0566, the four duplicates found by hand at D09, and nothing else. It misses a partial
near-copy (chain0474, de 0.009): the threshold stays at 0.002, since counting divergent or dovetail blocks flags allele pairs and the
connectors at chain junctions.
Give alleles.clipped.tsv as a second blocks file: it holds the alignments that end in a trimmed overlap, which alleles.blocks.tsv leaves out. Without it
a chain that lies whole in another goes unlisted when the graph trimmed either of them there.
Usage: group_copies.py groups.tsv alleles.blocks.tsv [alleles.clipped.tsv] [--shared groups.shared.tsv] [--rescued groups.rescued.tsv] > copies.tsv'''
import argparse, collections
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("groups"); p.add_argument("blocks", nargs="+"); p.add_argument("--shared"); p.add_argument("--rescued")
p.add_argument("--maxDe", type=float, default=0.002); p.add_argument("--minCover", type=float, default=0.8); p.add_argument("--minBp", type=int, default=300000)
a = p.parse_args()
G = collections.defaultdict(set); L = {}
for l in open(a.groups):
    if l[0] == "#" or not l.strip(): continue
    s = l.rstrip("\n").split("\t"); b = s[0].split(".")[0]; L[b] = int(s[1])
    if s[2] not in ("unassigned", "shared"): G[b].add(s[2])
if a.shared:
    for l in open(a.shared):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t")
        if s[0] in L: G[s[0]] |= {g for g in s[4].split(",") if g and g != "."}
call = {}
if a.rescued:
    for l in open(a.rescued):
        if l[0] != "#" and l.strip(): s = l.split("\t"); call[s[0]] = s[4]
B = collections.defaultdict(lambda: collections.defaultdict(list))   # chain -> other -> [(start, end)]
for l in (l for f in a.blocks for l in open(f)):
    if l[0] == "#" or not l.strip(): continue
    s = l.split("\t"); x, y = s[0], s[3]
    if x == y or float(s[6]) > a.maxDe: continue
    B[x][y].append((int(s[1]), int(s[2]))); B[y][x].append((int(s[4]), int(s[5])))
def cover(iv):
    n = e = 0
    for x, y in sorted(iv):
        x = max(x, e)
        if y > x: n += y - x; e = y
    return n
print("#chain\tlength\trescue_call\tcopy_of\tcopy_length\tgroups\tcover")
out = []
for c, by in B.items():
    if c not in L or not G[c]: continue
    for o, iv in by.items():
        both = G[c] & G.get(o, set())
        if not both or (L[c], c) > (L.get(o, 0), o): continue   # the shorter copy is listed (by name on a tie)
        n = cover(iv); f = n / L[c]
        if f >= a.minCover or (f >= 0.5 and n >= a.minBp): out.append((c, L[c], call.get(c, "-"), o, L[o], ",".join(sorted(both)), f"{f:.2f}"))
for r in sorted(out, key=lambda r: (-r[1], r[0])): print(*r, sep="\t")
