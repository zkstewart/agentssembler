#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Chains whose alleles change chromosome set part of the way along: a translocation inside the chain, or two chains joined.
Grouping gives a chain one set. A chain that runs across a breakpoint has its alleles in two: those of one stretch in the set it was
given, those of the rest in another. Grouping cannot cut it, and its minor stretch misleads the chains that are alleles of that stretch
(they look as if their alleles were on another chromosome). So such chains are listed here, with where the alleles change, for D04
(is it two chains joined?) and D12 (is it a translocation? reads or graph links across the place decide).

For each chain the aligned allele blocks (10_groups/alleles.blocks.tsv) are taken in order along it, each with the set its partner
chain is grouped in. The chain is listed if one cut divides them so that --pure of the block bp agree with it: the blocks before the
cut in one set, those after it in another, --minSide bp or more on each side. A chain with alleles in two sets all along it (a
duplication, a repeat) is not listed.

Usage: crossing_chains.py WORK PREFIX [--minSide 500000] [--pure 0.9]
       PREFIX: a grouping, as hic_group.py or group_joint.py write it (PREFIX.tsv, PREFIX.chroms.tsv), e.g. WORK/10_groups/groups
Output (tab-separated): chain, length, its set, cut (bp along the chain), set and block bp before, set and block bp after, largest partner chains each side
'''
import argparse, collections, os
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("work"); p.add_argument("prefix"); p.add_argument("--minSide", type=int, default=500000); p.add_argument("--pure", type=float, default=0.9)
a = p.parse_args(); w = a.work
rows = lambda f: [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"] if os.path.exists(f) else []
L = {r[0]: int(r[1]) for r in rows(f"{w}/12_broken/chains.fasta.fai")}; ch = dict(l.split()[:2] for l in open(a.prefix + ".chroms.tsv")); S = {r[0]: ch[r[2]] for r in rows(a.prefix + ".tsv") if r[2] in ch}
B = collections.defaultdict(list)                                                    # chain -> [(start, end, partner chain)]
for r in rows(f"{w}/10_groups/alleles.blocks.tsv"):
    if len(r) < 6 or r[0] == r[3]: continue
    B[r[0]].append((int(r[1]), int(r[2]), r[3])); B[r[3]].append((int(r[4]), int(r[5]), r[0]))
print("#chain\tlength\tset\tcut\tset_before\tblock_bp_before\tset_after\tblock_bp_after\tpartners_before\tpartners_after")
for c in sorted(B, key=lambda c: (-L.get(c, 0), c)):
    v = sorted((s, e, S[b], b) for s, e, b in B[c] if b in S)
    if len(v) < 2: continue
    tot = collections.Counter(); best = None
    for s, e, k, b in v: tot[k] += e - s
    if len(tot) < 2: continue
    left = collections.Counter(); right = collections.Counter(tot); allbp = sum(tot.values())
    for i, (s, e, k, b) in enumerate(v[:-1]):
        left[k] += e - s; right[k] -= e - s
        x, nx = left.most_common(1)[0]; y, ny = max(((k2, n2) for k2, n2 in right.items() if k2 != x), key=lambda t: t[1], default=(None, 0))
        if y is not None and nx >= a.minSide and ny >= a.minSide and (best is None or nx + ny > best[0]): best = (nx + ny, i, x, nx, y, ny)
    if best is None or best[0] < a.pure * allbp: continue
    _, i, x, nx, y, ny = best; cut = (v[i][1] + v[i + 1][0]) // 2
    top = lambda part, k: ", ".join(b for b, _ in collections.Counter({b: sum(e - s for s, e, k2, b2 in part if b2 == b and k2 == k) for _, _, k2, b in part if k2 == k}).most_common(2))
    print(f"{c}\t{L.get(c, 0)}\t{S.get(c, 'unassigned')}\t{cut}\t{x}\t{nx}\t{y}\t{ny}\t{top(v[:i + 1], x)}\t{top(v[i + 1:], y)}")
