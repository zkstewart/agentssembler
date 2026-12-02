#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Hi-C contact density from every placed chain to each group and to unassigned chains; flags chains that prefer another group.

Densities are pairs per Mb of the target group. A chain's own group is measured against the rest of that group, without the chain:
contacts inside a chain are not counted, so a group that is one chain has nothing to compare (relation "alone", own_density "-").
A chain is flagged (homolog, OTHER_CHROM) only when a group beats its own and stands above the others' background: at least
--ratio x the median density to the other groups, the best one left out (others_median). With chromosome-scale chains every group gets an even
background, and the smallest group wins on noise alone: on 14Q046 that flagged 16 chains of 408 Mb toward the 0.9 Mb shared
group, and, with shared left out, toward the smallest real group. Group sizes count only chains that occur in the pairs file.
Chains in no chromosome group (unassigned, and the shared chains of a collapsed sample) are never targets: their pairs are
counted in to_unassigned and to_shared.
Relations: own (own group densest), alone (no rest of group, nothing above background), own_low (another group is denser,
but none stands above background), homolog, OTHER_CHROM.
Usage: group_profile.py groups.tsv pairs.tsv.gz chromosomes.tsv out.tsv [--ratio 1.5] [--minRest 1000000]'''
import argparse, gzip, collections, statistics
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("groups", "pairs", "chroms", "out"): p.add_argument(x)
p.add_argument("--ratio", type=float, default=1.5); p.add_argument("--minRest", type=int, default=1000000); a = p.parse_args()
g = {}; L = {}
for l in open(a.groups):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t"); g[s[0]] = s[2]; L[s[0]] = int(s[1])
c2 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(a.chroms) if l[0] != "#"}
C = collections.defaultdict(collections.Counter); seen = set()
for l in gzip.open(a.pairs, "rt"):
    s = l.split("\t"); x, y = s[0], s[2]
    seen.add(x); seen.add(y)
    if x == y: continue
    C[x][g.get(y, "?")] += 1; C[y][g.get(x, "?")] += 1
# group size from the chains the pairs could reach: copies made after mapping (shared copies, split arms) have no pairs of their own
# and would dilute their group (17Q015: chain0002c, 15.5 Mb with no pairs, halved g02)
sz = collections.Counter()
for c, x in g.items():
    if c in seen: sz[x] += L[c]
NOT_GROUP = ("unassigned", "shared", "?")
rows = []
for c, cnt in C.items():
    x = g.get(c, "?")
    if x in NOT_GROUP: continue
    other = sorted(((k, v / (sz[k] / 1e6)) for k, v in cnt.items() if k not in NOT_GROUP and k != x and sz[k]), key=lambda t: -t[1])
    rest = sz[x] - L[c]
    own = cnt[x] / (rest / 1e6) if rest >= a.minRest else None
    if not other and own is None: continue
    bg = statistics.median(d for _, d in other[1:]) if len(other) > 1 else 0.0   # background without the best group, which is the one tested
    alt, ad = other[0] if other else ("-", 0.0)
    best, bd = (x, own) if own is not None and own >= ad else (alt, ad)
    nxt = (alt, ad) if best == x else next(((k, d) for k, d in other if k != best), ("-", 0.0))
    if best == x: rel = "own"
    elif ad < a.ratio * bg: rel = "alone" if own is None else "own_low"
    else: rel = "homolog" if c2.get(alt) == c2.get(x) else "OTHER_CHROM"
    rows.append((c, L[c], x, sum(cnt.values()), "-" if own is None else own, best, bd, nxt[0], nxt[1], bg, rel, cnt["unassigned"], cnt["shared"]))
fmt = lambda r: "\t".join(f"{v:.1f}" if isinstance(v, float) else str(v) for v in r)
with open(a.out, "w") as o:
    o.write("#chain\tlength\tgroup\tpairs\town_density\tbest_group\tbest_density\tnext_group\tnext_density\tothers_median\trelation\tto_unassigned\tto_shared\n")
    for r in sorted(rows, key=lambda r: -r[1]): o.write(fmt(r) + "\n")
c = collections.Counter(); b = collections.Counter()
for r in rows: c[r[10]] += 1; b[r[10]] += r[1]
print({k: (c[k], round(b[k] / 1e6, 1)) for k in c})
print("homolog or OTHER_CHROM, >=50 kb:")
for r in sorted(rows, key=lambda r: -r[1]):
    if r[10] in ("homolog", "OTHER_CHROM") and r[1] >= 50000 and ".g" not in r[0]: print(fmt(r))
print("own but next within 1.5x, >=300 kb, base chains:")
for r in sorted(rows, key=lambda r: -r[1]):
    if r[10] == "own" and r[1] >= 300000 and isinstance(r[4], float) and r[8] * 1.5 > r[4] and ".g" not in r[0]: print(fmt(r))
