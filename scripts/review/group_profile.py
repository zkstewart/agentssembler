#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Hi-C contact density from every placed chain to each group and to unassigned chains; flags chains that prefer another group.

Groups are compared by observed over expected (O/E): the expected pairs of a chain with a group follow from the pairs that each of the two has outside
its own group. Pairs per Mb alone make a group of small or satellite chains, which hold few unique pairs, look empty, and its large
chain misplaced; on a library where a haplotype stands out little over the rest (flat), most of all. The _density columns are pairs per Mb, for reading.
The contrast of the library is printed: the median O/E of chains to their own group over that to the others. A chain's own group is measured against the rest of that group, without the chain:
contacts inside a chain are not counted, so a group that is one chain has nothing to compare (relation "alone", own_density "-").
A chain is flagged (homolog, OTHER_CHROM) only when a group beats its own and stands above the others' background: at least
--ratio x the median O/E to the other groups, the best one left out (others_oe). With chromosome-scale chains every group gets an even
background, and the smallest group wins on noise alone: on 14Q046 that flagged 16 chains of 408 Mb toward the 0.9 Mb shared
group, and, with shared left out, toward the smallest real group. Group sizes count only chains that occur in the pairs file.
Chains in no chromosome group (unassigned, and the shared chains of a collapsed sample) are never targets: their pairs are
counted in to_unassigned and to_shared.
With --alleles, a flag must also stand without the pairs between a chain and its own alleles: reads of two near-identical copies map to either, so a
chain in its right place meets the homolog too often. A row that does not stand is "allele", unless the chain has more alleles in its own group than in the
other. allele_own and allele_best: bp of the chain with an allele in its own group and in the best one. An allele in its own group speaks for a move; one in the homolog's
group does not, since every chain in its right place has it there.
Relations: own (own group highest), alone (no rest of group, nothing above background), own_low (another group is higher,
but none stands above background), allele, homolog, OTHER_CHROM.
Usage: group_profile.py groups.tsv pairs.tsv.gz chromosomes.tsv out.tsv [--alleles alleles.pairs.tsv] [--ratio 1.5] [--minRest 1000000]'''
import argparse, gzip, collections, statistics
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("groups", "pairs", "chroms", "out"): p.add_argument(x)
p.add_argument("--alleles"); p.add_argument("--ratio", type=float, default=1.5); p.add_argument("--minRest", type=int, default=1000000); a = p.parse_args()
g = {}; L = {}
for l in open(a.groups):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t"); g[s[0]] = s[2]; L[s[0]] = int(s[1])
c2 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(a.chroms) if l[0] != "#"}
C = collections.defaultdict(collections.Counter); seen = set(); AL = collections.defaultdict(dict); PA = collections.Counter()   # chain -> its alleles; pairs with each
for l in open(a.alleles) if a.alleles else ():
    if l[0] != "#": s = l.split("\t"); AL[s[0]][s[1]] = int(s[2]); AL[s[1]][s[0]] = int(s[3])
for l in gzip.open(a.pairs, "rt"):
    s = l.split("\t"); x, y = s[0], s[2]
    seen.add(x); seen.add(y)
    if x == y: continue
    C[x][g.get(y, "?")] += 1; C[y][g.get(x, "?")] += 1
    if y in AL[x]: PA[x, y] += 1; PA[y, x] += 1
# group size from the chains the pairs could reach: copies made after mapping (shared copies, split arms) have no pairs of their own
# and would dilute their group (17Q015: chain0002c, 15.5 Mb with no pairs, halved g02)
sz = collections.Counter()
for c, x in g.items():
    if c in seen: sz[x] += L[c]
NOT_GROUP = ("unassigned", "shared", "?"); T = {c: sum(n for k, n in v.items() if k in NOT_GROUP or k != g.get(c, "?")) for c, v in C.items()}; TG = collections.Counter()   # pairs outside its own group: by chain, by group
for c, n in T.items(): TG[g.get(c, "?")] += n
ALL = sum(T.values()); CONTRAST = 2
here = lambda c, k: sum(n for z, n in AL[c].items() if g.get(z) == k)      # bp of c with an allele in group k
def stands(c, k):
    '''does chain c still prefer group k when the pairs with its alleles, and the alleles, are left out? A group with under --minRest left is not compared'''
    x = g[c]; n = collections.Counter(C[c]); t = collections.Counter(TG); size = collections.Counter(sz); t[x] -= T[c]; size[x] -= L[c]
    for z in AL[c]:
        if z in seen: q = g.get(z, "?"); n[q] -= PA[c, z]; t[q] -= T.get(z, 0); size[q] -= L.get(z, 0)
    d = {q: n[q] * ALL / (T[c] * t[q]) for q in t if q not in NOT_GROUP and t[q] > 0 and size[q] >= a.minRest}; own = d.pop(x, 0.0); o = sorted(d.values(), reverse=True)
    return k in d and d[k] == o[0] and o[0] > own and (len(o) < 2 or o[0] >= a.ratio * statistics.median(o[1:]))
rows = []
for c, cnt in C.items():
    x = g.get(c, "?")
    if x in NOT_GROUP: continue
    oe = lambda n, t: n * ALL / (T[c] * t) if T[c] and t else 0.0
    other = sorted(((k, oe(v, TG[k]), v / (sz[k] / 1e6)) for k, v in cnt.items() if k not in NOT_GROUP and k != x and sz[k]), key=lambda t: -t[1])
    rest = sz[x] - L[c]; own = (x, oe(cnt[x], TG[x] - T[c]), cnt[x] / (rest / 1e6)) if rest >= a.minRest else None
    if not other and own is None: continue
    bg = statistics.median(d for _, d, _ in other[1:]) if len(other) > 1 else 0.0   # background without the best group, which is the one tested
    alt = other[0] if other else ("-", 0.0, 0.0); none = ("-", 0.0, 0.0)
    best = own if own is not None and own[1] >= alt[1] else alt
    nxt = alt if best is own else next((t for t in other if t is not best), none)
    if best is own: rel = "own"
    elif alt[1] < a.ratio * bg: rel = "alone" if own is None else "own_low"
    elif AL[c] and here(c, x) <= here(c, alt[0]) and not stands(c, alt[0]): rel = "allele"
    else: rel = "homolog" if c2.get(alt[0]) == c2.get(x) else "OTHER_CHROM"
    rows.append((c, L[c], x, sum(cnt.values()), "-" if own is None else own[2], best[0], best[2], nxt[0], nxt[2], bg, rel, cnt["unassigned"], cnt["shared"], "-" if own is None else own[1], best[1], nxt[1],
                 *(here(c, k) if a.alleles else "." for k in (x, best[0]))))
fmt = lambda r: "\t".join((f"{v:.2f}" if i == 9 or i > 12 else f"{v:.1f}") if isinstance(v, float) else str(v) for i, v in enumerate(r))
with open(a.out, "w") as o:
    o.write("#chain\tlength\tgroup\tpairs\town_density\tbest_group\tbest_density\tnext_group\tnext_density\tothers_oe\trelation\tto_unassigned\tto_shared\town_oe\tbest_oe\tnext_oe\tallele_own\tallele_best\n")
    for r in sorted(rows, key=lambda r: -r[1]): o.write(fmt(r) + "\n")
ref = [(r[13], r[9]) for r in rows if isinstance(r[13], float) and r[9]]
if ref:
    con = statistics.median(o for o, _ in ref) / statistics.median(q for _, q in ref)
    print(f"contrast: a chain meets its own group {con:.2f} times as often as the others, by O/E (medians)" + (f". That is under {CONTRAST}: a flat library, where homolog and OTHER_CHROM need a second reason: an allele in the chain's own group, or graph links to chains of the group it prefers. An allele in that group is none: a chain in its right place has it there" if con < CONTRAST else ""))
c = collections.Counter(); b = collections.Counter()
for r in rows: c[r[10]] += 1; b[r[10]] += r[1]
print({k: (c[k], round(b[k] / 1e6, 1)) for k in c})
print("homolog or OTHER_CHROM, >=50 kb:")
for r in sorted(rows, key=lambda r: -r[1]):
    if r[10] in ("homolog", "OTHER_CHROM") and r[1] >= 50000 and ".g" not in r[0]: print(fmt(r))
print("own but next within 1.5x, >=300 kb, base chains:")
for r in sorted(rows, key=lambda r: -r[1]):
    if r[10] == "own" and r[1] >= 300000 and isinstance(r[13], float) and r[15] * 1.5 > r[13] and ".g" not in r[0]: print(fmt(r))
