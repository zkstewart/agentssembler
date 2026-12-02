#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 09 cross-check of the order search (D09). Collapsed builds run a second search beside the real one, with pairs between two shared
copies at half weight (hic_order.py --sharedPairWeight 0.5). Its orders are never used as they stand. Both orders of each group where they
differ are scored under the real objective (weight 1; review/order_edit_check.py, then hic_order.py --scoreOrders), and:
  better  the second order scores higher under the real objective: the real search stopped in a local optimum and missed it. A ready-made
          `order` row goes to prefix.edits.tsv, for D09 to accept or not, as with stage 3 proposals.
  worse   it scores lower: the order depends on shared-shared pairs, so the junctions where the two differ are weakly supported. Listed.
Agreement is not confirmation: a wrong order held by a graph link, as a rescued duplicate's, comes out of both searches.
On a 2026-12 build (RECORD) the second search differed in one group of 18, g17, scoring 11,195 higher: it put back inside the chromosome a
9-chain block the real search had left beyond an inward-facing telomere, the order found by hand at D09.
Usage: order_crosscheck.py check.tsv scores.tsv crosscheck_order.tsv prefix   (check.tsv and scores.tsv: order_edit_check.py and
       hic_order.py --scoreOrders run with the real search's order as raw and the cross-check's as edited)'''
import sys, collections
chk, sc, xo, pre = sys.argv[1:5]
S = collections.defaultdict(dict)
for l in open(sc):
    if l[0] == "#" or not l.strip(): continue
    r = l.rstrip("\n").split("\t"); S[r[1]][r[0]] = (float(r[3]), float(r[5]))
X = collections.defaultdict(list)
for l in open(xo):
    if l[0] == "#" or not l.strip(): continue
    r = l.rstrip("\n").split("\t")
    if r[1] != ".": X[r[0]].append(r[2] + r[3])
with open(pre + ".tsv", "w") as o, open(pre + ".edits.tsv", "w") as e:
    o.write("#group\tverdict\tobjective_change\thic_change\tlinks_real\tlinks_crosscheck\tlinks_lost\tlinks_gained\n")
    e.write("#chain\taction\tgroup\twhere\torientation\treason\n")
    for l in open(chk):
        if l[0] == "#" or not l.strip(): continue
        r = l.rstrip("\n").split("\t"); g = r[0]; d = S.get(g, {})
        if "raw" not in d or "edited" not in d: o.write(f"{g}\tnot_scored\t.\t.\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\n"); continue
        dob = d["edited"][0] - d["raw"][0]; dh = d["edited"][1] - d["raw"][1]
        v = "better" if dob > 1e-6 else "worse" if dob < -1e-6 else "tie"
        o.write(f"{g}\t{v}\t{dob:.1f}\t{dh:.1f}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\n")
        if v == "better":
            e.write(f".\torder\t{g}\t{','.join(X[g])}\t.\tD09: order cross-check (shared-shared pairs at half weight) found this order, which the real search's own objective prefers by {dob:,.0f} (Hi-C alone {dh:+,.0f}; links {r[4]} -> {r[5]})\n")
