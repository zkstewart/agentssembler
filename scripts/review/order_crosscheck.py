#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 09 cross-check of the order search (D09). Collapsed builds run a second search beside the real one, with pairs between two shared
copies at half weight (hic_order.py --sharedPairWeight 0.5). Its orders are never used as they stand. Both orders of each group where they
differ are scored under the real objective (weight 1; review/order_edit_check.py, then hic_order.py --scoreOrders), and:
  better  the second order scores higher under the real objective: the real search stopped in a local optimum and missed it. Since 0.3.18
          stage 09 gives the real search this order to climb from (--seedFrom), so this should be rare: stage 2 moves low-information chains after that, so the final orders can still score the other
          way round. When it happens, report it. A ready-made
          `order` row goes to prefix.edits.tsv, for D09 to accept or not, as with stage 3 proposals.
  disagrees  it scores lower under the real objective. That objective counts pairs between shared copies at full weight, and those pairs carry
          the other haplotype's Hi-C, so a disagreement made by them nearly always scores lower: the verdict says where the order rests on
          shared-shared pairs, not that the real order is right. The junctions of the real order that the second order breaks are listed
          (junctions_changed, left_end|right_end as in order_junctions.tsv). On the two collapsed builds where it was checked (RECORD,
          "The order cross-check's disagreements"), 3 of the 4 groups with this verdict held a junction later changed by hand, two found
          only at D12, and stage 3's homolog check had contradicted the same junction in all three. The
          report raises it as an alarm when stage 3's homolog check contradicts the same junction, or when Hi-C alone prefers the second order.
          Work directories from before 0.3.15 call this verdict `worse`.
Agreement is not confirmation: a wrong order held by a graph link, as a rescued duplicate's, comes out of both searches.
On a 2026-12 build (RECORD) the second search differed in one group of 18, g17, scoring 11,195 higher: it put back inside the chromosome a
9-chain block the real search had left beyond an inward-facing telomere, the order found by hand at D09.
Usage: order_crosscheck.py check.tsv scores.tsv crosscheck_order.tsv prefix [real_order.tsv]   (check.tsv and scores.tsv: order_edit_check.py and
       hic_order.py --scoreOrders run with the real search's order as raw and the cross-check's as edited)'''
import sys, collections
chk, sc, xo, pre = sys.argv[1:5]; ro = sys.argv[5] if len(sys.argv) > 5 else None
def orders(f):
    O = collections.defaultdict(list)
    for l in open(f):
        if l[0] == "#" or not l.strip(): continue
        r = l.rstrip("\n").split("\t")
        if r[1] != ".": O[r[0]].append((int(r[1]), r[2], r[3]))
    return {g: [(c, o) for _, c, o in sorted(v)] for g, v in O.items()}
flip = {"+": "-", "-": "+"}
def junctions(order):
    """Adjacent pairs as {left_end: right_end} in order_junctions.tsv's notation (the right chain's sign flipped). The key set is the
    same whichever way the group is read, so a whole group reversed changes nothing."""
    J = {}
    for (a, oa), (b, ob) in zip(order, order[1:]):
        J[frozenset((f"{a}{oa}", f"{b}{flip[ob]}"))] = f"{a}{oa}|{b}{flip[ob]}"
    return J
R = orders(ro) if ro else {}; XO = orders(xo)
S = collections.defaultdict(dict)
for l in open(sc):
    if l[0] == "#" or not l.strip(): continue
    r = l.rstrip("\n").split("\t"); S[r[1]][r[0]] = (float(r[3]), float(r[5]))
with open(pre + ".tsv", "w") as o, open(pre + ".edits.tsv", "w") as e:
    o.write("#group\tverdict\tobjective_change\thic_change\tlinks_real\tlinks_crosscheck\tlinks_lost\tlinks_gained\tjunctions_changed\n")
    e.write("#chain\taction\tgroup\twhere\torientation\treason\n")
    for l in open(chk):
        if l[0] == "#" or not l.strip(): continue
        r = l.rstrip("\n").split("\t"); g = r[0]; d = S.get(g, {})
        jr = junctions(R.get(g, [])); jx = junctions(XO.get(g, [])); jc = ",".join(jr[k] for k in jr if k not in jx) or "." if g in R else "."
        if "raw" not in d or "edited" not in d: o.write(f"{g}\tnot_scored\t.\t.\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t{jc}\n"); continue
        dob = d["edited"][0] - d["raw"][0]; dh = d["edited"][1] - d["raw"][1]
        v = "better" if dob > 1e-6 else "disagrees" if dob < -1e-6 else "tie"
        o.write(f"{g}\t{v}\t{dob:.1f}\t{dh:.1f}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t{jc}\n")
        if v == "better":
            e.write(f".\torder\t{g}\t{','.join(c + x for c, x in XO.get(g, []))}\t.\tD09: order cross-check (shared-shared pairs at half weight) found this order, which the real search's own objective prefers by {dob:,.0f} (Hi-C alone {dh:+,.0f}; links {r[4]} -> {r[5]})\n")
