#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''What the order edits did to each group they changed, against the search's order (D09). Order rows are long and written by hand, and
an orientation is easy to get wrong: in a 2026-12 build (RECORD: "rebuilt with 0.3.10") one character (chain0520- for chain0520+ in a 56-chain row) lost a 30.4 kb graph
overlap and built the chain reversed between two Hi-C gaps.

A group written in the other direction, chains and orientations reversed, is the same scaffold and not listed.
Per changed group, prefix.tsv gives the links (order_links.tsv: graph, read, bridge and hand links) honoured before and after, each link
lost (between chains still in the order; lost_to_unplaced: to a chain the edits took out) and gained, and each new adjacency whose two chains have a link between them that the order does not honour (`wrong_ends`: the
chains are neighbours, but a link joins other ends of them, so one is probably turned the wrong way). Where the edit keeps the same chains,
prefix.orders.tsv holds both orders for --scoreOrders, so the stage 09 report can give the change in the search objective and in Hi-C alone. Score them with
the method that made the order: order_count.py on the whole groups.tsv, as it learns contact against distance from the chains it is given, and the
edited groups alone have given a change the wrong sign; hic_order.py on prefix.groups.tsv (those groups only), as --decayIn brings its model. Where the edits only unplaced chains besides reordering
(same_chains raw_less_unplaced), the search's order is scored without them, so the score measures the reordering alone.
With order_rdna_joins.tsv (order_count.py --rdnaJoins) the two ends of a ribosomal DNA array it names get gap:N between them in the orders, the bp
missing there, or an edit that joins them would be charged for the pairs that sequence lacks.
Usage: order_edit_check.py order.raw.tsv order.tsv order_links.tsv groups.tsv prefix [order_rdna_joins.tsv]'''
import sys, collections
raw, fin, links, groups, pre = sys.argv[1:6]
ACROSS = {frozenset(s[1:3]): s[3] for s in (l.rstrip("\n").split("\t") for l in open(sys.argv[6])) if s[0][0] != "#"} if len(sys.argv) > 6 else {}
fl = {"+": "-", "-": "+"}
def orders(p):
    O = collections.defaultdict(list)
    for l in open(p):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t")
        if s[1] != ".": O[s[0]].append((s[2], s[3]))
    return O
R, F = orders(raw), orders(fin)
LK = {}; BY = collections.defaultdict(set)
for l in open(links):
    if l[0] == "#" or not l.strip(): continue
    s = l.split(); e1, e2 = (s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1])
    LK[frozenset((e1, e2))] = f"{s[0]}/{s[1]}"; BY[frozenset((e1[0], e2[0]))].add(f"{s[0]}/{s[1]}")
def adj(order):
    return [((i, oi), (j, oj)) for (i, oi), (j, oj) in zip(order, order[1:])]
def honoured(order):
    return {LK[k] for k in (frozenset(((i, oi), (j, fl[oj]))) for (i, oi), (j, oj) in adj(order)) if k in LK}
fmt = lambda v: ",".join(sorted(v)) or "."
canon = lambda o: min(tuple(o), tuple((c, fl[x]) for c, x in reversed(o)))   # an order and its reverse are one scaffold
ch = [g for g in sorted(set(R) | set(F)) if canon(R.get(g, [])) != canon(F.get(g, []))]
def row(v):
    gap = [ACROSS.get(frozenset((i + oi, j + fl[oj]))) for (i, oi), (j, oj) in adj(v)] + [None]
    return ",".join(c + x + (f",gap:{n}" if n else "") for (c, x), n in zip(v, gap))
keep = set()
with open(pre + ".tsv", "w") as o, open(pre + ".orders.tsv", "w") as so:
    o.write("#group\tchains_raw\tchains_edited\tsame_chains\tlinks_raw\tlinks_edited\tlost\tgained\twrong_ends\tlost_to_unplaced\n")
    for g in ch:
        a, b = R.get(g, []), F.get(g, []); ha, hb = honoured(a), honoured(b)
        old = {frozenset((x[0], y[0])) for x, y in adj(a)}
        wrong = []
        for (i, oi), (j, oj) in adj(b):
            k = frozenset(((i, oi), (j, fl[oj])))
            if k in LK or not BY.get(frozenset((i, j))): continue
            wrong.append(f"{i}{oi}|{j}{oj} (link {','.join(sorted(BY[frozenset((i, j))]))}{', also in the search' if frozenset((i, j)) in old else ''})")
        same = sorted(c for c, _ in a) == sorted(c for c, _ in b); inb = {c for c, _ in b}; a2 = [x for x in a if x[0] in inb]
        less = not same and sorted(c for c, _ in a2) == sorted(inb)   # only unplaced: score the search's order without those chains
        gone = {c for c, _ in a} - inb; lost = ha - hb
        lu = {x for x in lost if {e[:-1] for e in x.split("/")} & gone}   # a link to a chain the edits took out of the order
        o.write(f"{g}\t{len(a)}\t{len(b)}\t{'yes' if same else 'raw_less_unplaced' if less else 'no'}\t{len(ha)}\t{len(hb)}\t{fmt(lost - lu)}\t{fmt(hb - ha)}\t{';'.join(wrong) or '.'}\t{fmt(lu)}\n")
        if same or less:
            keep.add(g)
            for name, v in (("raw", a2), ("edited", b)): so.write(f"{name}\t{g}\t{row(v)}\n")
with open(pre + ".groups.tsv", "w") as o:
    for l in open(groups):
        if l[0] == "#" or (l.strip() and l.rstrip("\n").split("\t")[2] in keep): o.write(l)
print(f"{len(ch)} groups ordered differently in {fin} than in {raw}, {len(keep)} of them with the same chains", file=sys.stderr)   # stage 09 also compares the cross-check with this
