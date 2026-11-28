#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Apply a hand-edit table to a chain order and groups file. Actions: unplace (out of the order), append or prepend (added to a
group's end and assigned to it), and order: the group's whole order, as oriented chains in the `where` column (chain0015+,chain0024-,...,
chain column `.`), the same chains the order already places; this is how a stage 3 proposal (12_shared/order_proposals.edits.tsv) is
accepted at D09. Every row must carry a reason. Ranks are renumbered; added rows have no Hi-C statistics, and reordered rows keep their
lengths and links but not their LLRs (0), with end_link `edit`.
An unplaced chain is also written as unassigned in groups_out, so the stages that read it (arms, tails) treat it as free, not as a group
member missing from the order. With junctions_out, every adjacency an `order` row creates is written there (group, left end, right end,
reason): the build marks those gaps as set by homolog evidence, not by Hi-C. Blank lines are skipped. `order` rows apply before the others.
Usage: apply_order_edits.py edits.tsv order.tsv groups.tsv order_out.tsv groups_out.tsv [junctions_out.tsv]'''
import sys, collections
ed, od, gr, oo, go = sys.argv[1:6]; jo = sys.argv[6] if len(sys.argv) > 6 else None
drop = set(); add = collections.defaultdict(list); to = {}; L = {}; reorder = {}
hdr = None; G = []
for l in open(gr):
    if not l.strip(): continue
    if l[0] == "#": hdr = l; continue
    s = l.rstrip("\n").split("\t"); L[s[0]] = s[1]; G.append(s)
for l in open(ed):
    if l[0] == "#" or not l.strip(): continue
    s = l.rstrip("\n").split("\t")
    if not s[5].strip(): raise SystemExit(f"no reason for {s[0] if s[0] != '.' else s[2]}")
    if s[1] == "order":
        if s[2] in reorder: raise SystemExit(f"two order rows for {s[2]}")
        reorder[s[2]] = ([(x[:-1], x[-1]) for x in s[3].split(",") if x], s[5]); continue
    if s[0] not in L: raise SystemExit(f"unknown chain {s[0]}")
    if s[1] == "unplace": drop.add(s[0])
    elif s[1] in ("append", "prepend"): add[s[2]].append((s[1], s[0], s[4])); to[s[0]] = s[2]
    else: raise SystemExit(f"unknown action {s[1]}")
R = collections.defaultdict(list); head = ""; rest = collections.defaultdict(list)
for l in open(od):
    if not l.strip(): continue
    if l[0] == "#": head = l; continue
    s = l.rstrip("\n").split("\t")
    if s[1] == ".": rest[s[0]].append(s)
    else: R[s[0]].append(s)
fl = {"+": "-", "-": "+"}
created = []
for g, (want, why) in reorder.items():
    have = {s[2]: s for s in R.get(g, [])}
    if sorted(c for c, _ in want) != sorted(have) or any(o not in fl for _, o in want):
        raise SystemExit(f"order row for {g}: must name each of its {len(have)} placed chains once, with + or -")
    old_adj = {frozenset(((a[2], a[3]), (b[2], fl[b[3]]))) for a, b in zip(R[g], R[g][1:])}
    rows_ = []
    for c, o in want:
        s = list(have[c]); s[3] = o
        s[6] = s[7] = "0"; s[8] = "edit"
        rows_.append(s)
    for (c1, o1), (c2, o2) in zip(want, want[1:]):
        if frozenset(((c1, o1), (c2, fl[o2]))) not in old_adj: created.append((g, c1 + o1, c2 + fl[o2], why))
    R[g] = rows_
for g in list(R):
    R[g] = [s for s in R[g] if s[2] not in drop] + [s for s in rest.pop(g, []) if s[2] not in drop]
for g, v in rest.items(): R[g] = [s for s in v if s[2] not in drop]
for g, v in add.items():
    for act, c, o in v:
        row = [g, "0", c, o, L[c], "0", "0", "0", "edit"]
        if act == "append":
            k = next((i for i, s in enumerate(R[g]) if s[8] == "unplaced_in_group"), len(R[g])); R[g].insert(k, row)
        else: R[g].insert(0, row)
with open(oo, "w") as o:
    o.write(head)
    for g in sorted(R):
        i = 0
        for s in R[g]:
            if s[8] != "unplaced_in_group": i += 1; s[1] = str(i)   # rows the order search left unplaced keep rank '.'
            o.write("\t".join(s) + "\n")
with open(go, "w") as o:
    if hdr: o.write(hdr)
    for s in G:
        if s[0] in to: s[2] = to[s[0]]
        elif s[0] in drop: s[2] = "unassigned"
        o.write("\t".join(s) + "\n")
if jo:
    with open(jo, "w") as o:
        o.write("#group\tleft_end\tright_end\treason\n")
        for r in created: o.write("\t".join(r) + "\n")
print(len(drop), "unplaced,", len(to), "added,", len(reorder), "groups reordered")
