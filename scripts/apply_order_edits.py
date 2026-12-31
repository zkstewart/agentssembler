#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Apply a hand-edit table to a chain order and groups file. Actions: unplace (out of the order), append or prepend (added to a
group's end and assigned to it), and order: the group's whole order, as oriented chains in the `where` column (chain0015+,chain0024-,...,
chain column `.`), the same chains the order already places; this is how a stage 3 proposal (12_shared/order_proposals.edits.tsv) is
accepted at D09. Every row must carry a reason. Ranks are renumbered; added rows have no Hi-C statistics. In an `order` row, chains the edit
leaves in place (the longest common subsequence of chain and orientation, by bp) keep their LLRs, so the build still places a chain Hi-C
placed; chains it moves get LLRs 0, and every new adjacency gets end_link `edit`.
Chains that an unplace, append or prepend row names are taken out before the search (--takeOut, stage 09): a chain that is left in holds a place, and what its
neighbours' confidences say then rests on it. An `order` row may still name one, as rows written on an order that held it do: it is passed over.
An unplaced chain is also written as unassigned in groups_out, so the stages that read it (arms, tails) treat it as free, not as a group
member missing from the order. With junctions_out, every adjacency an `order` row creates is written there (group, left end, right end,
reason): the build marks those gaps as set by homolog evidence, not by Hi-C. Blank lines are skipped. `order` rows apply before the others.
Usage: apply_order_edits.py edits.tsv order.tsv groups.tsv order_out.tsv groups_out.tsv [junctions_out.tsv]
       apply_order_edits.py --takeOut edits.tsv groups.tsv groups_out.tsv     (the groups the search gets: those chains unassigned)'''
import sys, collections
if sys.argv[1] == "--takeOut":
    ed, gr, go = sys.argv[2:5]; out = {s[0] for s in (l.rstrip("\n").split("\t") for l in open(ed) if l.strip() and l[0] != "#") if s[1] in ("unplace", "append", "prepend")}
    with open(go, "w") as o:
        for l in open(gr):
            s = l.rstrip("\n").split("\t")
            if s[0] in out: s[2] = "unassigned"; l = "\t".join(s) + "\n"
            o.write(l)
    raise SystemExit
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
R = collections.defaultdict(list); head = ""; rest = collections.defaultdict(list); gone = drop | set(to)
for l in open(od):
    if not l.strip(): continue
    if l[0] == "#": head = l; continue
    s = l.rstrip("\n").split("\t")
    if s[2] in gone: continue
    if s[1] == ".": rest[s[0]].append(s)
    else: R[s[0]].append(s)
fl = {"+": "-", "-": "+"}
def in_place(old, new, L):
    '''chains an order row leaves in place: the longest common subsequence of (chain, orientation) by bp'''
    n, m = len(old), len(new); D = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(m):
            D[i + 1][j + 1] = D[i][j] + L[old[i][0]] if old[i] == new[j] else max(D[i][j + 1], D[i + 1][j])
    i, j, keep = n, m, set()
    while i and j:
        if old[i - 1] == new[j - 1] and D[i][j] == D[i - 1][j - 1] + L[old[i - 1][0]]: keep.add(old[i - 1][0]); i -= 1; j -= 1
        elif D[i - 1][j] >= D[i][j - 1]: i -= 1
        else: j -= 1
    return keep

created = []
for g, (want, why) in reorder.items():
    have = {s[2]: s for s in R.get(g, [])}; want = [x for x in want if x[0] not in gone]
    if sorted(c for c, _ in want) != sorted(have) or any(o not in fl for _, o in want):
        raise SystemExit(f"order row for {g}: must name each of its {len(have)} placed chains once, with + or -")
    old_adj = {frozenset(((a[2], a[3]), (b[2], fl[b[3]]))) for a, b in zip(R[g], R[g][1:])}
    stay = in_place([(s[2], s[3]) for s in R[g]], want, {c: int(s[4]) for c, s in have.items()})
    rows_ = []
    for k, (c, o) in enumerate(want):
        s = list(have[c]); s[3] = o
        if c not in stay: s[6] = s[7] = "0"
        if k and frozenset((want[k - 1], (c, fl[o]))) not in old_adj: s[8] = "edit"
        rows_.append(s)
    for (c1, o1), (c2, o2) in zip(want, want[1:]):
        if frozenset(((c1, o1), (c2, fl[o2]))) not in old_adj: created.append((g, c1 + o1, c2 + fl[o2], why))
    R[g] = rows_
for g in list(R):
    R[g] = R[g] + rest.pop(g, [])
for g, v in rest.items(): R[g] = v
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
