#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Reverse read-derived joins that failed review, as in decision D11. For each row of decisions.tsv (scaffold, left unitig, right unitig, reason), the flanks are restored from
pre.agp and the gap comes back, with any whole components the join or an excision removed. Other joins in cand.agp stay. Every row needs a reason. Coordinates are renumbered.
A row for a join that is not made any more (the gap it asks for is open in cand.agp, as it was in pre.agp) has nothing to do and changes nothing. REPORT has a line per row: reopened, or open_already.
Usage: apply_join_decisions.py cand.agp pre.agp decisions.tsv out.agp [REPORT.tsv]
'''
import sys, collections
cand, pre, dec, out = sys.argv[1:5]; rep = sys.argv[5] if len(sys.argv) > 5 else None; done = []
def load(p):
    R = collections.OrderedDict()
    for l in open(p):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t"); R.setdefault(s[0], []).append(s)
    return R
C, P = load(cand), load(pre)
def standing(v, want):
    '''whether the rows `want` of pre.agp (a flank, what lay between, the other flank) stand in v with every gap still a gap, in either direction'''
    name = lambda r: "gap" if r[4] in "NU" else r[5]; w = [name(r) for r in want]; x = [name(r) for r in v]
    return any(x[i:i + len(w)] in (w, w[::-1]) for i in range(len(x)))
for l in open(dec):
    if l[0] == "#" or not l.strip(): continue
    sc, lc, rc, *why = l.rstrip("\n").split("\t")
    if not why or not why[0].strip(): sys.exit(f"{sc} {lc} {rc}: no reason given")
    p = P[sc]; gi = next((i for i in range(1, len(p) - 1) if p[i][4] in "NU" and {p[i - 1][5], p[i + 1][5]} == {lc, rc}), None)
    if gi is None:
        # The join or gap took whole components with it (readfill.py: an excised run, or an overlap longer than the unitig at the gap edge), so in
        # pre.agp they and at least one gap lie between lc and rc, which in cand.agp are neighbours, or have one gap or one fill between them.
        # The whole run comes back, its gaps too, and so do the ends of lc and rc that face it. A unitig may be there twice: the shortest run counts.
        v = C[sc]; comp = lambda r: r[4] not in "NU"
        runs = sorted((j - i, i, j) for i, x in enumerate(p) for j, y in enumerate(p) if i < j and comp(x) and comp(y) and x[5] == lc and y[5] == rc and any(not comp(r) for r in p[i + 1:j]))
        at = [(i, j) for i, x in enumerate(v) for j in (i + 1, i + 2) if j < len(v) and comp(x) and comp(v[j]) and x[5] == lc and v[j][5] == rc and all(not comp(r) or r[5].startswith("rf_") for r in v[i + 1:j])]
        if not runs: sys.exit(f"{sc}: no gap between {lc} and {rc} in {pre}")
        if not at and standing(v, p[runs[0][1]:runs[0][2] + 1]): done.append((sc, lc, rc, "open_already", why[0])); continue
        if len(at) != 1: sys.exit(f"{sc}: {lc} and {rc} meet at {len(at)} places in {cand}, not one")
        (i, j), (_, ia, ib) = at[0], runs[0]; L, Rr = v[i][:], v[j][:]
        for row, was, left_of_gap in ((L, p[ia], True), (Rr, p[ib], False)): col = 7 if (was[8] == "+") == left_of_gap else 6; row[col] = was[col]
        v[i:j + 1] = [L] + [[sc] + r[1:] for r in p[ia + 1:ib]] + [Rr]; done.append((sc, lc, rc, "reopened", why[0]))
        print(f"{sc}: {ib - ia - 1} rows between {lc} and {rc} restored", file=sys.stderr); continue
    pl, pg, pr = p[gi - 1], p[gi], p[gi + 1]; v = C[sc]
    def find(a, b):
        return next((i for i in range(len(v) - 1) if v[i][5] == a[5] and (v[i + 1][5] == b[5] or (v[i + 1][5].startswith("rf_") and i + 2 < len(v) and v[i + 2][5] == b[5]))), None)
    idx = find(pl, pr); flipped = idx is None
    if flipped: idx = find(pr, pl)        # edits/flip.txt wrote the scaffold the other way round after pre.agp
    if idx is None and standing(v, [pl, pg, pr]): done.append((sc, lc, rc, "open_already", why[0])); continue
    if idx is None: sys.exit(f"{sc}: join {lc} {rc} not found in {cand}")
    jr = idx + 1 if v[idx + 1][5] == (pl if flipped else pr)[5] else idx + 2
    L = v[idx][:]; R = v[jr][:]
    # restore only the unitig end facing this gap, so a closure at the other end of a component stays. The facing end is the same
    # unitig end in either writing direction: the right end of a "+" component on the left of the gap is its unitig's end (column 8).
    def restore(row, pre, left_of_gap):
        col = 7 if (pre[8] == "+") == left_of_gap else 6; row[col] = pre[col]
    if not flipped: restore(L, pl, True); restore(R, pr, False)
    else: restore(L, pr, False); restore(R, pl, True)
    g = pg[:]; g[0] = sc
    v[idx:jr + 1] = [L, g, R]; done.append((sc, lc, rc, "reopened", why[0]))
if rep:
    with open(rep, "w") as o: o.write("#scaffold\tleft_unitig\tright_unitig\tstate\treason\n" + "".join("\t".join(r) + "\n" for r in done))
for r in done:
    if r[3] == "open_already": print(f"{r[0]}: {r[1]} and {r[2]} are not joined, the gap is open already: the row does nothing", file=sys.stderr)
with open(out, "w") as o:
    o.write("##agp-version 2.1\n")
    for sc, v in C.items():
        x = 1
        for i, r in enumerate(v, 1):
            n = int(r[5]) if r[4] in "NU" else int(r[7]) - int(r[6]) + 1
            r = r[:]; r[1], r[2], r[3] = str(x), str(x + n - 1), str(i); x += n
            o.write("\t".join(r) + "\n")
