#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Overlaps that an order would write twice (D09). Two chains of one scaffold whose facing ends are the same sequence, by a graph overlap, are
neighbours; where the order does not join them by a link, with a chain between them or a Hi-C gap, the builder writes the overlap once for each.
Ends that overlap the two ends of a short chain by more than its length overlap each other as well: a pair joined in the graph only through it.
--dovetails (10_groups/alleles.dovetails.tsv) adds ends that are the same sequence though the graph has no link between them. Column `seen_by` says
which: graph, chain (through a short one) or sequence. --unlinked (10_groups/unlinked_overlaps.tsv) adds, as sequence too, neighbours whose overlap the
unitig alignments lack; with chains between them such a pair is not listed. A plain link leaves the last kind on both sides of a gap, so it counts as joined only by
an overlap:N row in edits/order_links.tsv (D10); --proposals writes those rows for neighbours. On the genomes tried, the
reference holds the shared stretch once for 51 of 56 such pairs, so a row is a proposal: check it (D10) before use.
--groups (chain, length, group) with --bridges (graph.bridges.tsv): a proposal's reason names the chain of another group that the graph leads to from one of
the two ends, by a link or a bridge, if no link gives that chain a neighbour there in its own group: one of the two may be its missing neighbour.
--turns FILE: neighbours joined by no link whose ends would be the same sequence if one of them, or both, lay the other way round, and no link joins those ends to another chain.
--short FILE with --fasta (12_broken/chains.fasta): neighbours that a graph link under --minOverlap joins. The builder merges none of them, since most links that short lead
elsewhere, so the overlap stands on both sides of a gap. differences: of the two ends over the overlap. repeat: share of its 31-mers that come again within 100 kb of
either end, where the overlap could lie elsewhere too. reads: as in end_links.tsv, only those with 5 kb on each chain, so nearly always 0 for a graph link: 0 is no evidence against the join. other_links: what else the graph or reads join to the two ends
(end|other end:bp:reads:through, 1 where that chain runs on past the overlap as the other neighbour does, and so speaks for the join). Those that pass the builder's check (99.8%) go to --proposals, with what speaks against each.
--broken (08_final_chains/breaks.txt) with --agp (12_broken/chains.agp): joins of two unitigs that stage 04 broke (D03), which then speaks against the row.
Usage: written_twice.py order.tsv order_links.tsv end_links.tsv chains.fai [--dovetails alleles.dovetails.tsv] [--unlinked unlinked_overlaps.tsv] [--proposals rows.tsv] [--minOverlap 5000]
       [--groups groups.tsv --bridges graph.bridges.tsv] [--turns turns.tsv] [--short short_links.tsv --fasta chains.fasta [--broken breaks.txt --agp chains.agp]] > written_twice.tsv'''
import argparse, collections, os, re, sys
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "order links ends fai".split(): p.add_argument(x)
p.add_argument("--minOverlap", type=int, default=5000); p.add_argument("--dovetails"); p.add_argument("--unlinked"); p.add_argument("--proposals"); p.add_argument("--endTol", type=int, default=1000, help="bp a dovetail may stop short of a chain end")
p.add_argument("--groups"); p.add_argument("--bridges"); p.add_argument("--turns"); p.add_argument("--short"); p.add_argument("--fasta"); p.add_argument("--broken"); p.add_argument("--agp")
a = p.parse_args(); fl = {"+": "-", "-": "+"}
rows = lambda f: (l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#")
L = {r[0]: int(r[1]) for r in rows(a.fai)}; ov = {}; how = {}; ide = {}; by = collections.defaultdict(list); G = collections.defaultdict(list)
for x, y, _, _, n, *_ in rows(a.ends):
    if int(n) >= a.minOverlap and x[:-1] != y[:-1]: ov[frozenset((x, y))] = max(int(n), ov.get(frozenset((x, y)), 0)); by[x].append((y, int(n))); by[y].append((x, int(n)))
for c, n in L.items():
    for x, v in by.get(c + "+", []):
        for y, w in by.get(c + "-", []):
            if x[:-1] != y[:-1] and v + w - n >= a.minOverlap and frozenset((x, y)) not in ov: ov[frozenset((x, y))] = v + w - n; how[frozenset((x, y))] = "chain"
COPY = re.compile(r"\.g\w+$"); copies = collections.defaultdict(list)                        # a shared chain's copies are CHAIN.gNN in the order
for c in L: copies[COPY.sub("", c)].append(c)
for c, s, e, d, u, v, de, st in rows(a.dovetails) if a.dovetails else ():
    s, e, u, v = int(s), int(e), int(u), int(v)
    for x in copies.get(c, ()):
        for y in copies.get(d, ()):
            for end, other in (("+", "-" if st == "+" else "+"), ("-", "+" if st == "+" else "-")):
                # bp of each chain from the inner edge of the overlap to the chain's end, and bp the overlap stops short of that end
                nx, sx = (L[x] - s, L[x] - e) if end == "+" else (e, s); ny, sy = (L[y] - u, L[y] - v) if other == "+" else (v, u); k = frozenset((x + end, y + other))
                if max(sx, sy) <= a.endTol and e - s >= a.minOverlap and k not in ov: ov[k] = e - s; ide[k] = (de, {x + end: nx, y + other: ny}); how[k] = "sequence"   # N runs to the chain's end: the builder leaves stray end bases out
near = set()
for x, y, n, like, rep, *_ in rows(a.unlinked) if a.unlinked else ():      # tip to tip, so the overlap is the same bp on both chains; one in repeat is not told from an array
    for c in copies.get(x[:-1], ()) if float(rep) <= 0.5 and int(n) >= a.minOverlap else ():
        for d in copies.get(y[:-1], ()):
            k = frozenset((c + x[-1], d + y[-1]))
            if k not in ov: near.add(k); ov[k] = int(n); ide[k] = (f"{(1 - float(like)) / 31:.4f}", {e: int(n) for e in k}); how[k] = "sequence"
linked = set(); merged = set()                        # merged: links the builder joins without a gap, or with the sequence of a graph path
for r in rows(a.links):
    linked.add(frozenset(r[:2]))
    if r[2] in ("direct", "bridge") or r[2].startswith("overlap:"): merged.add(frozenset(r[:2]))
of = {r[0]: r[2] for r in rows(a.groups)} if a.groups else {}; away = collections.defaultdict(set)     # chain end -> ends of other groups that the graph leads to
for x, y, *r in [*rows(a.ends), *(rows(a.bridges) if a.bridges else ())]:
    n = r[2] if len(r) == 3 else r[3]; g, h = of.get(x[:-1], "unassigned"), of.get(y[:-1], "unassigned")
    if "unassigned" not in (g, h) and g != h and int(n) >= a.minOverlap: away[x].add((y, h)); away[y].add((x, g))
held = {e for k in linked for e in k}                                                   # one that a link joins in its own group has its neighbour already
prop = []; turns = []
for r in rows(a.order):
    if r[1] != ".": G[r[0]].append(r[2] + r[3])
print("#group\tleft\tright\toverlap\tchains_between\tbp_between\tseen_by")
for g, v in G.items():
    at = {x[:-1]: i for i, x in enumerate(v)}; out = []
    for k, n in ov.items():
        x, y = sorted(k, key=lambda e: at.get(e[:-1], -1)); i, j = at.get(x[:-1]), at.get(y[:-1])
        if i is None or j is None or v[i] != x or v[j] != y[:-1] + fl[y[-1]] or (j == i + 1 and k in (linked if how.get(k, "graph") == "graph" else merged)) or (j != i + 1 and k in near): continue
        if j == i + 1 and k in ide: prop.append((x, y, ide[k][1][x], ide[k][0], g))
        out.append((i, j, n, how.get(k, "graph")))
    side = [frozenset((x, y[:-1] + fl[y[-1]])) for x, y in zip(v, v[1:])]; used = {e for k in side if k in linked for e in k}
    for x, y in zip(v, v[1:]):
        here = frozenset((x, y[:-1] + fl[y[-1]]))
        if here not in linked and here not in ov: turns += [(g, x, y, n, "+".join(z[:-1] for z in k - here), how.get(k, "graph")) for k, n in ov.items() if {e[:-1] for e in k} == {x[:-1], y[:-1]} and not k & used]
    for i, j, n, h in sorted(out): print(g, v[i], v[j], n, j - i - 1, sum(L.get(x[:-1], 0) for x in v[i + 1:j]), h, sep="\t")
def rival(x, y):
    v = [f"{e} to {o} in {h}" for e in (x, y) for o, h in sorted(away[e]) if o not in held]; return f". CHECK: the graph leads from {', from '.join(v)}, so one of the two may belong there" if v else ""
def short_links():
    """rows of --short: (group, left, right, bp, differences, repeat, reads, [other links at the two ends])"""
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import numpy as np
    from chainlib import cut_reach, overlap_cut; from gaplib import edit_distance; from kmerlib import Fasta, kmers
    F = Fasta(a.fasta); comp = bytes.maketrans(b"ACGTN", b"TGCAN"); E = list(rows(a.ends)); at = collections.defaultdict(list); found = []; near = {}; reach = 100000
    done = {frozenset(z[:2]) for z in rows(a.links) if z[2] == "bridge" or z[2].startswith("overlap:")}       # a plain link leaves the gap
    for g, v in G.items():
        for x, y in zip(v, v[1:]): near[frozenset((x, y[:-1] + fl[y[-1]]))] = (g, x, y[:-1] + fl[y[-1]])
    for x, y, rd, _, n, *_ in E:
        if int(n) > 0 or int(rd) >= 3: at[x].append((y, int(n), int(rd))); at[y].append((x, int(n), int(rd)))
    def tip(e, n, out):
        """the last n bp of a chain at end e, read out of the chain, or into it"""
        c = COPY.sub("", e[:-1]); s = F.get(c, F.size[c] - n, F.size[c]) if e[-1] == "+" else F.get(c, 0, n); return s if (e[-1] == "+") == out else s.translate(comp)[::-1]
    for x, y, rd, _, n, *_ in E:
        n = int(n); k = frozenset((x, y))
        if not 0 < n < a.minOverlap or k not in near or k in done: continue
        g, x, y = near[k]; left = tip(x, n, True); right = tip(y, n + cut_reach(n), False); cut = overlap_cut(left.decode(), right.decode(), n)
        inner = np.concatenate([kmers(tip(x, n + reach, True)[:-n])[0], kmers(tip(y, cut + reach, False)[cut:])[0]]); own = kmers(left)[0]
        beyond = {x: tip(y, cut + 500, False)[cut:], y: tip(x, n + 500, False)[n:]}   # what follows the overlap, seen from each end
        through = lambda e, z, m: int(m > 0 and len(beyond[e]) == 500 and beyond[e] in tip(z, m + cut_reach(m) + 500, False)[max(0, m - cut_reach(m)):])
        found.append((g, x, y, n, edit_distance(left.decode(), right[:cut].decode()), float(np.isin(own, inner).mean()) if len(own) else 0.0, int(rd), [(e, *z, through(e, z[0], z[1])) for e in (x, y) for z in at[e] if z[0] not in k]))
    return found
short = short_links() if a.short and a.fasta else []
where = {c[:-1]: g for g, v in G.items() for c in v}
if a.short:
    with open(a.short, "w") as f:
        f.write("#group\tend_a\tend_b\toverlap\tdifferences\trepeat\treads\tother_links\n")
        for g, x, y, n, d, rep, rd, o in short: print(g, x, y, n, d, f"{rep:.2f}", rd, ",".join(f"{e}|{z}:{m}:{q}:{t}" for e, z, m, q, t in o) or ".", sep="\t", file=f)
tips = {}; broken = {frozenset(l.split()[:2]) for l in open(a.broken) if l.strip()} if a.broken and a.agp else set()      # chain end -> the unitig end there
for r in rows(a.agp) if broken else ():
    if r[4] not in "NU": tips.setdefault(r[0] + "-", r[5] + fl[r[8]]); tips[r[0] + "+"] = r[5] + r[8]
def reasons(g, x, y, n, d, rep, rd, o):
    v = ["broken at stage 04 (D03)"] if frozenset(tips.get(COPY.sub("", e[:-1]) + e[-1]) for e in (x, y)) in broken else []
    v += [f"{e} also joins {z} ({f'{m:,} bp' if m > 0 else f'{q} reads'}; {'not placed' if z[:-1] not in where else 'in ' + ('this group' if where[z[:-1]] == g else where[z[:-1]])})" for e, z, m, q, t in o if not t]
    if rep >= 0.5: v.append(f"{rep:.0%} of the overlap is repeat of these ends")
    w = sorted({z[:-1] for _, z, _, _, t in o if t})
    return f"D10: neighbours in {g} by a graph link of {n:,} bp ({d} differences), under the {a.minOverlap:,} bp that joins by itself" + (f"; {rd} read{'s' if rd > 1 else ''} with 5 kb on each chain cross{'' if rd > 1 else 'es'}" if rd else "") + (f". FOR: {', '.join(w)} runs through this join" if w else "") + (f". AGAINST: {'; '.join(v)}" if v else "")
if a.turns:
    with open(a.turns, "w") as f:
        f.write("#group\tleft\tright\toverlap\tturn\tseen_by\n"); f.writelines("\t".join(map(str, t)) + "\n" for t in turns)
if a.proposals:
    with open(a.proposals, "w") as f:
        f.write("#end_a\tend_b\ttype\treason\n")
        for x, y, n, de, g in prop: f.write(f"{x}\t{y}\toverlap:{n}\tD10: neighbours in {g} whose facing ends are the same {n / 1e3:.0f} kb (de {de}), with no graph link between them{rival(x, y)}\n")
        for z in short:
            if z[4] <= z[3] // 500: f.write(f"{z[1]}\t{z[2]}\toverlap:{z[3]}\t{reasons(*z)}\n")
