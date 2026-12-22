#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Compare oriented junction hypotheses for joint grouping before rescue and edits.

Usage: group_junctions.py PREFIX END_LINKS ALLELES EVIDENCE [--cutLinks cut_links.tsv]
EVIDENCE comes from junction_evidence.py on the same chains. Writes
PREFIX.junctions.tsv. Compare competing destinations on each physical end.
A local peak surviving the quarter deletion is a review cue only. Neither
the strongest contact nor an overlap determines which chain should move.
The two sides of a unitig cut (--cutLinks) are a graph link without overlap.
"""
import argparse
import os
from collections import defaultdict, deque

from chainlib import read_cut_links


def rows(path):
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def flip(end):
    return end[:-1] + ("+" if end[-1] == "-" else "-")


def routes(edges, lengths, placed, hops=10, cuts=()):
    """One shortest graph route per end pair. Flag branches even at the far end.

    Internal chains must be unplaced. Store path orientations in read order
    and subtract all overlaps to give the predicted end-to-end separation.
    """
    adj = defaultdict(dict)
    for a, b, _, _, overlap, *_ in edges:
        if int(overlap) >= 5000 and a[:-1] != b[:-1]:
            adj[a][b] = adj[b][a] = max(int(overlap), adj[a].get(b, 0))
    for pair in cuts:
        a, b = sorted(pair)
        if a[:-1] in lengths and b[:-1] in lengths:
            adj[a][b] = adj[b][a] = adj[a].get(b, 0)
    for start in sorted(adj):
        if start[:-1] not in placed:
            continue
        seen = set()
        todo = deque([(start, (), 0, False)])
        while todo:
            current, path, gap, branch = todo.popleft()
            for end, bp in sorted(adj[current].items()):
                c = end[:-1]
                if end in seen or c == start[:-1] or any(x[:-1] == c for x in path):
                    continue
                seen.add(end)
                fork = branch or len(adj[current]) > 1 or len(adj[end]) > 1
                if c in placed:
                    if start < end:
                        yield (start, end), ("branched" if fork else "linear", ",".join(path) or ".", gap-bp)
                elif len(path) < hops:
                    todo.append((flip(end), path+(flip(end),), gap-bp+lengths[c], fork))


def relation(x, y):
    if "." in (x[2], y[2]):
        return "unplaced"
    if x[2] != y[2]:
        return "set"
    if set(x[3].split(",")).isdisjoint(y[3].split(",")):
        return "phase"
    return "compatible"


def peak(counts, rival):
    """Deleting the densest terminal quarter must still beat every control."""
    t, first, second, inner, q1, q2 = counts
    left = t - max(q1, q2)
    return left, left > max(first, second, inner, rival)


def examine(prefix, links, alleles, evidence, cutLinks=None):
    data = {r[0]: r for r in rows(prefix+".decisions.tsv")}
    lengths = {c: int(r[1]) for c, r in data.items()}
    placed = {c for c in data if data[c][4] != "unplaced"}
    graph = dict(routes(rows(links), lengths, placed, cuts=read_cut_links(cutLinks)))
    aligned = {tuple(sorted((a, b))): min(int(u), int(v)) for a, b, u, v, *_ in rows(alleles)}
    # Compare to *all* other ends, including unplaced and shared ones.
    # Also keep the strongest placed peer in each class for inspection.
    best = defaultdict(list)
    classes = {}
    candidates = set(graph)
    counts_raw = {tuple(sorted((a, b))): int(r) for a, b, r, *_ in rows(links)}
    candidates.update(key for key, r in counts_raw.items() if r >= 3)
    # Give a displacement alternative all four orientations, including
    # explicit zeros. A lack of local contact can otherwise go unseen.
    for _, reason, affected, _, alternatives in rows(prefix+".review.tsv"):
        if reason not in ("displaced", "rejected", "history") or alternatives == ".":
            continue
        for x in affected.split():
            for y in alternatives.split():
                a, b = sorted((x.split("=")[0], y.split("=")[0]))
                if a != b:
                    candidates.update((a+i, b+j) for i in "+-" for j in "+-")
    for a, b, t, *rest in rows(evidence):
        if rest[-1] != ".":
            candidates.add((a, b))
        t = int(t)
        if not t:
            continue
        kind = relation(data[a[:-1]], data[b[:-1]])
        for u, v in ((a, b), (b, a)):
            best[u] = sorted(best[u]+[(t, v)], reverse=True)[:2]
            if kind != "unplaced":
                classes[u, kind] = max((t, v), classes.get((u, kind), (0, "")))
    candidates.update(tuple(sorted((a, b))) for (a, _), (_, b) in classes.items())
    hits = {(a, b): (list(map(int, counts)), reads) for a, b, *counts, reads in rows(evidence)
            if (a, b) in candidates}
    for a, b in sorted(candidates):
        x, y = data[a[:-1]], data[b[:-1]]
        if x[4] == y[4] == "unplaced":
            continue
        counts, reads = hits.get((a, b), ([0]*6, "."))
        route, path, gap = graph.get((a, b), (".", ".", "."))
        rival = max((n for u, v in ((a, b), (b, a)) for n, z in best[u] if z != v), default=0)
        kept, stable = peak(counts, rival)
        yield (x[5], y[5], a, b, relation(x, y), route, path, gap, reads, *counts[:4],
               kept, rival, "yes" if stable else "no", aligned.get((x[0], y[0]), 0), counts_raw.get((a, b), 0))


HEADER = ("#case_a case_b end_a end_b relation graph path gap_bp read_gaps terminal a_terminal "
          "b_terminal inner retained rival peak allele_bp raw_reads").split()


def write(prefix, links, alleles, evidence, cutLinks=None):
    path = prefix+".junctions.tsv"
    with open(path+".part", "w") as out:
        print(*HEADER, sep="\t", file=out)
        for row in examine(prefix, links, alleles, evidence, cutLinks):
            print(*row, sep="\t", file=out)
    os.replace(path+".part", path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("prefix", "links", "alleles", "evidence"):
        p.add_argument(arg)
    p.add_argument("--cutLinks", help="cut_links.tsv (cut_links.py)")
    write(**vars(p.parse_args()))
