#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Joins that passed a better route by, because it runs through a unitig dropped as redundant.

build_chains.py sees kept unitigs only. Where a unitig end overlaps a dropped unitig much further than the one it was joined to, and the dropped
one leads to the free end of another chain, the graph has two ways on and the chain took the thinner. Its haplotype may be the other one.
Often it is not: at the edge of a stretch that both haplotypes share, both ways are real and one of them had to be dropped. So this lists places to
look at, and Hi-C says which way each one leans, where it can.

A row needs an overlap at least --longer times that of the join and --more bp above it, no unitig of a high-copy chain on the way, at most --hops
dropped unitigs, and a free end of another chain behind them.
Hi-C: pairs between the --window bp on the near side of the join and what lies beyond it, in the chain (own) and in the other chain from its free
end (other), over windows of one size (window_bp: the shortest of --window, the rest of the chain and the other chain). call:
  leaves  10 pairs or more to the other chain, and over twice its own
  stays   the reverse
  even    10 or more to either, less than twice apart
  few     under 10 to both: Hi-C cannot tell, the usual answer
near is the unitig whose end has the two ways: left or right of the join. Positions are on chains.agp.
For ploidy 2 and above: a build of one haplotype drops every second allele, and to pass one by means nothing.
Usage: join_routes.py chains.agp chains.joins.tsv links.gfa pairs.tsv.gz out.tsv [--repeat repeat_chains.txt] [--contained chains.contained.tsv] [--window 500000]
'''
import argparse, collections, gzip, os
from chainlib import FLIP, gfa_overlap

MIN = 10                     # pairs


def rows(path):
    with open(path) as f:
        for l in f:
            if l.strip() and l[0] != "#": yield l.rstrip("\n").split("\t")


def graph(path):
    '''(unitig, end) -> {(unitig, end): overlap}'''
    adj = collections.defaultdict(dict)
    for s in rows(path):
        if s[0] != "L" or s[1] == s[3]: continue
        a, b, n = (s[1], s[2]), (s[3], FLIP[s[4]]), gfa_overlap(s[5])
        adj[a][b] = adj[b][a] = max(n, adj[a].get(b, 0))
    return adj


def beyond(adj, start, free, inside, barred, hops):
    '''From the end by which a dropped unitig is entered: free chain end -> the shortest path of dropped unitigs to it'''
    found = {}; level = [(start[0], FLIP[start[1]], (start[0],))]
    while level:
        after = []
        for u, out, path in level:
            for (v, e) in adj[u, out]:
                if (v, e) in free: found.setdefault(free[v, e], path)
                elif v not in inside and v not in barred and v not in path and len(path) < hops: after.append((v, FLIP[e], path + (v,)))
        level = after
    return found


def routes(parts, joins, adj, barred, contained, longer, more, hops):
    '''(chain, position, left, right, overlap, side, dropped unitig, its overlap, path, (other chain, its end))'''
    inside = {u for v in parts.values() for u, _, _ in v} | contained; free = {}
    for c, v in parts.items(): free[v[-1][0], v[-1][1]] = c, "+"; free[v[0][0], FLIP[v[0][1]]] = c, "-"
    for c, p, left, right, o, *_ in joins:
        p, o = int(p), int(o); best = {}
        for side, end in ("left", (left[:-1], left[-1])), ("right", (right[:-1], FLIP[right[-1]])):
            for x, n in adj[end].items():
                if x[0] in inside or x[0] in barred or n < longer * o or n < o + more: continue
                for other, path in beyond(adj, x, free, inside, barred, hops).items():
                    if other[0] == c: continue
                    k = side, other
                    if k not in best or (len(path), -n) < (len(best[k][2]), -best[k][1]): best[k] = x[0], n, path
        for (side, other), (x, n, path) in best.items(): yield c, p, left, right, o, side, x, n, path, other


def windows(route, length, size):
    '''Near side of the join, beyond it in the chain, and the other chain from its free end: zero-based half-open; the last two of one length'''
    c, p, *_, side, _, _, _, (d, e) = route; n, m = length[c], length[d]
    near, w = ((max(0, p - size), p), min(size, n - p, m)) if side == "left" else ((p, min(n, p + size)), min(size, p, m))
    return near, (p, p + w) if side == "left" else (p - w, p), (m - w, m) if e == "+" else (0, w)


def contacts(path, tests):
    '''tests: [(chain, near, own, other chain, other)] -> [[own pairs, other pairs]]'''
    by = collections.defaultdict(list); count = [[0, 0] for _ in tests]
    for i, (c, near, own, d, other) in enumerate(tests):
        by[c, c].append((i, 0, near, own)); by[c, d].append((i, 1, near, other))
    with gzip.open(path, "rt") as f:
        for l in f:
            s = l.split("\t"); a, b = s[0], s[2]
            if (a, b) not in by and (b, a) not in by: continue
            x, y = int(s[1]) - 1, int(s[3]) - 1
            for k, u, v in ((a, b), x, y), ((b, a), y, x):
                for i, j, (lo, hi), (lo2, hi2) in by.get(k, ()): count[i][j] += lo <= u < hi and lo2 <= v < hi2
    return count


def call(own, other):
    if max(own, other) < MIN: return "few"
    return "leaves" if other > 2 * own else "stays" if own > 2 * other else "even"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    [p.add_argument(x) for x in "agp joins gfa pairs out".split()]
    p.add_argument("--repeat", help="repeat_chains.txt: high-copy chains, whose unitigs lead nowhere in particular")
    p.add_argument("--contained", help="chains.contained.tsv: unitigs that are in a chain though its AGP leaves them out, so not dropped")
    p.add_argument("--window", type=int, default=500000); p.add_argument("--longer", type=float, default=1.3)
    p.add_argument("--more", type=int, default=10000); p.add_argument("--hops", type=int, default=3); a = p.parse_args()
    parts = collections.defaultdict(list)
    for r in rows(a.agp):
        if r[4] == "W": parts[r[0]].append((r[5], r[8], int(r[2])))
    length = {c: v[-1][2] for c, v in parts.items()}
    barred = {u.rstrip("+-") for r in rows(a.repeat) for u in r[2].split(",")} if a.repeat and os.path.exists(a.repeat) else set()
    held = {r[1] for r in rows(a.contained)} if a.contained and os.path.exists(a.contained) else set()
    R = list(routes(parts, rows(a.joins), graph(a.gfa), barred, held, a.longer, a.more, a.hops)); tests = []; size = []
    for r in R:
        near, own, other = windows(r, length, a.window); tests.append((r[0], near, own, r[9][0], other)); size.append(own[1] - own[0])
    N = contacts(a.pairs, tests); tally = collections.Counter()
    with open(a.out + ".part", "w") as o:
        o.write("#chain\tpos\tleft\tright\toverlap\tnear\tdropped\tdropped_overlap\tpath\tother_chain\tother_end\twindow_bp\town\tother\tcall\n")
        for r, w, n in zip(R, size, N):
            k = call(*n); tally[k] += 1; print(*r[:8], ",".join(r[8]), *r[9], w, *n, k, sep="\t", file=o)
    os.replace(a.out + ".part", a.out)
    print(f"{len({r[:2] for r in R})} joins with a longer overlap to a dropped unitig that leads to another chain, {len(R)} routes: " + ", ".join(f"{n} {k}" for k, n in tally.most_common()))


if __name__ == "__main__": main()
