#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Joins that skip sequence: two unitigs of a chain were joined on an overlap, while a unitig dropped as redundant links the same two ends with
longer overlaps and puts another length between them. A short overlap can be two copies of one repeat, and then what lies between them is lost.

A row needs a path of at most --hops dropped unitigs between the two ends, none of a high-copy chain, with every overlap at least --longer times
that of the join and --more bp above it (as in join_routes.py, which lists the dropped ways that lead to another chain), and a length that
differs by --least bp or more. extra_bp: what the dropped way has more (below 0: less).
Reads come from stage 04's mapping to the chains, where the dropped unitig is no target: a read that belongs to it lies over the join with
extra_bp inserted, in one alignment or two. Counted are reads aligned --side bp beyond the overlap on both sides, by the length they have between:
as_built, as_dropped or other. call:
  dropped  3 reads or more have the dropped way's length, and at least twice as many as the chain's: the join is most likely wrong
  built    the reverse;  both  neither has twice the other's: two versions, or two copies;  few  under 3 reads for either
Positions are on chains.agp. The rows called dropped also go to OUT with .txt for .tsv, as lines for edits/chain_breaks.txt (D04).
Usage: join_skips.py chains.agp chains.joins.tsv links.gfa unitigs.fasta.fai mapped.joins.tsv ont_vs_chains.paf.gz out.tsv [--repeat repeat_chains.txt] [--contained chains.contained.tsv]
  mapped.joins.tsv: the joins of the chains that the reads were mapped to
'''
import argparse, collections, gzip, os, re
from join_routes import graph, rows
from chainlib import FLIP

OPS = re.compile(r"(\d+)([M=XID])")


def skips(joins, adj, length, inside, barred, longer, more, hops, least):
    '''(chain, position, left, right, overlap, path, its shortest overlap, extra bp): for each join the path with the longest overlaps for each length'''
    for c, p, left, right, o, *_ in joins:
        o = int(o); goal = right[:-1], FLIP[right[-1]]; best = {}; enough = max(longer * o, o + more)
        stack = [((left[:-1], left[-1]), (), 10**9, 0)]
        while stack:
            end, path, least_ov, bp = stack.pop()
            for (v, e), n in adj[end].items():
                if n < enough: continue
                m = min(least_ov, n)
                if (v, e) == goal and path:
                    extra = bp - n + o; k = next((k for k in best if abs(k - extra) < least), extra)
                    if abs(extra) >= least and (k not in best or m > best[k][1]): best.pop(k, 0); best[extra] = path, m
                elif v not in inside and v not in barred and v not in path and len(path) < hops: stack.append(((v, FLIP[e]), path + (v,), m, bp + length[v] - n))
        for extra, (path, m) in best.items(): yield c, int(p), left, right, o, path, m, extra


def query_at(start, cigar, at):
    '''bases of the read from the alignment's start on the target to a place there'''
    q = 0
    for n, op in OPS.findall(cigar):
        n = int(n)
        if op == "I": q += n; continue
        if start + n > at: return q + (at - start if op != "D" else 0)
        start += n; q += n if op != "D" else 0
    return q


def lengths(paf, spans):
    '''spans: [(chain, from, to)] -> for each, the bp that each read has more than the chain between the two places'''
    by = collections.defaultdict(list); at = [collections.defaultdict(lambda: ([], [])) for _ in spans]
    for i, (c, *_) in enumerate(spans): by[c].append(i)
    with gzip.open(paf, "rt") as f:
        for l in f:
            s = l.split("\t", 12)
            if s[5] not in by: continue
            x, y = int(s[7]), int(s[8])
            for i in by[s[5]]:
                for k in (0, 1):
                    if x <= spans[i][k + 1] < y and "tp:A:P" in s[12] and "cg:Z:" in s[12]:
                        q = query_at(x, s[12].split("cg:Z:", 1)[1].split("\t", 1)[0], spans[i][k + 1])
                        at[i][s[0]][k].append((s[4], int(s[2]) + q if s[4] == "+" else q - int(s[3])))
    return [{r: [b - a - (hi - lo) for u, a in A for v, b in B if u == v] for r, (A, B) in d.items()} for (_, lo, hi), d in zip(spans, at)]


def call(built, dropped):
    if max(built, dropped) < 3: return "few"
    return "dropped" if dropped >= 2 * built else "built" if built >= 2 * dropped else "both"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    [p.add_argument(x) for x in "agp joins gfa fai mapped paf out".split()]
    p.add_argument("--repeat"); p.add_argument("--contained"); p.add_argument("--longer", type=float, default=1.3); p.add_argument("--more", type=int, default=10000)
    p.add_argument("--hops", type=int, default=3); p.add_argument("--least", type=int, default=50); p.add_argument("--side", type=int, default=2000); a = p.parse_args()
    has = lambda f: f and os.path.exists(f)
    inside = {r[5] for r in rows(a.agp) if r[4] == "W"} | ({r[1] for r in rows(a.contained)} if has(a.contained) else set())
    barred = {u.rstrip("+-") for r in rows(a.repeat) for u in r[2].split(",")} if has(a.repeat) else set()
    length = {r[0]: int(r[1]) for r in rows(a.fai)}; where = {(r[2], r[3]): (r[0], int(r[1])) for r in rows(a.mapped)}
    S = [s for s in skips(rows(a.joins), graph(a.gfa), length, inside, barred, a.longer, a.more, a.hops, a.least) if s[2:4] in where]; spans = []
    for c, _, left, right, o, _, _, extra in S:
        m, at = where[left, right]; far = a.side + max(0, -extra); spans.append((m, at - o - far, at + far))
    tally = collections.Counter()
    with open(a.out + ".part", "w") as f, open(os.path.splitext(a.out)[0] + ".txt", "w") as t:
        f.write("#chain\tpos\tleft\tright\toverlap\tdropped\tdropped_overlap\textra_bp\tas_built\tas_dropped\tother\tcall\n")
        for (c, at, left, right, o, path, m, extra), R in zip(S, lengths(a.paf, spans) if S else ()):
            n = collections.Counter(); room = max(30, abs(extra) // 4)
            for v in R.values():
                if v: z = min(v, key=lambda z: min(abs(z), abs(z - extra))); d = min(abs(z), abs(z - extra)); n["other" if d > room else "built" if abs(z) <= abs(z - extra) else "dropped"] += 1
            k = call(n["built"], n["dropped"]); tally[k] += 1
            print(c, at, left, right, o, ",".join(path), m, extra, n["built"], n["dropped"], n["other"], k, sep="\t", file=f)
            if k == "dropped": t.write(f"{c}\t{at}\tD04 join on {o} bp skips {','.join(path)} ({extra} bp): {n['dropped']} reads have its length, {n['built']} the chain's\n")
    os.replace(a.out + ".part", a.out)
    print(f"{len(S)} joins that a dropped unitig bridges with longer overlaps and another length: " + ", ".join(f"{n} {k}" for k, n in tally.most_common()))


if __name__ == "__main__": main()
