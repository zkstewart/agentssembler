#!/usr/bin/env python3
"""Check the six human_v2 graph distances using round 27 singleton hits.

Usage: markers.py PREFIX PANEL_CHAINS.agp 31.tsv.gz 21.tsv.gz
Only use markers beyond both overlaps, wholly within one panel component.
"""
from collections import Counter, defaultdict
import csv
import gzip
from statistics import median
import sys


def table(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def components(path):
    panel = defaultdict(list)
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c, a, b, _, kind, u, lo, hi, sign = line.split()
            if kind == "W":
                panel[c].append((int(a)-1, int(b), u, int(lo)-1, int(hi), sign))
    return panel


def fit(bins):
    # Give each occupied 10 kb window one vote. Retain its majority
    # component only if the same component wins across nearby windows.
    local = [bins[i] for i in sorted(bins)[:10]]
    def majority(labels):
        counts = Counter(labels)
        name, n = counts.most_common(1)[0]
        return name if 2*n > sum(counts.values()) else None
    names = [majority(u for u, x, y in hits) for hits in local]
    name = majority(names)
    samples = [[(x, y) for u, x, y in hits if u == name]
               for winner, hits in zip(names, local) if winner == name]
    if not name or len(samples) < 5:
        raise ValueError("insufficient local component support")
    def project(sign):
        offsets = [median(sign*y-x for x, y in hits) for hits in samples]
        center = median(offsets)
        return median(abs(v-center) for v in offsets), sign, center
    plus, minus = project(1), project(-1)
    if plus[0] == minus[0]:
        raise ValueError("ambiguous orientation")
    mad, sign, center = min(plus, minus)
    return name, sign, center, len(samples), mad, min(abs(x) for hits in samples for x, y in hits)


def check(path, panel, cuts, routes):
    exclude = {}
    for r in routes:
        for c, side, overlap in [(r["#chain"], r["side"], r["first_overlap"]),
                                 (r["peer"], r["peer_side"], r["second_overlap"])]:
            exclude[c, side] = max(int(overlap), int(cuts[c]["restore_bp"]))
    bins = defaultdict(lambda: defaultdict(list))
    targets = {c.encode() for c in cuts}
    lengths = set()
    with gzip.open(path, "rb") as f:
        for line in f:
            if line.split(b"\t", 1)[0] not in targets:
                continue
            c, x, b, y, k = line.decode().split()
            x, y, k = int(x)-int(cuts[c]["cut_bp"]), int(y), int(k)
            lengths.add(k)
            side = "left" if x < 0 else "right"
            if side == "right":
                x += int(cuts[c]["restore_bp"])
            distance = -x-k if side == "left" else x
            if distance < exclude[c, side]:
                continue
            for a, stop, u, lo, hi, sign in panel[b]:
                if a <= y and y+k <= stop:
                    pos = lo+y-a if sign == "+" else hi-(y-a)-k
                    bins[c, side][distance//10000].append((u, x, pos))
    k, = lengths
    ends = {key: fit(bins[key]) for key in exclude}
    for r in routes:
        a, b = r["#chain"], r["peer"]
        if r["side"] == r["peer_side"]:
            raise ValueError("expected left to right paths")
        if r["side"] == "right":
            a, b = b, a
        u, s, x, n, dx, left = ends[a, "left"]
        v, t, y, m, dy, right = ends[b, "right"]
        if (u, s) != (v, t):
            raise ValueError(f"discordant components or orientations for {a} to {b}")
        gap = int(r["gap_bp"])
        print(k, a, b, u, s, ends[a, "right"][0], n, m, left, right, dx, dy,
              gap, y-x, y-x-gap, gap+int(cuts[b]["restore_bp"]), sep="\t")


if __name__ == "__main__":
    prefix, agp, *hits = sys.argv[1:]
    cuts = {r["#chain"]: r for r in table(prefix+".phase_breaks.tsv") if r["review"] == "check_pair"}
    routes = list(table(prefix+".phase_routes.tsv"))
    print(*"k left right component direction original_right left_bins right_bins nearest_left nearest_right "
          "left_MAD right_MAD graph_gap marker_gap residual gap_vs_simple_swap".split(), sep="\t")
    for path in hits:
        check(path, components(agp), cuts, routes)
