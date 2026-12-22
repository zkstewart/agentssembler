#!/usr/bin/env python3
"""Locate the dense marker evidence within each disputed query chain.

Usage: components.py QUERY.agp PANEL.agp OUT/human_v2.tsv target31.tsv.gz target21.tsv.gz
Only words fully inside one component in both assemblies count. Raw counts
and occupied 10 kb bins describe coverage, without relaxing any call rule.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
import gzip
import sys

from compare import read, rows
from marker_phase import components, labelled


def inspect(query, panel, disputed, hits31, hits21):
    targets = read(disputed)
    spans = defaultdict(list)
    lengths = {}
    for c, start, end, _, kind, name, *_ in rows(query):
        spans[c].append((int(start)-1, int(end), kind, name))
        lengths[c] = int(end)
    labels = components(panel, ("haplotype1-", "haplotype2-"))
    hits = defaultdict(Counter)
    bins = defaultdict(set)
    for k, path in ((31, hits31), (21, hits21)):
        with gzip.open(path, "rt") as f:
            for c, x, size, phase in labelled(f, labels, lengths):
                if size != k:
                    raise ValueError("wrong marker length")
                if c in targets:
                    i = bisect_right(spans[c], (x+1,))-1
                    if x+k <= spans[c][i][1]:
                        hits[c, i, k][phase] += 1
                        bins[c, i, k].add(x//10000)
    print("chain", "component", "first_bp", "last_bp", "A_31", "B_31", "bins_31",
          "A_21", "B_21", "bins_21", sep="\t")
    for c in sorted(targets):
        for i, (start, stop, kind, name) in enumerate(spans[c]):
            if kind == "W":
                print(c, name, start+1, stop, *(n for k in (31, 21) for n in
                      (hits[c, i, k][0], hits[c, i, k][1], len(bins[c, i, k]))), sep="\t")


if __name__ == "__main__":
    inspect(*sys.argv[1:])
