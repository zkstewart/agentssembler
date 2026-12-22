#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Local evidence for physical chain ends, independent of proposed chromosome groups.

Usage: junction_evidence.py FAI PAIRS.gz PAF.gz OUT
For each end take a terminal band and an equally wide inner band. Width
is min(250 kb, chain length / 4). The two ends never share a position.
Retain the largest terminal quarter on each side for sensitivity checks.
PAF pairs must face out of one chain and into another with at least 5 kb
of nonoverlapping query on both. These are mapping filters, not proof of
unique sequence. Coordinates on the query are zero-based, half-open.
"""
import argparse
import gzip
import os
from collections import defaultdict
from itertools import combinations


def bands(length, pos, width=250000):
    """Return physical end and quarter band index, or None outside the bands."""
    if not 0 <= pos < length:
        return None
    side = "-" if pos < length//2 else "+"
    distance = pos if side == "-" else length-1-pos
    w = min(width, length//4)
    if distance < 2*w:
        return side, 4*distance//w


def contacts(pairs, lengths):
    # Only a small fraction of pairs connect different physical ends.
    counts = {}
    with gzip.open(pairs, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, p, b, q, *_ = line.split()
            if a == b:
                continue
            i, j = bands(lengths[a], int(p)-1), bands(lengths[b], int(q)-1)
            if not i or not j:
                continue
            if a > b:
                a, b, i, j = b, a, j, i
            key = a+i[0], b+j[0]
            if key not in counts:
                counts[key] = [0]*12
            row = counts[key]
            x, y = i[1], j[1]
            row[2*(x >= 4)+(y >= 4)] += 1
            if max(x, y) < 4:
                row[4+x] += 1
                row[8+y] += 1
    return counts


def read_pairs(alignments, anchor=5000, slack=5000):
    """One observation per read and pair. Drop conflicting gap estimates."""
    hits = defaultdict(set)
    for x, y in combinations(sorted(set(alignments)), 2):
        s, t, strand, a, length, lo, hi = x
        u, v, other, b, size, start, stop = y
        if a == b or min(min(t, u)-s, v-max(t, u)) < anchor:
            continue
        left = length-hi if strand == "+" else lo
        right = start if other == "+" else size-stop
        if max(left, right) > slack:
            continue
        e = a+strand
        h = b+("-" if other == "+" else "+")
        gap = u-t-left-right
        if min(hi-lo+left, stop-start+right) < anchor+max(0, -gap):
            continue
        hits[tuple(sorted((e, h)))].add(gap)
    for key, values in hits.items():
        if len(values) == 1:
            yield key, next(iter(values))


def spans(paf, anchor=5000, slack=5000):
    """Do not assume sorted PAF. Store only alignments that can reach a junction."""
    local = defaultdict(list)
    with gzip.open(paf, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            r = line.rstrip().split("\t", 12)
            if len(r) < 13 or not 20 <= int(r[11]) < 255 or "tp:A:P" not in r[12].split("\t"):
                continue
            length, lo, hi = map(int, r[6:9])
            if min(lo, length-hi) > slack:
                continue
            size, s, t = map(int, r[1:4])
            if min(hi-lo, t-s) >= anchor and max(s, size-t) >= anchor:
                local[r[0]].append((s, t, r[4], r[5], length, lo, hi))
    gaps = defaultdict(list)
    for alignments in local.values():
        if len(alignments) > 1:
            for key, gap in read_pairs(alignments, anchor, slack):
                gaps[key].append(gap)
    return gaps


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("fai", "pairs", "paf", "out"):
        p.add_argument(arg)
    a = p.parse_args()
    with open(a.fai) as f:
        lengths = {r[0]: int(r[1]) for r in map(str.split, f)}
    gaps = spans(a.paf)
    counts = contacts(a.pairs, lengths)
    with open(a.out+".part", "w") as out:
        print("#end_a", "end_b", "terminal", "a_terminal", "b_terminal", "inner",
              "max_a_quarter", "max_b_quarter", "read_gaps", sep="\t", file=out)
        for key in sorted(counts.keys() | gaps.keys()):
            row = counts.get(key, [0]*12)
            print(*key, *row[:4], max(row[4:8]), max(row[8:]), ",".join(map(str, sorted(gaps.get(key, ())))) or ".",
                  sep="\t", file=out)
    os.replace(a.out+".part", a.out)


if __name__ == "__main__":
    main()
