#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""List chains whose allele partners change chromosome set across a physical cut. Inspect the graph and spanning reads at D04/D12.

Usage: crossing_chains.py WORK PREFIX [--minSide 500000] [--pure 0.9]
PREFIX is a grouping written by hic_group.py or group_joint.py. Coordinates are zero-based and half-open.
Each covered base counts once. Bases with partners in competing sets only contribute to the denominator.
"""
import argparse
from collections import Counter, defaultdict


def intervals(blocks):
    """Disjoint intervals with a single known partner set, or None for ambiguous bases."""
    events = defaultdict(Counter)
    for start, end, label, _ in blocks:
        if end > start:
            events[start][label] += 1
            events[end][label] -= 1
    active = Counter()
    prev = None
    for pos, changes in sorted(events.items()):
        if active:
            yield prev, pos, next(iter(active)) if len(active) == 1 else None
        for label, delta in changes.items():
            active[label] += delta
            if not active[label]:
                del active[label]
        prev = pos


def crossing(blocks, minimum, pure):
    spans = list(intervals(blocks))
    right = Counter()
    for start, end, label in spans:
        right[label] += end - start
    required = pure * sum(right.values())
    right.pop(None, None)
    if len(right) < 2:
        return None
    left = Counter()
    best = None
    # With distinct labels, a maximum lies at an interval boundary. A gap
    # between two intervals leaves the whole intervening cut range possible.
    for (start, end, label), (next_start, _, _) in zip(spans, spans[1:]):
        if label is not None:
            left[label] += end - start
            right[label] -= end - start
        # At most one label is disallowed by the opposite side.
        for x, a in left.most_common(2):
            for y, b in right.most_common(2):
                if x == y or min(a, b) < minimum or a + b < required:
                    continue
                rank = (a + b, min(a, b), -end)
                if best is None or rank > best[0]:
                    best = rank, end, next_start, x, a, y, b
    if best is None:
        return None
    _, lo, hi, x, a, y, b = best
    cut = (lo + hi) // 2

    def partners(label, before):
        by = defaultdict(list)
        for s, e, k, partner in blocks:
            if k == label:
                by[partner].append((s, min(e, cut), k, partner) if before else (max(s, cut), e, k, partner))
        ranked = sorted((sum(e - s for s, e, _ in intervals(v)), p) for p, v in by.items())
        return ", ".join(p for count, p in ranked[::-1][:2] if count)
    return cut, x, a, y, b, partners(x, True), partners(y, False), lo, hi


def crossings(path, groups, lengths, minimum=500000, pure=0.9):
    blocks = defaultdict(list)
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, s, e, b, t, u, *_ = line.rstrip().split("\t")
            if a == b:
                continue
            for c, start, end, partner in ((a, s, e, b), (b, t, u, a)):
                if partner in groups and c in lengths:
                    blocks[c].append((max(0, int(start)), min(lengths[c], int(end)), groups[partner], partner))
    for c in sorted(blocks, key=lambda c: (-lengths[c], c)):
        result = crossing(blocks[c], minimum, pure)
        if result:
            yield (c, lengths[c], groups.get(c, "unassigned"), *result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work")
    p.add_argument("prefix")
    p.add_argument("--minSide", type=int, default=500000)
    p.add_argument("--pure", type=float, default=0.9)
    a = p.parse_args()
    if a.minSide < 1 or not 0 < a.pure <= 1:
        p.error("require --minSide >= 1 and 0 < --pure <= 1")

    def rows(path):
        with open(path) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    yield line.split()
    lengths = {r[0]: int(r[1]) for r in rows(f"{a.work}/12_broken/chains.fasta.fai")}
    chrom = {r[0]: r[1] for r in rows(a.prefix + ".chroms.tsv")}
    groups = {r[0]: chrom[r[2]] for r in rows(a.prefix + ".tsv") if r[2] in chrom}
    print("#chain\tlength\tset\tcut\tset_before\tblock_bp_before\tset_after\tblock_bp_after\tpartners_before\tpartners_after\tcut_min\tcut_max")
    for row in crossings(f"{a.work}/10_groups/alleles.blocks.tsv", groups, lengths, a.minSide, a.pure):
        print(*row, sep="\t")


if __name__ == "__main__":
    main()
