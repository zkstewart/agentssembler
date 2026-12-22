#!/usr/bin/env python3
"""Diploid phase audit against labelled input contigs from another assembly.

Run marker_phase.py PANEL.agp HITS.tsv.gz PREFIX > calls.tsv. HITS comes
from unique_markers.cpp on complete query and panel chain FASTAs. PREFIX
is the joint grouping proposal, before rescue or edits. Use labelled
components of the panel's chain AGP, never scaffold order or group names.
"""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import gzip
from pathlib import Path

from real_builds import groups, rows


def components(path, prefixes):
    """Zero-based intervals in panel chain coordinates, including gaps."""
    if any(not p for p in prefixes) or any(p.startswith(q) for p, q in (prefixes, prefixes[::-1])):
        raise ValueError("phase prefixes must be distinct and unambiguous")
    segments = defaultdict(list)
    for c, start, end, _, kind, name, *_ in rows(path):
        first, stop = int(start)-1, int(end)
        prev = segments[c][-1][1] if segments[c] else 0
        if first != prev or stop <= first:
            raise ValueError(f"noncontiguous panel AGP at {c}:{start}")
        phase = None
        if kind not in ("N", "U"):
            phase = next((i for i, p in enumerate(prefixes) if name.startswith(p)), None)
        segments[c].append((first, stop, phase))
    if {s[2] for v in segments.values() for s in v if s[2] is not None} != {0, 1}:
        raise ValueError("panel AGP must contain both phase prefixes")
    return dict(segments)


def labelled(lines, panel, lengths):
    """Ignore words crossing a panel junction or lacking a component label."""
    k = None
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        c, x, name, y, word = line.split()
        x, y, size = int(x), int(y), int(word)
        if k is not None and k != size:
            raise ValueError("mixed marker lengths")
        k = size
        if x < 0 or x+size > lengths[c] or y < 0 or y+size > panel[name][-1][1]:
            raise ValueError(f"marker outside {c} or {name}")
        segments = panel[name]
        i = bisect_right(segments, (y+1,))-1
        _, end, phase = segments[i]
        if phase is None or y+size > end:
            continue
        yield c, x, size, phase


def tally(lines, panel, lengths, width):
    """One physical start position belongs to one window."""
    counts = defaultdict(dict)
    for c, x, _, phase in labelled(lines, panel, lengths):
        counts[c].setdefault(x//width, [0, 0])[phase] += 1
    if not counts:
        raise ValueError("no labelled markers")
    return counts


def consensus(a, b, total, minimum, fraction):
    if total < minimum:
        return "sparse"
    if a == b or max(a, b) < fraction*total:
        return "mixed"
    return "A" if a > b else "B"


def summarize(bins, minimum, fraction):
    a = sum(x > y for x, y in bins.values())
    b = sum(x < y for x, y in bins.values())
    return (consensus(a, b, len(bins), minimum, fraction), a, b, len(bins)-a-b,
            sum(x for x, y in bins.values()), sum(y for x, y in bins.values()))


def audit(prefix, counts, minimum, fraction, anchors, exclude=()):
    """Orient each set on other accepted core chains. Never score a shared chain."""
    placed = groups(prefix)
    stage = {r[0]: r[6] for r in rows(prefix+".margins.tsv")}
    data = rows(prefix+".decisions.tsv")
    if not placed or not data or set(stage) != {r[0] for r in data}:
        raise ValueError("inconsistent joint tables")
    stats = {c: summarize(counts.get(c, {}), minimum, fraction) for c in placed}
    pairs = defaultdict(set)
    votes = defaultdict(Counter)
    eligible = set()
    for c, _, k, g, status, *_ in data:
        if c not in placed:
            continue
        if placed[c] != (k, g):
            raise ValueError(f"inconsistent grouping for {c}")
        pairs[k].add(g)
        label = stats[c][0]
        if c not in exclude and status == "accepted" and stage[c] == "core" and label in ("A", "B"):
            votes[g][label] += 1
            eligible.add(c)

    def majority(v):
        return consensus(v["A"], v["B"], v["A"]+v["B"], anchors, fraction)

    for c, bp, k, g, status, *_ in data:
        if c not in placed or len(pairs[k]) != 2:
            continue
        rival, = pairs[k]-{g}
        label = stats[c][0]
        own = votes[g].copy()
        if c in eligible:
            own[label] -= 1
        other = votes[rival]
        home, away = majority(own), majority(other)
        oriented = {home, away} == {"A", "B"}
        call = label
        if label in ("A", "B"):
            call = ("support" if home == label else "opposite") if oriented else "unoriented"
        yield (c, bp, k, g, status, stage[c], *stats[c], own["A"], own["B"], other["A"], other["B"],
               home if oriented else ".", call)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("agp", type=Path)
    p.add_argument("hits", type=Path)
    p.add_argument("prefix")
    p.add_argument("--prefixes", nargs=2, default=("haplotype1-", "haplotype2-"))
    p.add_argument("--width", type=int, default=10000)
    p.add_argument("--windows", type=int, default=5)
    p.add_argument("--anchors", type=int, default=3)
    p.add_argument("--fraction", type=float, default=.8)
    p.add_argument("--exclude", help="chain IDs to withhold from orientation, one per line")
    p.add_argument("--bins", type=Path, help="optional per-window counts for sensitivity tests")
    args = p.parse_args()
    if min(args.width, args.windows, args.anchors) < 1 or not .5 < args.fraction <= 1:
        p.error("use positive sizes and a majority above one half")
    lengths = {r[0]: int(r[1]) for r in rows(args.prefix+".decisions.tsv")}
    panel = components(args.agp, args.prefixes)
    with gzip.open(args.hits, "rt") as f:
        counts = tally(f, panel, lengths, args.width)
    if args.bins:
        with args.bins.open("x") as f:
            for c in sorted(counts):
                for i, (a, b) in sorted(counts[c].items()):
                    print(c, i, a, b, sep="\t", file=f)
    excluded = set()
    if args.exclude:
        with open(args.exclude) as f:
            excluded = {line.strip() for line in f}
    print("chain", "bp", "set", "group", "status", "stage", "label", "windows_A", "windows_B", "tied",
          "hits_A", "hits_B", "own_A", "own_B", "rival_A", "rival_B", "expected", "call", sep="\t")
    for r in audit(args.prefix, counts, args.windows, args.fraction, args.anchors, excluded):
        print(*r, sep="\t")


if __name__ == "__main__":
    main()
