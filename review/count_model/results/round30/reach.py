"""Estimate read length needed to observe marker pairs at each round 30 junction.

Usage: reach.py INPUT_DIRECTORY TARGET_DIRECTORY < READ_LENGTHS > reach.tsv
"""
from bisect import bisect_left
from pathlib import Path
import sys
from score import joins, positions, arm_markers, K, ANCHOR, SEPARATION


def extent(ordered):
    if not ordered:
        return None
    return next((p for p in ordered if abs(p-ordered[0]) >= SEPARATION), None)


def bounds(j, band, markers):
    lo, hi = getattr(j, band+"_start"), getattr(j, band+"_stop")
    intervals = [(lo-ANCHOR, hi+ANCHOR)]
    for k in K:
        left, right = arm_markers(j, band, k, markers[k])
        a, b = extent(left[::-1]), extent(right)
        if a is None or b is None:
            return None
        intervals.append((a, b+k))
    return max(y for x, y in intervals)-min(x for x, y in intervals)


def main(inputs, panel):
    lengths = sorted(map(int, sys.stdin))
    if not lengths:
        raise ValueError("expected read lengths")
    markers = {k: positions(inputs, k) for k in K}
    print("left", "right", "band", "aligned_bp", "marker_bp", "long_enough", "total", "longest", sep="\t")
    for j in joins(panel).values():
        for band in ("inner", "outer"):
            aligned = getattr(j, band+"_stop")-getattr(j, band+"_start")+2*ANCHOR
            span = bounds(j, band, markers)
            count = len(lengths)-bisect_left(lengths, span) if span is not None else 0
            print(j.left, j.right, band, aligned, span or ".", count, len(lengths), lengths[-1], sep="\t")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
