"""Evaluate competitive alignments to round 30 paths. Output only aggregate counts.

Usage: score.py INPUT_DIRECTORY TARGET_DIRECTORY ALIGNMENT_DIRECTORY > summary.tsv
"""
from bisect import bisect_left
from collections import defaultdict
import gzip
from pathlib import Path
import re
import sys
from targets import Join, WIDTH, table

K = (31, 21)
OPS = re.compile(r"(\d+)([=XID])")
ANCHOR = 2000
SEPARATION = 100


def joins(path):
    return {row["name"]: Join(row["name"], row["left"], row["right"],
                              *[int(row[k]) for k in list(Join.__annotations__)[3:]])
            for row in table(path/"joins.tsv")}


def positions(directory, k):
    """Offsets in intact windows, before translating the right arm to each path."""
    pos = defaultdict(list)
    cuts = {r["#chain"]: int(r["cut_bp"]) for r in table(directory/"breaks.tsv")}
    with gzip.open(directory/f"{k}.pos.gz", "rt") as f:
        for line in f:
            c, x, u, y, size = line.split()
            if c != u or int(x)+cuts[c]-WIDTH != int(y) or int(size) != k or not 0 <= int(x) <= 2*WIDTH-k:
                raise ValueError("stale singleton coordinates")
            pos[c].append(int(x))
    return {c: sorted(v) for c, v in pos.items()}


def arm_markers(j, band, k, pos):
    lo, hi = getattr(j, band+"_start"), getattr(j, band+"_stop")
    shift = j.gap+j.restore
    a = [x for x in pos.get(j.left, ()) if x+k <= lo]
    b = [x+shift for x in pos.get(j.right, ()) if x+shift >= hi]
    return a, b


def blocks(cigar, start, end, query):
    """Return aligned and exact intervals, plus the largest gap in the alignment."""
    used = gap = span = 0
    match, exact = [], []
    for token in OPS.finditer(cigar):
        n, op = int(token[1]), token[2]
        if n == 0 or token.start() != used:
            raise ValueError("expected --eqx CIGAR")
        used = token.end()
        if op in "=X":
            match.append((start, start+n))
            if op == "=":
                exact.append((start, start+n))
        else:
            gap = max(gap, n)
        if op != "I":
            start += n
        if op != "D":
            span += n
    if used != len(cigar) or start != end or span != query:
        raise ValueError("inconsistent alignment")
    return match, exact, gap


def spans(match, lo, hi):
    before = sum(max(0, min(y, lo)-x) for x, y in match)
    after = sum(max(0, y-max(x, hi)) for x, y in match)
    return min(before, after) >= ANCHOR


def support(exact, sites, k):
    """A single variant can supply many overlapping words. Require separated starts for two."""
    first = None
    for x, y in exact:
        if y-x < k:
            continue
        i = bisect_left(sites, x)
        if i < len(sites) and sites[i]+k <= y:
            if first is None:
                first = sites[i]
            last = sites[bisect_left(sites, y-k+1, lo=i)-1]
            if last-first >= SEPARATION:
                return 2
    return int(first is not None)


def audit(paf, targets, markers):
    evidence = defaultdict(lambda: defaultdict(set))
    links = defaultdict(set)
    sites = {(name, band, k): arm_markers(j, band, k, markers[k])
             for name, j in targets.items() for band in ("inner", "outer") for k in K}
    with open(paf) as f:
        for line in f:
            fields = line.rstrip().split("\t")
            name, length, start, end = fields[5:9]
            j = targets[name]
            if int(length) != j.size:
                raise ValueError("incorrect path length")
            start, end = int(start), int(end)
            if start > j.inner_start-ANCHOR or end < j.inner_stop+ANCHOR:
                continue
            tags = {s[:2]: s[5:] for s in fields[12:]}
            read = fields[0]
            high = tags["tp"] == "P" and 20 <= int(fields[11]) < 255
            match, exact, gap = blocks(tags["cg"], start, end, int(fields[3])-int(fields[2]))
            for band in ("inner", "outer"):
                lo, hi = getattr(j, band+"_start"), getattr(j, band+"_stop")
                if not spans(match, lo, hi):
                    continue
                hits = evidence[name, band]
                hits["aligned"].add(read)
                if gap >= ANCHOR:
                    continue
                hits["continuous"].add(read)
                if high:
                    hits["q20"].add(read)
                strong = True
                for k in K:
                    n = min(support(exact, side, k) for side in sites[name, band, k])
                    if n:
                        hits["one"+str(k)].add(read)
                    if n == 2:
                        hits["two"+str(k)].add(read)
                    else:
                        strong = False
                if strong:
                    hits["both"].add(read)
                    links[band, read].add(name)
                    if high:
                        hits["high_both"].add(read)
    for name in targets:
        for band in ("inner", "outer"):
            hits = evidence[name, band]
            hits["exclusive"] = {r for r in hits["high_both"] if links[band, r] == {name}}
    return evidence


def main(directory, panel, mappings):
    targets = joins(panel)
    markers = {k: positions(directory, k) for k in K}
    modes = ("upstream", "downstream", "connector")
    results = {m: audit(mappings/(m+".paf"), targets, markers) for m in modes}
    cols = "aligned continuous q20 one31 two31 one21 two21 both high_both exclusive".split()
    print("mode", "left", "right", "band", "interval_bp", "ungapped_bp", *cols, sep="\t")
    for name, j in targets.items():
        for band in ("inner", "outer"):
            width = getattr(j, band+"_stop")-getattr(j, band+"_start")
            for m in (*modes, "all"):
                def count(key):
                    if m == "all":
                        return len(set.intersection(*(d[name, band][key] for d in results.values())))
                    return len(results[m][name, band][key])
                print(m, j.left, j.right, band, width, width+2*ANCHOR, *map(count, cols), sep="\t")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
