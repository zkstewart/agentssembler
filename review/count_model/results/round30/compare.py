"""Compare edit counts on identical query intervals across all four paths of a reciprocal pair.

Usage: compare.py TARGET_DIRECTORY MAPPING_DIRECTORY > competition.tsv
"""
from collections import Counter, defaultdict
from pathlib import Path
import sys
from score import ANCHOR, blocks, joins, spans


def comparisons(targets, path):
    data = defaultdict(lambda: defaultdict(list))
    with path.open() as f:
        for line in f:
            v = line.rstrip().split("\t")
            j = targets[v[5]]
            start, end = int(v[7]), int(v[8])
            if int(v[6]) != j.size:
                raise ValueError("stale target")
            if start > j.inner_start-ANCHOR or end < j.inner_stop+ANCHOR:
                continue
            tags = {t[:2]: t[5:] for t in v[12:]}
            match, _, gap = blocks(tags["cg"], start, end, int(v[3])-int(v[2]))
            if spans(match, j.inner_start, j.inner_stop):
                data[v[0]][j.name].append((tuple(v[1:5]), int(tags["NM"]), gap))
    return data


def profile(rows, paths):
    """Each row is one spelling. Discard clipped, duplicated or missing competitors."""
    if any(len(row.get(name, ())) != 1 for row in rows for name in paths):
        return None
    if len({row[name][0][0] for row in rows for name in paths}) != 1:
        return None
    output = []
    for row in rows:
        edits = [row[name][0][1] for name in paths]
        best = min(edits)
        delta = [n-best for n in edits]
        gapped = any(row[name][0][2] >= ANCHOR for name, d in zip(paths, delta) if not d)
        output.append((tuple(delta), gapped))
    return tuple(output)


def result(values, paths):
    top = [tuple(i for i, d in enumerate(delta) if d == 0) for delta, gap in values]
    if any(gap for delta, gap in values):
        return "gapped_best", "."
    if len(set(top)) > 1:
        return "changes", "."
    if len(top[0]) != 1:
        return "tie", "."
    return paths[top[0][0]], min(sorted(delta)[1] for delta, gap in values)


def main(panel, folder):
    targets = joins(panel)
    modes = ("upstream", "downstream", "connector")
    comp = [comparisons(targets, folder/(m+".paf")) for m in modes]
    reads = set.union(*(set(r) for r in comp))
    print("a", "b", "panels", "best", "margin", "delta_AA_AB_BA_BB", "reads", sep="\t")
    for j in targets.values():
        a, b = j.left, j.right
        if a >= b:
            continue
        paths = [x+"_"+y for x in (a, b) for y in (a, b)]
        panels = [(m, [r]) for m, r in zip(modes, comp)]
        for mode, subset in panels + [("all", comp)]:
            counts = Counter()
            for read in reads:
                rows = [r.get(read, {}) for r in subset]
                if not any(name in row for row in rows for name in paths):
                    continue
                values = profile(rows, paths)
                if values is None:
                    counts["incomplete", ".", "."] += 1
                else:
                    delta = "/".join(",".join(map(str, d)) for d, gap in values)
                    counts[(*result(values, paths), delta)] += 1
            for key, n in sorted(counts.items()):
                print(a, b, mode, *key, n, sep="\t")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
