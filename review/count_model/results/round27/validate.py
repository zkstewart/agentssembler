#!/usr/bin/env python3
"""Check marker direction at AGP joins and repeat the chain audit at full density.

Run compare.py first. Supply the two sampled *.windows files as DIR/{31,21}.windows.
Without --dense print the list of query chains for the focused FASTA. With --dense
also read DIR/target{31,21}.windows and write the two validation tables.
"""
import argparse
from pathlib import Path
from compare import read, rows
from marker_phase import audit, summarize
from phase_switch import joins


def windows(path):
    bins = {}
    for c, i, a, b in rows(path):
        bins.setdefault(c, {})[int(i)] = (int(a), int(b))
    return bins


def sides(bins, stop, k):
    # Conservative for all marker starts in a bin, even at an exact bin edge.
    left = {i: v for i, v in bins.items() if (i+1)*10000+k-1 <= stop}
    right = {i: v for i, v in bins.items() if i*10000 >= stop}
    return [summarize(part, 5, .8)[:4] for part in (left, right)]


def check_joins(agp, prior, now, scans, out):
    cuts = joins(agp, {c: int(r[1]) for c, r in prior.items()})
    warnings = {}
    for _, kind, affected, detail, _ in rows(now+".review.tsv"):
        if kind == "phase_switch":
            c = affected.split("=")[0]
            warnings[c] = int(detail.split()[2]), detail
    eligible = {c for c in cuts if prior[c][4] == "accepted" and c in scans[31][1]}
    if warnings.keys()-eligible:
        raise ValueError("missing switch candidate")
    with (out/"joins.tsv").open("x") as f:
        print("chain", "bp", "set", "join_bp", "warned", "expected", "marker_switch", "direction_check",
              *(f"{side}_{key}_{k}" for k in scans for side in ("left", "right")
                for key in ("phase", "A", "B", "tie")), "evidence", sep="\t", file=f)
        for c in sorted(eligible):
            target, evidence = warnings.get(c, (None, "."))
            if target is not None and target not in cuts[c]:
                raise ValueError(f"invalid join {c}")
            for cut in cuts[c]:
                a, b, x, y = [side for k, (bins, _) in scans.items() for side in sides(bins.get(c, {}), cut, k)]
                switched = {a[0], b[0]} == {"A", "B"} and (a[0], b[0]) == (x[0], y[0])
                flagged = cut == target
                if not switched and not flagged:
                    continue
                expected = scans[31][1][c]["expected"]
                direction = "."
                if flagged and switched and expected in ("A", "B") and scans[21][1][c]["expected"] == expected:
                    own, other = map(int, evidence.split("left ")[1].split(",")[0].split("/"))
                    direction = "agree" if (own > other) == (a[0] == expected) else "differ"
                print(c, *prior[c][1:3], cut, int(flagged), expected, int(switched), direction,
                      *a, *b, *x, *y, evidence if flagged else ".", sep="\t", file=f)
    print(len(eligible), "eligible chains,", sum(len(cuts[c]) for c in eligible), "joins")
    return {r[0] for r in rows(out/"joins.tsv")[1:]}


def validate(args):
    prior = {r[0]: r for r in rows(args.prefix+".decisions.tsv")}
    disputed = read(args.out/"human_v2.tsv")
    sampled = {k: read(args.directory/f"{k}.calls") for k in (31, 21)}
    focus = set(disputed)
    focus.update(c for c, r in prior.items() if "branched_phase" in r[6].split(","))
    focus.update(c for c, r in sampled[31].items() if r["status"] == "accepted" and r["call"] == "opposite")
    if not args.dense:
        print(*sorted(focus), sep="\n")
        return
    scans = {k: (windows(args.directory/f"{k}.windows"), data) for k, data in sampled.items()}
    candidates = check_joins(args.work/"12_broken/chains.agp", prior, args.now, scans, args.out)
    now = {r[0]: r for r in rows(args.now+".decisions.tsv")}
    results = {}
    for k, (bins, calls) in scans.items():
        # A group orientation driven by the problematic chains themselves
        # would make the direction check circular.
        excluded = focus | candidates
        for row in audit(args.prefix, bins, 5, .8, 3, excluded):
            c = row[0]
            if c in excluded and row[-2] != calls[c]["expected"]:
                raise ValueError(f"orientation depends on tested chains in {c}")
        dense = windows(args.directory/f"target{k}.windows")
        if dense.keys()-focus:
            raise ValueError("unexpected focused chain")
        for c in focus:
            full = dense.get(c, {})
            for i, pair in bins.get(c, {}).items():
                if any(a > b for a, b in zip(pair, full.get(i, (0, 0)))):
                    raise ValueError(f"missing sampled markers in {c}")
            bins[c] = full
        results[k] = {r[0]: r for r in audit(args.prefix, bins, 5, .8, 3, excluded)}
    with (args.out/"dense.tsv").open("x") as f:
        print("chain", "bp", "set", "group", "cohort", "current", "reasons", "consensus",
              *(f"{key}_{k}" for k in scans for key in "phase A B tied hits_A hits_B expected call".split()),
              sep="\t", file=f)
        for c in sorted(focus):
            name = ("disputed" if c in disputed else
                    "branch" if "branched_phase" in prior[c][6].split(",") else "other_opposite")
            a, b = (v[c] for v in results.values())
            call = a[-1] if a[-1] == b[-1] and a[-1] in ("opposite", "support") else "unclear"
            print(c, *prior[c][1:4], name, now[c][4], now[c][6], call,
                  *(v for r in (a, b) for v in (*r[6:12], *r[-2:])), sep="\t", file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("prefix")
    p.add_argument("now")
    p.add_argument("directory", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--dense", action="store_true")
    validate(p.parse_args())
