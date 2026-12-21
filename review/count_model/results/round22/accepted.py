#!/usr/bin/env python3
"""Measure coverage and errors of automatic placements on reciprocal exchanges.

Usage: accepted.py [workers] > acceptance.tsv
Round 21's panel plus extra seeds. Use the original scorer for whole-run
comparability. Independently label provisional groups and sets by reciprocal
length majorities of the placed chains. Count unmatched labels as unsafe.
Both copies count and each simulated chain has one known physical destination.
"""
import itertools
import multiprocessing
from pathlib import Path
import sys
import tempfile
from collections import Counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "round20"))
import real_like_cases as rl
sys.path.insert(0, str(HERE.parents[3] / "scripts"))
from count_decisions import matching


def one(case):
    ploidy, overhang, rate, seed = case
    opts = dict(over=3000000, tmin=300000, tmax=4000000) if overhang else {}
    with tempfile.TemporaryDirectory() as d:
        truth = rl.gen(d, ploidy=ploidy, chroms=6, seed=seed, mismap=rate, **opts, **rl.REAL)
        result = rl.tc.score(d, truth, rl.NEW, ploidy, 6, ((0, 0, 1, 0, 20000000),),
                             extra=("--endLinks", d + "/end_links"))
        if result is None:
            raise RuntimeError(f"failed case {case}")
        n, moved, rest, _ = result
        wrong = sum(b for r in (moved, rest) for k, b in r.items() if k not in ("unassigned", "right"))
        omitted = sum(r.get("unassigned", 0) for r in (moved, rest))
        passed = wrong == 0 and n == 6 and omitted < .02*6*30*ploidy
        with open(d + "/g.decisions.tsv") as f:
            rows = [line.split() for line in f if not line.startswith("#")]
        if set(truth) != {r[0] for r in rows} or len(rows) != len(truth):
            raise ValueError(case)
        lengths = {c: v[3]-v[2] for c, v in truth.items()}
        sets, groups = [matching({r[0]: r[1+i] for r in rows if r[4] != "unplaced"},
                                 {c: v[:i] for c, v in truth.items()}, lengths) for i in (1, 2)]
        bp = Counter()
        for c, _, chrom, group, status, *_ in rows:
            bp[status] += lengths[c]
            if status == "unplaced":
                continue
            for i, (label, mapping) in enumerate(((chrom, sets), (group, groups)), 1):
                if mapping.get(label) != truth[c][:i]:
                    bp[status + ("_unmatched" if label not in mapping else "_wrong")] += lengths[c]
                    break
        cases = {r[5] for r in rows if r[5] != "."}
        return (*case, int(passed), len(cases), *(bp[k] for k in METRICS))


METRICS = ("accepted", "accepted_wrong", "accepted_unmatched", "review", "review_wrong", "review_unmatched", "unplaced")

if __name__ == "__main__":
    print("ploidy", "overhang", "mismap", "seed", "pass", "cases", *(k+"_bp" for k in METRICS), sep="\t")
    cases = itertools.chain(itertools.product([2, 3], [0, 1], [.005, .01, .02, .05], range(1, 7)),
                            itertools.product([2, 3], [0, 1], [0, .005, .01], range(7, 19)))
    with multiprocessing.Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        for row in pool.imap(one, cases):
            print(*row, sep="\t", flush=True)
