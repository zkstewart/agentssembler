#!/usr/bin/env python3
"""Stress-test a single graph join with known contact preferences."""
from collections import Counter
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4]/"scripts"))
from phase_switch import strongest


def trial(rng, ploidy, mode, depth):
    # Eight distinct peers per group. A contact hits a member of the
    # intended group 90% of the time except under the balanced null.
    groups = {i: i//8 for i in range(8*ploidy)}
    sides = []
    for side in range(2):
        hits = Counter()
        for _ in range(depth):
            group = side if mode == "switch" else 0
            if mode == "balanced":
                group = rng.randrange(ploidy)
            elif rng.random() < .1:
                group = (group+rng.randrange(1, ploidy)) % ploidy
            hits[group*8+rng.randrange(8)] += 1
        sides.append(hits)
    if mode == "one_peer":
        sides[1][8] += depth*5
    best = strongest([100], sides, 0, groups, 3.)
    return None if best is None else best[2]


if __name__ == "__main__":
    print("ploidy", "contacts_per_side", "mode", "trials", "flagged", "wrong_rival_at_switch", sep="\t")
    for ploidy in (2, 3):
        for depth in (10, 50):
            for mode in ("constant", "balanced", "one_peer", "switch"):
                rng = random.Random(27)
                counts = Counter(trial(rng, ploidy, mode, depth) for _ in range(1000))
                print(ploidy, depth, mode, 1000, 1000-counts[None],
                      counts[2] if mode == "switch" else ".", sep="\t")
