"""Sparse late repeats with known phase and competing graph edges.

Run fork_cases.py OLD_GROUP_JOINT. The proposal files must match on every seed.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"tests"))
from test_units import CountModel


def sample(d, seed, ploidy, t):
    spans = [(k, h, 2*x, 2*x+2) for k in range(5) for h in range(ploidy) for x in range(10)]
    t.model(d, spans, 100, seed=seed, trans=.004)
    rng = np.random.default_rng(seed)
    true, hits = {}, Counter()
    with open(d+"/links.tsv", "a") as links, open(d+"/fai", "a") as lengths, \
            open(d+"/repeat", "w") as repeats, open(d+"/ends", "w") as ends, open(d+"/connectors", "w") as connectors:
        for i in range(100):
            c, b = f"r{i:02d}", f"b{i:02d}"
            print(c, 30000, sep="\t", file=lengths)
            print(b, 30000, sep="\t", file=lengths)
            print(c, 30000, 0.9, sep="\t", file=repeats)
            print(b, file=connectors)
            # An even mix of correct and incorrect links for the initial trial.
            # Reserve fresh seeds with varied phases and 10% incorrect links.
            phase = 0 if seed <= 16 else i % ploidy
            error = i % 2 if seed <= 16 else int(i % 10 == i//10)
            target = (phase + error) % ploidy
            true[c] = f"c{10*phase:03d}"
            print(c+"+", f"c{10*target+i//2%10:03d}-", 0, "NA", 10000, sep="\t", file=ends)
            print(c+"+", b+"-", 0, "NA", 15000, sep="\t", file=ends)
            n = 1+(i//2)%5 if seed <= 16 else 1+(i//10)%5
            for _ in range(n):
                j = int(rng.integers(0, 10))
                peer = (phase + int(rng.random() < .15)) % ploidy
                hits[c, 10*peer+j] += 1
        for (c, j), v in hits.items():
            print(c, f"c{j:03d}", v, sep="\t", file=links)
    return true, hits


def compare(d, seed, ploidy, baseline):
    t = CountModel()
    true, hits = sample(d, seed, ploidy, t)
    def run(script, tag):
        prefix = d+"/"+tag
        t.py(script, d+"/links.tsv", d+"/alleles", d+"/fai", prefix, "--chroms", 5, "--ploidy", ploidy,
             "--repeat", d+"/repeat", "--connectors", d+"/connectors", "--endLinks", d+"/ends")
        return {r[0]: r for r in t.rows(prefix+".decisions.tsv")}
    old = run(baseline, "old")
    new = run(ROOT/"scripts/group_joint.py", "now")
    for suffix in (".tsv", ".chroms.tsv", ".margins.tsv"):
        t.assertEqual(Path(d+"/old"+suffix).read_bytes(), Path(d+"/now"+suffix).read_bytes())
    # Verify that each anchor group identifies exactly one generating phase.
    labels = [old[f"c{10*i:03d}"][3] for i in range(5*ploidy)]
    t.assertEqual(len(set(labels)), len(labels))
    for i, label in enumerate(labels):
        for j in range(10):
            t.assertEqual(old[f"c{10*i+j:03d}"][3], label)
    out = Counter()
    for c, anchor in true.items():
        if old[c][4] != "accepted":
            t.assertNotEqual(new[c][4], "accepted")
            continue
        status = "right" if old[c][3] == old[anchor][3] else "wrong"
        out["before_"+status] += 1
        if new[c][4] == "accepted":
            out["after_"+status] += 1
            continue
        t.assertEqual(new[c][6], "branched_phase")
        same = sum(v for (x, j), v in hits.items() if x == c and old[f"c{j:03d}"][3] == old[c][3])
        other = sum(v for (x, j), v in hits.items() if x == c and old[f"c{j:03d}"][3] != old[c][3])
        if same > other:
            out["would_restore_"+status] += 1
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline")
    args = parser.parse_args()
    keys = "before_right before_wrong after_right after_wrong would_restore_right would_restore_wrong".split()
    print("ploidy", "seed", "wrong_link_pct", *keys, sep="\t")
    for ploidy in (2, 3):
        for seed in range(1 if ploidy == 2 else 17, 33):
            with tempfile.TemporaryDirectory() as d:
                n = compare(d, seed, ploidy, args.baseline)
                print(ploidy, seed, 50 if seed <= 16 else 10, *(n[k] for k in keys), sep="\t")
