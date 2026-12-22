"""Summarize sensitivity to marker length on the round 26 comparison cohort.

Usage: compare.py WORK PREFIX CALLS31 CALLS21 OUT
The adopted comparison is attached after computing the marker calls.
"""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from adjudicate import groups, matching, outcome, rows


def read(path):
    with open(path) as f:
        result = list(csv.DictReader(f, delimiter="\t"))
    indexed = {r["chain"]: r for r in result}
    if not indexed or len(indexed) != len(result):
        raise ValueError(f"empty or duplicate marker calls in {path}")
    return indexed


def compare(work, prefix, a, b, out):
    data = {r[0]: r for r in rows(prefix+".decisions.tsv")}
    lengths = {c: int(r[1]) for c, r in data.items()}
    proposed, adopted = groups(prefix), groups(str(work/"10_groups/final"))
    if not adopted or not proposed or a.keys() != b.keys():
        raise ValueError("need both groupings and matched calls")
    maps = [matching({c: g[i] for c, g in proposed.items()}, {c: g[i] for c, g in adopted.items()}, lengths)
            for i in (0, 1)]
    repeats = {r[0] for r in rows(prefix+".repeat_phase.tsv")}
    rescued = {r[0]: r[4] for r in rows(work/"10_groups/groups.rescued.tsv")}
    n = defaultdict(Counter)
    fields = "label windows_A windows_B tied hits_A hits_B expected call".split()
    out.mkdir()
    with (out/"human_v2.tsv").open("w") as f:
        print("chain", "bp", "set", "group", "stage", "repeat_tested", "rescue", "consensus",
              *(k+"_"+size for size in ("31", "21") for k in fields), sep="\t", file=f)
        for c in sorted(proposed, key=lambda x: (-lengths[x], x)):
            status = data[c][4]
            label = outcome(c, proposed, adopted, maps)
            focus = status == "accepted" and label == "phase"
            if c not in a:
                if focus:
                    raise ValueError(f"missing chain {c}")
                continue
            for row in (a[c], b[c]):
                if [row[k] for k in ("bp", "set", "group", "status")] != data[c][1:5]:
                    raise ValueError(f"stale calls for {c}")
            pair = a[c]["call"], b[c]["call"]
            result = pair[0] if pair[0] == pair[1] and pair[0] in ("support", "opposite") else "unclear"
            categories = [status, status+"_"+label]
            if c in repeats:
                categories.append("late_repeat")
            if "branched_phase" in data[c][6].split(","):
                categories.append("branched_phase")
            if focus:
                if c in repeats:
                    categories.append("disputed_repeat")
                if rescued.get(c) in ("arbitrary", "allele_of_arbitrary"):
                    categories.append("disputed_arbitrary")
                print(c, lengths[c], *proposed[c], a[c]["stage"], int(c in repeats), rescued.get(c, "."), result,
                      *(r[k] for r in (a[c], b[c]) for k in fields), sep="\t", file=f)
            for cat in categories:
                n[cat][result] += 1
                n[cat][result+"_bp"] += lengths[c]
    keys = "support opposite unclear support_bp opposite_bp unclear_bp".split()
    with (out/"summary.tsv").open("w") as f:
        print("subset", *keys, sep="\t", file=f)
        for cat, counts in sorted(n.items()):
            print(cat, *(counts[k] for k in keys), sep="\t", file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("prefix")
    p.add_argument("calls31")
    p.add_argument("calls21")
    p.add_argument("out", type=Path)
    args = p.parse_args()
    compare(args.work, args.prefix, read(args.calls31), read(args.calls21), args.out)
