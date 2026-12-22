#!/usr/bin/env python3
"""Audit previously accepted phase disagreements and late repeats on a saved build.

Usage: phase_contacts.py WORK PRIOR_PREFIX NOW_PREFIX > contacts.tsv
Use unique stage 06 pairs and the marginal stage of each placement. Only contacts
between two late chains were absent from both individual phase comparisons.
The fit still uses the chain totals. This is a sensitivity test within one library.
"""
import argparse
from collections import Counter, defaultdict
import gzip
from pathlib import Path

from adjudicate import groups, matching, outcome, rows


def counts(work, selected, eligible, lengths, proposed):
    """Exclude every reported allele and direct end link, even below fit thresholds."""
    skip = set()
    for filename, ends in (("alleles.pairs.tsv", False), ("end_links.tsv", True)):
        path = work/"10_groups"/filename
        if not path.is_file():
            raise FileNotFoundError(path)
        for a, b, *_ in rows(path):
            if ends:
                a, b = a[:-1], b[:-1]
            skip.update(((a, b), (b, a)))
    peers = defaultdict(Counter)
    with gzip.open(work/"12_broken/pairs.tsv.gz", "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, x, b, y, *_ = line.split()
            if a == b or (a not in selected and b not in selected) or (a, b) in skip:
                continue
            for c, pos, w in ((a, x, b), (b, y, a)):
                if c in selected and w in eligible and proposed[c][0] == proposed[w][0]:
                    quarter = 4*(int(pos)-1)//lengths[c]
                    if not 0 <= quarter < 4:
                        raise ValueError(f"{c} coordinate outside chain")
                    peers[c][w, quarter] += 1
    return peers


def audit(work, prior, now):
    d = {r[0]: r for r in rows(prior+".decisions.tsv")}
    updated = {r[0]: r for r in rows(now+".decisions.tsv")}
    margins = {r[0]: r for r in rows(prior+".margins.tsv")}
    lengths = {c: int(r[1]) for c, r in d.items()}
    predicted, adopted = groups(prior), groups(str(work/"10_groups/final"))
    if (not adopted or predicted != groups(now) or d.keys() != updated.keys()
            or lengths != {r[0]: int(r[1]) for r in rows(work/"12_broken/chains.fasta.fai")}):
        raise ValueError("need unchanged proposals and chain lengths")
    maps = [matching({c: g[i] for c, g in predicted.items()}, {c: g[i] for c, g in adopted.items()}, lengths)
            for i in (0, 1)]
    labels = {c: outcome(c, predicted, adopted, maps) for c in predicted}
    accepted = {c for c in predicted if d[c][4] == "accepted"}
    repeat = {r[0] for r in rows(prior+".repeat_phase.tsv")}
    low_repeat = {r[0] for r in rows(work/"10_groups/chain_repeat.tsv") if float(r[2]) <= .5}
    rescued = {r[0]: r[4] for r in rows(work/"10_groups/groups.rescued.tsv")}
    selected = {c for c in accepted if labels[c] == "phase" or c in repeat or updated[c][4] == "review"}
    eligible = {c for c in accepted if updated[c][4] == "accepted" and margins[c][6] in ("core", "after")}
    peers = counts(work, selected, eligible, lengths, predicted)
    by_set = defaultdict(set)
    for k, g in predicted.values():
        by_set[k].add(g)
    print("chain", "bp", "set", "group", "rival", "stage", "repeat_tested", "comparison", "rescue_call",
          "now", "core_same", "core_rival", "late_same", "late_rival", "late_same_peers", "late_rival_peers",
          "same_minus_top_peer", "same_minus_top_quarter", "late_low_repeat_same", "late_low_repeat_rival",
          "late_agreed_same", "late_agreed_rival", "core_agreed_same", "core_agreed_rival",
          "late_low_agreed_same", "late_low_agreed_rival", sep="\t")
    for c in sorted(selected, key=lambda c: (-lengths[c], c)):
        k, group = predicted[c]
        for rival in sorted(by_set[k]-{group}):
            core, late, quarter = Counter(), defaultdict(Counter), Counter()
            low, agreed, agreed_core, low_agreed = Counter(), Counter(), Counter(), Counter()
            for (w, q), n in peers[c].items():
                g = predicted[w][1]
                if margins[w][6] == "core":
                    core[g] += n
                    if labels[w] == "same":
                        agreed_core[g] += n
                else:
                    late[g][w] += n
                    if w in low_repeat:
                        low[g] += n
                        if labels[w] == "same":
                            low_agreed[g] += n
                    if labels[w] == "same":
                        agreed[g] += n
                    if g == group:
                        quarter[q] += n
            same = sum(late[group].values())
            print(c, lengths[c], k, group, rival, margins[c][6], int(c in repeat), labels[c], rescued.get(c, "."),
                  updated[c][4], core[group], core[rival], same, sum(late[rival].values()),
                  len(late[group]), len(late[rival]), same-max(late[group].values(), default=0),
                  same-max(quarter.values(), default=0), low[group], low[rival],
                  agreed[group], agreed[rival], agreed_core[group], agreed_core[rival],
                  low_agreed[group], low_agreed[rival], sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("prior")
    parser.add_argument("now")
    args = parser.parse_args()
    audit(args.work, args.prior, args.now)
