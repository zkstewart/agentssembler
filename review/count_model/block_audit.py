#!/usr/bin/env python3
"""Check an additive review change across two real_builds.py panels.

Run block_audit.py BUILDS.tsv PRIOR NOW. The adopted labels are comparators only.
"""
from collections import Counter, defaultdict
import gzip
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from pathlib import Path
import argparse

from adjudicate import groups, matching, outcome, rows
from bridge_targets import layout
from choose_bridges import count_spans, write_results


def geometry(work):
    lengths = {r[0]: int(r[1]) for r in rows(work/"12_broken/chains.fasta.fai")}
    overlaps = {frozenset((a, b)): int(n) for a, b, _, _, n in rows(work/"10_groups/end_links.tsv")}
    base = work/"12_shared/base.bridges.tsv"
    paths = rows(base if base.exists() else work/"12_shared/graph.bridges.tsv")
    saved = work/"13_scaffold/bridges"
    chosen = Counter((a, b, p) for a, b, _, p, *_ in rows(saved/"choices.tsv"))
    candidates = defaultdict(list)
    targets = {}
    n = Counter()
    for a, b, yes, p, *_ in paths:
        if yes != "yes":
            continue
        n["paths"] += 1
        name = f"{a}_{b}_{len(candidates[a, b])}"
        candidates[a, b].append(p.split(","))
        targets[name] = layout(lengths, overlaps, a, b, p.split(","), 30000, False)
        if not chosen[a, b, p]:
            continue
        chosen[a, b, p] -= 1
        n["ranked"] += 1
        t = layout(lengths, overlaps, a, b, p.split(","), 30000)
        n["original_possible"] += targets[name].possible(5000)
        n["extended_possible"] += t.possible(5000)
        n["invalid"] += t.graph != "known"
    if +chosen:
        raise ValueError(f"{work}: saved paths missing from graph")
    # Reuse the saved PAF to verify every candidate count and tie break.
    with TemporaryDirectory() as d:
        args = SimpleNamespace(out=Path(d), auditChoices=None)
        paf = saved/"reads.paf.gz"
        if (saved/"ids.txt").stat().st_size:
            with gzip.open(paf, "rt") as f:
                counts, witnesses = count_spans(f, targets, 2000, None)
        else:
            counts, witnesses = count_spans([], targets, 2000, None)
        write_results(args, candidates, targets, lengths, counts, witnesses)
        if (args.out/"choices.tsv").read_bytes() != (saved/"choices.tsv").read_bytes():
            raise ValueError(f"{work}: changed ranking on archived alignments")
    return n


def compare(work, prior, now):
    for suffix in (".tsv", ".chroms.tsv", ".margins.tsv", ".shared.tsv", ".dosage.tsv"):
        a, b = (Path(p+suffix) for p in (prior, now))
        if a.exists() != b.exists() or (a.exists() and a.read_bytes() != b.read_bytes()):
            raise ValueError(f"proposal changed at {b}")
    def read(p, name):
        f = Path(p+"."+name+".tsv")
        if not f.is_file():
            raise FileNotFoundError(f)
        return rows(f)
    def evidence(p):
        return Counter(tuple(r[1:]) for r in read(p, "review"))
    if evidence(prior) - evidence(now):
        raise ValueError(f"{now}: lost review evidence")
    before, after = (read(p, "decisions") for p in (prior, now))
    old = {r[0]: r for r in before}
    lengths = {r[0]: int(r[1]) for r in after}
    if not (len(before) == len(old) == len(lengths) == len(after) and old.keys() == lengths.keys()):
        raise ValueError(f"{now}: chain list changed")
    predicted, adopted = groups(now), groups(str(work/"10_groups/final"))
    if not predicted or not adopted:
        raise ValueError(f"{work}: missing labels")
    maps = [matching({c: g[i] for c, g in predicted.items()}, {c: g[i] for c, g in adopted.items()}, lengths)
            for i in (0, 1)]
    n = geometry(work)
    for p, suffix in ((prior, "before"), (now, "after")):
        cases = {r[0] for r in read(p, "review")}
        queue = read(p, "queue")
        if Counter(c for r in queue for c in r[-1].split(",")) != Counter(cases):
            raise ValueError(f"{p}: queue does not cover each case once")
        n["cases_"+suffix], n["queue_"+suffix] = len(cases), len(queue)
    for r in after:
        c, bp, _, _, status, case, reasons = r
        prev = old[c]
        if prev[:4] != r[:4] or set(prev[6].split(",")) - {"."} - set(reasons.split(",")):
            raise ValueError(f"{now}: changed proposal or lost warning on {c}")
        label = outcome(c, predicted, adopted, maps)
        if prev[4] != status:
            if (prev[4], status) != ("accepted", "review") or case not in cases:
                raise ValueError(f"{now}: unexpected change on {c}")
            n["added"] += 1
            n["added_bp"] += int(bp)
            n["added_"+label] += 1
            n["added_"+label+"_bp"] += int(bp)
        if status == "accepted" and label in ("phase", "set"):
            n[label+"_bp"] += int(bp)
    for r in read(now, "repeat_phase"):
        n["repeat_tested"] += 1
        if r[8] == "1":
            n["sensitive"] += 1
            n["sensitive_bp"] += int(r[1])
            n["sensitive_"+outcome(r[0], predicted, adopted, maps)] += 1
    return n


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("builds", "prior", "now"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    keys = ("cases_before cases_after queue_before queue_after added added_bp added_phase added_phase_bp "
            "added_same added_same_bp added_proposal_only added_proposal_only_bp phase_bp set_bp "
            "repeat_tested sensitive sensitive_bp sensitive_phase sensitive_same sensitive_proposal_only "
            "paths ranked original_possible extended_possible invalid").split()
    print("build", *keys, sep="\t")
    for name, work in rows(args.builds):
        counts = compare(Path(work), *(str(root/name/"now/groups") for root in (args.prior, args.now)))
        print(name, *(counts[k] for k in keys), sep="\t")
