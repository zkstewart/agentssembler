#!/usr/bin/env python3
"""Audit joint decisions on saved builds. Run after real_builds.py.

Usage: adjudicate.py BUILDS PANEL OUT
OUT must be separate from the builds. Extract stage 07 evidence first.
Later choices and edited group labels only enter the retrospective tables.
"""
import argparse
from collections import Counter, defaultdict
import gzip
from pathlib import Path
import subprocess
import sys

from real_builds import REPO, groups, matching, rows
from group_junctions import flip, write


def bridge_reads(work, lengths):
    """Replay the span test on the exact stage 08 target for each ranked path.

    The left flank includes sequence also present on the first path chain.
    The overlap on the right has already been trimmed from the right flank.
    Even an alignment extending beyond both overlaps may be nonunique.
    """
    root = work/"13_scaffold/bridges"
    choices = rows(root/"choices.tsv")
    if not choices:
        return
    candidates = defaultdict(list)
    base = work/"12_shared/base.bridges.tsv"
    for a, b, use, path, *_ in rows(base if base.exists() else work/"12_shared/graph.bridges.tsv"):
        if use == "yes":
            candidates[a, b].append(path)
    overlaps = {frozenset((a, b)): max(0, int(bp)) for a, b, _, _, bp in rows(work/"10_groups/end_links.tsv")}
    targets = {}
    for a, b, _, path, left, right, full, *_ in choices:
        name = f"{a}_{b}_{candidates[a,b].index(path)}"
        start = stop = min(30000, lengths[a[:-1]])
        prev = a
        for i, end in enumerate(path.split(",")):
            ov = overlaps.get(frozenset((prev, flip(end))), 0)
            if not i:
                outer = start-ov
            stop += max(0, lengths[end[:-1]]-ov)
            prev = end
        trim = overlaps.get(frozenset((prev, b)), 0)
        size = stop+min(30000, max(0, lengths[b[:-1]]-trim))
        targets[name] = (a, b, path, int(left), int(right), int(full), start, stop, outer, size)
    raw = Counter()
    distinct, beyond = defaultdict(set), defaultdict(set)
    with gzip.open(root/"reads.paf.gz", "rt") as f:
        for line in f:
            r = line.rstrip().split("\t", 12)
            key = r[5]
            if key not in targets or "tp:A:P" not in r[12].split("\t"):
                continue
            start, stop, outer, size = targets[key][-4:]
            if size != int(r[6]):
                raise ValueError(f"{work} {key}: target length mismatch")
            lo, hi = map(int, r[7:9])
            if lo <= start-2000 and hi >= stop+2000:
                raw[key] += 1
                if 20 <= int(r[11]) < 255:
                    distinct[key].add(r[0])
                    if lo <= outer-5000 and hi >= stop+5000:
                        beyond[key].add(r[0])
    for key, (a, b, path, left, right, full, start, stop, outer, size) in targets.items():
        if raw[key] != full:
            raise ValueError(f"{work} {key}: expected {full} spans, got {raw[key]}")
        yield (a, b, path, left, right, full, len(distinct[key]), len(beyond[key]),
               int(outer >= 5000 and size-stop >= 5000))


def adjacent(work):
    """Only identical chain IDs with both ends facing in the edited order."""
    ordered = defaultdict(list)
    for g, rank, c, strand, *_ in rows(work/"12_shared/order.tsv"):
        if rank != "." and strand in ("+", "-"):
            ordered[g].append((int(rank), c+strand))
    pairs = set()
    for group in ordered.values():
        group.sort()
        for (i, a), (j, b) in zip(group, group[1:]):
            if j == i+1:
                pairs.add(tuple(sorted((a, flip(b)))))
    return pairs


def outcome(c, predicted, adopted, maps):
    if c not in predicted or c not in adopted:
        return "proposal_only" if c in predicted else "adopted_only" if c in adopted else "neither"
    for i, name in enumerate(("set", "phase")):
        label = maps[i].get(predicted[c][i])
        if label is None:
            return "unmatched"
        if label != adopted[c][i]:
            return name
    return "same"


def audit(work, pre, out):
    data = rows(pre+".decisions.tsv")
    lengths = {r[0]: int(r[1]) for r in data}
    predicted, adopted = groups(pre), groups(str(work/"10_groups/final"))
    if not adopted or not predicted or lengths != {r[0]: int(r[1]) for r in rows(work/"12_broken/chains.fasta.fai")}:
        raise ValueError(f"{pre}: missing or inconsistent grouping")
    maps = [matching({c: g[i] for c, g in predicted.items()}, {c: g[i] for c, g in adopted.items()}, lengths)
            for i in (0, 1)]
    for required in ("12_shared/order.tsv", "12_shared/choices.tsv", "13_scaffold/bridges/choices.tsv"):
        if not (work/required).is_file():
            raise ValueError(f"{work}: missing {required}")
    table = Counter()
    table["queue"] = len(rows(pre+".queue.tsv"))
    order = adjacent(work)
    # The later arm assignment can use a different path on these same ends.
    # Keep copied chain IDs distinct and orient each path from the ranked end.
    chosen = {}
    for a, b, use, path, *reads in rows(work/"12_shared/choices.tsv"):
        if use == "yes":
            chosen[a, b] = path
            chosen[b, a] = ",".join(flip(e) for e in reversed(path.split(","))) if path != "." else "."
    later = {}
    with (out/"bridges.tsv").open("w") as f:
        print("#end_a end_b path left right full distinct20 beyond possible ordered later_path".replace(" ", "\t"), file=f)
        for a, b, path, left, right, full, distinct, beyond, possible in bridge_reads(work, lengths):
            key = tuple(sorted((a, b)))
            later[key] = full
            print(a, b, path, left, right, full, distinct, beyond, possible, int(key in order), chosen.get((a, b), "."), sep="\t", file=f)
            table["bridges"] += 1
            table["with_full"] += full > 0
            table["with_distinct"] += distinct > 0
            table["outer_possible"] += possible
            table["with_outer"] += beyond > 0
    views = defaultdict(list)
    ends = defaultdict(set)
    labels = {r[0]: r[2] for r in data}
    alternatives = set()
    for _, _, a, b, relation, graph, path, gap, gaps, t, _, _, _, retained, _, peak, bp, raw in rows(out/"groups.junctions.tsv"):
        if relation == "phase" and graph == "branched":
            alternatives.update([a[:-1], b[:-1]])
        if peak == "yes":
            table["peaks"] += 1
            if relation in ("set", "phase"):
                table["conflict_peaks"] += 1
                table["aligned_conflicts"] += int(bp) > 0
                table["ordered_conflicts"] += (a, b) in order
                table["linear_conflict_peaks"] += graph == "linear"
        for u, v in ((a, b), (b, a)):
            if graph == "linear":
                ends[u[:-1]].add(labels[v[:-1]])
            if graph != "." or peak == "yes" or gaps != ".":
                tag = f"{u}>{v}/{relation}/{graph}/{peak}"
                views[u[:-1]].append(tag)
    cases = set()
    with (out/"audit.tsv").open("w") as f:
        print("#chain bp case status reasons set groups adopted result split_check copy_check junctions ordered_peers ranked_full".replace(" ", "\t"), file=f)
        peers = defaultdict(list)
        for a, b in sorted(order):
            for u, v in ((a, b), (b, a)):
                peers[u[:-1]].append((v, str(later.get((a, b), "."))))
        shared = {c for c, _, g in rows(pre+".tsv") if g == "shared"}
        for c, bp, s, g, status, case, reasons in data:
            result = outcome(c, predicted, adopted, maps)
            if case != ".":
                cases.add(case)
            table["chains"] += 1
            table[status] += 1
            if result in ("set", "phase"):
                table[status+"_"+result+"_bp"] += int(bp)
            if "sole_allele" in reasons.split(","):
                table["sole_allele"] += 1
                table["sole_"+result] += 1
            if status == "accepted" and c in alternatives:
                table["branched_"+result] += 1
            split = len(ends[c]) > 1 or "crossing" in reasons.split(",")
            print(c, bp, case, status, reasons, s, g, ":".join(adopted.get(c, (".",))), result, int(split),
                  int(c in shared or "dosage" in reasons.split(",")), ",".join(views[c]) or ".",
                  ",".join(p[0] for p in peers[c]) or ".", ",".join(p[1] for p in peers[c]) or ".", sep="\t", file=f)
    table["cases"] = len(cases)
    return table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("builds", "panel", "out"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    builds = rows(a.builds)
    if not builds or len({n for n, _ in builds}) != len(builds):
        p.error("missing or duplicate builds")
    if any(Path(work).resolve() in a.out.resolve().parents for _, work in builds):
        p.error("write outside the saved builds")
    a.out.mkdir(parents=True, exist_ok=False)
    metrics = ("chains accepted review unplaced cases queue sole_allele sole_set sole_same sole_proposal_only "
               "accepted_set_bp accepted_phase_bp review_set_bp review_phase_bp branched_phase branched_same "
               "peaks conflict_peaks aligned_conflicts ordered_conflicts linear_conflict_peaks "
               "bridges with_full with_distinct outer_possible with_outer").split()
    print("build", *metrics, sep="\t")
    for n, directory in builds:
        if Path(n).name != n or n in (".", ".."):
            p.error("invalid build name")
        work, out = Path(directory), a.out/n
        out.mkdir()
        pre = str(a.panel/n/"now/groups")
        for table in ("decisions", "review"):
            (out/f"groups.{table}.tsv").write_bytes(Path(f"{pre}.{table}.tsv").read_bytes())
        evidence = out/"evidence.tsv"
        subprocess.run([sys.executable, Path(REPO)/"scripts/junction_evidence.py", work/"12_broken/chains.fasta.fai",
                        work/"12_broken/pairs.tsv.gz", work/"11_ont_chains/ont_vs_chains.paf.gz", evidence], check=True)
        write(str(out/"groups"), work/"10_groups/end_links.tsv", work/"10_groups/alleles.pairs.tsv", evidence)
        result = audit(work, pre, out)
        print(n, *(result[k] for k in metrics), sep="\t", flush=True)


if __name__ == "__main__":
    main()
