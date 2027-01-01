#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Rank candidate paths by the reads over the places where they differ, or audit them on extended targets.

Usage: choose_bridges.py bridges.tsv end_links.tsv chains.fasta ont_vs_chains.paf.gz reads outdir
  [--preset lr:hq] [--minimap2 minimap2] [--seqkit seqkit] [--agp chains.agp] [--auditChoices ranked/choices.tsv]

How paths are ranked: bubble_arms.py. Where another junction can take the same arm (the homolog's, mostly), and in a tangle, by the weaker
seam, then full reads, then length: only reads that reach an outer chain tell which haplotype an arm goes with. The seam counts in choices.tsv
are also for assign_arms2. --agp gives the unitig
names that settle a tie; without it chain names do. arms.tsv lists the paths that differ from the first by an insert of 50 bases or more:
end_a end_b first other first_bp other_bp places first_reads other_reads favours. *_bp: bases that only this path has; *_reads: reads over the
difference that fit this path; favours: first or other (3 reads or more and twice the other's), both, few; shared: ranked by the seams, as
another junction can take the same arm, and *_reads are then partly the other haplotype's.
For --auditChoices use a separate output directory. Recruit and remap across the
overlaps plus --flank outside each one. Write anchors.tsv for every candidate,
including alternative winners and distinct reads reaching both outer flanks.
Neither pass needs the read tools when there are no candidates or no local reads.
"""
import argparse
from collections import defaultdict
import gzip
import os
from pathlib import Path
import shlex
import subprocess

from bridge_targets import anchored, layout, opposite, sequence, windows
from bubble_arms import MOST, compare, favours, order, versions
from chainlib import stable_path


def rows(path):
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def build_targets(args, paths):
    pieces = {}
    with open(args.fasta) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                pieces[name] = []
            else:
                pieces[name].append(line.strip())
    for name in pieces:
        pieces[name] = "".join(pieces[name])
    lengths = {name: len(seq) for name, seq in pieces.items()}
    overlaps = {frozenset((x, y)): int(o) for x, y, _, _, o in rows(args.links)}
    ends = defaultdict(set)
    targets, rivals = {}, {}
    extended = args.auditChoices is not None
    with (args.out/"targets.fasta").open("w") as f:
        for (x, y), candidates in paths.items():
            for i, path in enumerate(candidates):
                name = f"{x}_{y}_{i}"
                if name in targets:
                    raise ValueError(f"duplicate bridge target {name}")
                target = layout(lengths, overlaps, x, y, path, args.flank, expanded=extended)
                targets[name] = target
                seq = sequence(pieces, x, y, path, target)
                print(">"+name, seq, sep="\n", file=f)
                if len(candidates) > 1:
                    rivals[name] = seq
                for c, interval in windows(lengths, x, y, path, target,
                                           legacy_flank=None if extended else args.flank):
                    ends[c].add(interval)
    return targets, ends, lengths, rivals


def shared(paths):
    """The junctions where a chain that only some of their paths have is in a path between two other ends too: both could be built with it"""
    users = defaultdict(set)
    for ends, candidates in paths.items():
        for path in candidates:
            for e in path:
                users[e[:-1]].add(ends)
    found = set()
    for ends, candidates in paths.items():
        chains = [{e[:-1] for e in path} for path in candidates]
        if any(not set(ends) & set(other) for c in set.union(*chains)-set.intersection(*chains) for other in users[c]):
            found.add(ends)
    return found


def rank(args, paths, targets, lengths, counts, rivals):
    """{junction: its paths by index, best first}, and the rows of arms.tsv. Junctions with one path are left out"""
    ranks, table, reads = {}, [], defaultdict(list)
    if rivals and (args.out/"reads.paf.gz").exists():
        with gzip.open(args.out/"reads.paf.gz", "rt") as f:
            for line in f:
                s = line.rstrip("\n").split("\t")
                if s[5] in rivals and "tp:A:P" in s[12:]:
                    reads[s[5]].append((int(s[7]), int(s[8]), next((t[5:] for t in s[12:] if t.startswith("cg:Z:")), "")))
    parts = defaultdict(list)
    for s in rows(args.agp) if args.agp else ():
        if s[4] == "W":
            parts[s[0]].append((s[5], s[8]))
    twice = shared(paths)
    for (x, y), candidates in paths.items():
        if len(candidates) < 2:
            continue
        names = [f"{x}_{y}_{i}" for i in range(len(candidates))]
        seams = [(min(counts[n][:2]), counts[n][2], sum(lengths[e[:-1]] for e in path)) for n, path in zip(names, candidates)]
        # From either end: which one comes first in the tables goes by chain names, and those can change
        keys = [min(stable_path(parts, p), stable_path(parts, [*map(opposite, reversed(p))])) for p in candidates]
        if len(candidates) > MOST or (x, y) in twice:
            ranks[x, y] = sorted(range(len(candidates)), key=lambda i: ([-n for n in seams[i]], keys[i]))
        if len(candidates) > MOST:
            print(f"{x} to {y}: {len(candidates)} paths, ranked by their seams", flush=True)
            continue
        # The same piece of both outer chains for all: a target reaches further into one where its path overlaps that chain further
        T = [targets[n] for n in names]
        start, stop = min(t.left_stop for t in T), min(t.size-t.right_start for t in T)
        cut = [(t.left_stop-start, t.right_start+stop) for t in T]
        seqs = [rivals[n][a:b] for n, (a, b) in zip(names, cut)]
        found, votes = compare(seqs, [[(u-a, v-a, c) for u, v, c in reads[n]] for n, (a, _) in zip(names, cut)],
                               args.minSide, args.minimap2, args.threads)
        if (x, y) not in twice:
            ranks[x, y] = order(found, votes, seams, keys)
        first = ranks[x, y][0]
        for k, a_bp, b_bp, n, a, b in versions(first, found, votes, len(candidates)):
            table.append((x, y, ",".join(candidates[first]), ",".join(candidates[k]), a_bp, b_bp, n, f"{a:g}", f"{b:g}", "shared" if (x, y) in twice else favours(a, b)))
    return ranks, table


def pipe(first, second, log):
    with log.open("w") as err:
        subprocess.run(["bash", "-o", "pipefail", "-c", first+" | "+second], check=True, stderr=err)


def recruit(args, ends):
    """The reads that touch the given stretches of the chains, to reads.fasta; False if there are none"""
    out = args.out
    ids = set()
    if ends:
        with gzip.open(args.paf, "rt") as f:
            for line in f:
                s = line.split("\t", 9)
                if s[5] in ends:
                    u, v = int(s[7]), int(s[8])
                    if any(u < stop and v > start for start, stop in ends[s[5]]):
                        ids.add(s[0])
    with (out/"ids.txt").open("w") as f:
        for read in sorted(ids):
            print(read, file=f)
    print(len(ids), "local reads", flush=True)
    if not ids:
        return False
    # Always extract from the current IDs. A previous failed mapping may
    # have left a different path panel in the output directory.
    part = out/"reads.fasta.part"
    pipe(shlex.join([args.seqkit, "grep", "-f", str(out/"ids.txt"), args.reads]),
         shlex.join([args.seqkit, "fq2fa", "-w", "0", "-o", str(part)]), out/"seqkit.log")
    os.replace(part, out/"reads.fasta")
    return True


def map_reads(args, ends):
    if not recruit(args, ends):
        return
    out = args.out
    paf = out/"reads.paf.gz"
    pipe(shlex.join([args.minimap2, "-I", "1000G", "-x", args.preset, "-c", "--secondary=no", "-t", str(args.threads),
                     str(out/"targets.fasta"), str(out/"reads.fasta")]),
         "gzip -1 > "+shlex.quote(str(paf)+".part"), out/"mm2.log")
    os.replace(str(paf)+".part", paf)
    with gzip.open(paf, "rt") as f:
        yield from f


def count_spans(lines, targets, side, anchor):
    counts = defaultdict(lambda: [0, 0, 0])
    witnesses = defaultdict(set)
    for line in lines:
        s = line.rstrip().split("\t", 12)
        if len(s) < 13 or "tp:A:P" not in s[12].split("\t"):
            continue
        name = s[5]
        t = targets[name]
        if int(s[6]) != t.size:
            raise ValueError(f"wrong target length for {name}")
        u, v = int(s[7]), int(s[8])
        left = u <= t.left_stop-side and v >= t.left_stop+side
        right = u <= t.right_stop-side and v >= t.right_stop+side
        counts[name][0] += left
        counts[name][1] += right
        counts[name][2] += left and right
        if anchor and anchored(t, s, anchor):
            witnesses[name].add(s[0])
    return counts, witnesses


def write_results(args, paths, targets, lengths, counts, witnesses, ranks={}):
    audit = args.auditChoices is not None
    if audit:
        ranked = {}
        for x, y, use, path, *_ in rows(args.auditChoices):
            if use != "yes":
                continue
            if (x, y) in ranked:
                raise ValueError(f"duplicate ranked junction at {x} to {y}")
            ranked[x, y] = path
        if set(ranked) != set(paths):
            raise ValueError("ranked junctions do not match the current bridges")
    output = args.out/("anchors.tsv" if audit else "choices.tsv")
    with open(str(output)+".part", "w") as out:
        if audit:
            print("#end_a", "end_b", "path", "ranked", "expanded_best", "graph", "left_bp", "right_bp",
                  "possible", "left_reads", "right_reads", "full_reads", "outer_reads", "target", sep="\t", file=out)
        else:
            print("#end_a", "end_b", "chosen", "path", "left_reads", "right_reads", "full_reads", "path_bp",
                  "alternatives", sep="\t", file=out)
        for (x, y), candidates in paths.items():
            scores = []
            for i, path in enumerate(candidates):
                name = f"{x}_{y}_{i}"
                c = counts[name]
                bp = sum(lengths[e[:-1]] for e in path)
                scores.append((min(c[:2]), c[2], bp, name, ",".join(path), c))
            if (x, y) in ranks:
                scores = [scores[i] for i in ranks[x, y]]
            else:
                scores.sort(key=lambda r: r[:3], reverse=True)
            _, _, bp, best, path, c = scores[0]
            if not audit:
                alt = ";".join(p+":"+"/".join(map(str, v)) for *_, p, v in scores[1:]) or "."
                print(x, y, "yes", path, *c, bp, alt, sep="\t", file=out)
                continue
            if ranked[x, y] not in {r[4] for r in scores}:
                raise ValueError(f"missing ranked path at {x} to {y}")
            # A query that spans competing paths cannot distinguish them.
            seen, ambiguous = set(), set()
            for _, _, _, name, _, _ in scores:
                ambiguous.update(seen & witnesses[name])
                seen.update(witnesses[name])
            for _, _, _, name, path, c in scores:
                t = targets[name]
                print(x, y, path, int(path == ranked[x, y]), int(name == best), t.graph,
                      max(0, t.left_start), t.size-t.right_stop, int(t.possible(args.anchor)),
                      *c, len(witnesses[name]-ambiguous), name, sep="\t", file=out)
    os.replace(str(output)+".part", output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("bridges", "links", "fasta", "paf", "reads"):
        p.add_argument(arg)
    p.add_argument("out", type=Path)
    p.add_argument("--flank", type=int, default=30000)
    p.add_argument("--minSide", type=int, default=2000)
    p.add_argument("--anchor", type=int, default=5000)
    p.add_argument("--auditChoices", type=Path)
    p.add_argument("--agp")
    p.add_argument("--threads", type=int, default=14)
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--seqkit", default="seqkit")
    p.add_argument("--preset", default="lr:hq")
    args = p.parse_args()
    if min(args.flank, args.minSide, args.anchor) < 1:
        p.error("flank, minSide and anchor must be positive")
    if args.auditChoices and (args.auditChoices.resolve().parent == args.out.resolve()
                              or (args.out/"choices.tsv").exists()):
        p.error("use a separate audit directory to preserve ranked targets")
    if not args.auditChoices and (args.out/"anchors.tsv").exists():
        p.error("use a separate ranking directory to preserve audit targets")
    args.out.mkdir(parents=True, exist_ok=True)
    paths = defaultdict(list)
    for x, y, sg, path, *_ in rows(args.bridges):
        if sg == "yes":
            paths[x, y].append(path.split(","))
    targets, ends, lengths, rivals = build_targets(args, paths)
    print(len(targets), "candidate paths,", len(paths), "junctions", flush=True)
    counts, witnesses = count_spans(map_reads(args, ends), targets, args.minSide,
                                     args.anchor if args.auditChoices else None)
    ranks, table = rank(args, paths, targets, lengths, counts, rivals)
    if not args.auditChoices:
        with open(args.out/"arms.tsv.part", "w") as f:
            print("#end_a", "end_b", "first", "other", "first_bp", "other_bp", "places", "first_reads", "other_reads", "favours", sep="\t", file=f)
            for row in table:
                print(*row, sep="\t", file=f)
        os.replace(args.out/"arms.tsv.part", args.out/"arms.tsv")
    write_results(args, paths, targets, lengths, counts, witnesses, ranks)


if __name__ == "__main__":
    main()
