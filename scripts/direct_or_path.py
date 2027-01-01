#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Where two chain ends have a graph link the builder joins (>= --minOverlap) and a path through further chains too: the reads for each way.

build_scaffolds.py takes the link before the path, whatever the reads say. The read column of end_links.tsv cannot judge it: a read over a
graph overlap fits one of the two chains whole, so that column is 0 at good links as well. Here both ways are written out with the same flanks,
the reads near them are mapped to each by itself, and a read counts for a way if it crosses a seam there with --side bp on each side and its alignment
scores over --margin more than on the other way (two differences). MAPQ would not do: with a copy in tandem, reads that fit one way better still get a low one. The path is the one that choose_bridges.py ranked first. The two sides of a unitig cut (--cutLinks) were one unitig, and are passed over. A link given by hand (overlap:N) is
not in end_links.tsv and so not here: the report lists those over a ranked path.

Output: end_a end_b link_bp path path_bp added_bp link_reads left_reads right_reads link_all left_all right_all favours
  added_bp   how much longer the scaffold is by the path
  *_reads    reads that fit this way better: over the link; on the path, where end a's chain stops and where end b's begins. *_all: with those that fit both ways alike
  favours    path or link: at least 3 reads (at both places), and the other way has at most half as many; both; few (neither way has 3); . = not counted
The table is written before the reads are mapped too, with . for the counts, so the pairs are named if that fails.

Usage: direct_or_path.py bridges.tsv end_links.tsv chains.fasta ont_vs_chains.paf.gz reads outdir --ranked choices.tsv --out direct.tsv
         [--cutLinks cut_links.tsv] [--preset lr:hq] [--minimap2 minimap2] [--seqkit seqkit]
"""
import argparse
from collections import defaultdict
import gzip
import os
from pathlib import Path
import subprocess

from bridge_targets import opposite
from chainlib import is_cut, read_cut_links
from choose_bridges import recruit, rows

HEAD = ("#end_a", "end_b", "link_bp", "path", "path_bp", "added_bp", "link_reads", "left_reads", "right_reads",
        "link_all", "left_all", "right_all", "favours")


def favours(link, left, right, least=3):
    path = min(left, right)
    if max(link, path) < least:
        return "few"
    return "path" if path >= 2*link else "link" if link >= 2*path else "both"


def pairs(args):
    """(end a, end b, link bp, path) for each two ends of one group with a link and a path"""
    overlaps = {frozenset((x, y)): int(o) for x, y, _, _, o in rows(args.links)}
    cut = read_cut_links(args.cutLinks)
    ranked = {(r[0], r[1]): r[3] for r in rows(args.ranked) if r[2] == "yes"}
    found = {}
    for x, y, same, path, *_ in rows(args.bridges):
        n = overlaps.get(frozenset((x, y)), -1)
        if same == "yes" and n >= args.minOverlap and not is_cut(x, y, cut):
            found.setdefault((x, y), (n, ranked.get((x, y), path).split(",")))
    return [(x, y, n, path) for (x, y), (n, path) in found.items()], overlaps


def sequences(fasta, names):
    """The sequences of the named chains only"""
    seqs, keep = defaultdict(list), None
    with open(fasta) as f:
        for line in f:
            if line[0] == ">":
                keep = line[1:].split()[0]
                keep = keep if keep in names else None
            elif keep:
                seqs[keep].append(line.strip())
    return {c: "".join(v) for c, v in seqs.items()}


def write_out(seqs, overlaps, x, y, link, path, flank):
    """Both ways with the same flanks, (sequence, seams), and the stretches of chain whose reads are wanted"""
    tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")

    def out_of(end):      # the chain, read towards this end
        return seqs[end[:-1]] if end[-1] == "+" else seqs[end[:-1]].translate(tr)[::-1]
    a, b = out_of(x), out_of(opposite(y))
    cuts = [max(0, overlaps.get(frozenset(k), 0)) for k in zip((x, *path), (*map(opposite, path), y))]
    left = a[-(flank+max(link, cuts[0])):]
    right = b[:flank+max(link, cuts[-1])]
    mid = "".join(out_of(e)[n:] for e, n in zip(path, cuts))
    ends = [(x, len(left)), (y, len(right)), *((e, len(seqs[e[:-1]])) for e in path)]
    spans = [(e[:-1], (len(seqs[e[:-1]])-n, len(seqs[e[:-1]])) if e[-1] == "+" else (0, n)) for e, n in ends]
    return (left+right[link:], [len(left)]), (left+mid+right[cuts[-1]:], [len(left), len(left+mid)-cuts[-1]]), spans


def touching(paf, ends):
    """For each pair the reads that touch its own stretches: a read of another pair's satellite would fit here too, badly"""
    near = [set() for _ in ends]
    with gzip.open(paf, "rt") as f:
        for line in f:
            s = line.split("\t", 9)
            for reads, spans in zip(near, ends):
                if any(s[5] == c and int(s[7]) < stop and int(s[8]) > start for c, (start, stop) in spans):
                    reads.add(s[0])
    return near


def spanning(args, reads, seq, seams):
    """For each seam {read: score of its alignment across it}, and {read: its best score on this way}"""
    target = args.dir/"target.fasta"
    target.write_text(f">way\n{seq}\n")
    # -U: on a target this small minimap2 keeps the k-mers of a satellite array, and a few hundred reads then take minutes
    r = subprocess.run([args.minimap2, "-x", args.preset, "-U", "5,20", "-c", "--secondary=no", "-t", str(args.threads), str(target), str(args.dir/"reads.fasta")],
                       check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    over, best = [{} for _ in seams], {}
    for line in r.stdout.splitlines():
        s = line.split("\t")
        if s[0] not in reads:
            continue
        score = int(next(t for t in s[12:] if t.startswith("AS:i:"))[5:])
        best[s[0]] = max(best.get(s[0], 0), score)
        for k, at in enumerate(seams):
            if int(s[7]) <= at-args.side and int(s[8]) >= at+args.side:
                over[k][s[0]] = max(over[k].get(s[0], 0), score)
    return over, best


def write_table(path, table):
    with open(str(path)+".part", "w") as f:
        print(*HEAD, sep="\t", file=f)
        for row in table:
            print(*row, sep="\t", file=f)
    os.replace(str(path)+".part", path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for arg in ("bridges", "links", "fasta", "paf", "reads"):
        p.add_argument(arg)
    p.add_argument("dir", type=Path)
    p.add_argument("--ranked", required=True)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--cutLinks")
    p.add_argument("--minOverlap", type=int, default=5000)
    p.add_argument("--flank", type=int, default=30000)
    p.add_argument("--side", type=int, default=2000)
    p.add_argument("--margin", type=int, default=10)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--seqkit", default="seqkit")
    p.add_argument("--preset", default="lr:hq")
    args = p.parse_args()
    found, overlaps = pairs(args)
    print(len(found), "pairs of ends with a link and a path")
    if not found:
        write_table(args.out, [])
        return
    seqs = sequences(args.fasta, {e[:-1] for x, y, _, path in found for e in (x, y, *path)})
    args.dir.mkdir(parents=True, exist_ok=True)
    table, ways, near, ends = [], [], [], defaultdict(set)
    for x, y, link, path in found:
        direct, through, spans = write_out(seqs, overlaps, x, y, link, path, args.flank)
        table.append([x, y, link, ",".join(path), sum(len(seqs[e[:-1]]) for e in path), len(through[0])-len(direct[0])])
        ways.append((direct, through))
        near.append(spans)
        for c, span in spans:
            ends[c].add(span)
    write_table(args.out, [r+["."]*7 for r in table])
    out, args.out = args.out, args.dir      # where recruit writes
    found = recruit(args, ends)
    for row, pair, reads in zip(table, ways, touching(args.paf, near)):
        (link, a), (path, b) = (spanning(args, reads, *w) if found else ([{}], {}) for w in pair)
        seams = [(link[0], b)]+[(s, a) for s in (path if found else [{}, {}])]
        better = [sum(v > other.get(q, 0)+args.margin for q, v in s.items()) for s, other in seams]
        row += better+[len(s) for s, _ in seams]+[favours(*better)]
    write_table(out, table)


if __name__ == "__main__":
    main()
