#!/usr/bin/env python3
"""Exploratory human_v2 regrouping after splitting the round 27 warnings.

Usage: trial.py WORK PRIOR_PREFIX NEW_DIRECTORY
Freeze repeat classification, existing shared/connector calls and outer
read links. Restore graph evidence at exposed ends. Compare retaining the
direct original edges against withholding just those edges.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from pathlib import Path
import subprocess
import sys

S = Path(__file__).resolve().parents[4]/"scripts"
sys.path.insert(0, str(S))
from chainlib import gfa_overlap


def rows(path):
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                yield line.split()


def inputs(work, out, cuts):
    groups = work/"10_groups"
    graph = work/"07_chains2"
    links = (graph/"links.gfa").read_bytes()
    added = (graph/"dovetails.gfa").read_bytes()
    if not links.endswith(added):
        raise ValueError("cannot recover original graph")
    pieces = defaultdict(list)
    for c, _, _, _, _, u, _, _, sign in rows(out/"chains.agp"):
        pieces[c].append((u, sign))
    terminals = {}
    for c, v in pieces.items():
        u, sign = v[0]
        terminals[u, sign == "-"] = c+"-"
        u, sign = v[-1]
        terminals[u, sign == "+"] = c+"+"
    def lift(end):
        return end[:-1]+"b+" if end[-1] == "+" and end[:-1] in cuts else end
    evidence = {}
    for a, b, n, gap, overlap in rows(groups/"end_links.tsv"):
        evidence[tuple(sorted([lift(a), lift(b)]))] = (n, gap, int(overlap))
    exposed = {x for c in cuts for x in (c+"+", c+"b-")}
    for line in links[:len(links)-len(added)].decode().splitlines():
        _, u, s, v, t, cigar, *_ = line.split()
        a, b = terminals.get((u, s == "+")), terminals.get((v, t == "-"))
        if not a or not b or a[:-1] == b[:-1] or not exposed.intersection((a, b)):
            continue
        key = tuple(sorted([a, b]))
        n, gap, old = evidence.get(key, (0, "NA", -1))
        evidence[key] = n, gap, max(old, gfa_overlap(cigar))
    direct = {(c+"+", c+"b-") for c in cuts}
    for variant in ("retain", "withhold"):
        with (out/(variant+".edges.tsv")).open("w") as f:
            for key in sorted(evidence):
                if variant == "retain" or key not in direct:
                    print(*key, *evidence[key], sep="\t", file=f)
    sizes = dict(rows(out/"chains.lengths.tsv"))
    with (out/"repeats.tsv").open("w") as f:
        for c, _, *stats in rows(groups/"chain_repeat.tsv"):
            for piece in ([c, c+"b"] if c in cuts else [c]):
                print(piece, sizes[piece], *stats, sep="\t", file=f)


def command(work, out, variant):
    return [sys.executable, S/"group_joint.py", out/"links.tsv", out/"alleles.pairs.tsv",
            out/"chains.lengths.tsv", out/variant, "--chroms", "23", "--ploidy", "2",
            "--shared", work/"10_groups/shared.txt", "--connectors", work/"12_broken/connector_chains.tsv",
            "--endLinks", out/(variant+".edges.tsv"), "--repeat", out/"repeats.tsv",
            "--alleleBlocks", out/"alleles.blocks.tsv", "--phaseJoins", out/"chains.agp", out/"pairs.tsv.gz"]


def main(work, prefix, directory):
    directory.mkdir()
    cuts = {}
    for _, kind, chain, *detail in rows(prefix+".review.tsv"):
        if kind == "phase_switch":
            cuts[chain.split("=")[0]] = int(detail[2])
    if not cuts:
        raise ValueError("no round 27 switches")
    with (directory/"cuts.txt").open("w") as f:
        for c, p in cuts.items():
            print(c, p, file=f)
    out = directory/"layout"
    broken = work/"12_broken"
    subprocess.run([sys.executable, S/"break_chain.py", directory/"cuts.txt", broken/"chains.agp",
                    broken/"pairs.tsv.gz", out, work/"00_inputs/unitigs.fasta", "--layoutOnly"], check=True)
    subprocess.run([sys.executable, S/"allele_table.py", out/"chains.agp",
                    work/"03_unitig_align/unitigs_self.paf.gz", out/"alleles"], check=True)
    inputs(work, out, cuts)

    def fit(variant):
        with (out/(variant+".log")).open("w") as f:
            subprocess.run(command(work, out, variant), check=True, stdout=f)

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(fit, ("retain", "withhold")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("prefix")
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    main(args.work, args.prefix, args.directory)
