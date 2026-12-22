#!/usr/bin/env python3
"""Replay just the reciprocal cuts on human_v2 with connector recovery.

Usage: replay.py WORK ROUND28_PREFIX FRESH_DIRECTORY
"""
import csv
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"round28"))
from trial import S, command, inputs, rows


def run(program, *args):
    subprocess.run([sys.executable, S/program, *args], check=True)


def main(work, prefix, out):
    with open(prefix+".phase_breaks.tsv") as f:
        flagged = [r for r in csv.DictReader(f, delimiter="\t") if r["review"] == "check_pair"]
    cuts = {r["#chain"]: int(r["cut_bp"]) for r in flagged}
    if len(cuts) != 6 or {r["peer"] for r in flagged} != cuts.keys():
        raise ValueError("expected the three reciprocal pairs from round 28")
    out.mkdir()
    with (out/"cuts.txt").open("w") as f:
        for c, p in cuts.items():
            print(c, p, file=f)
    layout = out/"layout"
    broken = work/"12_broken"
    run("break_chain.py", out/"cuts.txt", broken/"chains.agp", broken/"pairs.tsv.gz",
        layout, work/"00_inputs/unitigs.fasta", "--layoutOnly")
    stage = work/"07_chains2"
    graph = (stage/"links.gfa").read_bytes()
    added = (stage/"dovetails.gfa").read_bytes()
    if not graph.endswith(added):
        raise ValueError("inconsistent stage 04 graph")
    (out/"graph.gfa").write_bytes(graph[:len(graph)-len(added)])
    old = {u: c for c, u in rows(broken/"connector_chains.tsv")}
    with (out/"active.agp").open("w") as f:
        for row in rows(layout/"chains.agp"):
            if row[5] not in old:
                print(*row, sep="\t", file=f)
    run("restore_connectors.py", out/"active.agp", out/"graph.gfa", work/"04_copynumber/copy_number.tsv",
        stage/"repeat_chains.txt", out/"restored.tsv", "--repeat", "97")
    chosen = {u: n for u, n, *_ in rows(out/"restored.tsv")}
    if old.keys()-chosen.keys():
        raise ValueError("lost existing connector")
    inputs(work, layout, cuts)
    # Preserve all prior names to keep read links valid at unchanged ends.
    new = {u: f"chain8{len(old)+i+1:03d}" for i, u in enumerate(sorted(chosen.keys()-old.keys()))}
    with (layout/"chains.agp").open("a") as agp, (layout/"chains.lengths.tsv").open("a") as fai:
        for u, c in new.items():
            print(c, 1, chosen[u], 1, "W", u, 1, chosen[u], "+", sep="\t", file=agp)
            print(c, chosen[u], sep="\t", file=fai)
    with (layout/"connectors.tsv").open("w") as f:
        for u, c in {**old, **new}.items():
            print(c, u, sep="\t", file=f)
    run("allele_table.py", layout/"chains.agp", work/"03_unitig_align/unitigs_self.paf.gz", layout/"alleles")
    # Rebuild all graph links, then restore the already lifted outer read links.
    import gzip
    with gzip.open(out/"empty.paf.gz", "wb"):
        pass
    run("chain_end_links.py", layout/"chains.agp", out/"graph.gfa", out/"empty.paf.gz",
        layout/"chains.lengths.tsv", out/"graph.tsv")
    edges = {(x, y): (n, gap, ov) for x, y, n, gap, ov in rows(out/"graph.tsv")}
    for x, y, n, gap, ov in rows(layout/"retain.edges.tsv"):
        if int(n):
            edges[x, y] = n, gap, ov
    with (layout/"restored.edges.tsv").open("w") as f:
        for e, stats in sorted(edges.items()):
            print(*e, *stats, sep="\t", file=f)
    args = command(work, layout, "restored")
    args[args.index("--connectors")+1] = layout/"connectors.tsv"
    with (layout/"fit.log").open("w") as f:
        subprocess.run(args, stdout=f, check=True)
    run("chain_bridges.py", layout/"restored.edges.tsv", layout/"restored.tsv", layout/"graph")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]))
