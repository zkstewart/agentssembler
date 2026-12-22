"""Count one-unitig alternatives at all passing boundary combinations for the three human_v2 pairs.

Usage: alternatives.py WORK PREFIX
"""
import csv
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4]/"scripts"))
from phase_breaks import alternatives, boundaries, graph, rows


def positions(r):
    return [int(r["cut_bp"])]+[int(x) for x in r["other_cuts"].split(",") if x != "."]


def main(work, prefix):
    agp = work/"12_broken/chains.agp"
    used = {r[5] for r in rows(agp) if r[4] == "W"}
    ends = dict(boundaries(agp))
    adj = graph(work)
    with open(prefix+".phase_breaks.tsv") as f:
        cuts = {r["#chain"]: r for r in csv.DictReader(f, delimiter="\t") if r["review"] == "check_pair"}
    print("chain", "peer", "cut", "peer_cut", "left_right", "right_left", "left_left", "right_right", sep="\t")
    for c, r in cuts.items():
        b = r["peer"]
        if b < c:
            continue
        for p, q in product(positions(r), positions(cuts[b])):
            x, y = ends[c, p][:2], ends[b, q][:2]
            def paths(i, j):
                return ",".join(sorted(entry for entry, *_ in alternatives(adj, used, x[i], y[j]))) or "."
            print(c, b, p, q, paths(0, 1), paths(1, 0), paths(0, 0), paths(1, 1), sep="\t")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
