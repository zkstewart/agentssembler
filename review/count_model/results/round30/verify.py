"""Intersect by molecule across both word sizes and all three overlap conventions.

Usage: verify.py INPUT_DIRECTORY TARGET_DIRECTORY QUERIES.fa MAPPINGS [--control]
"""
from pathlib import Path
import sys
from linkage import audit as raw
from score import audit, joins, positions, K


def evaluate(directory, panel, reads, mappings, control):
    names = joins(panel)
    markers = {k: positions(directory, k) for k in K}
    aligned = [audit(mappings/(mode+".paf"), names, markers)
               for mode in ("upstream", "downstream", "connector")]
    links = {k: raw(panel, reads, directory, k) for k in K}
    with (mappings/"links.tsv").open("w") as f:
        print("left", "right", "band", "one31", "two31", "one21", "two21", "one_both",
              "two_both", "exclusive", "stable", "stable_q20", sep="\t", file=f)
        for name, j in names.items():
            for band in ("inner", "outer"):
                def common(level):
                    return links[31][name, band, level] & links[21][name, band, level]
                rivals = set().union(*(links[k][other, band, 1] for k in K for other in names if other != name))
                counts = [len(links[k][name, band, n]) for k in K for n in (1, 2)]
                exclusive = common(2)-rivals
                stable = exclusive.intersection(*(d[name, band]["both"] for d in aligned))
                strict = stable.intersection(*(d[name, band]["exclusive"] for d in aligned))
                print(j.left, j.right, band, *counts, len(common(1)), len(common(2)),
                      len(exclusive), len(stable), len(strict), sep="\t", file=f)
                if control:
                    if any(read.split(".")[0] != name for read in common(1)):
                        raise ValueError(f"wrong-path control supports {name}")
                    if not {name+".150000+", name+".150000-"} <= stable:
                        raise ValueError(f"long controls missed {name} at {band}")


if __name__ == "__main__":
    evaluate(*map(Path, sys.argv[1:5]), "--control" in sys.argv[5:])
