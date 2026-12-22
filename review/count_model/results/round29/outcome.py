#!/usr/bin/env python3
"""Summarize placements and exact oriented bridge candidates after replay.py.

Usage: outcome.py PREFIX REPLAY_DIRECTORY MARKER_FOLDER CONTROLS.tsv
"""
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4]/"scripts"))
from count_decisions import matching
from phase_breaks import flip, rows


def table(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(path):
    return {r["#chain"]: r for r in table(path)}


def controls(old, new, groups, markers, output):
    """Only compare single labels. Leave shared placements and missing group orientations unscored."""
    from collections import Counter
    calls = [{r["chain"]: r for r in table(markers/f"{k}.calls")} for k in (31, 21)]
    translate = {v: k for k, v in groups.items()}
    chromosomes = {r["groups"]: r["set"] for r in old.values() if r["status"] == "accepted"}
    results = Counter()
    with output.open("w") as f:
        print("chain", "bp", "old_status", "new_status", "old_group", "new_group",
              "marker31", "marker21", sep="\t", file=f)
        for c, before in sorted(old.items()):
            after = new[c]
            if before["bp"] != after["bp"]:
                continue
            label = translate.get(after["groups"], ".")
            control = before["status"] == "accepted" and "," not in before["groups"]
            if control:
                results[after["status"], label == before["groups"]] += 1
            if before["status"] == after["status"] and (not control or label == before["groups"]):
                continue
            scores = []
            for scan in calls:
                row = scan.get(c)
                score = "."
                if (row and row["call"] in ("support", "opposite") and row["group"] == before["groups"]
                        and chromosomes.get(label) == before["set"]):
                    agrees = (row["call"] == "support") == (label == row["group"])
                    score = "support" if agrees else "opposite"
                scores.append(score)
            print(c, before["bp"], before["status"], after["status"], before["groups"], label,
                  *scores, sep="\t", file=f)
    print("Previously accepted single placements by status and label agreement", results, file=sys.stderr)


def main(prefix, layout, markers, output):
    cuts = index(prefix+".phase_breaks.tsv")
    old = index(prefix+".decisions.tsv")
    new = index(layout/"restored.decisions.tsv")
    margins = index(layout/"restored.margins.tsv")
    shared = {c for c in old.keys() & new.keys() if c not in cuts
              and old[c]["bp"] == new[c]["bp"]
              and all(d[c]["status"] == "accepted" and d[c]["groups"].startswith("g")
                      and "," not in d[c]["groups"] for d in (old, new))}
    groups = matching({c: old[c]["groups"] for c in shared}, {c: new[c]["groups"] for c in shared},
                      {c: int(old[c]["bp"]) for c in shared})
    controls(old, new, groups, markers, output)
    connectors = {u: c for c, u in rows(layout/"connectors.tsv")}
    bridges = {}
    for a, b, same, path, *_ in rows(layout/"graph.bridges.tsv"):
        if "," not in path:
            bridges[a, b, path] = bridges[b, a, flip(path)] = same
    print(*"chain side piece expected proposed status placement reasons peer_piece connector same_group_bridge".split(),
          sep="\t")
    for r in table(prefix+".phase_routes.tsv"):
        a, b = r["#chain"], r["peer"]
        side, other = r["side"], r["peer_side"]
        def end(c, arm):
            return c+("+" if arm == "left" else "b-")
        x, y = end(a, side), end(b, other)
        entry = r["entry"]
        path = connectors[entry[:-1]]+flip(entry)[-1]
        bridge = bridges.get((x, y, path), "absent")
        for c, arm, p, q in [(a, side, x, y), (b, other, y, x)]:
            piece = p[:-1]
            expected = groups[cuts[c][arm+"_phase"]]
            info = new[piece]
            print(c, arm, piece, expected, info["groups"], info["status"], margins[piece]["placed"],
                  info["reasons"], q[:-1], path[:-1], bridge, sep="\t")


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2])/"layout", Path(sys.argv[3]), Path(sys.argv[4]))
