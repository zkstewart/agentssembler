#!/usr/bin/env python3
"""Compare the 25 split chains and unchanged controls against frozen round 27 results.

Usage: validate.py WORK ROUND26_PREFIX ROUND27_PREFIX ROUND28_PREFIX WINDOWS_DIR TRIAL_LAYOUT OUT
"""
from collections import Counter, defaultdict
import csv
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]/"scripts"))
sys.path.insert(0, str(HERE.parents[1]))
from count_decisions import matching
from marker_phase import summarize
from phase_breaks import boundaries, rows, Site, spans
from phase_switch import Switch


def keyed(path):
    return {r[0]: r for r in rows(path)}


def table(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def reads(work, old, flagged, markers, out):
    unitigs = {c: int(bp) for c, bp, *_ in rows(work/"00_inputs/unitigs.fasta.fai")}
    sites = {}
    for (c, p), (left, right, _, lo, hi) in boundaries(work/"12_broken/chains.agp"):
        if old[c][4] != "accepted" or "," in old[c][3]:
            continue
        ov = lo-1 if right.endswith("-") else unitigs[right[:-1]]-hi
        change = Switch(c, p, "", "", (), "", (0, 0), False)
        sites[c, p] = Site(change, (left, right), int(old[c][1]), ov, ())
    counts = defaultdict(list)
    with (out/"reads.tsv").open("w") as f:
        print("chain", "join", "subset", "restore_bp", "nominal", "nominal_q20", "outer", "outer_q20", sep="\t", file=f)
        for c, values in spans(work/"11_ont_chains/ont_vs_chains.paf.gz", sites.values()).items():
            name, p = c
            site = sites[c]
            subset = "warning" if c in flagged else "marker_only" if c in markers else "other"
            counts[subset].append(values)
            print(name, p, subset, site.overlap, *values, sep="\t", file=f)
    for name, values in sorted(counts.items()):
        print(name, len(values), "medians", *map(median, zip(*values)),
              ">=3", *(sum(v >= 3 for v in col) for col in zip(*values)))


def local_markers(work, directory, flagged, out):
    parts = defaultdict(list)
    for c, start, stop, _, kind, u, *_ in rows(work/"12_broken/chains.agp"):
        if kind == "W":
            parts[c].append((int(start)-1, int(stop), u))
    votes = defaultdict(list)
    for k in (31, 21):
        windows = defaultdict(dict)
        for c, i, x, y in rows(directory/f"{k}.windows"):
            windows[c][int(i)] = int(x), int(y)
        for c, p in flagged:
            for a, b, u in parts[c]:
                if a == p or b == p:
                    bins = {i: v for i, v in windows[c].items() if a <= i*10000 and (i+1)*10000+k-1 <= b}
                    votes[c, p].append(summarize(bins, 5, .8)[:4])
    with (out/"adjacent.tsv").open("w") as f:
        print("chain", "join", "localized", "support",
              *(f"{side}_{field}_{k}" for k in (31, 21) for side in ("left", "right")
                for field in ("call", "A", "B", "ties")), sep="\t", file=f)
        for key, r in flagged.items():
            a, b, x, y = votes[key]
            expected = r["left_phase_31"], r["right_phase_31"]
            agree = (a[0], b[0]) == (x[0], y[0]) == expected
            print(*key, r["localized"], int(agree), *a, *b, *x, *y, sep="\t", file=f)


def score(layout, baseline, flagged, out, directory):
    calls = [{r["chain"]: r for r in table(directory/f"{k}.calls")} for k in (31, 21)]
    split = {c for c, p in flagged}
    basis = {c: r[3] for c, r in baseline.items() if r[4] == "accepted" and "," not in r[3]}
    groups = defaultdict(set)
    for c, g in basis.items():
        groups[baseline[c][2]].add(g)
    with (out/"trial.tsv").open("w") as f:
        print("variant", "piece", "bp", "expected", "actual", "status", "reasons", "margin", "stage", sep="\t", file=f)
        for variant in ("retain", "withhold"):
            data = keyed(layout/f"{variant}.decisions.tsv")
            margins = keyed(layout/f"{variant}.margins.tsv")
            anchors = {c: data[c][3] for c in basis if data[c][4] != "unplaced"}
            translate = matching(anchors, basis, {c: int(data[c][1]) for c in anchors})
            print(variant, "unchanged chain controls",
                  Counter((data[c][4], translate.get(data[c][3]) == g) for c, g in basis.items()))
            print(variant, "new acceptances among prior review or unplaced",
                  Counter(baseline[c][4] for c in baseline if c not in split
                          and baseline[c][4] != "accepted" and data[c][4] == "accepted"))
            with (out/(variant+".changes.tsv")).open("w") as changes:
                print("chain", "bp", "old_status", "new_status", "old_group", "new_group", "reasons",
                      "marker31", "marker21", sep="\t", file=changes)
                for c, old in sorted(baseline.items()):
                    if c in split or (old[4] == data[c][4] and c not in basis):
                        continue
                    now = data[c]
                    label = translate.get(now[3], ".")
                    if old[4] == now[4] and old[3] == label:
                        continue
                    support = []
                    for scan in calls:
                        row = scan.get(c)
                        call = "."
                        if row and row["call"] in ("support", "opposite") and label in groups[old[2]]:
                            agree = (label == old[3]) == (row["call"] == "support")
                            call = "support" if agree else "opposite"
                        support.append(call)
                    print(c, old[1], old[4], now[4], old[3], label, now[6], *support, sep="\t", file=changes)
            results = Counter()
            for (c, p), r in flagged.items():
                for name, side in ((c, "left"), (c+"b", "right")):
                    row, margin = data[name], margins[name]
                    # Verify the broad marker direction before comparing the re-fit.
                    expected = r[side+"_phase"]
                    for k in ("31", "21"):
                        same = r[side+"_phase_"+k] == r["expected"]
                        if same != (baseline[c][3] == expected):
                            raise ValueError(f"marker direction differs for {name}")
                    actual = translate.get(row[3], ".")
                    results[row[4], actual == expected] += 1
                    print(variant, name, row[1], expected, actual, row[4], row[6], margin[5], margin[6], sep="\t", file=f)
            print(variant, "split pieces", results)


def main(work, prior, baseline, current, windows, layout, out):
    out.mkdir()
    markers = {(r["chain"], int(r["join_bp"])): r for r in table(HERE.parent/"round27/joins.tsv")}
    flagged = {}
    for r in table(current+".phase_breaks.tsv"):
        key = r["#chain"], int(r["cut_bp"])
        if markers[key]["direction_check"] != "agree":
            raise ValueError(f"unexpected switch {key}")
        flagged[key] = {**markers[key], **r}
    if flagged.keys() != {key for key, r in markers.items() if r["warned"] == "1"}:
        raise ValueError("switch cohort changed")
    local_markers(work, windows, flagged, out)
    score(layout, keyed(baseline+".decisions.tsv"), flagged, out, windows)
    reads(work, keyed(prior+".decisions.tsv"), flagged, markers, out)


if __name__ == "__main__":
    work, prior, baseline, current, windows, layout, out = sys.argv[1:]
    main(Path(work), prior, baseline, current, Path(windows), Path(layout), Path(out))
