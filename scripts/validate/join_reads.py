#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Reads through every sequence-merging join: adjacent AGP components with no gap, as a bridge or graph link leaves them. Read fill
counts reads over gaps, so these joins are otherwise never checked at final coordinates. For each join, primary alignments covering
it by --anchors bp on both sides, at any MAPQ and at MAPQ >= 20, with the median depth --flank bp either side for comparison.
Under 3 reads at the longest anchor flags a join. Joins inside a duplicated stretch need masked PAFs: a read cannot anchor otherwise.
Give each haplotype's PAF without the other haplotype's scaffolds (raw.hN, ont.hN): in whole ones a read over a join is there once per file, and counts twice.
--overlaps (the builder's PREFIX.overlap_joins.tsv) with --overlapsOut: the joins made by an overlap:N row (D10). The count above cannot test
one, since both sides of the join point lie in one chain. Had the two chains each held their own copy, reads from the far side of either
copy would align into the overlap and stop at its edge with the rest of the read left over. So, for each: reads through the whole overlap,
reads that pass each edge by 2 kb, and reads that turn away there (>= 2 kb aligned inside, ending within 100 bp of the edge, >= 1 kb of the
read left over). Flag `turns` with 5 or more at an edge, or 3 that are a fifth of the reads passing; `unspanned` if no read reaches across, which
is usual for an overlap longer than the reads. Use raw reads for this (stage 13): corrected reads end where the chains end, since the graph was
built from them, and cannot turn away. On 14Q044, 0-2 raw reads turned at each of 14 edges where 77-130 passed, and 13 and 75 at two gap edges.
Usage: join_reads.py final.agp out.tsv reads.paf.gz [more.paf.gz ...] [--anchors 2000,10000 --flank 30000] [--overlaps overlap_joins.tsv --overlapsOut out2.tsv]'''
import argparse, bisect, collections, gzip, statistics as st
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("agp"); p.add_argument("out"); p.add_argument("paf", nargs="+"); p.add_argument("--anchors", default="2000,10000"); p.add_argument("--flank", type=int, default=30000); p.add_argument("--overlaps"); p.add_argument("--overlapsOut")
a = p.parse_args(); AN = [int(x) for x in a.anchors.split(",")]
rows = collections.defaultdict(list)
for l in open(a.agp):
    if l[0] != "#":
        s = l.rstrip("\n").split("\t"); rows[s[0]].append(s)
J = collections.defaultdict(list)
for sc, r in rows.items():
    for x, y in zip(r, r[1:]):
        if x[4] == "W" and y[4] == "W": J[sc].append({"pos": int(x[2]), "left": x[5] + x[8], "right": y[5] + y[8], "n": [0] * len(AN), "q": [0] * len(AN), "dl": 0, "dr": 0})
start = {sc: [j["pos"] for j in v] for sc, v in J.items()}
OV = collections.defaultdict(list)   # scaffold -> overlap joins, each with its first and last base in the final coordinates
if a.overlaps:
    def where(u, c, on):
        for sc in [on] if on in rows else rows:   # a unitig in a shared chain is on both haplotypes: the join is on the scaffold the builder names
            for x in rows[sc]:
                if x[4] == "W" and x[5] == u and int(x[6]) <= c <= int(x[7]): return sc, int(x[1]) + c - int(x[6]) if x[8] != "-" else int(x[2]) - (c - int(x[6]))
    for l in open(a.overlaps):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t"); p1, p2 = where(s[4], int(s[5]), s[0]), where(s[6], int(s[7]), s[0])
        if p1 and p2 and p1[0] == p2[0]: lo, hi = sorted((p1[1], p2[1])); OV[p1[0]].append({"a": s[1], "b": s[2], "n": s[3], "lo": lo - 1, "hi": hi, "thr": [0] * len(AN), "pass": [0, 0], "turn": [0, 0]})
        else: OV["."].append({"a": s[1], "b": s[2], "n": s[3], "lo": None})
mx, F = max(AN), a.flank
seen = set()
for f in a.paf:
    with gzip.open(f, "rt") as fh:
        for l in fh:
            s = l.split("\t", 12); t = s[5]
            if (t not in J and t not in OV) or "tp:A:P" not in s[12]: continue
            x, y, q = int(s[7]), int(s[8]), int(s[11]); v = J.get(t, [])
            for o in OV.get(t, ()):   # lo, hi: the overlap's two edges
                if y < o["lo"] - 100 or x > o["hi"] + 100: continue
                ql, qs, qe = int(s[1]), int(s[2]), int(s[3]); before, after = (qs, ql - qe) if s[4] == "+" else (ql - qe, qs)   # read left over on each side of the alignment
                for k, an in enumerate(AN): o["thr"][k] += x <= o["lo"] - an and y >= o["hi"] + an
                for e, edge in enumerate((o["lo"], o["hi"])): o["pass"][e] += x <= edge - 2000 and y >= edge + 2000
                o["turn"][0] += abs(x - o["lo"]) <= 100 and before >= 1000 and y >= o["lo"] + 2000
                o["turn"][1] += abs(y - o["hi"]) <= 100 and after >= 1000 and x <= o["hi"] - 2000
            if t not in J: continue
            i = bisect.bisect_left(start[t], x - F - 1)
            while i < len(v) and v[i]["pos"] <= y + F:
                j = v[i]; p0 = j["pos"]; i += 1
                for k, an in enumerate(AN):
                    if x <= p0 - an and y >= p0 + an:
                        j["n"][k] += 1
                        if q >= 20: j["q"][k] += 1
                if x <= p0 - F and y >= p0 - F: j["dl"] += 1
                if x <= p0 + F and y >= p0 + F: j["dr"] += 1
H = "\t".join(f"reads_{x}\tq20_{x}" for x in AN)
n = bad = 0
with open(a.out, "w") as o:
    o.write(f"#scaffold\tpos\tleft\tright\t{H}\tdepth_left\tdepth_right\tflag\n")
    for sc, v in J.items():
        for j in v:
            n += 1; fl = "weak" if j["n"][-1] < 3 else "no_q20" if j["q"][-1] == 0 else "ok"; bad += fl != "ok"
            c = "\t".join(f"{j['n'][k]}\t{j['q'][k]}" for k in range(len(AN)))
            o.write(f"{sc}\t{j['pos']}\t{j['left']}\t{j['right']}\t{c}\t{j['dl']}\t{j['dr']}\t{fl}\n")
print(f"{n} merged joins, {bad} flagged")
if a.overlaps and a.overlapsOut:
    with open(a.overlapsOut, "w") as o:
        o.write("#scaffold\tfirst\tlast\tend_a\tend_b\toverlap\t" + "\t".join(f"through_{x}" for x in AN) + "\tpass_first\tpass_last\tturn_first\tturn_last\tflag\n")
        for sc, v in OV.items():
            for j in v:
                if j["lo"] is None: o.write(f".\t.\t.\t{j['a']}\t{j['b']}\t{j['n']}" + "\t." * (len(AN) + 4) + "\tnot_found\n"); continue
                fl = "turns" if any(t >= 5 or (t >= 3 and 5 * t >= p_) for t, p_ in zip(j["turn"], j["pass"])) else "unspanned" if j["thr"][0] == 0 else "ok"
                o.write("\t".join(map(str, [sc, j["lo"] + 1, j["hi"], j["a"], j["b"], j["n"], *j["thr"], *j["pass"], *j["turn"], fl])) + "\n")
    print(f"{sum(map(len, OV.values()))} overlap joins")
