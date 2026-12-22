#!/usr/bin/env python3
"""A table of joins against the trio truth of round 27. against_trio.py TABLE truth.tsv broken.agp [COLUMN [VALUE...]]
TABLE is joins.phase.tsv (COLUMN 5, the verdict, the default) or phase_breaks.d04.tsv (COLUMN 16, the call). Joins are matched by their unitig
ends, so the layouts may differ. With VALUEs, the rows holding them follow, each with its truth."""
import collections, sys
ROOT = __import__("os").path.abspath(__file__).split("/review/")[0] + "/"
sys.path.insert(0, ROOT+"scripts")
from phase_breaks import boundaries, flip, rows
table, truth, agp = sys.argv[1:4]; col = int(sys.argv[4]) if len(sys.argv) > 4 else 5; show = sys.argv[5:]
at = {(r[0], r[1]): r[2] for r in rows(truth)}; known = {}
for (c, p), (l, r, *_) in boundaries(agp):
    v = at.get((c, str(p)), "?"); known[l, flip(r)] = v; known[r, flip(l)] = v
R = [(known.get((r[2], r[3]), "?"), r) for r in rows(table)]; T = collections.defaultdict(collections.Counter)
for v, r in R: T[r[col]][v] += 1
if not show:
    print("#value\tsame\tswitched\tno_truth")
    for k, v in sorted(T.items()): print(k, v["same"], v["switch"], v["?"], sep="\t")
for v, r in R:
    if r[col] in show: print({"switch": "switched", "?": "no_truth"}.get(v, v), *r, sep="\t")
