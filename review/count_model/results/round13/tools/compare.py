#!/usr/bin/env python3
'''
Compare every file two work directories wrote after stage 08 (stage 09 onward), byte for byte.
Usage: compare.py MAIN BRANCH OUT.tsv
Skips archive/ (the reset's copy of the adopted outputs), logs/ and state/ (time stamps), decisions/ (time stamps in the replayed records).
For a file in both that differs: line counts, and lines only in one (as sorted sets; '##' header lines kept), for text and .gz text.
'''
import filecmp, gzip, os, sys
A, B, out = sys.argv[1:4]
SKIP = ("archive/", "logs/", "state/", "decisions/", ".tmp/")
ref = os.path.join(A, "state", "08_bridges.done")
t0 = os.path.getmtime(ref)
def files(root):
    S = set()
    for d, _, fs in os.walk(root):
        for f in fs:
            p = os.path.join(d, f); r = os.path.relpath(p, root)
            if r.startswith(SKIP) or os.path.islink(p): continue
            if os.path.getmtime(p) >= t0: S.add(r)
    return S
def lines(p):
    try:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt") as f: return f.read().splitlines()
    except Exception: return None
fa, fb = files(A), files(B)
rows = []
for r in sorted(fa | fb):
    if r not in fb: rows.append((r, "only_main", "", "", "", "")); continue
    if r not in fa: rows.append((r, "only_branch", "", "", "", "")); continue
    pa, pb = os.path.join(A, r), os.path.join(B, r)
    if filecmp.cmp(pa, pb, shallow=False): rows.append((r, "same", os.path.getsize(pa), "", "", "")); continue
    big = os.path.getsize(pa) > 300e6 or r.endswith((".bam", ".hic", ".bwt", ".sa", ".pac"))
    la, lb = (None, None) if big else (lines(pa), lines(pb))
    if la is None or lb is None: rows.append((r, "differs", os.path.getsize(pa), os.path.getsize(pb), "", "")); continue
    sa, sb = set(la), set(lb)
    rows.append((r, "differs", len(la), len(lb), len(sa - sb), len(sb - sa)))
with open(out, "w") as f:
    f.write("#path\tstatus\tmain_lines_or_bytes\tbranch_lines_or_bytes\tonly_main\tonly_branch\n")
    for x in rows: f.write("\t".join(map(str, x)) + "\n")
from collections import Counter
print(Counter(x[1] for x in rows))
