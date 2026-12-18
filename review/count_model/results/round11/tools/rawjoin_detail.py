#!/usr/bin/env python3
"""Round 11: detail for the raw-read checks of the 7 overlap joins (diagnostic, not part of agentssembler).

Usage: rawjoin_detail.py joined.tsv raw_vs_joined.paf.gz through_vs_joined.paf
Alignments with MAPQ >= 20 and >= 75% matching bases. Prints, per pair:
  1. reads through the overlap with >= 0.5, 2 and 10 kb of each chain beyond it;
  2. reads entering the overlap from either side that stop inside it with >= 5 kb of the read clipped, and how far in they stop;
  3. the 2-kb bins where clipped alignment starts and ends pile up (a short repeat shows as thousands at one place);
then, for pair4 (chain0035-|chain0001+), the differences of each crossing read (CIGAR, cs tag) over the last 207 bp of the
overlap as written in joined.fa (chain0035's first 207 bp), over a control 207 bp 2 kb inside it, and over the next 207 bp.
"""
import collections, gzip, re, sys

J = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l[0] != "#"}
ok = lambda s: int(s[11]) >= 20 and int(s[9]) >= 0.75 * int(s[10])
thr = collections.defaultdict(lambda: [0, 0, 0]); L = collections.defaultdict(list); R = collections.defaultdict(list)
st_ = collections.defaultdict(collections.Counter); en_ = collections.defaultdict(collections.Counter)
for l in gzip.open(sys.argv[2], "rt"):
    s = l.split("\t")
    if not ok(s): continue
    p = s[5]; ql, qs, qe, sd = int(s[1]), int(s[2]), int(s[3]), s[4]; ts, te = int(s[7]), int(s[8])
    a, b = int(J[p][5]), int(J[p][6]); lc, rc = (qs, ql - qe) if sd == "+" else (ql - qe, qs)
    for i, f in enumerate((500, 2000, 10000)):
        if ts <= a - f and te >= b + f: thr[p][i] += 1
    if ts < a - 2000 and a + 1000 < te < b + 2000: L[p].append((te - a, rc))
    if te > b + 2000 and a - 2000 < ts < b - 1000: R[p].append((b - ts, lc))
    if lc >= 5000: st_[p][ts // 2000 * 2] += 1
    if rc >= 5000: en_[p][te // 2000 * 2] += 1
print("#pair\tend_a\tend_b\toverlap\tthrough_0.5kb\tthrough_2kb\tthrough_10kb\tenter_from_a\tstop_in_ov_clipped_a(kb in)\tenter_from_b\tstop_in_ov_clipped_b(kb in)\tclipped_start_piles(kb:n)\tclipped_end_piles(kb:n)")
for p, j in J.items():
    f = lambda v: ",".join(str(round(x / 1e3)) for x, c in sorted(v) if c >= 5000) or "."
    print(p, j[1], j[2], j[3], *thr[p], len(L[p]), f(L[p]), len(R[p]), f(R[p]),
          ",".join(f"{k}:{n}" for k, n in st_[p].most_common(3)), ",".join(f"{k}:{n}" for k, n in en_[p].most_common(3)), sep="\t")
print("\n#pair4 read\tstub_207bp_diffs\tcontrol_207bp_diffs\tnext_207bp_diffs")
for l in open(sys.argv[3]):
    s = l.rstrip("\n").split("\t")
    if s[5] != "pair4" or not ok(s): continue
    a, b = int(J["pair4"][5]), int(J["pair4"][6]); ts, te = int(s[7]), int(s[8])
    if not (ts <= a - 500 and te >= b + 500): continue
    W = [[b - 207, b, 0], [b - 2000, b - 1793, 0], [b, b + 207, 0]]; pos = ts
    for op in re.findall(r"(:\d+|\*[a-z]{2}|[+-][a-z]+)", [t for t in s[12:] if t.startswith("cs:Z:")][0][5:]):
        if op[0] == ":": pos += int(op[1:]); continue
        n = 1 if op[0] == "*" else len(op) - 1
        for w in W:
            if w[0] <= pos < w[1]: w[2] += n
        if op[0] != "+": pos += n
    print(s[0], *(w[2] for w in W), sep="\t")
