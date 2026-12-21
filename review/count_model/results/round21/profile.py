#!/usr/bin/env python3
"""The Hi-C pairs between two chains along each of them, by window (windows.py), with what the first background of group_joint.py
expects of the pair spread evenly (the files of make_dbg.py). A junction shows as contact that falls away from one end.
usage: profile.py round5/BUILD/windows.npz round4/final/dbg/BUILD/z chainA:chainB ... [--merge K]   (K windows as one)"""
import sys
import numpy as np
wz, z = sys.argv[1:3]; args = sys.argv[3:]; K = 1
if "--merge" in args: i = args.index("--merge"); K = int(args[i + 1]); args = args[:i] + args[i + 2:]
w = np.load(wz); M, chain, start, end = w["M"], w["chain"], w["start"], w["end"]
core = [l.split("\t")[0] for l in open(z + ".core.txt")]; ix = {c: i for i, c in enumerate(core)}; E = np.load(z + ".E0.npz")["E"]
def wins(c): return np.flatnonzero(chain == c)
def line(counts, lens, e_pair, tot_len):
    out = []
    for k in range(0, len(counts), K):
        n = counts[k:k + K].sum(); e = e_pair * lens[k:k + K].sum() / tot_len; out.append(f"{n}({n / e:.1f})" if e > 0 else f"{n}")
    return " ".join(out)
for p in args:
    a, b = p.split(":"); wa, wb = wins(a), wins(b); S = M[np.ix_(wa, wb)]; e = E[ix[a], ix[b]] if a in ix and b in ix else float("nan")
    la, lb = (end - start)[wa], (end - start)[wb]
    print(f"{a} ({la.sum() / 1e6:.2f} Mb) - {b} ({lb.sum() / 1e6:.2f} Mb): {S.sum()} Hi-C pairs, {S.sum() / e:.2f} x background; per {K * int(w['win']) // 1000} kb window from the chain's start: pairs(x background)")
    print(f"   along {b}: {line(S.sum(0), lb, e, lb.sum())}")
    print(f"   along {a}: {line(S.sum(1), la, e, la.sum())}")
