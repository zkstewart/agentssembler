#!/usr/bin/env python3
"""A trial copy of group_joint.py (f96fa42): "two places" for "two pairs of chains".
displaced() asks that a block touch the larger block in two pairs of chains that agree: no pair of chains decides alone. Where the larger
block is one long chain there can be one pair only, however strong, and the block is turned down. Had that chain been assembled in two
pieces, the same Hi-C would have counted as two pairs. So here a pair of chains that touch counts once for every window of the larger
block's chain in which the other chain touches it by the same tests, on that window's own count: 20 Hi-C pairs, the score, and the
alleles' shadow of the pair. Windows are those of windows.py ($ZWIN, 500 kb), taken $ZWINK at a time (2: 1 Mb). A chain of under two such
windows is one place. Nothing else is changed, and without $ZWIN the copy is the script.
usage: make_trial.py group_joint.py OUT.py      (group_joint.py may be the copy make_dbg.py made, to save what the check sees too)"""
import sys
s = open(sys.argv[1]).read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:80])
    s = s.replace(a, b)


rep("import argparse", '''import os as _os2
_ZW = _os2.environ.get("ZWIN"); _PL = [None]; _Qm = [None]
def _places(touch, n, E, Q, nb, rates, mix, tau, cnames):
    """PL[i, j]: in how many windows along chain j does chain i touch it"""
    W = np.load(_ZW); M = W["M"]; L = (W["end"] - W["start"]).astype(float); k = int(_os2.environ.get("ZWINK", "2")); idx = {}
    for wi, c in enumerate(W["chain"].tolist()): idx.setdefault(c, []).append(wi)
    PL = np.zeros((len(cnames), len(cnames)), np.int32)
    for i, j in zip(*(v.tolist() for v in np.nonzero(touch))):
        wi, wj = idx.get(cnames[i]), idx.get(cnames[j])
        if not wi or not wj or len(wj) < 2 * k: continue
        at = np.arange(0, len(wj), k); x = np.add.reduceat(M[np.ix_(wi, wj)].sum(0).astype(float), at); l = np.add.reduceat(L[wj], at); y = np.maximum(E[i, j] * l / l.sum(), 1e-9)
        hc, hh, hs = robust(*(nb.logodds(x, y, q) for q in rates)); h = hs if mix[i, j] else hc
        PL[i, j] = int(((h >= tau) & (x >= 20) & (x / y >= Q[i, j])).sum())
    if _os2.environ.get("ZDBG"): np.save(_os2.environ["ZDBG"] + ".PL.npy", PL)
    return PL
import argparse''')
rep("Q = np.maximum(Q, Q.T); Q *= 1.5; touch =", "Q = np.maximum(Q, Q.T); Q *= 1.5; _Qm[0] = Q; touch =")
rep("tv = Hf.ravel()[tk].astype(np.float32); del Hf", "tv = Hf.ravel()[tk].astype(np.float32); del Hf; _PL[0] = _places(touch, n, E, _Qm[0], nb, rates, mix, a.minMargin, [names[c] for c in core]) if _ZW else None")
rep("            v = (int(one.sum()), float(ln[np.unique(ai[one])].sum()), -k, K, ai[one], bi[one], len(ai))",
    "            v = (int(np.maximum(_PL[0][ai[one], bi[one]], 1).sum()) if _PL[0] is not None else int(one.sum()), float(ln[np.unique(ai[one])].sum()), -k, K, ai[one], bi[one], len(ai))")
open(sys.argv[2], "w").write(s)
