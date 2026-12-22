#!/usr/bin/env python3
"""A scratch copy of group_joint.py that saves what touching() and displaced() see, each time they are called, to $ZDBG.*
Nothing that is computed changes: the groups of the copy are compared byte for byte with the script's own.
  ZDBG.core.txt        the core chains, in the script's order, with their lengths
  ZDBG.touchF.npz      touching() of fit F: the score H, contact over background R (Rm: without alleles), the alleles' shadow Q, pairs n
  ZDBG.EF.npz          the first background E of fit F, and the allele and link tables
  ZDBG.dispK.pkl       the K-th call of displaced(): homes, blocks, sets, what was named and what was turned down
  ZDBG.grpF.R.npz      the grouping of round R of fit F (set and haplotype per chain) and the background it left
usage: make_dbg.py group_joint.py OUT.py"""
import sys
s = open(sys.argv[1]).read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:80])
    s = s.replace(a, b)


rep("import argparse", "import os as _os\n_Z = _os.environ.get('ZDBG'); _K = [0, 0]\nimport argparse")
rep("; np.fill_diagonal(touch, False); return touch",
    "; np.fill_diagonal(touch, False)\n    if _Z: np.savez(f'{_Z}.touch{_K[0]}.npz', H=H, Rm=Rm, Q=Q, n=n, touch=touch, P=P, R=R); _K[0] += 1\n    return touch")
rep("    return mark, out, no\n\n\ndef ",
    "    if _Z:\n        import pickle; pickle.dump(dict(home=home, lab=lab, sets=sets, by=by, mark=mark, was=was, cross=cross, out=out, no=no, fit=_K[0] - 1), open(f'{_Z}.disp{_K[1]}.pkl', 'wb')); _K[1] += 1\n    return mark, out, no\n\n\ndef ")
rep("    if C < 2: sys.exit(\"group_joint: fewer than two chains with enough Hi-C\")",
    "    if C < 2: sys.exit(\"group_joint: fewer than two chains with enough Hi-C\")\n    if _Z: open(f'{_Z}.core.txt', 'w').write(''.join(f'{names[x]}\\t{int(ln[x])}\\n' for x in core))")
rep("tv = Hf.ravel()[tk].astype(np.float32); del Hf",
    "tv = Hf.ravel()[tk].astype(np.float32); del Hf\n            if _Z and rnd == 0: np.savez(f'{_Z}.E{_K[0] - 1}.npz', E=E, A=A, AB=AB, G=G)")
rep("            new = found[0] & ~away; unsure = found[2]",
    "            if _Z: np.savez(f'{_Z}.grp{_K[0] - 1}.{rnd}.npz', c=g.c, h=g.h, E=E)\n            new = found[0] & ~away; unsure = found[2]")
open(sys.argv[2], "w").write(s)
