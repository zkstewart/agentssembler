#!/usr/bin/env python3
'''group_joint.py, an older one and this, on made-up genomes (tests/test_units.py, CountModel.polygenome) with whole chromosomes as single chains, few long chains, and ordinary ones.
A run is right when there are as many sets as chromosomes, no set holds chains of two chromosomes, and under 2 Mb is unassigned.
Columns per script: runs right / all; sets holding two chromosomes; Mb in a group with another haplotype's chains; Mb unassigned.
Usage: whole_chain_cases.py OLD_SCRIPT [processes]     OLD_SCRIPT: git show main:scripts/group_joint.py > old.py   (about 10 minutes on 4)'''
import collections, filecmp, multiprocessing, os, re, subprocess, sys, tempfile
R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")); sys.path.insert(0, R)
from tests.test_units import CountModel
T = CountModel("test_group_joint"); W = [0, 4_000_000, 9_500_000, 13_000_000, 19_000_000, 24_500_000, 30_000_000]; whole = lambda ks: [(k, 0, 30_000_000, (0, 1)) for k in ks]; CASES = []
for ch, kw in ((3, {}), (6, {}), (9, {}), (6, dict(cmin=1e6, cmax=3e6)), (3, dict(cmin=1e6, cmax=3e6)), (6, dict(cmin=1.2e7, cmax=2.5e7)), (9, dict(cmin=2e7, cmax=3.1e7))):
    CASES += [(f"A  one or two chromosomes as one chain of both haplotypes, {ch} chromosomes", 2, ch, dict(seed=s, collapsed=whole(range(k)), **kw)) for s in (7, 11, 12, 13) for k in (1, 2)]
for s in (7, 11, 12):
    CASES += [(f"B  {k} of {ch} chromosomes as one chain of both haplotypes" + (": all but one" if k == ch - 1 else ""), 2, ch, dict(seed=s, collapsed=whole(range(k)))) for ch, k in ((9, 1), (9, 2), (9, 4), (9, 6), (9, 8), (9, 9), (6, 3), (6, 5), (4, 1), (4, 2), (4, 3), (3, 1), (3, 2), (2, 1))]
    CASES += [(f"B  ploidy 1, every chromosome one chain", 1, ch, dict(seed=s, cmin=3.1e7, cmax=3.2e7)) for ch in (3, 6, 9)] + [("B  ploidy 2, every haplotype one chain", 2, 6, dict(seed=s, cmin=3.1e7, cmax=3.2e7)), ("B  ploidy 1, chains of 3-7 Mb", 1, 6, dict(seed=s))]
for ch in (6, 9, 12, 16):
    for lo, hi in ((1e7, 2.5e7), (2e7, 3.1e7), (3.1e7, 3.2e7), (6e6, 1.6e7)):
        CASES += [(f"C  few long chains, no collapsed chain: ploidy {P}", P, ch, dict(seed=1000 * ch + int(lo / 1e5) + s, cmin=lo, cmax=hi, **x)) for s in (1, 2, 3, 4) for P, x in ((2, {}), (2, dict(mismap=0.15)), (2, dict(cis=6000)), (1, {}))]
for ch in (3, 6, 9, 12):
    for s in (1, 2, 3):
        CASES += [("D  ordinary: chains of 0.5-7 Mb, with and without collapsed stretches, sparse Hi-C, misplaced ends", P, ch, kw) for P, kw in (
            (2, dict(seed=10 * ch + s)), (2, dict(seed=20 * ch + s, cmin=5e5, cmax=2e6)), (2, dict(seed=30 * ch + s, mismap=0.15, cmin=1e6, cmax=3e6)), (2, dict(seed=40 * ch + s, cis=3000, mismap=0.15, cmin=1e6, cmax=3e6)),
            (2, dict(seed=60 * ch + s, collapsed=[(0, 0, 4_000_000, (0, 1)), (1, 10_000_000, 13_000_000, (0, 1))], mismap=0.1)), (2, dict(seed=70 * ch + s, collapsed=[(0, a, b, (0, 1)) for a, b in zip(W, W[1:])])), (1, dict(seed=80 * ch + s)), (1, dict(seed=90 * ch + s, cmin=5e5, cmax=2e6)))]
        CASES += [("D2 ordinary: chains of 10-25 Mb", 2, ch, dict(seed=50 * ch + s, cmin=1e7, cmax=2.5e7))]
def score(d, pre, C, ch):
    G = {l.split("\t")[0]: l.split("\t")[2].strip() for l in open(f"{d}/{pre}.tsv") if l[0] != "#"}; chm = dict(l.split() for l in open(f"{d}/{pre}.chroms.tsv")); by = collections.defaultdict(collections.Counter); own = collections.defaultdict(set)
    S = {l.split("\t")[0]: l.split("\t")[2] for l in open(f"{d}/{pre}.shared.tsv") if l[0] != "#"} if os.path.exists(f"{d}/{pre}.shared.tsv") else {}
    for c, g in G.items():
        if g in chm and len(C[c][1]) == 1: by[g][(C[c][0], C[c][1][0])] += C[c][3] - C[c][2]; own[chm[g]].add(C[c][0])
    for c, k in S.items():
        if k != "unassigned": own[k].add(C[c][0])
    un = (sum(C[c][3] - C[c][2] for c, g in G.items() if g == "unassigned" and len(C[c][1]) == 1) + sum(C[c][3] - C[c][2] for c, k in S.items() if k == "unassigned")) / 1e6; mixed = sum(len(v) > 1 for v in own.values())
    part = collections.defaultdict(set)
    for c, g in list(G.items()) + [(c, "set " + k) for c, k in S.items()]: part[g if g in chm or g.startswith("set c") else g + c].add(c)
    return (len(own) == ch and not mixed and un < 2, mixed, sum(n for v in by.values() for t, n in v.items() if t != max(v, key=v.get)) / 1e6, un), frozenset(frozenset(v) for v in part.values())
def one(case):
    OLD, tag, P, ch, kw = case; out = []
    with tempfile.TemporaryDirectory() as d:
        C = T.polygenome(d, P, ch, **kw); sh = any(len(v[1]) > 1 for v in C.values()); logs = []
        for pre, script in (("o", OLD), ("n", f"{R}/scripts/group_joint.py")):
            o = subprocess.run([sys.executable, script, f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/{pre}", "--chroms", str(ch), "--ploidy", str(P)] + (["--shared", f"{d}/shared"] if sh else []), capture_output=True, text=True)
            if o.returncode: return tag, None, o.stderr[-300:]
            logs.append(re.sub(r"; \d+ s\n", "\n", o.stdout).replace(f"{d}/{pre}", "X")); out.append(score(d, pre, C, ch))
        same = logs[0] == logs[1] and all(filecmp.cmp(f"{d}/n.{f}", f"{d}/o.{f}", shallow=False) for f in ("tsv", "chroms.tsv", "shared.tsv", "margins.tsv") if os.path.exists(f"{d}/o.{f}"))
        return tag, same, out[0][0], out[1][0], out[0][1] == out[1][1]
if __name__ == "__main__":
    OLD = os.path.abspath(sys.argv[1]); res = collections.defaultdict(list)
    with multiprocessing.Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.imap(one, [(OLD,) + c for c in CASES]): res[r[0]].append(r)
    for tag in sorted(res):
        v = res[tag]; bad = [r for r in v if r[1] is None]; v = [r for r in v if r[1] is not None]; f = lambda k: f"{sum(r[k][0] for r in v)}/{len(v)} right; {sum(r[k][1] for r in v)} sets of two chromosomes; {sum(r[k][2] for r in v):.1f} Mb wrong haplotype; {sum(r[k][3] for r in v):.1f} Mb unassigned"
        print(f"{tag}\n     before: {f(2)}\n     after:  {f(3)}\n     output byte-identical in {sum(r[1] for r in v)} of {len(v)}; the same chains together in {sum(r[4] for r in v)}" + (f"; FAILED {len(bad)}: {bad[0][2]}" if bad else ""))
