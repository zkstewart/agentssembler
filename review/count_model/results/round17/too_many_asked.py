#!/usr/bin/env python3
'''A control for RESULTS17.md: group_joint.py told of two chromosomes more than the made-up genome has. Then there are always "too few
sets", and nothing may be cut to make more. Counted: runs with as many sets as the genome has chromosomes, none holding two and none of a
chromosome in two sets; and the runs where the fit from each chain's own level was tried, and where it was used.
Usage: too_many_asked.py OLD_SCRIPT      OLD_SCRIPT: git show main:scripts/group_joint.py > old.py   (about 6 minutes)'''
import collections, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../round16")); import whole_chain_cases as wc
W = wc.W; CASES = []
for s in (1, 2, 3, 4):
    CASES += [("ordinary, 6 chromosomes", 2, 6, kw) for kw in (dict(seed=10 + s), dict(seed=20 + s, cmin=5e5, cmax=2e6), dict(seed=30 + s, mismap=0.15, cmin=1e6, cmax=3e6), dict(seed=40 + s, cis=3000, mismap=0.15, cmin=1e6, cmax=3e6), dict(seed=50 + s, collapsed=[(0, a, b, (0, 1)) for a, b in zip(W, W[1:])]))]
    CASES += [("few long chains, 6 and 9 chromosomes", P, ch, dict(seed=60 + s, cmin=lo, cmax=hi)) for P in (1, 2) for ch in (6, 9) for lo, hi in ((1e7, 2.5e7), (6e6, 1.6e7))]
    CASES += [(f"{k} of 6 chromosomes as one chain of both haplotypes", 2, 6, dict(seed=70 + s, collapsed=wc.whole(range(k)))) for k in (1, 3, 5)]
def run(script, d, pre, C, P, ch):
    o = subprocess.run([sys.executable, script, f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/{pre}", "--chroms", str(ch + 2), "--ploidy", str(P)] + (["--shared", f"{d}/shared"] if any(len(v[1]) > 1 for v in C.values()) else []), capture_output=True, text=True); assert o.returncode == 0, o.stderr[-400:]
    G = {l.split("\t")[0]: l.split("\t")[2].strip() for l in open(f"{d}/{pre}.tsv") if l[0] != "#"}; chm = dict(l.split() for l in open(f"{d}/{pre}.chroms.tsv")); own = collections.defaultdict(set)
    S = {l.split("\t")[0]: l.split("\t")[2] for l in open(f"{d}/{pre}.shared.tsv") if l[0] != "#"} if os.path.exists(f"{d}/{pre}.shared.tsv") else {}
    for c, k in [(c, chm[g]) for c, g in G.items() if g in chm] + [(c, k) for c, k in S.items() if k != "unassigned"]: own[k].add(C[c][0])
    split = sum(sum(x in v for v in own.values()) > 1 for x in range(ch)); line = [l for l in o.stdout.splitlines() if "own level" in l]
    return len(own) == ch and all(len(v) == 1 for v in own.values()) and not split, split, bool(line), bool(line) and "which is used" in line[0]
if __name__ == "__main__":
    t = collections.Counter()
    for tag, P, ch, kw in CASES:
        with tempfile.TemporaryDirectory() as d:
            C = wc.T.polygenome(d, P, ch, **kw); a = run(os.path.abspath(sys.argv[1]), d, "o", C, P, ch); b = run(f"{wc.R}/scripts/group_joint.py", d, "n", C, P, ch)
            t[(tag, "runs")] += 1; t[(tag, "right before")] += a[0]; t[(tag, "right after")] += b[0]; t[(tag, "chromosomes in two sets, before")] += a[1]; t[(tag, "chromosomes in two sets, after")] += b[1]; t[(tag, "own-level fit tried")] += b[2]; t[(tag, "used")] += b[3]
    for tag in dict.fromkeys(c[0] for c in CASES): print(tag + ": " + "; ".join(f"{k[1]} {v}" for k, v in t.items() if k[0] == tag))
