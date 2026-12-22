#!/usr/bin/env python3
'''group_joint.py above ploidy 2 on made-up genomes (tests/test_units.py, CountModel.polygenome): the cases of RESULTS15.md, one line each.
Columns: groups made / expected; chains of single haplotypes in a group with another haplotype's (Mb); such chains unassigned / all;
sets holding two chromosomes; shared chains on the haplotypes they were collapsed from / all, and how many of those were called arbitrary
(a guess, which is not counted wrong); D05 and D06 warnings beyond the standing one; seconds.
Usage: polyploid_cases.py [name ...]      (from the repository; about 3 minutes for all)'''
import collections, itertools, os, subprocess, sys, tempfile, time
R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../..")); sys.path.insert(0, R)
from tests.test_units import CountModel
T = CountModel("test_group_joint"); rows = lambda f: [l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#"] if os.path.exists(f) else []
seg = lambda k, hs, cuts: [(k, a, b, hs) for a, b in zip(cuts, cuts[1:])]; W = [0, 4_000_000, 9_500_000, 13_000_000, 19_000_000, 24_500_000, 30_000_000]
tri = lambda: seg(0, (0, 1), W[:4]) + seg(1, (1, 2), W[2:5]) + [(2, 0, 3_000_000, (0, 1, 2)), (2, 20_000_000, 23_000_000, (0, 2))]
tet = lambda: seg(0, (0, 1), W[:4]) + seg(0, (2, 3), W[:3]) + seg(1, (0, 1, 2), W[2:5]) + [(2, 0, 3_000_000, (0, 1, 2, 3)), (2, 20_000_000, 23_000_000, (1, 3))]
CASES = [(f"plain, ploidy {p}, seed {s}", p, dict(seed=s)) for p in (3, 4) for s in (1, 2, 3)] + [("plain, ploidy 6", 6, dict(seed=1))]
CASES += [(f"short chains, ploidy {p}, seed {s}", p, dict(seed=s, cmin=5e5, cmax=2e6)) for p, s in ((3, 4), (3, 5), (4, 6))]
CASES += [(f"{int(m * 100)}% of ends on another haplotype, ploidy {p}", p, dict(seed=s, mismap=m, cmin=1e6, cmax=3e6)) for p, s, m in ((3, 7, 0.15), (3, 8, 0.3), (4, 9, 0.2))]
CASES += [(f"sparse Hi-C, ploidy {p}", p, dict(seed=s, cis=3000, mismap=0.15, cmin=1e6, cmax=3e6)) for p, s in ((3, 41), (4, 42))]
CASES += [(f"2x and 3x stretches, ploidy 3, seed {s}", 3, dict(seed=s, mismap=0.15, cmin=1e6, cmax=4e6, collapsed=tri())) for s in range(20, 26)]
CASES += [(f"2x, 3x and 4x stretches, ploidy 4, seed {s}", 4, dict(seed=s, mismap=0.15, cmin=1e6, cmax=4e6, collapsed=tet())) for s in range(30, 34)]
CASES += [("ploidy 3, two collapsed on 80% of a chromosome", 3, dict(seed=40, mismap=0.1, collapsed=seg(0, (0, 1), W[:5]))), ("ploidy 3, two collapsed all along one", 3, dict(seed=16, mismap=0.15, collapsed=seg(0, (0, 1), W))),
          ("ploidy 4, two collapsed all along one", 4, dict(seed=14, mismap=0.15, collapsed=seg(0, (0, 1), W) + [(1, 3_000_000, 9_000_000, (0, 1, 2, 3))])),
          ("ploidy 4, two pairs collapsed all along one", 4, dict(seed=17, collapsed=seg(0, (0, 1), W) + seg(0, (2, 3), [0, 6_000_000, 11_000_000, 17_500_000, 22_000_000, 30_000_000]))),
          ("ploidy 3, one chain for two collapsed chromosomes", 3, dict(seed=11, collapsed=[(0, 0, 30_000_000, (0, 1))])),
          ("9 chromosomes, ploidy 3, short chains", 3, dict(seed=15, chroms=9, cmin=5e5, cmax=2.5e6, cis=8000, mismap=0.15)), ("9 chromosomes, ploidy 4, short chains", 4, dict(seed=43, chroms=9, cmin=4e5, cmax=1.5e6, cis=8000, mismap=0.15))]
def one(name, P, kw):
    kw = dict(kw); ch = kw.pop("chroms", 3)
    with tempfile.TemporaryDirectory() as d:
        C = T.polygenome(d, P, ch, **kw); t = time.time(); sh = any(len(v[1]) > 1 for v in C.values())
        o = subprocess.run([sys.executable, f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", str(ch), "--ploidy", str(P)] + (["--shared", f"{d}/shared", "--classDepth", f"{d}/class", "--hap", "20"] if sh else []), capture_output=True, text=True)
        if o.returncode: return f"FAILED  {name}: {o.stderr[-300:]}"
        G = {r[0]: r[2] for r in rows(f"{d}/g.tsv")}; chm = dict(rows(f"{d}/g.chroms.tsv")); S = {r[0]: r for r in rows(f"{d}/g.shared.tsv")}; arb = {r[0] for r in rows(f"{d}/g.dosage.tsv") if r[-1] == "arbitrary"}; by = collections.defaultdict(collections.Counter)
        for c, g in G.items():
            if g not in ("shared", "unassigned"): by[g][(C[c][0], C[c][1][0])] += C[c][3] - C[c][2]
        truth = {g: max(v, key=v.get) for g, v in by.items()}; wrong = sum(n for g, v in by.items() for t_, n in v.items() if t_ != truth[g]) / 1e6; spec = [c for c, v in C.items() if len(v[1]) == 1]; un = sum(G.get(c) == "unassigned" for c in spec)
        sets = collections.defaultdict(set); gs = collections.defaultdict(list); twice = len(truth) - len(set(truth.values()))
        for g, c in chm.items():
            gs[c].append(g)
            if g in truth: sets[c].add(truth[g][0])
        okc = 0; nsh = sum(len(v[1]) > 1 for v in C.values())
        for c, grp in gs.items():
            mine = [x for x, r in S.items() if r[2] == c and len(C[x][1]) > 1 and C[x][0] in (sets[c] or {C[x][0]})]; best = 0
            for pm in itertools.permutations(range(P), len(grp)):
                nm = dict(zip(grp, pm))
                if all(truth[g][1] == nm[g] for g in grp if g in truth): best = max(best, sum({nm[g] for g in S[x][4].split(",") if g in nm} == set(C[x][1]) or x in arb for x in mine))
            okc += best
        want = len({(v[0], h) for v in C.values() for h in v[1]}); warn = sum(l.startswith("# WARNING") for l in o.stdout.splitlines()) - 1
        ok = len(chm) == want and not wrong and not twice and all(len(v) <= 1 for v in sets.values()) and len(gs) == ch and okc == nsh
        return f"{'ok   ' if ok else 'CHECK'}  {name}: {len(C)} chains; groups {len(chm)}/{want}; wrong haplotype {wrong:.1f} Mb; unassigned {un}/{len(spec)}; mixed sets {sum(len(v) > 1 for v in sets.values())}; shared right {okc}/{nsh} ({len(arb)} arbitrary); warnings {warn}; {time.time() - t:.0f} s"
if __name__ == "__main__":
    res = [one(*c) for c in CASES if not sys.argv[1:] or any(a in c[0] for a in sys.argv[1:])]
    print("\n".join(res)); print(f"{sum(r.startswith('ok') for r in res)} of {len(res)} with every group one haplotype of one chromosome, every set one chromosome and every shared chain right or called arbitrary")
