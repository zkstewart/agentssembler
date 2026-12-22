#!/usr/bin/env python3
'''group_joint.py on made-up genomes with a reciprocal translocation and what the real builds of round 20 showed that round 19's
genomes lacked (RESULTS20.md): chains of 0.2-0.8 Mb, pairs of chains on different chromosomes with Hi-C as if they were neighbours,
pairs of small chains with 3-8 pairs, graph links from one short chain to two other chromosomes and between homologs, short alignments
between chromosomes, and a chain that runs past the breakpoint with small chains beyond it. Scored as in round 19.

Usage: real_like_cases.py OLD_SCRIPT [processes]     OLD_SCRIPT: git show b4c8d4e:scripts/group_joint.py > old.py   (about 6 minutes on 4)'''
import collections, multiprocessing, os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "../round19")); import translocation_cases as tc
NEW = os.path.join(HERE, "../../../../scripts/group_joint.py")

def gen(d, ploidy=3, chroms=6, seed=1, size=30_000_000, cmin=3e6, cmax=9e6, cis=25000, trans=((0, 0, 1, 0, 20_000_000),), tmin=None, tmax=None, mismap=0.0, homolog=1.0, far=0.012,
        over=0, tiny=0, stray=0, stray_tiny=0, bridges=0, hlinks=0, stray_alleles=0, adj=0.3):
    """As round 19's gen(), with chains ending at the breakpoint, and:
    over: the chain before the breakpoint runs this many bp past it, so it has alleles on both chromosomes; tiny: chains of 0.2-0.8 Mb
    cut from the end of this many chains of each haplotype; stray: pairs of chains of 1 Mb or more on different chromosomes given about
    150 Hi-C pairs; stray_tiny: pairs of chains under 1 Mb on different chromosomes given 3-8; bridges: short chains with a graph link to
    a chain on each of two other chromosomes; hlinks: graph links between chains of two haplotypes of one chromosome that are not
    alleles; stray_alleles: alignments of 20-500 kb between chains of different chromosomes; adj: the share of neighbours on a haplotype
    that have a graph link. Writes links.tsv, fai, alleles, end_links. -> {chain: (chromosome, haplotype, start, end, came from: first, last)}"""
    rg = np.random.default_rng(seed); os.makedirs(d, exist_ok=True); C = {}; n = 0; src = tc.sources(trans, ploidy, chroms, size); part = {}
    for ka, ha, kb, hb, p in trans: part[(ka, ha)] = (kb, hb, p); part[(kb, hb)] = (ka, ha, p)
    for (k, h), segs in src.items():
        p = 0
        for si, (s, e, o) in enumerate(segs):
            lo, hi = (cmin, cmax) if o == k or tmin is None else (tmin, tmax)
            while p < e:
                q = min(p + int(rg.uniform(lo, hi)), e); q = e if e - q < lo / 3 else q; o2 = o
                if q == e and over and si + 1 < len(segs): q = e + int(over); o2 = segs[si + 1][2]
                C[f"c{n}"] = (k, h, p, q, o, o2); n += 1; p = q
    for t in sorted(src):
        long = [c for c, v in C.items() if v[:2] == t and v[3] - v[2] >= 3e6 and v[4] == v[5]]
        for c in rg.choice(long, min(tiny, len(long)), replace=False) if tiny and long else []:
            k, h, p, q, o, _ = C[c]; x = q - int(rg.uniform(2e5, 8e5)); C[c] = (k, h, p, x, o, o); C[f"c{n}"] = (k, h, x, q, o, o); n += 1
    S = {t: sorted((v[2], c) for c, v in C.items() if v[:2] == t) for t in src}; st = {t: np.array([a for a, _ in v]) for t, v in S.items()}; names = {t: np.array([c for _, c in v]) for t, v in S.items()}
    T = collections.Counter(); L = collections.Counter()
    def swap(k, h, x):
        k, h = k.copy(), h.copy()
        for t, (k2, h2, p) in part.items():
            q = (k == t[0]) & (h == t[1]) & (x >= p)
            if q.any(): k[q] = -k2 - 1; h[q] = h2
        q = k < 0; k[q] = -k[q] - 1; return k, h
    def chain(k, h, x):
        k, h = np.asarray(k), np.asarray(h); out = np.empty(len(x), object)
        if mismap:
            ok, oh = swap(k, h, x); q = rg.random(len(x)) < mismap; oh[q] = (oh[q] + rg.integers(1, ploidy, int(q.sum()))) % ploidy; k, h = swap(ok, oh, x)
        for t in src:
            q = (k == t[0]) & (h == t[1])
            if q.any(): out[q] = names[t][np.searchsorted(st[t], x[q], side="right") - 1]
        return out
    def put(a, x, b, y):
        for c, e in zip(chain(np.full(len(x), a[0]), np.full(len(x), a[1]), x), chain(np.full(len(y), b[0]), np.full(len(y), b[1]), y)):
            T[c] += 1; T[e] += 1
            if c != e: L[tuple(sorted((c, e)))] += 1
    keys = sorted(src)
    for t in keys:
        x = rg.uniform(0, size, cis); y = x + 10 ** rg.uniform(4, np.log10(size), cis) * rg.choice([-1, 1], cis); q = (y > 0) & (y < size); put(t, x[q], t, y[q])
    for i, a in enumerate(keys):
        for b in keys[i:]:
            m = int(cis * far * (homolog if a[0] == b[0] and a != b else 1.0)); put(a, rg.uniform(0, size, m), b, rg.uniform(0, size, m))
    cl = sorted(C); ln = {c: C[c][3] - C[c][2] for c in cl}; big = [c for c in cl if ln[c] >= 1e6]; small = [c for c in cl if ln[c] < 1e6]
    def apart(pool, pool2=None):
        """two chains on different chromosomes, neither holding sequence that came from the other's"""
        for _ in range(1000):
            a, b = rg.choice(pool), rg.choice(pool2 or pool)
            if len({C[a][0], C[a][4], C[a][5]} | {C[b][0], C[b][4], C[b][5]}) == len({C[a][0], C[a][4], C[a][5]}) + len({C[b][0], C[b][4], C[b][5]}): return str(a), str(b)
    def more(a, b, k): L[tuple(sorted((a, b)))] += k; T[a] += k; T[b] += k
    for _ in range(stray): more(*apart(big), int(rg.poisson(150)))
    for _ in range(stray_tiny if len(small) > 1 else 0): more(*apart(small), int(rg.integers(3, 9)))
    links = []
    for t in keys:
        v = [c for _, c in S[t]]; links += [(a, b) for a, b in zip(v, v[1:]) if rg.random() < adj]
    for _ in range(bridges):
        a, b = apart(small or big, big); c = apart([a], [x for x in big if C[x][0] != C[b][0]]); links += [(a, b)] + ([c] if c else [])
    for _ in range(hlinks):
        for _ in range(1000):
            a, b = (str(x) for x in rg.choice(big, 2, replace=False))
            if C[a][0] == C[b][0] and C[a][1] != C[b][1] and not tc.shared_bp(C[a], C[b], src): links.append((a, b)); break
    w = lambda f, t: open(f"{d}/{f}", "w").write(t)
    w("links.tsv", "".join(f"{c}\t.\t{n}\n" for c, n in T.items()) + "".join(f"{a}\t{b}\t{n}\n" for (a, b), n in L.items() if n)); w("fai", "".join(f"{c}\t{v[3] - v[2]}\n" for c, v in C.items()))
    w("end_links", "".join(f"{a}R\t{b}L\t5\t0\t5000\n" for a, b in links))
    al = "#\n"; cs = list(C.items())
    for i, (a, v) in enumerate(cs):
        for b, u in cs[i + 1:]:
            if v[:2] == u[:2]: continue
            ov = tc.shared_bp(v, u, src)
            if ov > 2e5: al += f"{a}\t{b}\t{int(ov * .8)}\t{int(ov * .8)}\t0.01\t3\n"
    for _ in range(stray_alleles): a, b = apart(cl); bp = int(min(rg.uniform(2e4, 5e5), 0.8 * ln[a], 0.8 * ln[b])); al += f"{a}\t{b}\t{bp}\t{bp}\t0.03\t3\n"
    w("alleles", al); return C

def one(t):
    old, tag, ploidy, chroms, kw = t
    with tempfile.TemporaryDirectory() as d:
        C = gen(d, ploidy=ploidy, chroms=chroms, **kw); tr = kw.get("trans", ((0, 0, 1, 0, 20_000_000),)); x = ("--endLinks", f"{d}/end_links")
        return tag, ploidy, chroms, sum(v[3] - v[2] for v in C.values()) / 1e6, tc.score(d, C, old, ploidy, chroms, tr, extra=x), tc.score(d, C, NEW, ploidy, chroms, tr, extra=x)

SEEDS = (1, 2, 3, 4, 5, 6)
REAL = dict(tiny=2, stray=6, stray_tiny=10, bridges=3, hlinks=2, stray_alleles=8)
CASES = []
for pl in (3, 2):
    for mm in (0.0, 0.1):
        CASES += [(f"ploidy {pl}, 10 Mb exchanged, chains of 3-9 Mb ending at the breakpoint, {mm:.0%} of read ends on the wrong copy", pl, 6, dict(seed=s, mismap=mm, **REAL)) for s in SEEDS]
        CASES += [(f"ploidy {pl}, 10 Mb exchanged, a chain runs 3 Mb past the breakpoint and the rest is in chains of 0.3-4 Mb, {mm:.0%} on the wrong copy", pl, 6, dict(seed=s, mismap=mm, over=3e6, tmin=3e5, tmax=4e6, **REAL)) for s in SEEDS]
CASES += [("ploidy 3, 9 chromosomes of 34 Mb, 16 Mb exchanged in one chain, none on the wrong copy", 3, 9, dict(seed=s, size=34_000_000, cmax=12e6, tmin=15e6, tmax=17e6, trans=((0, 0, 1, 0, 18_000_000),), **REAL)) for s in SEEDS]
CASES += [("ploidy 3, two exchanges (chromosomes 1 and 2, 3 and 4), none on the wrong copy", 3, 6, dict(seed=s, trans=((0, 0, 1, 0, 20_000_000), (2, 1, 3, 2, 22_000_000)), **REAL)) for s in SEEDS]
CASES += [(f"control, no exchange: ploidy {pl}, {mm:.0%} on the wrong copy", pl, 6, dict(seed=s, mismap=mm, trans=(), **REAL)) for pl in (3, 2) for mm in (0.0, 0.1) for s in SEEDS]
CASES += [("control, no exchange: ploidy 3, three times the strays and links, none on the wrong copy", 3, 6, dict(seed=s, trans=(), **{k: 3 * v for k, v in REAL.items()})) for s in SEEDS]

if __name__ == "__main__":
    OLD = os.path.abspath(sys.argv[1]); res = collections.defaultdict(list)
    with multiprocessing.Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.imap(one, [(OLD,) + c for c in CASES]): res[r[0]].append(r)
    def line(v, k):
        ok = [r[k] for r in v if r[k] is not None]; tr = collections.Counter(); ot = collections.Counter()
        for s, a, b, _ in ok: tr.update(a); ot.update(b)
        good = sum(1 for r in v if r[k] is not None and set(r[k][1]) | set(r[k][2]) <= {"right", "unassigned"} and r[k][1].get("unassigned", 0) + r[k][2].get("unassigned", 0) < 0.02 * r[3] and r[k][0] == r[2])
        f = lambda c: ", ".join(f"{x} {c[x]:.0f}" for x in ("right", "with_alleles", "other_set", "other_haplotype", "unassigned") if c[x] >= 0.5) or "none"
        return f"{good}/{len(v)} genomes right" + (f" ({len(v) - len(ok)} failed)" if len(ok) < len(v) else "") + f"; sets {' '.join(str(s) for s, *_ in ok)}; displaced chains, Mb: {f(tr)}; other chains, Mb: {f(ot)}"
    for tag in dict.fromkeys(c[0] for c in CASES):
        v = res[tag]; said = sum(1 for r in v if r[5] and any(l.startswith("# displaced") for l in r[5][3])); turned = sum(1 for r in v if r[5] and any(l.startswith("# not displaced") for l in r[5][3]))
        print(f"{tag}\n     before: {line(v, 4)}\n     after:  {line(v, 5)}\n     displaced chains named in {said} of {len(v)} logs; candidates turned down in {turned}", flush=True)
