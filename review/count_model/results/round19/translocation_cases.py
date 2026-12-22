#!/usr/bin/env python3
'''group_joint.py on made-up genomes with a reciprocal translocation in one haplotype of each of two chromosomes: the cases of RESULTS19.md,
run by an older script and by this one. Hi-C follows where sequence is now, alleles where it came from.

A haplotype belongs to the chromosome most of it came from. A chain is right if its group is its own haplotype's and its set is that
chromosome's; with_alleles if it is displaced (it came from another chromosome than most of its haplotype) and its set is the chromosome
it came from; else other_haplotype, other_set or unassigned. A genome is right if no chain is wrong and under 2% of it is unassigned.

Usage: translocation_cases.py OLD_SCRIPT [processes]     OLD_SCRIPT: git show 8ff4bfc:scripts/group_joint.py > old.py   (about 10 minutes on 4)'''
import collections, multiprocessing, os, subprocess, sys, tempfile
import numpy as np
NEW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../scripts/group_joint.py")

def sources(trans, ploidy, chroms, size):
    """(chromosome, haplotype) -> [(start, end, the chromosome that stretch came from)]"""
    src = {(k, h): [(0, size, k)] for k in range(chroms) for h in range(ploidy)}
    for ka, ha, kb, hb, p in trans: src[(ka, ha)] = [(0, p, ka), (p, size, kb)]; src[(kb, hb)] = [(0, p, kb), (p, size, ka)]
    return src
def pieces(v, src): return [(max(s, v[2]), min(e, v[3]), o) for s, e, o in src[v[:2]] if s < v[3] and e > v[2]]
def shared_bp(v, u, src): return sum(max(0, min(e, f) - max(s, t)) for s, e, o in pieces(v, src) for t, f, p in pieces(u, src) if o == p)

def gen(d, ploidy=3, chroms=6, seed=1, size=30_000_000, cmin=3e6, cmax=9e6, cis=25000, trans=((0, 0, 1, 0, 20_000_000),), tmin=None, tmax=None, mismap=0.0, homolog=1.0, far=0.012, cut=True, frag=()):
    """trans: (chromosome, haplotype, chromosome, haplotype, position): the two exchange all beyond position. tmin, tmax: chain sizes in the
    exchanged stretches, and in the haplotypes listed in frag. cut: chains end at the breakpoint; else a chain may run across it, and then has alleles in two sets.
    mismap: the share of read ends placed on another copy of the same sequence, where that copy is now. homolog: contact between
    homologs, x that between other chromosomes (far, as a share of the pairs within one haplotype).
    Writes links.tsv, fai, alleles. -> {chain: (chromosome, haplotype, start, end, came from: first, last)}"""
    rg = np.random.default_rng(seed); os.makedirs(d, exist_ok=True); C = {}; n = 0; src = sources(trans, ploidy, chroms, size); part = {}
    for ka, ha, kb, hb, p in trans: part[(ka, ha)] = (kb, hb, p); part[(kb, hb)] = (ka, ha, p)
    for (k, h), segs in src.items():
        if cut:
            for s, e, o in segs:
                lo, hi = (cmin, cmax) if o == k and (k, h) not in frag or tmin is None else (tmin, tmax); p = s
                while p < e:
                    q = min(p + int(rg.uniform(lo, hi)), e); q = e if e - q < lo / 3 else q; C[f"c{n}"] = (k, h, p, q, o, o); n += 1; p = q
        else:
            p = 0
            while p < size:
                q = min(p + int(rg.uniform(cmin, cmax)), size); q = size if size - q < cmin / 3 else q; o = [x[2] for x in segs if x[0] < q and x[1] > p]; C[f"c{n}"] = (k, h, p, q, o[0], o[-1]); n += 1; p = q
    S = {t: sorted((v[2], c) for c, v in C.items() if v[:2] == t) for t in src}; st = {t: np.array([a for a, _ in v]) for t, v in S.items()}; names = {t: np.array([c for _, c in v]) for t, v in S.items()}
    T = collections.Counter(); L = collections.Counter()
    def swap(k, h, x):
        """a haplotype and a place on it <-> the haplotype that sequence came from (an exchange is its own inverse)"""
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
    w = lambda f, t: open(f"{d}/{f}", "w").write(t)
    w("links.tsv", "".join(f"{c}\t.\t{n}\n" for c, n in T.items()) + "".join(f"{a}\t{b}\t{n}\n" for (a, b), n in L.items() if n)); w("fai", "".join(f"{c}\t{v[3] - v[2]}\n" for c, v in C.items()))
    al = "#\n"; cs = list(C.items())
    for i, (a, v) in enumerate(cs):
        for b, u in cs[i + 1:]:
            if v[:2] == u[:2]: continue
            ov = shared_bp(v, u, src)
            if ov > 2e5: al += f"{a}\t{b}\t{int(ov * .8)}\t{int(ov * .8)}\t0.01\t3\n"
    w("alleles", al); return C

def score(d, C, script, ploidy, chroms, trans, size=30_000_000, extra=()):
    """-> None if the script failed, else (sets, {result: Mb} of displaced chains, {result: Mb} of the others, log lines about displaced chains)"""
    r = subprocess.run([sys.executable, script, f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", str(chroms), "--ploidy", str(ploidy), *extra], capture_output=True, text=True)
    if r.returncode: return None
    G = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(f"{d}/g.tsv") if l[0] != "#"}; ch = dict(l.split()[:2] for l in open(f"{d}/g.chroms.tsv")); src = sources(trans, ploidy, chroms, size)
    home = {t: max(collections.Counter({o: sum(e - s for s, e, p in v if p == o) for _, _, o in v}).items(), key=lambda x: x[1])[0] for t, v in src.items()}; by = collections.defaultdict(collections.Counter)
    for c, g in G.items():
        if g in ch: by[g][C[c][:2]] += C[c][3] - C[c][2]
    own = {g: v.most_common(1)[0][0] for g, v in by.items()}; sets = collections.defaultdict(collections.Counter)
    for g, t in own.items(): sets[ch[g]][home[t]] += sum(by[g].values())
    sc = {s: v.most_common(1)[0][0] for s, v in sets.items()}; out = (collections.Counter(), collections.Counter())
    for c, v in C.items():
        g = G.get(c, "unassigned"); t = v[4] != home[v[:2]] and v[5] != home[v[:2]]
        res = "unassigned" if g not in ch else ("right" if own[g] == v[:2] else "other_haplotype") if sc[ch[g]] == home[v[:2]] else "with_alleles" if t and sc[ch[g]] == v[4] else "other_set"
        out[0 if t else 1][res] += (v[3] - v[2]) / 1e6
    return len(set(ch.values())), dict(out[0]), dict(out[1]), [l for l in r.stdout.split("\n") if l.startswith("# displaced") or l.startswith("# not displaced")]

def one(t):
    old, tag, ploidy, chroms, kw = t
    with tempfile.TemporaryDirectory() as d:
        C = gen(d, ploidy=ploidy, chroms=chroms, **kw); tr = kw.get("trans", ((0, 0, 1, 0, 20_000_000),)); return tag, ploidy, chroms, sum(v[3] - v[2] for v in C.values()) / 1e6, score(d, C, old, ploidy, chroms, tr), score(d, C, NEW, ploidy, chroms, tr)

SEEDS = (1, 2, 3, 4, 5, 6)
CASES = []
for pl in (3, 2, 4):
    for mm in (0.0, 0.1, 0.2):
        for small in (False, True):
            if pl == 4 and (small or mm == 0.2): continue
            CASES += [(f"ploidy {pl}, 6 chromosomes, 10 Mb exchanged, {mm:.0%} of read ends on the wrong copy, " + ("exchanged stretches in chains of 0.3-4 Mb" if small else "chains of 3-9 Mb"), pl, 6, dict(seed=s, mismap=mm, **(dict(tmin=3e5, tmax=4e6) if small else {}))) for s in SEEDS]
CASES += [("ploidy 3, 9 chromosomes of 34 Mb, 16 Mb exchanged, 10% on the wrong copy, chains of 3-12 Mb", 3, 9, dict(seed=s, mismap=0.1, size=34_000_000, cmax=12e6, trans=((0, 0, 1, 0, 18_000_000),))) for s in SEEDS]
CASES += [("ploidy 3, 6 chromosomes, 20 of 30 Mb exchanged (the exchanged part is the larger), 10% on the wrong copy", 3, 6, dict(seed=s, mismap=0.1, trans=((0, 0, 1, 0, 10_000_000),))) for s in SEEDS]
CASES += [("ploidy 2, 6 chromosomes, 20 of 30 Mb exchanged (the exchanged part is the larger), 10% on the wrong copy", 2, 6, dict(seed=s, mismap=0.1, trans=((0, 0, 1, 0, 10_000_000),))) for s in SEEDS]
CASES += [("ploidy 3, 6 chromosomes, two exchanges (chromosomes 1 and 2, 3 and 4), 10% on the wrong copy", 3, 6, dict(seed=s, mismap=0.1, trans=((0, 0, 1, 0, 20_000_000), (2, 1, 3, 2, 22_000_000)))) for s in SEEDS]
CASES += [("ploidy 3, 6 chromosomes, 3 Mb exchanged, 10% on the wrong copy, chains of 1-3 Mb", 3, 6, dict(seed=s, mismap=0.1, cmin=1e6, cmax=3e6, trans=((0, 0, 1, 0, 27_000_000),))) for s in SEEDS]
CASES += [("ploidy 3, 6 chromosomes, 10 Mb exchanged, chains run across the breakpoint, 10% on the wrong copy", 3, 6, dict(seed=s, mismap=0.1, cut=False)) for s in SEEDS]
CASES += [("ploidy 3, 6 chromosomes, 10 Mb exchanged, homologs touch 3 x as much as other chromosomes, none on the wrong copy", 3, 6, dict(seed=s, homolog=3.0)) for s in SEEDS]
CASES += [(f"control, no exchange: ploidy {pl}, 6 chromosomes, {mm:.0%} on the wrong copy", pl, 6, dict(seed=s, mismap=mm, trans=())) for pl in (3, 2) for mm in (0.0, 0.1, 0.2) for s in SEEDS]
CASES += [("control, no exchange: ploidy 3, 6 chromosomes, one haplotype of one chromosome in chains of 0.3-1 Mb beside chains of 3-9 Mb, 10% on the wrong copy", 3, 6, dict(seed=s, mismap=0.1, trans=(), frag=((0, 0),), tmin=3e5, tmax=1e6)) for s in SEEDS]

if __name__ == "__main__":
    OLD = os.path.abspath(sys.argv[1]); res = collections.defaultdict(list)
    with multiprocessing.Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.imap(one, [(OLD,) + c for c in CASES]): res[r[0]].append(r)
    def line(v, k):
        ok = [r[k] for r in v if r[k] is not None]; tr = collections.Counter(); ot = collections.Counter(); tot = sum(r[3] for r in v if r[k] is not None)
        for s, a, b, _ in ok: tr.update(a); ot.update(b)
        good = sum(1 for r in v if r[k] is not None and set(r[k][1]) | set(r[k][2]) <= {"right", "unassigned"} and r[k][1].get("unassigned", 0) + r[k][2].get("unassigned", 0) < 0.02 * r[3] and r[k][0] == r[2])
        f = lambda c: ", ".join(f"{x} {c[x]:.0f}" for x in ("right", "with_alleles", "other_set", "other_haplotype", "unassigned") if c[x] >= 0.5) or "none"
        return f"{good}/{len(v)} genomes right" + (f" ({len(v) - len(ok)} failed)" if len(ok) < len(v) else "") + f"; sets {' '.join(str(s) for s, *_ in ok)}; displaced chains, Mb: {f(tr)}; other chains, Mb: {f(ot)}"
    for tag in dict.fromkeys(c[0] for c in CASES):
        v = res[tag]; said = sum(1 for r in v if r[5] and any(l.startswith("# displaced") for l in r[5][3])); turned = sum(1 for r in v if r[5] and any(l.startswith("# not displaced") for l in r[5][3]))
        print(f"{tag}\n     before: {line(v, 4)}\n     after:  {line(v, 5)}\n     displaced chains named in {said} of {len(v)} logs; candidates turned down in {turned}", flush=True)
