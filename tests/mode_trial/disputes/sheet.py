#!/usr/bin/env python3
'''The blind sheet of the mode trial: the places where two runs lay out the same chains differently, as versions X and Y in random order.

Usage: sheet.py GENOME TABLES OUT --seed N [--pairs raw_A:raw_B raw_B:raw_C A:B B:C] [--most 40]
  TABLES holds, for each run, RUN.chains.agp (12_shared/chains.agp) and RUN.GENOME.graph.agp and .graph.placement.tsv (13_scaffold).
  OUT/blind/places.md is for the judge. OUT/key/key.tsv says which run is which: not to be opened before the verdicts are in.

A place is a set of chains of 200 kb or more that sit on another scaffold in the two runs (haplotype numbers matched for each chromosome), or have
another neighbour. The window runs on, on both haplotypes, to two chains that one haplotype alone holds and that did not move, so a place
between shared chains can be read; it can therefore hold other places too. That once made a judge give one finding at many places
(issues.tsv, scoring, minneola). So each row marks [the place's own chains] and (chains of other places), and the joins that only one version
has are listed, for the own chains alone. Two comparisons are one question when both versions say the same of the own
chains: the same joins, between the same nearest chains that did not move. Over --most places in one comparison: that many at random, each as likely as its length (SCORING.md).
'''
import argparse, collections, os, random, re
MIN = 200_000
base = lambda t: t.rstrip("+-")
b0 = lambda c: re.sub(r"\.g\d+$", "", c)                  # a shared chain's copies carry their group's name
sw = lambda n: n[:-1] + ("2" if n[-1] == "1" else "1")
turn = lambda t: t[:-1] + ("+" if t[-1] == "-" else "-")
rev = lambda o: [turn(t) for t in o[::-1]]
join = lambda a, b: min((a, b), (turn(b), turn(a)))


def load(d, genome, r):
    """chain sizes, and {scaffold: [chain or unitig with its direction]}, read from the AGP, so that tails and connectors are in"""
    size, at, U, O = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
    for l in open(f"{d}/{r}.{genome}.graph.placement.tsv"):
        if l[0] != "#": s = l.rstrip("\n").split("\t"); size[b0(s[0])] = int(s[1]); at[s[0]] = s[3]
    for l in open(f"{d}/{r}.chains.agp"):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and s[4] == "W": U[s[5]].append((s[0], int(s[6]), int(s[7]), s[8]))
    for l in open(f"{d}/{r}.{genome}.graph.agp"):
        s = l.rstrip("\n").split("\t")
        if l[0] == "#" or s[4] in "NU": continue
        a, b = int(s[6]), int(s[7]); best = None
        for c, x, y, q in U.get(s[5], ()):
            v = min(b, y) - max(a, x)
            if at.get(c, s[0]) not in (".", s[0]): continue        # a copy placed on another scaffold
            if v > 0 and (best is None or v > best[0]): best = v, b0(c) + ("+" if q == s[8] else "-")
        t = best[1] if best else s[5] + s[8]
        if not O[s[0]] or O[s[0]][-1] != t: O[s[0]].append(t)
    return size, dict(O)


def differ(s1, O1, s2, O2):
    """places as sets of chains, chains that moved, joins of one version only, and the second run's scaffolds with matched haplotype numbers"""
    size = {**s1, **s2}; big = lambda o: [t for t in o if size.get(t[:-1], 0) >= MIN]
    where = lambda O: (lambda W: [W[t[:-1]].add(k) for k, o in O.items() for t in big(o)] and W or W)(collections.defaultdict(set))
    joins = lambda O: {join(a, b) for o in O.values() for q in [big(o)] for a, b in zip(q, q[1:])}
    S, T = where(O1), where(O2); vote = collections.Counter()
    for c in set(S) & set(T):
        if len(S[c]) == len(T[c]) == 1:
            a, b = min(S[c]), min(T[c])
            if a[:-1] == b[:-1]: vote[a[:-1], a == b] += size[c]
    flip = {c for c, _ in vote if vote[c, False] > vote[c, True]}
    O2 = {(sw(k) if k[:-1] in flip else k): o for k, o in O2.items()}; T = where(O2); A, B = joins(O1), joins(O2)
    moved = {c for c in set(S) | set(T) if S.get(c, set()) != T.get(c, set())}; par = {}
    def find(c):
        par.setdefault(c, c)
        while par[c] != c: c = par[c]
        return c
    for a, b in A ^ B: par[find(a[:-1])] = find(b[:-1])
    for c in moved: find(c)
    for a, b in A & B:                                          # neighbours in both runs that change haplotype together are one place
        if a[:-1] in moved and b[:-1] in moved: par[find(a[:-1])] = find(b[:-1])
    G = collections.defaultdict(set)
    for c in par: G[find(c)].add(c)
    return size, sorted(G.values(), key=sorted), moved, A - B, B - A, O2


def windows(size, O, g, moved):
    """{scaffold: (from, to)}: out from the place's chains to two chains a side that one haplotype alone holds and that did not move"""
    W = collections.defaultdict(set)
    for k, o in O.items():
        for t in o: W[t[:-1]].add(k)
    big = lambda t: size.get(t[:-1], 0) >= MIN
    fixed = lambda t: big(t) and len(W[t[:-1]]) == 1 and t[:-1] not in moved; F = set(g)
    while True:
        out, new = {}, set(F)
        for k, o in O.items():
            hit = [i for i, t in enumerate(o) if t[:-1] in F]
            if not hit: continue
            a, b, n = hit[0], hit[-1], 0
            while a > 0 and n < 2: a -= 1; n += fixed(o[a])
            n = 0
            while b < len(o) - 1 and n < 2: b += 1; n += fixed(o[b])
            out[k] = a, b; new |= {t[:-1] for i, t in enumerate(o[a:b + 1], a) if big(t) and len(W[t[:-1]]) == 2 and min(abs(i - h) for h in hit) <= 12}
        if new == F: return out
        F = new


def show(size, O1, O2, g, moved, others):
    """the two versions as text, each scaffold in one direction for both"""
    w = windows(size, O1, g, moved), windows(size, O2, g, moved); txt = [], []
    mark = lambda t: f"[{t}]" if t[:-1] in g else f"({t})" if t[:-1] in others else t
    for i, k in enumerate(sorted(set(w[0]) | set(w[1])), 1):
        ref = None
        for v, O in enumerate((O1, O2)):
            o = O.get(k); seg = w[v].get(k)
            if o and not seg:                                   # the same stretch as in the other version
                W = {t[:-1] for t in (O1, O2)[1 - v][k][w[1 - v][k][0]:w[1 - v][k][1] + 1]}; h = [j for j, t in enumerate(o) if t[:-1] in W]; seg = (min(h), max(h)) if h else None
            if not o or not seg: txt[v].append(f"s{i}: none of these chains"); continue
            a, b = seg; t = o[a:b + 1]; e = "END" if a == 0 else "...", "END" if b == len(o) - 1 else "..."
            if ref is None: ref = {u[:-1]: u[-1] for u in t}
            elif sum(1 if ref[u[:-1]] == u[-1] else -1 for u in t if u[:-1] in ref) < 0: t, e = rev(t), e[::-1]
            txt[v].append(" ".join([f"s{i}:", e[0], *map(mark, t), e[1]]))
    for v, O in enumerate((O1, O2)):
        got = {t[:-1] for o in O.values() for t in o}; txt[v].append("not placed: " + (", ".join(sorted(c for c in g if c not in got)) or "none"))
    return ["\n".join(t) for t in txt]


def core(size, O, g, moved):
    """what a version says about the place's own chains: on each scaffold, they and the nearest chain a side that one haplotype alone holds and that did not move"""
    W = collections.defaultdict(set); out = []
    for k, o in O.items():
        for t in o: W[t[:-1]].add(k)
    for o in O.values():
        big = [t for t in o if size.get(t[:-1], 0) >= MIN]; hit = [i for i, t in enumerate(big) if t[:-1] in g]
        if not hit: continue
        ok = lambda t: len(W[t[:-1]]) == 1 and t[:-1] not in moved
        t = [next((t for t in big[:hit[0]][::-1] if ok(t)), "END"), *(big[i] for i in hit), next((t for t in big[hit[-1] + 1:] if ok(t)), "END")]
        out.append(min(tuple(t), tuple("END" if x == "END" else turn(x) for x in t[::-1])))
    return tuple(sorted(out))


def questions(tables, genome, pairs, most, rng):
    """[(key, [(level, run1, run2, text1, text2, joins1, joins2, chains, bp, what each version says)])]: comparisons that ask the same share a key"""
    Q, L = {}, {}; dropped = {}
    for x, y in pairs:
        for r in (x, y): L.setdefault(r, load(tables, genome, r))
        size, G, moved, A, B, O2 = differ(*L[x], *L[y]); O1 = L[x][1]; every = set().union(*G) if G else set()
        bp = lambda g: sum(size[c] for c in g if c in moved) or sum(size[c] for c in g)
        if len(G) > most:
            dropped[x, y] = len(G) - most; G = sorted(sorted(G, key=lambda g: rng.random() ** (1 / bp(g)))[-most:], key=sorted)
        for g in G:
            a, b = show(size, O1, O2, g, moved, every - g); own = [sorted(" > ".join(j) for j in E if j[0][:-1] in g) for E in (A, B)]
            two = [(tuple(j), core(size, O, g, moved) if g & moved else ()) for j, O in zip(own, (O1, O2))]
            if two[0] == two[1]: two = [(q, t) for q, t in zip(two, (a, b))]                    # differs only in what lies between: never merged by its core
            Q.setdefault(frozenset(two), []).append(("raw" if x.startswith("raw") else "guided", x, y, a, b, *own, sorted(g), sum(size[c] for c in g & moved), two))
    return list(Q.items()), dropped


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("genome"); p.add_argument("tables"); p.add_argument("out"); p.add_argument("--seed", type=int, required=True)
    p.add_argument("--pairs", nargs="+", default=["raw_A:raw_B", "raw_B:raw_C", "A:B", "B:C"]); p.add_argument("--most", type=int, default=40)
    a = p.parse_args(); rng = random.Random(a.seed); items, dropped = questions(a.tables, a.genome, [q.split(":") for q in a.pairs], a.most, rng); rng.shuffle(items)
    for d in ("blind", "key"): os.makedirs(f"{a.out}/{d}", exist_ok=True)
    if os.path.exists(f"{a.out}/key/key.tsv"): p.error("OUT has a key already: a second sheet would no longer go with the verdicts")
    with open(f"{a.out}/blind/places.md", "w") as f, open(f"{a.out}/key/key.tsv", "w") as kf:
        print("#place", "level", "run_X", "run_Y", "moved_bp", "chains", sep="\t", file=kf)
        for n, (k, v) in enumerate(items, 1):
            first = v[0]; swap = rng.random() < .5; t = [(first[3], first[5]), (first[4], first[6])][::-1 if swap else 1]
            f.write(f"## P{n:02d}\n\nChains in question: {', '.join(first[7])}\n\n" + "".join(f"Version {q}\n\n```\n{s}\n```\n\nJoins of its own: {'; '.join(j) or 'none'}\n\n" for q, (s, j) in zip("XY", t)))
            for level, x, y, *_, g, bp, two in v:
                same = two[0] == first[9][0]                    # is this comparison's first run the first row's first version?
                X, Y = (x, y) if same != swap else (y, x); print(f"P{n:02d}", level, X, Y, bp, ",".join(g), sep="\t", file=kf)
    print(f"{len(items)} questions, {sum(len(v) for _, v in items)} comparisons" + "".join(f"; {x} and {y}: {n} places left out at random" for (x, y), n in dropped.items()))


if __name__ == "__main__":
    main()
