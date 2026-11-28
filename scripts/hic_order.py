#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Order and orient the chains of each haplotype group from evidence about the sample only.

Likelihood: every Hi-C pair between two chains implies a genomic distance given their order and
orientation; log P(distance) comes from the decay measured on pairs within chains, mixed with a
small flat background so that stray pairs (e.g. homolog crosstalk) do not dominate.

Prior: a link between two chain ends (--endLinks: graph overlaps, or reads joining the ends) adds
--linkBonus to the likelihood when those ends face each other in the order, because graph and read
evidence outranks Hi-C.

Telomeres (--telomeres, telomeres.py output on the chains) add --telBonus for each scaffold end where a chain's
telomeric end faces outwards: a telomere can only be at a chromosome end. Chains with a telomere or an end link are
always ordered, however few pairs they have.

Low-information chains (--stats, within-chain density below --minWithin; mostly satellite arrays) are handled in a
second stage: their few uniquely placed pairs do not follow linear distance, yet a few hundred of them can outweigh the
order of megabases of informative chains. Stage 1 orders with their pairs ignored (links and telomeres still count).
Stage 2 counts their pairs but moves only blocks made entirely of low-information chains, so the backbone is fixed.

Search: greedy insertion of chains longest first (every position and orientation), then local moves
(move any contiguous block to any position in either orientation, which includes reinserting one chain,
flipping and reversing a segment) to convergence. This is repeated from random orders, because a
single block move can be blocked when two blocks must move together (e.g. both carry a telomere bonus);
the best result over all starts is kept. Restarts stop after --patience in a row that do not beat the best (at most
--starts): the search spends effort where restarts still find better orders, and a group whose restarts keep failing
stops early (on 292, chr2 with 52 and 53 chains per group: 6 min instead of about 2 h, same order). Each group's restarts draw from a generator seeded by
the group's name, so a group's result does not depend on the others. The log gives, per group, the restarts run, those
that improved, and those that reached the best stage-1 order (in either direction): few reaching it means local optima, and an
order to read with its LLRs. Chains shorter than --minLen or with
fewer than --minPairs links to the group are appended unordered as 'unplaced_in_group'.

Output columns: group, rank, chain, orientation, length, links to group, orientation_llr, position_llr,
end_link (whether the junction with the previous chain has a link). The LLRs are the best alternative's
loss in log-likelihood: small values mean Hi-C does not settle that chain's orientation or position.

Usage: hic_order.py groups.tsv pairs.tsv.gz[,more.tsv.gz] chains.fai out.tsv [--endLinks links.tsv] [--decayIn decay.tsv]
       hic_order.py groups.tsv pairs.tsv.gz[,more] chains.fai - --decayOut decay.tsv
'''
import gzip, math, argparse, collections, sys, zlib
import numpy as np

EDGES = np.logspace(2, 9, 141)
def decay_hist(pairs_within):
    """Counts of within-chain pair distances in the decay model's log bins."""
    d = np.asarray(pairs_within, dtype=float); d = d[d > 0]
    return np.histogram(d, bins=EDGES)[0]
def decay_model(pairs_within, bg=1e-3, lengths=None, hist=None):
    """log P(contact | distance), up to a constant, from pairs within chains. With lengths (the chains the pairs came from), each bin is
    divided by the bp of chain at which that distance can be seen, sum(max(L - d, 0)) averaged over the bin: near the chain lengths few
    positions are that far apart, so raw counts fall away and understate long-range contact. The average is exact per chain (0 for
    L <= a, L - (a + b) / 2 for L >= b, (L - a)^2 / 2(b - a) between), so a bin the longest chain ends in is never divided by ~0."""
    edges = EDGES
    h = decay_hist(pairs_within) if hist is None else np.asarray(hist)
    w = np.diff(edges); dens = (h + 0.5) / w / max(h.sum(), 1)
    if lengths is not None:
        Ls = np.asarray(lengths, dtype=float)[:, None]; lo, hi = edges[None, :-1], edges[None, 1:]
        opp = np.where(Ls >= hi, Ls - (lo + hi) / 2, np.where(Ls > lo, (Ls - lo) ** 2 / (2 * (hi - lo)), 0.0)).sum(axis=0)
        dens = dens / np.maximum(opp, 1.0)
    c = np.sqrt(edges[:-1] * edges[1:]); lc, ld = np.log(c), np.log(dens)
    # beyond the observed range, extend with the slope of the last well-populated decade (bins with >= 50 pairs, or any pairs in a sparse
    # library); contact never rises with distance, so the slope is at most 0
    ok = np.where(h >= 50)[0]
    if len(ok) < 2: ok = np.where(h > 0)[0]
    if len(ok) == 0: return lambda x: np.zeros_like(np.asarray(x, dtype=float))
    last = ok[-1]; first = ok[max(0, len(ok) - 20)]
    slope = min((ld[last] - ld[first]) / (lc[last] - lc[first] + 1e-9), 0.0)
    ld2 = ld.copy(); ld2[last + 1:] = ld[last] + slope * (lc[last + 1:] - lc[last])
    floor = np.log(bg) + ld[ok].min()
    def logp(x):
        y = np.interp(np.log(np.maximum(x, 100.0)), lc, ld2)
        return np.logaddexp(y, floor)
    return logp

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("groups"); p.add_argument("pairs"); p.add_argument("fai"); p.add_argument("out")
    p.add_argument("--endLinks", help="end_a end_b weight, ends as chain+ / chain-")
    p.add_argument("--linkBonus", type=float, default=200.0)
    p.add_argument("--starts", type=int, default=40, help="most random restarts per group")
    p.add_argument("--patience", type=int, default=3, help="stop after this many restarts in a row that do not beat the best")
    p.add_argument("--stats", help="chain_stats.tsv")
    p.add_argument("--minWithin", type=float, default=700)
    p.add_argument("--telomeres", help="telomeres.py output for the chains")
    p.add_argument("--telBonus", type=float, default=20000.0)
    p.add_argument("--gap", type=int, default=20000, help="assumed gap between adjacent chains, bp")
    p.add_argument("--minLen", type=int, default=20000)
    p.add_argument("--minPairs", type=int, default=10)
    p.add_argument("--maxPairs", type=int, default=3000, help="subsample per chain pair (scaled back in the score)")
    p.add_argument("--decayNorm", action="store_true", help="divide the distance histogram by the bp at which each distance can be seen")
    p.add_argument("--decayOut", help="write the within-chain distance histogram (and the chains it came from) here and stop: the decay "
                   "model is the same for every group, so stage 09 builds it once instead of once per chromosome job")
    p.add_argument("--decayIn", help="read the histogram --decayOut wrote, instead of collecting within-chain pairs")
    p.add_argument("--runsOut", help="per run (chains joined by end links): Hi-C-only orientation and position LLRs, and whether stage 3 moved it")
    p.add_argument("--junctionsOut", help="per junction between runs in the output order: what set it (hic or homolog) and its homolog support")
    p.add_argument("--alleleBlocks", help="alleles.blocks.tsv: enables stage 3, which places Hi-C-blind runs by the homologs' graph-joined runs")
    p.add_argument("--repeat", help="chain_repeat.tsv: chains over --maxRepeat are not used to lift positions to a homolog")
    p.add_argument("--maxRepeat", type=float, default=0.5)
    p.add_argument("--blindLLR", type=float, default=20.0, help="a run is Hi-C-blind when its Hi-C-only orientation or position LLR is below "
                   "this; stage 3 never accepts a move that costs Hi-C more than this")
    p.add_argument("--homWindow", type=int, default=300000, help="bp at a run end lifted to the homolog")
    p.add_argument("--homMaxDist", type=int, default=1000000, help="two run ends support a junction when they lift this close in one homolog run")
    a = p.parse_args()
    L = { l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) }
    gr = collections.defaultdict(list); of = {}
    for l in open(a.groups):
        if l[0] == "#": continue
        c, n, g = l.rstrip().split("\t")
        if g != "unassigned": gr[g].append(c); of[c] = g
    within = []; wchains = set(); P = collections.defaultdict(list); H = None
    if a.decayIn:
        for l in open(a.decayIn):
            k, *v = l.rstrip("\n").split("\t")
            if k == "hist": H = [int(x) for x in v]
            elif k == "chain": wchains.add(v[0])
    for l in (l for f in a.pairs.split(",") for l in gzip.open(f, "rt")):
        x, u, y, v = l.split("\t")
        if x == y:
            if H is None: within.append(abs(int(u) - int(v))); wchains.add(x)
            continue
        if a.decayOut: continue
        if x in of and y in of and of[x] == of[y]:
            u = int(u); v = int(v)
            if x < y: P[(x, y)].append((u, v))
            else: P[(y, x)].append((v, u))
    if a.decayOut:
        with open(a.decayOut, "w") as o:
            o.write("hist\t" + "\t".join(str(int(x)) for x in decay_hist(within)) + "\n")
            for c in sorted(wchains): o.write(f"chain\t{c}\n")
        return
    logp = decay_model(within, lengths=[L[c] for c in wchains] if a.decayNorm else None, hist=H)
    rng = np.random.default_rng(1)
    A = {}; W = {}
    for k, v in P.items():
        arr = np.asarray(v, dtype=float); W[k] = 1.0
        if len(arr) > a.maxPairs:
            W[k] = len(arr) / a.maxPairs; arr = arr[rng.choice(len(arr), a.maxPairs, replace=False)]
        A[k] = arr
    bonus = collections.defaultdict(float)
    if a.endLinks:
        for l in open(a.endLinks):
            if l[0] == "#" or not l.strip(): continue
            s = l.split(); bonus[frozenset(((s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1])))] = max(bonus[frozenset(((s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1])))], a.linkBonus)
    tel = {}
    if a.telomeres:
        for l in open(a.telomeres):
            if l[0] == "#": continue
            r = l.rstrip().split("\t"); tel[r[0]] = r[4]
    def tel_score(order):
        if not order or not tel: return 0.0
        s = 0.0
        c, o = order[0]; call = tel.get(c, "--")          # the first chain's left end faces out
        if (call[0] if o == "+" else call[1]) == "T": s += a.telBonus
        c, o = order[-1]; call = tel.get(c, "--")         # the last chain's right end faces out
        if (call[1] if o == "+" else call[0]) == "T": s += a.telBonus
        return s
    lowinfo = set(); stage2 = [False]
    if a.stats:
        lowinfo = { l.split("\t")[0] for l in open(a.stats) if l[0] != "#" and float(l.split("\t")[2]) < a.minWithin }
    def pair_score(i, oi, j, oj, between):
        '''i before j in the scaffold, orientations oi/oj, `between` bp between them'''
        k = (i, j) if i < j else (j, i)
        if k not in A or (not stage2[0] and (i in lowinfo or j in lowinfo)): return 0.0
        arr = A[k]; xi, xj = (arr[:, 0], arr[:, 1]) if i < j else (arr[:, 1], arr[:, 0])
        di = L[i] - xi if oi == "+" else xi     # distance from the read to i's end that faces j
        dj = xj if oj == "+" else L[j] - xj     # distance from j's end that faces i to the read
        return float(W[k] * logp(di + dj + between).sum())
    cache = {}
    def ps(i, oi, j, oj, between):
        b = int(round(between / 5000.0))        # memoise on 5 kb of spacing: enough for this decay
        key = (i, oi, j, oj, b, stage2[0])
        if key not in cache: cache[key] = pair_score(i, oi, j, oj, b * 5000.0)
        return cache[key]
    # partners with pairs, per stage: a chain pair without pairs scores exactly 0.0, so skipping it leaves every total
    # unchanged (same terms, same order of addition) and the search identical; with many chains most pairs are empty
    NB = [collections.defaultdict(set), collections.defaultdict(set)]
    for i, j in A:
        NB[1][i].add(j); NB[1][j].add(i)
        if i not in lowinfo and j not in lowinfo: NB[0][i].add(j); NB[0][j].add(i)
    def total(order):
        s = 0.0; pos = 0; st = []
        for c, o in order: st.append(pos); pos += L[c] + a.gap
        nb_stage = NB[1] if stage2[0] else NB[0]
        for m in range(len(order)):
            i, oi = order[m]; nb = nb_stage[i]; sm = st[m] + L[i]
            if nb:
                for n in range(m + 1, len(order)):
                    j, oj = order[n]
                    if j in nb: s += ps(i, oi, j, oj, st[n] - sm)
            if m + 1 < len(order):
                i, oi = order[m]; j, oj = order[m + 1]
                e1 = (i, oi); e2 = (j, "-" if oj == "+" else "+")
                s += bonus.get(frozenset((e1, e2)), 0.0)
        return s + tel_score(order)
    def links_to(c, cs):
        return sum(len(P.get((c, x) if c < x else (x, c), ())) for x in cs if x != c)
    res = {}
    for g in sorted(gr):
        cs = sorted(gr[g], key=lambda c: -L[c])
        # a chain that is its whole group has nothing to link to, and is already in order
        linked = { e[0] for k in bonus for e in k }
        use = cs if len(cs) == 1 else [ c for c in cs if (L[c] >= a.minLen and links_to(c, cs) >= a.minPairs) or c in linked or "T" in tel.get(c, "") ]
        rest = [ c for c in cs if c not in use ]
        def climb(order, only_low=False):
            cur = total(order); improved = True; rounds = 0
            n = len(order)
            while improved and rounds < 200:
                improved = False; rounds += 1
                for size in range(1, n + 1):
                    for x in range(n - size + 1):
                        seg = order[x:x + size]; base = order[:x] + order[x + size:]
                        if only_low and any(c not in lowinfo for c, _ in seg): continue
                        rev = [ (c, "-" if o == "+" else "+") for c, o in reversed(seg) ]
                        for pos in range(len(base) + 1):
                            for sg in (seg, rev):
                                t = base[:pos] + sg + base[pos:]
                                if t == order: continue
                                s = total(t)
                                if s > cur + 1e-6: cur, order, improved = s, t, True; break
                            if improved: break
                        if improved: break
                    if improved: break
            return cur, order, rounds
        order = []
        for c in use:
            best = None
            for pos in range(len(order) + 1):
                for o in "+-":
                    t = order[:pos] + [(c, o)] + order[pos:]; s = total(t)
                    if best is None or s > best[0]: best = (s, t)
            order = best[1]
        cur, order, it = climb(order)
        greedy = cur; wins = 0; runs = []; miss = 0
        canon = lambda o: min(tuple(o), tuple((c, "-" if x == "+" else "+") for c, x in reversed(o)))   # an order and its reverse are one scaffold
        if len(order) > 2:
            rg = np.random.default_rng(zlib.crc32(g.encode()))
            for st in range(a.starts):
                t = [ (use[i], "+-"[int(rg.integers(2))]) for i in rg.permutation(len(use)) ]
                s, t, _ = climb(t); runs.append(canon(t))
                if s > cur + 1e-6: cur, order = s, t; wins += 1; miss = 0
                else: miss += 1
                if miss >= a.patience: break
        if cur > greedy + 1e-6: print(f"# {g}: restarts improved the score by {cur - greedy:.1f}", file=sys.stderr)
        if runs: print(f"# {g}: restarts {len(runs)} of at most {a.starts} (patience {a.patience}), improved {wins}, reached the best order {sum(r == canon(order) for r in runs)}", file=sys.stderr)
        stage2[0] = True
        cur, order, _ = climb(order, only_low=True)
        stage2[0] = False
        res[g] = {"order": order, "rest": rest, "cs": cs, "it": it}

    # Runs and Hi-C alone. Link and telomere bonuses are in total() and in the LLRs above, so a chain joined by graph links reads as
    # confident whatever Hi-C says. The units Hi-C decides are runs (chains joined by end links); hic() scores an order by Hi-C only.
    # On 17Q015 chr2 four runs of 1-6 Mb sat at junctions with 0-5 pairs per 500 kb: Hi-C could not tell their order from any other,
    # while the homolog's graph-joined sequence crossed each junction's position without a gap.
    flip1 = lambda o: "-" if o == "+" else "+"
    def hic(order):
        keep = stage2[0]; stage2[0] = False
        s = 0.0; pos = 0; st = []
        for c, o in order: st.append(pos); pos += L[c] + a.gap
        for m in range(len(order)):
            i, oi = order[m]; nb = NB[0][i]; sm = st[m] + L[i]
            if nb:
                for n in range(m + 1, len(order)):
                    j, oj = order[n]
                    if j in nb: s += ps(i, oi, j, oj, st[n] - sm)
        stage2[0] = keep
        return s
    def priors(order):
        s = sum(bonus.get(frozenset(((i, oi), (j, flip1(oj)))), 0.0) for (i, oi), (j, oj) in zip(order, order[1:]))
        return s + tel_score(order)
    def joined(x, y): return frozenset(((x[0], x[1]), (y[0], flip1(y[1])))) in bonus
    def split_runs(order):
        R = []
        for k, x in enumerate(order):
            if k and joined(order[k - 1], x): R[-1].append(x)
            else: R.append([x])
        return R
    flipr = lambda r: [(c, flip1(o)) for c, o in reversed(r)]
    flat = lambda R: [x for r in R for x in r]
    def run_llrs(R):
        """per run, Hi-C-only loss of flipping it in place, and of its best other place in either orientation"""
        cur = hic(flat(R)); llr = []
        for i in range(len(R)):
            if len(R) == 1: llr.append((float("inf"), float("inf"))); continue
            ol = cur - hic(flat(R[:i] + [flipr(R[i])] + R[i + 1:]))
            rest_ = R[:i] + R[i + 1:]; best = None
            for q in range(len(rest_) + 1):
                for v in (R[i], flipr(R[i])):
                    if q == i and v is R[i]: continue
                    s = hic(flat(rest_[:q] + [v] + rest_[q:]))
                    if best is None or s > best: best = s
            llr.append((ol, cur - best))
        return llr
    RU = {g: split_runs(res[g]["order"]) for g in res}
    LL = {g: run_llrs(RU[g]) for g in res}
    blind = {g: [min(x) < a.blindLLR for x in LL[g]] for g in res}

    # Stage 3 (--alleleBlocks). A Hi-C-blind run may move only to junctions that a homolog's graph-joined sequence crosses: both facing ends
    # lift, through allele blocks or a shared copy, into one run of the homolog (never across the homolog's own Hi-C junctions, so two guesses
    # cannot support each other), close together and facing each other. A move must gain homolog support, keep every link and telomere
    # term, and cost Hi-C under --blindLLR, so where Hi-C decides the order it stays as it was. Positions come from stage-2 orders.
    base = lambda c: c.split(".")[0]
    where = collections.defaultdict(list); AB = collections.defaultdict(list); sat = set()
    if a.alleleBlocks:
        if a.repeat:
            sat = { l.split("\t")[0] for l in open(a.repeat) if l[0] != "#" and float(l.split("\t")[2]) > a.maxRepeat }
        for g in res:
            pos = 0
            for ri, r in enumerate(RU[g]):
                for c, o in r:
                    where[base(c)].append((g, c, pos, o, ri)); pos += L[c] + a.gap
        for l in open(a.alleleBlocks):
            if l[0] == "#" or not l.strip(): continue
            x, s1, e1, y, s2, e2, _, st = l.rstrip("\n").split("\t")[:8]
            if x in sat or y in sat: continue
            AB[x].append((int(s1), int(e1), y, int(s2), int(e2), st)); AB[y].append((int(s2), int(e2), x, int(s1), int(e1), st))
    LC = {}
    def lift(g, c, end):
        """where the last --homWindow bp at chain c's end ('+' its end, '-' its start) lie in each homolog group:
        {h: (run in h, scaffold position, direction on h that leads out of the run end)}"""
        if (g, c, end) in LC: return LC[(g, c, end)]
        W = a.homWindow; Lc = L[c]; bc = base(c); d = 1 if end == "+" else -1
        lo, hi = (max(0, Lc - W), Lc) if d > 0 else (0, min(Lc, W))
        cand = []
        if bc not in sat:
            for h, m, S, om, ri in where.get(bc, ()):            # a shared copy: the same sequence on the homolog
                if h != g: cand.append((hi - lo, h, m, S, om, ri, hi if d > 0 else lo, d))
            for a1, a2, bm, b1, b2, st in AB.get(bc, ()):
                ov = min(a2, hi) - max(a1, lo)
                if ov <= 0: continue
                x = min(a2, hi) if d > 0 else max(a1, lo)       # the block's point nearest the run end
                f = (x - a1) / max(a2 - a1, 1)
                y = b1 + f * (b2 - b1) if st == "+" else b2 - f * (b2 - b1)
                for h, m, S, om, ri in where.get(bm, ()):
                    if h != g: cand.append((ov, h, m, S, om, ri, y, d if st == "+" else -d))
        best = {}
        for ov, h, m, S, om, ri, y, dm in cand:
            if h not in best or ov > best[h][0]:
                best[h] = (ov, ri, S + y if om == "+" else S + L[m] - y, dm if om == "+" else -dm)
        LC[(g, c, end)] = { h: v[1:] for h, v in best.items() }
        return LC[(g, c, end)]
    def support(g, x, y):
        """homologs whose graph-joined sequence crosses the junction of x's right end and y's left end"""
        e1, e2 = lift(g, x[0], x[1]), lift(g, y[0], flip1(y[1])); n = 0
        for h in e1:
            if h not in e2: continue
            r1, p1, u1 = e1[h]; r2, p2, u2 = e2[h]
            if r1 == r2 and u2 == -u1 and (p2 - p1) * u1 >= -a.homWindow and abs(p2 - p1) <= a.homMaxDist: n += 1
        return n
    final = {}; moved = {}
    for g in sorted(res):
        R = RU[g]; arr = [(k, False) for k in range(len(R))]
        mat = lambda arr: [x for k, f in arr for x in (flipr(R[k]) if f else R[k])]
        hom = lambda arr: sum(support(g, (flipr(R[k1]) if f1 else R[k1])[-1], (flipr(R[k2]) if f2 else R[k2])[0]) for (k1, f1), (k2, f2) in zip(arr, arr[1:]))
        if a.alleleBlocks and any(blind[g]) and len(R) > 1:
            h0 = hom(arr); o0 = mat(arr); hic0 = hic(o0); hc = hic0; pc = priors(o0); hcur = h0
            for _ in range(100):
                best = None; n = len(arr)
                for size in range(1, n + 1):
                    for x in range(n - size + 1):
                        seg = arr[x:x + size]
                        if not all(blind[g][k] for k, _ in seg): continue
                        rest_ = arr[:x] + arr[x + size:]; rev = [(k, not f) for k, f in reversed(seg)]
                        for q in range(len(rest_) + 1):
                            for sg in (seg, rev):
                                t = rest_[:q] + sg + rest_[q:]
                                if t == arr: continue
                                ht = hom(t)
                                if ht <= hcur: continue
                                ot = mat(t)
                                if priors(ot) < pc - 1e-6: continue
                                st_ = hic(ot)
                                if st_ < hc - a.blindLLR: continue
                                if best is None or (ht, st_) > best[:2]: best = (ht, st_, t)
                if best is None: break
                hcur, hc, arr = best
            if arr != [(k, False) for k in range(len(R))]:
                print(f"# {g}: stage 3 moved Hi-C-blind runs: homolog-supported junctions {h0} -> {hcur}, Hi-C {hc - hic0:+.1f}", file=sys.stderr)
        final[g] = mat(arr); moved[g] = { k for i, (k, f) in enumerate(arr) if (k, f) != (i, False) }
        moved[g].update(k for k in range(len(R)) if (k, False) not in arr and (k, True) in arr)

    out = open(a.out, "w")
    out.write("#group\trank\tchain\torientation\tlength\tlinks\torientation_llr\tposition_llr\tend_link\n")
    stage2[0] = True
    for g in sorted(res):
        order = final[g]; rest = res[g]["rest"]; cs = res[g]["cs"]; cur = total(order); n = len(order)
        for r, (c, o) in enumerate(order):
            flip = order[:r] + [(c, "-" if o == "+" else "+")] + order[r + 1:]
            ollr = cur - total(flip)
            base_ = order[:r] + order[r + 1:]
            pl = [ total(base_[:q] + [(c, o2)] + base_[q:]) for q in range(n) if q != r for o2 in "+-" ]
            pllr = cur - max(pl) if pl else float("inf")
            el = "."
            if r:
                pc_, po = order[r - 1]
                el = "yes" if frozenset(((pc_, po), (c, "-" if o == "+" else "+"))) in bonus else "no"
            out.write(f"{g}\t{r+1}\t{c}\t{o}\t{L[c]}\t{links_to(c, cs)}\t{ollr:.1f}\t{pllr:.1f}\t{el}\n")
        for c in rest: out.write(f"{g}\t.\t{c}\t.\t{L[c]}\t{links_to(c, cs)}\t.\t.\tunplaced_in_group\n")
        print(f"# {g}: {n} ordered, {len(rest)} not ordered, iterations {res[g]['it']}", file=sys.stderr)
    stage2[0] = False
    out.close()
    if a.runsOut:
        with open(a.runsOut, "w") as o:
            o.write("#group\trun\tfirst\tlast\tchains\tbp\thic_orientation_llr\thic_position_llr\thic_blind\tmoved\n")
            for g in sorted(res):
                for k, r in enumerate(RU[g]):
                    ol, pl = LL[g][k]
                    o.write(f"{g}\t{k+1}\t{r[0][0]}{r[0][1]}\t{r[-1][0]}{r[-1][1]}\t{len(r)}\t{sum(L[c] for c, _ in r)}\t{ol:.1f}\t{pl:.1f}\t"
                            f"{'yes' if blind[g][k] else 'no'}\t{'yes' if k in moved[g] else 'no'}\n")
    if a.junctionsOut:
        with open(a.junctionsOut, "w") as o:
            o.write("#group\tleft_end\tright_end\tset_by\thomolog_support\n")
            for g in sorted(res):
                before = { frozenset(((x[0], x[1]), (y[0], flip1(y[1])))) for x, y in zip(res[g]["order"], res[g]["order"][1:]) }
                for x, y in zip(final[g], final[g][1:]):
                    if joined(x, y): continue
                    k = frozenset(((x[0], x[1]), (y[0], flip1(y[1]))))
                    o.write(f"{g}\t{x[0]}{x[1]}\t{y[0]}{flip1(y[1])}\t{'hic' if k in before else 'homolog'}\t{support(g, x, y) if a.alleleBlocks else '.'}\n")

if __name__ == "__main__":
    main()
