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
import gzip, math, argparse, collections, os, sys, zlib
import numpy as np

EDGES = np.logspace(2, 9, 141)
S3BIN = 1_000_000   # stage 3 coverage bins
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
    p.add_argument("--alleleBlocks", help="alleles.blocks.tsv: enables stage 3, which proposes orders for runs at Hi-C-blind junctions from the "
                   "homologs' graph-joined runs (needs --calibration)")
    p.add_argument("--calibration", help="hic_calibrate.py output: linked-junction ratio quantiles and background levels")
    p.add_argument("--repeat", help="chain_repeat.tsv: chains over --maxRepeat are not used to lift positions to a homolog")
    p.add_argument("--maxRepeat", type=float, default=0.5)
    p.add_argument("--blindLLR", type=float, default=20.0, help="runs table only: a run whose Hi-C-only orientation or position LLR is below this")
    p.add_argument("--window", type=int, default=500000, help="bp each side of a junction, kept inside the run, for the junction's Hi-C counts")
    p.add_argument("--vetoLLR", type=float, default=5.0, help="stage 3 drops a move when a moved run's own measured pairs (or all moved "
                   "runs together) prefer the order before stage 3 by more than this (and exceed --vetoZ)")
    p.add_argument("--vetoZ", type=float, default=2.0, help="minimum Vuong z-score magnitude (-LLR / SE) required alongside --vetoLLR "
                   "to veto a move (0 disables)")
    p.add_argument("--sharedVeto", choices=("exclude", "hombg"), default="hombg", help="pairs with a shared chain in the veto: left out, "
                   "or kept with per-copy coverage and bg_inter + (dosage - 1) * bg_hom")
    p.add_argument("--applyHomolog", action="store_true", help="write stage 3's orders; by default they are only proposed (--proposalsOut)")
    p.add_argument("--proposalsOut", help="stage 3 proposals: per group, the order before and after, each changed junction and the veto terms")
    p.add_argument("--orderIn", help="an order.tsv to start stage 3 from, skipping the stage 1 and 2 search (tests)")
    p.add_argument("--depth2Max", type=int, default=8, help="groups with at most this many breakable blocks also try every pair of moves")
    p.add_argument("--maxInformative", type=float, default=0.5, help="stage 3 moves only runs with less than this fraction of their bp in "
                   "unique (unshared) chains at or above --minWithin: a run Hi-C can see is never moved on homolog evidence")
    p.add_argument("--homWindow", type=int, default=300000, help="bp at a run end lifted to the homolog, walking into the run past short chains")
    p.add_argument("--homMaxDist", type=int, default=1000000, help="two run ends support a junction when they lift this close in one homolog run")
    a = p.parse_args()
    L = { l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) }
    gr = collections.defaultdict(list); of = {}
    for l in open(a.groups):
        if l[0] == "#": continue
        c, n, g = l.rstrip().split("\t")
        if g != "unassigned": gr[g].append(c); of[c] = g
    within = []; wchains = set(); P = collections.defaultdict(list); H = None
    # stage 3 uses measured pairs only (the first pairs file; later files are projected pairs): Pm between chains of one group, Wm within
    # chains, and cov, each 1 Mb bin's pair ends whose mate is on another chain
    Pm = collections.defaultdict(list); Wm = collections.defaultdict(list); cov = collections.Counter(); S3 = bool(a.alleleBlocks)
    bidx = lambda c, u: min(int(u) // S3BIN, max(0, (L[c] - 1) // S3BIN))
    if a.decayIn:
        for l in open(a.decayIn):
            k, *v = l.rstrip("\n").split("\t")
            if k == "hist": H = [int(x) for x in v]
            elif k == "chain": wchains.add(v[0])
    for fi, f in enumerate(a.pairs.split(",")):
        for l in gzip.open(f, "rt"):
            x, u, y, v = l.split("\t")
            if x == y:
                if H is None: within.append(abs(int(u) - int(v))); wchains.add(x)
                if S3 and fi == 0 and x in of: Wm[x].append((int(u), int(v)))
                continue
            if a.decayOut: continue
            if S3 and fi == 0:
                if x in of: cov[(x, bidx(x, u))] += 1
                if y in of: cov[(y, bidx(y, v))] += 1
            if x in of and y in of and of[x] == of[y]:
                u = int(u); v = int(v)
                if x < y: P[(x, y)].append((u, v))
                else: P[(y, x)].append((v, u))
                if S3 and fi == 0:
                    if x < y: Pm[(x, y)].append((u, v))
                    else: Pm[(y, x)].append((v, u))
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
    lowinfo = set(); trans_total = {}; stage2 = [False]
    if a.stats:
        for l in open(a.stats):
            if l[0] == "#" or not l.strip(): continue
            s = l.rstrip("\n").split("\t")
            if float(s[2]) < a.minWithin: lowinfo.add(s[0])
            if len(s) >= 5 and s[4] not in ("", "."):
                trans_total[s[0]] = float(s[4]) * L.get(s[0], int(s[1])) / 1e6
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
    res = {}; OI = collections.defaultdict(list); OR = collections.defaultdict(list)
    if a.orderIn:
        for l in open(a.orderIn):
            r = l.rstrip("\n").split("\t")
            if r[0][0] == "#" or r[0] not in gr: continue
            if r[1] == ".": OR[r[0]].append(r[2])
            else: OI[r[0]].append((r[2], r[3]))
    for g in sorted(gr):
        cs = sorted(gr[g], key=lambda c: -L[c])
        if a.orderIn:
            res[g] = {"order": OI[g], "rest": OR[g], "cs": cs, "it": 0}; continue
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
    # confident whatever Hi-C says. The units Hi-C decides are runs (chains joined by end links). hic() scores an order by Hi-C only, with
    # the pairs stage 2 counted (low-information and projected pairs too): without them a run beside a low-information spacer read as
    # better placed elsewhere, because jumping the spacer shortened every pair across it (17Q015 g16, g05, g14: position LLRs to -727).
    flip1 = lambda o: "-" if o == "+" else "+"
    def priors(order):
        s = sum(bonus.get(frozenset(((i, oi), (j, flip1(oj)))), 0.0) for (i, oi), (j, oj) in zip(order, order[1:]))
        return s + tel_score(order)
    def hic(order):
        keep = stage2[0]; stage2[0] = True
        s = total(order) - priors(order)
        stage2[0] = keep
        return s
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

    # Stage 3 (--alleleBlocks). Where Hi-C cannot settle a junction between runs, the homologs' graph-joined sequence may propose it.
    # The rules came from the 17Q015 chr2 case, its external reviews and the synthetic tests (review/17Q015_chr2 on the review branch):
    #  - a junction the move breaks is breakable when cross == 0 (either blind or unsupported), or cross == 1 and either Hi-C could not
    #    see it (q90 expectation < 5) or Hi-C actively contradicts it (q10 expectation >= 5, P(X <= 1) < 0.01);
    #  - a junction the move creates needs homolog support, Hi-C confirmation, or a run with no homolog lift on one side; it is refused
    #    if Hi-C could see it and shows too few pairs (q10 expectation >= 5, P(X <= cross) < 0.01) or a homolog contradicts it;
    #  - homolog support counts only a homolog's graph-joined run, so two Hi-C guesses never support each other; a homolog contradicts
    #    when its run holds both ends in another arrangement, or when either end lifts inside a different homolog run with > --homMaxDist
    #    of graph-joined sequence continuing past it (ploidy >= 3: no support, and an alarm when another homolog agrees);
    #  - a run with no homolog lift keeps every other run on the same side of it, so a haplotype-specific insertion is never ejected
    #    (except tiny < 500 kb stage-2 low-information chains, which stage 1 did not place and should not deadlock blind-region fixes);
    #  - the veto: each moved run's own measured pairs, conditional on their count (one free scale per moved run, and per pair of moved
    #    runs, so a shorter order scores no better for being shorter), length-normalised decay plus fixed background from --calibration
    #    (shared chains use 1x per-copy coverage from --stats and per-chromosome bg_hom); a run whose own terms lose more than --vetoLLR
    #    with Vuong z-score below -(--vetoZ), or all terms together, drops the move;
    #  - a run with --maxInformative or more of its bp in unique informative chains is never moved: the veto cannot protect a run whose
    #    orientation evidence sits in breakpoint regions Hi-C cannot map (a synthetic inversion on the triploid test genome).
    # Link and telomere terms must not drop. Moves are proposals unless --applyHomolog.
    base = lambda c: c.split(".")[0]
    shared_groups = collections.defaultdict(set)
    for c in L:
        if "." in c:
            bc, sg = c.rsplit(".", 1); shared_groups[bc].add(sg)
    where = collections.defaultdict(list); run_span = {}; AB = collections.defaultdict(list); sat = set(); CAL = {}
    if a.alleleBlocks:
        if not a.calibration: sys.exit("--alleleBlocks needs --calibration (hic_calibrate.py)")
        CAL = {l.split("\t")[0]: float(l.rstrip("\n").split("\t")[1]) for l in open(a.calibration) if l.strip() and l[0] != "#"}
        if a.repeat:
            sat = { l.split("\t")[0] for l in open(a.repeat) if l[0] != "#" and float(l.split("\t")[2]) > a.maxRepeat }
        for g in res:
            pos = 0
            for ri, r in enumerate(RU[g]):
                rs = pos
                for c, o in r:
                    where[base(c)].append((g, c, pos, o, ri)); pos += L[c] + a.gap
                run_span[(g, ri)] = (rs, pos - a.gap)
        for l in open(a.alleleBlocks):
            if l[0] == "#" or not l.strip(): continue
            x, s1, e1, y, s2, e2, _, st = l.rstrip("\n").split("\t")[:8]
            if x in sat or y in sat: continue
            AB[x].append((int(s1), int(e1), y, int(s2), int(e2), st)); AB[y].append((int(s2), int(e2), x, int(s1), int(e1), st))
    Pa = {k: np.asarray(v, dtype=float) for k, v in Pm.items()}
    Wa = {k: np.asarray(v, dtype=float) for k, v in Wm.items()}
    LC = {}
    def lift(g, c, end, W):
        """where the last W bp at chain c's end ('+' its end, '-' its start) lie in each homolog group:
        {h: (run in h, scaffold position of the end, direction on h that leads out of the end)}"""
        key = (g, c, end, W)
        if key in LC: return LC[key]
        Lc = L[c]; bc = base(c); d = 1 if end == "+" else -1
        lo, hi = (max(0, Lc - W), Lc) if d > 0 else (0, min(Lc, W))
        cand = []
        if bc not in sat:
            for h, m, S, om, ri in where.get(bc, ()):            # a shared copy: the same sequence on the homolog
                if h != g: cand.append((hi - lo, h, m, S, om, ri, hi if d > 0 else lo, d, 0))
            for a1, a2, bm, b1, b2, st in AB.get(bc, ()):
                ov = min(a2, hi) - max(a1, lo)
                if ov <= 0: continue
                x = min(a2, hi) if d > 0 else max(a1, lo)       # the block's point nearest the end
                f = (x - a1) / max(a2 - a1, 1)
                y = b1 + f * (b2 - b1) if st == "+" else b2 - f * (b2 - b1)
                for h, m, S, om, ri in where.get(bm, ()):
                    if h != g: cand.append((ov, h, m, S, om, ri, y, d if st == "+" else -d, (hi - x) if d > 0 else (x - lo)))
        best = {}
        for ov, h, m, S, om, ri, y, dm, off in cand:
            if h not in best or ov > best[h][0]:
                u = dm if om == "+" else -dm
                best[h] = (ov, ri, (S + y if om == "+" else S + L[m] - y) + u * off, u)   # extended to the chain end
        LC[key] = { h: v[1:] for h, v in best.items() }
        return LC[key]
    def lift_run(g, k, side):
        """the run end ('end' or 'start' of RU[g][k] as ordered) lifted to each homolog: walk into the run up to --homWindow, so a short
        chain at the end that lifts nowhere does not hide the run (17Q015 chr2: chain0185, chain0250)"""
        key = ("run", g, k, side)
        if key in LC: return LC[key]
        r = RU[g][k]; seq = list(reversed(r)) if side == "end" else r; off = 0; out = {}
        for c, o in seq:
            if off >= a.homWindow: break
            facing = (o if side == "end" else flip1(o))
            for h, (ri, P_, u) in lift(g, c, facing, a.homWindow - off).items():
                if h not in out: out[h] = (ri, P_ + u * off, u)
            off += L[c] + a.gap
        LC[key] = out
        return out
    ends = lambda k, f: (("start", "end") if not f else ("end", "start"))   # (left side, right side) of run k flipped or not
    SUP = {}
    def support(g, x, y):
        """homologs agreeing / contradicting that run end x = (k, f) right side meets run end y = (k2, f2) left side"""
        key = (g, x, y)
        if key in SUP: return SUP[key]
        e1 = lift_run(g, x[0], ends(*x)[1]); e2 = lift_run(g, y[0], ends(*y)[0]); n = m = 0
        for h in e1:
            if h not in e2: continue
            r1, p1, u1 = e1[h]; r2, p2, u2 = e2[h]
            if r1 != r2:
                # across the homolog's own Hi-C junction: no evidence unless a homolog run continues past either end (> homMaxDist)
                s1, e1_ = run_span[(h, r1)]; s2, e2_ = run_span[(h, r2)]
                rem1 = (e1_ - p1) if u1 > 0 else (p1 - s1)
                rem2 = (e2_ - p2) if u2 > 0 else (p2 - s2)
                if rem1 > a.homMaxDist or rem2 > a.homMaxDist: m += 1
                continue
            if u2 == -u1 and (p2 - p1) * u1 >= -a.homWindow and abs(p2 - p1) <= a.homMaxDist: n += 1
            else: m += 1
        SUP[key] = (n, m)
        return SUP[key]
    def win(g, k, side):
        """chain intervals within --window bp of a run end, inside the run"""
        r = RU[g][k]; seq = list(reversed(r)) if side == "end" else r; rem = a.window; out = []
        for c, o in seq:
            if rem <= 0: break
            t = min(L[c], rem); atEnd = (o == "+") == (side == "end")
            out.append((c, L[c] - t, L[c]) if atEnd else (c, 0, t)); rem -= L[c] + a.gap
        return out
    def npair(A_, B_):
        n = 0
        for c1, l1, h1 in A_:
            for c2, l2, h2 in B_:
                if c1 == c2:
                    if A_ is not B_: continue
                    w = Wa.get(c1)
                    if w is not None and len(w): n += int(((w[:, 0] >= l1) & (w[:, 0] < h1) & (w[:, 1] >= l1) & (w[:, 1] < h1)).sum())
                    continue
                if A_ is B_ and c1 > c2: continue
                k = (c1, c2) if c1 < c2 else (c2, c1); arr = Pa.get(k)
                if arr is None: continue
                u, v = (arr[:, 0], arr[:, 1]) if c1 < c2 else (arr[:, 1], arr[:, 0])
                n += int(((u >= l1) & (u < h1) & (v >= l2) & (v < h2)).sum())
        return n
    JS = {}
    def jstat(g, x, y):
        """measured Hi-C at the junction of run end x (right side) and y (left side): self_L, self_R, cross"""
        key = (g, x, y)
        if key not in JS:
            A_ = win(g, x[0], ends(*x)[1]); B_ = win(g, y[0], ends(*y)[0])
            JS[key] = (npair(A_, A_), npair(B_, B_), npair(A_, B_))
        return JS[key]
    def pcdf(k, lam):
        """exact lower-tail Poisson CDF P(X <= k | lam) for k < lam (returns 1.0 for k >= lam; never overflows)"""
        if lam <= 0 or k >= lam: return 1.0
        t = math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1)); s = t
        for i in range(k, 0, -1):
            t *= i / lam; s += t
            if t < 1e-12 * s: break
        return s
    def judge(g, x, y):
        sL, sR, cr = jstat(g, x, y); r = math.sqrt(sL * sR)
        e90, e50, e10 = CAL["ratio_q90"] * r, CAL["ratio_q50"] * r, CAL["ratio_q10"] * r
        blind = e90 < 5 and cr <= 1
        contradicted = e10 >= 5 and pcdf(cr, e10) < 0.01
        breakable = (cr == 0) or (cr == 1 and (e90 < 5 or contradicted))
        return {"self_L": sL, "self_R": sR, "cross": cr, "e90": e90, "e50": e50, "e10": e10,
                "blind": blind, "breakable": breakable,
                "confirmed": e50 >= 5 and cr >= max(3, 0.5 * e50),
                "contradicted": contradicted}
    lp_norm = decay_model(within, lengths=[L[c] for c in wchains], hist=H) if a.alleleBlocks else None
    def veto_terms(g, arr0, arr1, M):
        """conditional log-likelihood of the moved runs' own measured pairs, arr1 against arr0, one free scale per moved run (and per
        pair of moved runs): sum log f(d1)/f(d0) - K log(W1/W0), f = normalised decay + fixed background, W = coverage-weighted f over
        1 Mb bins; returns (name, llr, K, vuong_var) per term"""
        R = RU[g]
        def place(arr):
            st = {}; pos = 0
            for k, fl in arr:
                for c, o in (flipr(R[k]) if fl else R[k]): st[c] = (pos, o); pos += L[c] + a.gap
            return st
        s0, s1 = place(arr0), place(arr1)
        usable = lambda c: c not in lowinfo and not (a.sharedVeto == "exclude" and "." in c)
        bg_inter = CAL["bg_inter"]; bg_hom_g = CAL.get(f"bg_hom:{g}", CAL["bg_hom"])
        def pair_model(c1, c2):
            G1 = (shared_groups[base(c1)] | {g}) if "." in c1 else {g}
            G2 = (shared_groups[base(c2)] | {g}) if "." in c2 else {g}
            d_cis = len(G1 & G2)
            return float(d_cis), bg_inter + ((len(G1) * len(G2) - d_cis) / d_cis) * bg_hom_g
        f = lambda d, bg: np.exp(lp_norm(np.maximum(d, 100.0))) + bg
        def sp(st, c, u):
            p0, o = st[c]; return p0 + (u if o == "+" else L[c] - u)
        def bins(st, c):
            nb = max(1, (L[c] - 1) // S3BIN + 1)
            lo = np.arange(nb, dtype=float) * S3BIN
            hi = np.minimum(lo + S3BIN, float(L[c]))
            cen = 0.5 * (lo + hi)
            m = np.array([cov[(c, b)] for b in range(nb)], float)
            if "." in c and c in trans_total:
                target = trans_total[c] / max(1, len(shared_groups[base(c)]))
                s = m.sum()
                if s > 0: m = m * (target / s)
                elif target > 0 and L[c] > 0: m = target * (hi - lo) / L[c]
            return sp(st, c, cen), m
        def term(cs1, cs2):
            W0 = 0.0; W1 = 0.0; lrs = []
            for c1 in cs1:
                for c2 in cs2:
                    mult, bg = pair_model(c1, c2); k = (c1, c2) if c1 < c2 else (c2, c1); arr = Pa.get(k)
                    if arr is not None and len(arr):
                        u, v = (arr[:, 0], arr[:, 1]) if c1 < c2 else (arr[:, 1], arr[:, 0])
                        d0 = np.abs(sp(s0, c1, u) - sp(s0, c2, v)); d1 = np.abs(sp(s1, c1, u) - sp(s1, c2, v))
                        lrs.append(np.log(f(d1, bg)) - np.log(f(d0, bg)))
                    for st, acc in ((s0, 0), (s1, 1)):
                        p1, m1 = bins(st, c1); p2, m2 = bins(st, c2)
                        w = mult * float((m1[:, None] * m2[None, :] * f(np.abs(p1[:, None] - p2[None, :]), bg)).sum())
                        if acc: W1 += w
                        else: W0 += w
            if not lrs or W0 <= 0 or W1 <= 0: return 0.0, 0, 0.0
            xs = np.concatenate(lrs) - math.log(W1 / W0)
            K = len(xs)
            var = float(np.var(xs, ddof=1) * K) if K > 1 else 0.0
            return float(xs.sum()), K, var
        chains = lambda ks: [c for k in ks for c, _ in R[k] if usable(c)]
        fixed = [k for k in range(len(R)) if k not in M]; out = []
        Ms = sorted(M)
        for m in Ms:
            v, K, var = term(chains([m]), chains(fixed)); out.append((f"run{m+1}:fixed", v, K, var))
        for i in range(len(Ms)):
            for j in range(i + 1, len(Ms)):
                v, K, var = term(chains([Ms[i]]), chains([Ms[j]])); out.append((f"run{Ms[i]+1}:run{Ms[j]+1}", v, K, var))
        return out
    def lcs_moved(arr0, arr1):
        """the runs that moved: those outside the common subsequence of the two orders (either direction of arr1) that keeps the most bp"""
        w = {k: sum(L[c] for c, _ in RU_g[0][k]) for k, _ in arr0}; best = None
        for t in (arr1, [(k, not f) for k, f in reversed(arr1)]):
            n, m = len(arr0), len(t); D = [[0] * (m + 1) for _ in range(n + 1)]
            for i in range(n - 1, -1, -1):
                for j in range(m - 1, -1, -1):
                    D[i][j] = max(D[i + 1][j], D[i][j + 1], D[i + 1][j + 1] + w[arr0[i][0]] if arr0[i] == t[j] else 0)
            i = j = 0; keep = set()
            while i < n and j < m:
                if arr0[i] == t[j] and D[i][j] == D[i + 1][j + 1] + w[arr0[i][0]]: keep.add(arr0[i][0]); i += 1; j += 1
                elif D[i + 1][j] >= D[i][j + 1]: i += 1
                else: j += 1
            if best is None or D[0][0] > best[1]: best = (keep, D[0][0])
        return {k for k, _ in arr0} - best[0]
    def canon_j(x, y):
        """a junction as an unordered pair of run sides"""
        return frozenset(((x[0], ends(*x)[1]), (y[0], ends(*y)[0])))
    def fmt_term(n_, v, K, var, compact=False):
        z = f",z={v / math.sqrt(var):+.1f}" if var > 0 else ""
        return f"{n_}={v:+.1f}(n={K}{z})" if compact else f"{n_} {v:+.1f} (n={K}{z})"
    final = {}; moved = {}; PROP = {}; alarms = []; RU_g = [None]; nveto = collections.Counter(); nvis = collections.Counter()
    for g in sorted(res):
        R = RU[g]; arr0 = [(k, False) for k in range(len(R))]; arr = arr0; RU_g[0] = R
        mat = lambda arr: [x for k, f in arr for x in (flipr(R[k]) if f else R[k])]
        J0 = {canon_j(x, y): (x, y) for x, y in zip(arr0, arr0[1:])}
        # A run that lifts to no homolog (haplotype-specific sequence, or an allele placed nowhere) has no homolog evidence about where
        # it goes, so stage 3 keeps every other run on the same side of it; otherwise its flanks could be joined by moving either flank
        # past it, which ejects a real insertion to the scaffold end (the external review's case). Tiny (< 500 kb) stage-2 low-information
        # runs (excluded from stage 1 and dropped in greedily by stage 2) are exempted so they cannot deadlock a blind-region fix.
        nolift = {k for k in range(len(R)) if not lift_run(g, k, "start") and not lift_run(g, k, "end")} if a.alleleBlocks else set()
        lowruns = {k for k, r in enumerate(R) if all(c in lowinfo for c, _ in r)}
        # Runs Hi-C can see stay where Hi-C put them. On 17Q015 the chr2 runs stage 3 moves are 0-10% unique informative sequence;
        # every synthetic inversion target was 100%, and on a triploid one (3.2 Mb, 6152 own pairs) had no orientation signal left
        # once 500 kb at each breakpoint was masked, so the veto could not keep it: the run's own informativeness has to gate the move.
        infofrac = {k: sum(L[c] for c, _ in r if c not in lowinfo and "." not in c) / max(1, sum(L[c] for c, _ in r)) for k, r in enumerate(R)}
        visible = {k for k in range(len(R)) if infofrac[k] >= a.maxInformative}
        keep_side = {k for k in nolift if k not in lowruns or sum(L[c] for c, _ in R[k]) >= 500_000}
        def keeps_sides(arr0, t):
            for tt in (t, [(k, not f) for k, f in reversed(t)]):
                i0 = {k: i for i, (k, _) in enumerate(arr0)}; it = {k: i for i, (k, _) in enumerate(tt)}
                if all((i0[k] < i0[u]) == (it[k] < it[u]) for u in keep_side for k in i0 if k != u): return True
            return False
        def hom(arr):
            n = m = 0
            for x, y in zip(arr, arr[1:]):
                s, c = support(g, x, y)
                if c: m += 1
                else: n += s
            return n, m
        if a.alleleBlocks and len(R) > 1:
            for x, y in zip(arr0, arr0[1:]):
                s, c = support(g, x, y)
                if c and s: alarms.append(f"# ALARM {g}: homologs disagree at {R[x[0]][-1][0]}|{R[y[0]][0][0]} ({s} agree, {c} contradict)")
            h0 = hom(arr0); o0 = mat(arr0); pc = priors(o0); hcur = h0; chosen = None
            unbrk = {k for k, xy in J0.items() if not judge(g, *xy)["breakable"]}
            d2_warned = False
            if os.environ.get("S3DEBUG"):
                for x, y in zip(arr0, arr0[1:]): print(f"# DEBUG {g} current {x}|{y}: {judge(g, x, y)}", file=sys.stderr)
                for k in range(len(R)):
                    t = arr0[:k] + [(k, True)] + arr0[k + 1:]
                    print(f"# DEBUG {g} flip run{k+1}: hom {hom(t)}; ends L {lift_run(g, k, 'start')} R {lift_run(g, k, 'end')}", file=sys.stderr)
            def moves(arr):
                n = len(arr); out = []
                for size in range(1, n):
                    for x in range(n - size + 1):
                        if x > 0 and canon_j(arr[x - 1], arr[x]) in unbrk: continue
                        if x + size < n and canon_j(arr[x + size - 1], arr[x + size]) in unbrk: continue
                        seg = arr[x:x + size]; rest_ = arr[:x] + arr[x + size:]; rev = [(k, not f) for k, f in reversed(seg)]
                        for q in range(len(rest_) + 1):
                            if 0 < q < len(rest_) and canon_j(rest_[q - 1], rest_[q]) in unbrk: continue
                            for sg in (seg, rev):
                                t = rest_[:q] + sg + rest_[q:]
                                if t != arr: out.append(t)
                return out
            def vetoed(v, var):
                if v >= -a.vetoLLR: return False
                if a.vetoZ <= 0 or var <= 0: return True
                return v / math.sqrt(var) < -a.vetoZ
            for _ in range(20):
                cands = moves(arr)
                n_blk = 1 + sum(1 for x, y in zip(arr, arr[1:]) if canon_j(x, y) not in unbrk)
                if n_blk <= a.depth2Max: cands = cands + [t2 for t in cands for t2 in moves(t)]
                elif not d2_warned:
                    alarms.append(f"# ALARM {g}: {n_blk} breakable blocks (>{a.depth2Max}); depth-2 stage-3 search skipped"); d2_warned = True
                seen = set(); scored = []
                for t in cands:
                    key = tuple(t); rk = tuple((k, not f) for k, f in reversed(t))
                    if key in seen or rk in seen: continue
                    seen.add(key)
                    ht = hom(t)
                    if ht[0] <= hcur[0] or ht[1] > hcur[1]: continue
                    Jt = {canon_j(x, y): (x, y) for x, y in zip(t, t[1:])}
                    broken = [J0[k] for k in J0 if k not in Jt]
                    if not all(judge(g, *xy)["breakable"] for xy in broken): continue
                    scored.append((ht, -len(lcs_moved(arr0, t)), t, Jt, broken))
                scored.sort(key=lambda z: (z[0][0], z[1]), reverse=True)
                pick = None; dbg = os.environ.get("S3DEBUG")
                if dbg: print(f"# DEBUG {g}: {len(scored)} candidates gain support with blind breaks (support now {hcur})", file=sys.stderr)
                for ht, _, t, Jt, broken in scored:
                    ot = mat(t)
                    if priors(ot) < pc - 1e-6:
                        if dbg: print(f"# DEBUG {g} {t} {ht}: priors drop", file=sys.stderr)
                        continue
                    created = [Jt[k] for k in Jt if k not in J0]; ok = True
                    M = lcs_moved(arr0, t)
                    if M & visible:
                        if dbg: print(f"# DEBUG {g} {t} {ht}: moves a run Hi-C can see {sorted(k+1 for k in M & visible)}", file=sys.stderr)
                        nvis[g] += 1; continue
                    if not keeps_sides(arr0, t):
                        if dbg: print(f"# DEBUG {g} {t} {ht}: a run with no homolog lift changes sides", file=sys.stderr)
                        continue
                    for x, y in created:
                        j = judge(g, x, y); s, c = support(g, x, y)
                        if j["contradicted"] or c or not (s or j["confirmed"] or x[0] in nolift or y[0] in nolift):
                            ok = False
                            if dbg: print(f"# DEBUG {g} {t} {ht}: created {x}|{y} refused: support {s}/{c}, cross {j['cross']}, e50 {j['e50']:.1f}", file=sys.stderr)
                            break
                    if not ok: continue
                    terms = veto_terms(g, arr0, t, M)
                    per_v = collections.Counter(); per_var = collections.Counter()       # each moved run on all its own terms: another run's gain cannot cover its loss
                    for n_, v, _, var in terms:
                        for part in n_.split(":"):
                            if part != "fixed": per_v[part] += v; per_var[part] += var
                    tot_v = sum(v for _, v, _, _ in terms); tot_var = sum(var for _, _, _, var in terms)
                    if any(vetoed(per_v[p], per_var[p]) for p in per_v) or vetoed(tot_v, tot_var):
                        nveto[g] += 1
                        if nveto[g] == 1: alarms.append(f"# {g}: Hi-C vetoes a homolog-supported order (moved runs {sorted(k+1 for k in M)}: "
                                      + ", ".join(fmt_term(*x) for x in terms) + ")")
                        continue
                    pick = (ht, t, broken, created, M, terms); break
                if pick is None: break
                hcur, arr = pick[0], pick[1]; chosen = pick
            if chosen:
                ht, t, broken, created, M, terms = chosen
                PROP[g] = {"from": arr0, "to": t, "broken": broken, "created": created, "moved": M, "terms": terms, "h": (h0, ht)}
                print(f"# {g}: stage 3 {'moved' if a.applyHomolog else 'proposes moving'} runs {sorted(k+1 for k in M)}: homolog-supported "
                      f"junctions {h0[0]} -> {ht[0]}, veto terms " + ", ".join(fmt_term(*x) for x in terms), file=sys.stderr)
        use_arr = PROP[g]["to"] if (g in PROP and a.applyHomolog) else arr0
        final[g] = mat(use_arr); moved[g] = PROP[g]["moved"] if g in PROP else set()
    for m in alarms: print(m, file=sys.stderr)
    for g, n in sorted(nvis.items()): print(f"# {g}: {n} homolog-supported candidate orders would move a run Hi-C can see (>= --maxInformative); not proposed", file=sys.stderr)
    for g, n in sorted(nveto.items()): print(f"# {g}: Hi-C vetoed {n} homolog-supported candidate orders (the first is above)", file=sys.stderr)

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
    def jrow(g, which, x, y, set_by):
        R = RU[g]; le = (R[x[0]][0] if x[1] else R[x[0]][-1]); ri = (R[y[0]][-1] if y[1] else R[y[0]][0])
        le = (le[0], flip1(le[1]) if x[1] else le[1]); ri = (ri[0], flip1(ri[1]) if y[1] else ri[1])
        if not a.alleleBlocks: return f"{g}\t{which}\t{le[0]}{le[1]}\t{ri[0]}{flip1(ri[1])}\t{set_by}" + "\t." * 9 + "\n"
        j = judge(g, x, y); s, c = support(g, x, y)
        return (f"{g}\t{which}\t{le[0]}{le[1]}\t{ri[0]}{flip1(ri[1])}\t{set_by}\t{j['self_L']}\t{j['self_R']}\t{j['cross']}\t{j['e90']:.1f}\t"
                f"{j['e50']:.1f}\t{'yes' if j['blind'] else 'no'}\t{'yes' if j['confirmed'] else 'no'}\t{s}\t{c}\n")
    if a.junctionsOut:
        with open(a.junctionsOut, "w") as o:
            o.write("#group\torder\tleft_end\tright_end\tset_by\tself_L\tself_R\tcross\texp_q90\texp_q50\tblind\thic_confirmed\thomolog_agree\thomolog_contradict\n")
            for g in sorted(res):
                arr0 = [(k, False) for k in range(len(RU[g]))]
                for x, y in zip(arr0, arr0[1:]): o.write(jrow(g, "current", x, y, "hic"))
                if g in PROP:
                    t = PROP[g]["to"]; J0 = {canon_j(x, y) for x, y in zip(arr0, arr0[1:])}
                    for x, y in zip(t, t[1:]): o.write(jrow(g, "proposed", x, y, "hic" if canon_j(x, y) in J0 else "homolog"))
    if a.proposalsOut:
        with open(a.proposalsOut, "w") as o:
            o.write("#group\tapplied\tmoved_runs\thomolog_support_before\thomolog_support_after\tveto_terms\torder_before\torder_after\n")
            for g in sorted(PROP):
                Pg = PROP[g]; R = RU[g]
                fmt = lambda arr: " ".join(f"run{k+1}{'-' if f else '+'}" for k, f in arr)
                o.write(f"{g}\t{'yes' if a.applyHomolog else 'no'}\t{','.join(str(k+1) for k in sorted(Pg['moved']))}\t{Pg['h'][0][0]}\t{Pg['h'][1][0]}\t"
                        + ";".join(fmt_term(*x, compact=True) for x in Pg["terms"]) + f"\t{fmt(Pg['from'])}\t{fmt(Pg['to'])}\n")


if __name__ == "__main__":
    main()
