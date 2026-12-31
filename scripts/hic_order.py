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
always ordered, however few pairs they have. The Hi-C term grows with library depth and the bonuses do not, so stage 09
sets both from the library (SETTINGS, `link_bonus`); this script's own defaults are not used there.

Low-information chains (--stats, within-chain density below --minWithin; mostly satellite arrays) are handled in a
second stage: their few uniquely placed pairs do not follow linear distance, yet a few hundred of them can outweigh the
order of megabases of informative chains. Stage 1 orders with their pairs ignored (links and telomeres still count).
Stage 2 counts their pairs but moves only blocks made entirely of low-information chains, so the backbone is fixed.

Search: greedy insertion of chains longest first (every position and orientation), then local moves
(move any contiguous block to any position in either orientation, which includes reinserting one chain,
flipping and reversing a segment) to convergence, or to a cap of max(--minRounds, --roundsPerChain x chains) accepted
moves (each round accepts one); the log counts climbs the cap stopped. A climb from a random order needed up to 7.3
rounds per chain on four past genomes, one from the greedy start up to 1.2.

A single block move can be blocked when the steps between two good orders each lose a link or a telomere bonus. So once
the climb converges it tries escapes, each followed by a new climb, until none improves (0.3.18): a telomeric chain
(alone, or its run when it ends one) put at either end facing out, with the block it strands left in place or moved
anywhere in either orientation; the double in-place reversal order[:i] + rev(order[i:j]) + rev(order[j:k]) + order[k:]
at every chain boundary (the one 3-opt reconnection block moves lack); and climbs from the --kicks best-scoring orders
that honour a link the order does not. They replace random restarts (--starts, now 0), which on six genomes beat the
greedy start in 2 of 563 runs, took 95% of the search's moves, and at 400 chains cannot converge in affordable time;
--starts 40 --noEscapes gives the search of 0.3.17. Each group's log line ("search:") gives what the escapes gained,
the margin (how much the best single block move scores below the order: 0 means a tie, an orientation or position the
objective cannot settle), and the links honoured and telomeric ends facing out. With --starts, restarts stop after
--patience in a row that do not beat the best, draw from a generator seeded by the group's name, and are logged as before.
--seedOrder starts the first climb from a given order (a continuation, or a test). --seedFrom also climbs, after the
escapes, from a given order and keeps it if it scores higher: stage 09 passes the half-weight cross-check search's order,
which on a past build reached the two better orders the first search had missed. Stage 2's round cap counts only its
low-information chains, and a group without any skips stage 2. Chains shorter than --minLen or with
fewer than --minPairs links to the group are appended unordered as 'unplaced_in_group'.

Output columns: group, rank, chain, orientation, length, links to group, orientation_llr, position_llr,
end_link (whether the junction with the previous chain has a link). The LLRs are the best alternative's
loss in log-likelihood: small values mean Hi-C does not settle that chain's orientation or position. They hold the bonuses of every link and telomere
the alternative would break, a neighbour's too, so one more link in the group can raise a chain's LLR from hundreds to tens of thousands.

--sharedPairWeight w scales pairs between two shared copies (chains whose base name, before the `.gNN` suffix, is in more than one group).
Stage 09 runs it only as a cross-check, a second search at 0.5 beside the real one, never as the order: in collapsed groups such pairs
dominate the score, and changing their weight changes the search's path. On a 2026-12 build (RECORD), in one group, the second search found an order
the real objective prefers by 11,195 that the real search had missed (review/order_crosscheck.py).

--scoreOrders scores given orders instead of searching (review/order_edit_check.py, D09): rows name, group, chain+,chain-,...; written
to out as the search objective (stage 1: links, telomeres, Hi-C without low-information chains), its priors, and Hi-C alone with every
pair counted. Compare two orders only over the same chains. Pairs over --maxPairs are subsampled as in the search, so values match a
search's own only when the groups file is the same.

Speed: total() and each round of the local moves run in a C kernel (order_kernel.c, built by order_kernel.py; stage 09 builds it once
per work directory, --kernelDir). It gives the same orders, logs and LLRs as the Python code, to the bit: the same candidates in the
same order, and the same pair terms. Scores are summed as integers in millionths, so any order of addition gives the same total.
It skips only moves that cannot change the result: the second of
the two ways to write a swap of two adjacent blocks. Without a C compiler, or with --noKernel, the Python code runs, with identical
results and many times slower on groups of a few hundred chains.

Score tables (0.3.21): each chain pair's score in each relative orientation is worked out once at fixed separations (knots: every 2 kb
to 131 kb, then 64 per doubling) and interpolated between them in integers, about as close to the exact score as the 5 kb bins used before.
A pair term then costs one array read. Before, pair terms were memoised per 5 kb of separation; on HG002's groups of 200
chains that memo never held enough, and recomputing them took most of the time. Other groups' tables are freed before a group
once they hold a quarter of --memoGB. Past --memoGB all are dropped and refilled when needed, which changes only the time, but a lot of
it; the log warns of a group that will need more. 400 chains on a 200 Mb chromosome need up to 1.9 GB, and about 580 reach the default. --kernelLog writes per group: lookups,
tables filled, tables held, bytes they take, times emptied (the first two and the last count from the start of the run), and the seconds
spent on greedy insertion, the first climb, the escapes, the --seedFrom climb, restarts and stage 2.

Move scoring (0.3.22): the kernel scores a candidate from the pairs the move changes, with sums carried from each block size to the
next, so a candidate costs about n pair terms instead of n^2 / 2 (n chains): some 40 times fewer for 100 chains, 150 for 400. Integer
scores make this exact: the same moves are accepted in the same order, and each accepted move's score is checked against a full sum.
Greedy insertion, the double reversal and the final LLRs are done the same way. A climb that reaches an order already confirmed
as one no block move improves stops there (0.3.23).

Usage: hic_order.py groups.tsv pairs.tsv.gz[,more.tsv.gz] chains.fai out.tsv [--endLinks links.tsv] [--decayIn decay.tsv]
       hic_order.py groups.tsv pairs.tsv.gz[,more] chains.fai - --decayOut decay.tsv
'''
import gzip, math, argparse, collections, os, sys, time, zlib
import numpy as np

EDGES = np.logspace(2, 9, 141)

# Score tables: a pair's score at separation `between` bp is interpolated between knots. With x = between + TOFF (so the small negative
# separations a negative --gap gives are covered), knots lie every 2^TSTEP bp up to x = 2 TOFF, then 2^TBITS per doubling. order_kernel.c
# has the same constants and arithmetic.
TSTEP, TBITS = 11, 6
TOFF = 1 << (TSTEP + TBITS)
def knot_index(x):
    """x >= 0 -> (k, r, sh): x is r / 2^sh of the way from knot k to knot k + 1"""
    sh = x.bit_length() - 1 - TBITS if x >= TOFF else TSTEP
    return ((sh - TSTEP) << TBITS) + (x >> sh), x & ((1 << sh) - 1), sh
def knot_sep(k):
    """the separation, in bp, of knot k"""
    b = max((k >> TBITS) - 1, 0)
    return ((k - (b << TBITS)) << (TSTEP + b)) - TOFF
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
    p.add_argument("--starts", type=int, default=0, help="most random restarts per group (40 before 0.3.18; off: the escapes replace them)")
    p.add_argument("--patience", type=int, default=3, help="stop after this many restarts in a row that do not beat the best")
    p.add_argument("--seedOrder", help="an order file (this script's output format): each group's first climb starts from its ordered "
                   "chains there, the group's other chains inserted greedily after them")
    p.add_argument("--seedFrom", help="an order file: after the first search and its escapes, also climb from each group's order there "
                   "(with escapes) and keep it if it scores higher (stage 09: the half-weight cross-check's order)")
    p.add_argument("--noEscapes", dest="escapes", action="store_false", help="no escapes after the first climb (with --starts 40: the search of 0.3.17)")
    p.add_argument("--kicks", type=int, default=4, help="climbs from this many link kicks (the best-scoring) per escape pass")
    p.add_argument("--roundsPerChain", type=int, default=10, help="round cap per climb: this many accepted moves per chain ordered ...")
    p.add_argument("--minRounds", type=int, default=200, help="... but never fewer than this (200, the fixed cap before 0.3.17)")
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
    p.add_argument("--applyHomolog", action="store_true", help="write stage 3's orders; by default they are only proposed (--proposalsOut)")
    p.add_argument("--proposalsOut", help="stage 3 proposals: per group, the order before and after, and the evidence at each junction it creates")
    p.add_argument("--sharedPairWeight", type=float, default=1.0, help="weight of pairs between two shared copies; see above")
    p.add_argument("--scoreOrders", help="score these orders (name, group, oriented chains) and stop; see above")
    p.add_argument("--kernelDir", help="build the C kernel here once and reuse it (stage 09: 12_shared/by_chrom); default: a temporary build per run")
    p.add_argument("--noKernel", action="store_true", help="score in Python (identical results, slower)")
    p.add_argument("--memoGB", type=float, default=4.0, help="most memory for pair score tables; past it they are dropped and refilled as needed (same results)")
    p.add_argument("--kernelLog", help="per group: C kernel lookups, score tables filled, held, their bytes, times emptied, "
                   "then seconds spent on: greedy insertion, first climb, escapes, --seedFrom climb, restarts, stage 2")
    p.add_argument("--orderIn", help="an order.tsv to start stage 3 from, skipping the stage 1 and 2 search (tests)")
    p.add_argument("--depth2Max", type=int, default=8, help="groups with at most this many breakable blocks also try every pair of moves")
    p.add_argument("--maxInformative", type=float, default=0.25, help="stage 3 moves only runs with less than this fraction of their bp in "
                   "unique (unshared) chains at or above --minWithin: a run Hi-C can see is never moved on homolog evidence")
    p.add_argument("--homWindow", type=int, default=300000, help="bp at a run end lifted to the homolog, walking into the run past short chains")
    p.add_argument("--homMaxDist", type=int, default=1000000, help="two run ends support a junction when they lift this close in one homolog run")
    a = p.parse_args()
    if a.minRounds < 1 or a.roundsPerChain < 0 or a.kicks < 0: p.error("--minRounds must be at least 1, --roundsPerChain and --kicks at least 0")
    # outputs are written beside their names and renamed at the end, so a run that is killed leaves none: stage 09 takes a file that
    # is there as complete
    parts = []
    def whole(p):
        if os.path.exists(p) and not os.path.isfile(p): return open(p, "w")   # /dev/stdout, a pipe
        parts.append(p); return open(p + ".part", "w")
    def finish():
        for p in reversed(parts): os.replace(p + ".part", p)   # the order last
    L = { l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) }
    gr = collections.defaultdict(list); of = {}
    for l in open(a.groups):
        if l[0] == "#": continue
        c, n, g = l.rstrip().split("\t")
        if g != "unassigned": gr[g].append(c); of[c] = g
    within = []; wchains = set(); P = collections.defaultdict(list); H = None
    # stage 3 counts measured pairs only (the first pairs file; later files are projected pairs): Pm between chains of one group, Wm
    # within chains
    Pm = collections.defaultdict(list); Wm = collections.defaultdict(list); S3 = bool(a.alleleBlocks)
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
    base = collections.defaultdict(set)
    for c, g in of.items(): base[c.split(".")[0]].add(g)
    copy = {c for c in of if len(base[c.split(".")[0]]) > 1}   # a shared chain's copies, one per group
    for k, v in P.items():
        arr = np.asarray(v, dtype=float); W[k] = 1.0
        if len(arr) > a.maxPairs:
            W[k] = len(arr) / a.maxPairs; arr = arr[rng.choice(len(arr), a.maxPairs, replace=False)]
        if k[0] in copy and k[1] in copy: W[k] *= a.sharedPairWeight
        A[k] = arr
    P_len = {k: len(v) for k, v in P.items()}; P = None   # only the pair counts are needed from here (links_to): frees most memory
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
        lowinfo = { l.split("\t")[0] for l in open(a.stats) if l[0] != "#" and l.strip() and float(l.split("\t")[2]) < a.minWithin }
    # Scores are summed as integers in millionths (Q): integer sums are exact in any order, so the C kernel and Python agree
    # exactly however they add the terms. Pair terms are rounded to millionths in their tables.
    Q = 1e6
    def q(v): return int(round(v * Q))
    bonus_q = { k: q(v) for k, v in bonus.items() }; tel_q = q(a.telBonus)
    span = max([sum(L[c] + max(a.gap, 0) for c in cs if c in L) for cs in gr.values()] or [0])
    XMAX = TOFF + max(span * (2 if a.scoreOrders else 1), 1 << 20)   # separations past it (only --scoreOrders orders with other groups' chains) count as this far
    KN = knot_index(XMAX)[0] + 2; KLO = knot_index(a.gap + TOFF)[0] if a.gap >= 0 else 0   # no chains are closer than the gap
    knots = np.array([knot_sep(k) for k in range(KLO, KN)], dtype=float)
    def pair_row(i, oi, j, oj):
        '''chain i before chain j (i < j) in the scaffold, orientations oi/oj: the score at every knot, as integers in millionths (0 at
        those below KLO, which are never read)'''
        arr = A[(i, j)]; xi, xj = arr[:, 0], arr[:, 1]
        di = L[i] - xi if oi == "+" else xi     # distance from the read to i's end that faces j
        dj = xj if oj == "+" else L[j] - xj     # distance from j's end that faces i to the read
        d = di + dj; s = np.zeros(KN - KLO)
        for m in range(0, len(d), 500):
            block = d[m:m + 500]; part = 0.0   # 64 pairs at a time stay in the processor's cache; added row by row, as one sum would be
            for q_ in range(0, len(block), 64):
                v = logp(block[q_:q_ + 64, None] + knots); v[0] += part; part = v.sum(axis=0)
            s += part
        t = np.zeros(KN, dtype=np.int64); t[KLO:] = np.rint(W[(i, j)] * s * Q).astype(np.int64)
        return t
    cache = {}; cache_max = max(1, int(a.memoGB * 1e9 / (8 * KN)))
    def ps(i, oi, j, oj, between):
        '''i before j, `between` bp between them: an integer, in millionths. Only for pairs in NB, below'''
        key = (i, oi, j, oj) if i < j else (j, "-" if oj == "+" else "+", i, "-" if oi == "+" else "+")   # the same pair read from its other end
        t = cache.get(key)
        if t is None:
            if len(cache) >= cache_max: cache.clear()   # recomputed exactly: only time changes
            t = cache[key] = pair_row(*key)
        k, r, sh = knot_index(min(max(between + TOFF, 0), XMAX))
        u, v = int(t[k]), int(t[k + 1])
        return u + (((v - u) * r) >> sh)
    # partners with pairs, per stage: a chain pair without pairs scores exactly 0.0, so skipping it leaves every total
    # unchanged (same terms, same order of addition) and the search identical; with many chains most pairs are empty
    NB = [collections.defaultdict(set), collections.defaultdict(set)]
    for i, j in A:
        NB[1][i].add(j); NB[1][j].add(i)
        if i not in lowinfo and j not in lowinfo: NB[0][i].add(j); NB[0][j].add(i)
    def total_py(order):
        s = 0; pos = 0; st = []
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
                s += bonus_q.get(frozenset((e1, e2)), 0)
        t = 0
        if order and tel:
            c, o = order[0]; call = tel.get(c, "--")
            if (call[0] if o == "+" else call[1]) == "T": t += tel_q
            c, o = order[-1]; call = tel.get(c, "--")
            if (call[1] if o == "+" else call[0]) == "T": t += tel_q
        return (s + t) / Q
    # the C kernel (order_kernel.py): the same totals and climb, bit for bit; checked against total_py on each group before use
    K = None; KLOG = open(a.kernelLog, "w") if a.kernelLog else None
    if not a.noKernel:
        import order_kernel
        lib, why = order_kernel.load(a.kernelDir)
        if lib:
            try: K = order_kernel.Kernel(lib, L, a.gap, [gr[g] for g in sorted(gr)], A, NB, lowinfo, bonus_q, tel, tel_q,
                                         lambda *k: cache[k] if k in cache else pair_row(*k), KN, XMAX, cache_max)
            except (ValueError, KeyError, MemoryError) as e: why = f"setup: {e}"
        if K:
            keep = stage2[0]
            for g in sorted(gr):
                cs_ = sorted(c for c in gr[g] if c in L)[:40]
                t_ = [(c, "+-"[k % 2]) for k, c in enumerate(cs_)]
                for st_ in (False, True):
                    stage2[0] = st_
                    for o_ in ([], t_[:1], t_, t_[::-1]):
                        t1_ = total_py(o_)   # first: the kernel then takes this check's tables from the cache
                        if K.total(o_, st_) != t1_: why = f"self-check failed on {g}"; K = None; break
                    if not K: break
                if not K: break
            stage2[0] = keep; cache.clear()   # the check's tables: the kernel has its own copies
        if not K: print(f"# order kernel not used ({why}): scoring in Python, same results, slower", file=sys.stderr)
    total = (lambda order: K.total(order, stage2[0])) if K else total_py
    def fresh():
        '''before a group: drop other groups' score tables, once they hold a quarter of --memoGB (below that, keep them to use again)'''
        if K and K.stats()[3] > a.memoGB * 1e9 / 4: K.drop()
    npairs = collections.Counter(of[i] for i, _ in A)
    for g in sorted(npairs):   # at least this group's tables would be dropped and refilled again and again
        need = 4 * npairs[g] * 8 * KN
        if need > a.memoGB * 1e9: print(f"# {g}: score tables need up to {need / 1e9:.1f} GB, more than --memoGB {a.memoGB:g}: this group will be slow", file=sys.stderr, flush=True)
    def links_to(c, cs):
        return sum(P_len.get((c, x) if c < x else (x, c), 0) for x in cs if x != c)
    if a.scoreOrders:
        fl_ = {"+": "-", "-": "+"}
        with whole(a.out) as o:
            o.write("#name\tgroup\tchains\tobjective\tpriors\thic_all_pairs\n")
            for l in open(a.scoreOrders):
                if l[0] == "#" or not l.strip(): continue
                name, g, ords = l.rstrip("\n").split("\t")[:3]; order = [(x[:-1], x[-1]) for x in ords.split(",") if x]
                if any(c not in L for c, _ in order): raise SystemExit(f"{name}: a chain is not in the fai")
                pri = sum(bonus.get(frozenset(((i, oi), (j, fl_[oj]))), 0.0) for (i, oi), (j, oj) in zip(order, order[1:])) + tel_score(order)
                stage2[0] = False; t1 = total(order); stage2[0] = True; t2 = total(order); stage2[0] = False
                o.write(f"{name}\t{g}\t{len(order)}\t{t1:.1f}\t{pri:.1f}\t{t2 - pri:.1f}\n")
        finish(); return
    res = {}; OI = collections.defaultdict(list); OR = collections.defaultdict(list); SO = collections.defaultdict(list); SF = collections.defaultdict(list)
    for f, D_ in ((a.seedOrder, SO), (a.seedFrom, SF)):
        if not f: continue
        for l in open(f):
            r = l.rstrip("\n").split("\t")
            if r[0][0] != "#" and r[1] != ".": D_[r[0]].append((r[2], r[3]))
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
        capped = collections.Counter(); settled = {}   # orders a climb has confirmed no block move improves -> their margin
        def climb(order, only_low=False, kind="greedy", movable=None):
            """block moves to convergence: (score, order, rounds, margin), margin = how much the best candidate of the last
            round (which found no move) scores below the order: the order's lead over every single block move, nan if capped"""
            cur = total(order); improved = True; rounds = 0; best = -math.inf
            n = len(order)
            def counts(t):
                # for the margin: not the same scaffold; in stage 1, not one whose informative chains read the same either way round
                # (only low-information chains, which have no pairs there, have moved; stage 2 places them). As ok_scan.
                if stage2[0]: return t != rv(order)
                key = [x for x in order if x[0] not in lowinfo]; kt = [x for x in t if x[0] not in lowinfo]
                return kt != key and kt != rv(key)
            cap = max(a.minRounds, a.roundsPerChain * (n if movable is None else movable))   # stage 2: its low-information chains
            while improved and rounds < cap:
                improved = False; rounds += 1; best = -math.inf
                at = (tuple(order), stage2[0], only_low)
                if at in settled: return cur, order, rounds, settled[at]   # a kick that climbed back, say: no need to scan it again
                if K:   # one round of the loops below, in C
                    mv = K.scan(order, cur, stage2[0], only_low, lowinfo)
                    if mv[0] is None: best = mv[1]
                    else:
                        size, x, pos, w, s = mv
                        seg = order[x:x + size]; base = order[:x] + order[x + size:]
                        sg = [ (c, "-" if o == "+" else "+") for c, o in reversed(seg) ] if w else seg
                        cur, order, improved = s, base[:pos] + sg + base[pos:], True
                    continue
                for size in range(1, n + 1):
                    for x in range(n - size + 1):
                        seg = order[x:x + size]; base = order[:x] + order[x + size:]
                        alllow = all(c in lowinfo for c, _ in seg)
                        if only_low and not alllow: continue
                        rev = [ (c, "-" if o == "+" else "+") for c, o in reversed(seg) ]
                        for pos in range(len(base) + 1):
                            for sg in (seg, rev):
                                t = base[:pos] + sg + base[pos:]
                                if t == order: continue
                                s = total(t)
                                if s > cur + 1e-6: cur, order, improved = s, t, True; break
                                if s > best and counts(t): best = s
                            if improved: break
                        if improved: break
                    if improved: break
            if not improved: settled[at] = cur - best
            if improved: capped[kind] += 1   # reached the cap without a confirming round that found no move
            return cur, order, rounds, (math.nan if improved else cur - best)
        # Escapes (0.3.18), tried once a climb has converged, each followed by a new climb: moves the block-move neighbourhood
        # cannot make in one step when the steps between lose a link or a telomere bonus. They replace random restarts.
        fl1 = lambda o: "-" if o == "+" else "+"
        rv = lambda seg: [ (c, fl1(o)) for c, o in reversed(seg) ]
        def joined(x, y): return bonus.get(frozenset((x, (y[0], fl1(y[1])))), 0.0) > 0
        def bounds(order):   # run starts (chains joined by honoured links), and len(order)
            return [0] + [ m for m in range(1, len(order)) if not joined(order[m - 1], order[m]) ] + [len(order)]
        def tel_out_left(c, o): call = tel.get(c, "--"); return (call[0] if o == "+" else call[1]) == "T"
        def tel_left(order):
            """telomeric chain (alone, or its run when it ends one) put at the left end facing out; the block it leaves behind
            stays, or goes anywhere in either orientation"""
            out = []; b = bounds(order)
            for m, (c, o) in enumerate(order):
                if "T" not in tel.get(c, "") or (m == 0 and tel_out_left(c, o)): continue
                k = max(x for x in b if x <= m); e = min(x for x in b if x > m)
                for u0, u1 in sorted({(m, m + 1)} | ({(k, e)} if m in (k, e - 1) else set())):
                    U = order[u0:u1]
                    for V in (U, rv(U)):
                        if V[0][0] != c or not tel_out_left(*V[0]): continue
                        S = order[:u0]; R = order[u1:]
                        out.append(V + S + R)
                        if S:
                            for pos in range(len(R) + 1):
                                for sg in (S, rv(S)): out.append(V + R[:pos] + sg + R[pos:])
            return out
        def esc_tel(order, cur):
            best = None
            for t in tel_left(order) + [ rv(t) for t in tel_left(rv(order)) ]:
                if t == order: continue
                s = total(t)
                if s > cur + 1e-6 and (best is None or s > best[0]): best = (s, t)
            return best
        def esc_dbl(order, cur):   # at every chain boundary: the one 3-opt reconnection block moves lack
            b = list(range(len(order) + 1))
            if len(b) < 4: return None
            if K:
                r = K.dbl(order, cur, stage2[0], b)
                if not r: return None
                i, j, k, s = r; return s, order[:i] + rv(order[i:j]) + rv(order[j:k]) + order[k:]
            for ai in range(len(b) - 2):
                for bi in range(ai + 1, len(b) - 1):
                    for ci in range(bi + 1, len(b)):
                        i, j, k = b[ai], b[bi], b[ci]
                        t = order[:i] + rv(order[i:j]) + rv(order[j:k]) + order[k:]; s = total(t)
                        if s > cur + 1e-6: return s, t
            return None
        def kicked(order):
            """orders that honour one link the order does not: one end's run (or the chain alone, when it is inside its run)
            moved beside the other end"""
            out = []; at = { c: m for m, (c, _) in enumerate(order) }; b = bounds(order)
            def put(order, anchor, mover, mo, after):
                m = at[mover]; k = max(x for x in b if x <= m); e = min(x for x in b if x > m)
                U = order[k:e] if m in (k, e - 1) else [order[m]]
                for V in (U, rv(U)):
                    if (V[0] if after else V[-1]) != (mover, mo): continue
                    if anchor in { c for c, _ in V }: return None
                    base = [ x for x in order if x[0] not in { c for c, _ in V } ]
                    ai = next(q for q, (c, _) in enumerate(base) if c == anchor)
                    return base[:ai + 1] + V + base[ai + 1:] if after else base[:ai] + V + base[ai:]
                return None
            for key in sorted(bonus, key=lambda k: sorted(k)):
                if bonus[key] <= 0 or len(key) != 2: continue
                (x, ox), (y, oy) = sorted(key)
                if x == y or x not in at or y not in at: continue
                mx, my = at[x], at[y]
                q = min(mx, my)
                if abs(mx - my) == 1 and frozenset((order[q], (order[q + 1][0], fl1(order[q + 1][1])))) == key: continue   # honoured
                # the link reads x(ox) then y(flip oy), or y(oy) then x(flip ox)
                for anchor, mover in ((x, y), (y, x)):
                    ao = order[at[anchor]][1]
                    if anchor == x: mo, aft = (fl1(oy), True) if ao == ox else (oy, False)
                    else: mo, aft = (fl1(ox), True) if ao == oy else (ox, False)
                    t = put(order, anchor, mover, mo, aft)
                    if t and t != order and t not in out: out.append(t)
            return out
        def polish(cur, order, margin, esc):
            """escapes after convergence until none improves: telomere moves and the double reversal first, then climbs from
            the --kicks best-scoring link kicks"""
            while True:
                while True:
                    r = esc_tel(order, cur); kind = "telomere"
                    if not r: r = esc_dbl(order, cur); kind = "double reversal"
                    if not r: break
                    esc[kind] += 1; cur, order, _, margin = climb(r[1], kind="escape")
                K_ = sorted(((total(t), q, t) for q, t in enumerate(kicked(order))), key=lambda v: (-v[0], v[1]))[:a.kicks]
                won = False
                for _, _, t in K_:
                    esc["kicks tried"] += 1
                    s, t, _, m = climb(t, kind="kick")
                    if s > cur + 1e-6: cur, order, margin, won = s, t, m, True; esc["link kick"] += 1; break
                if not won: return cur, order, margin
        def start(seed):
            """a seed's chains that this group orders, in the seed's order, then the others inserted greedily longest first"""
            order = [ x for x in seed if x[0] in use ]; have = { c for c, _ in order }
            for c in use:
                if c in have: continue
                if K:   # the loops below, in C
                    pos, o, _ = K.insert(order, c, stage2[0]); order = order[:pos] + [(c, o)] + order[pos:]; continue
                best = None
                for pos in range(len(order) + 1):
                    for o in "+-":
                        t = order[:pos] + [(c, o)] + order[pos:]; s = total(t)
                        if best is None or s > best[0]: best = (s, t)
                order = best[1]
            return order
        fresh()
        tm = [time.monotonic()]   # --kernelLog: seconds per phase
        order = start(SO.get(g, []))   # --seedOrder: the first climb starts there; without it, greedy insertion
        tm.append(time.monotonic())
        cur, order, it, margin = climb(order); tm.append(time.monotonic())
        greedy = cur; esc = collections.Counter()
        if a.escapes and len(order) > 2: cur, order, margin = polish(cur, order, margin, esc)
        escaped = cur; tm.append(time.monotonic())
        canon = lambda o: min(tuple(o), tuple((c, "-" if x == "+" else "+") for c, x in reversed(o)))   # an order and its reverse are one scaffold
        seeded = None
        if SF.get(g) and len(order) > 1:   # --seedFrom (stage 09: the half-weight cross-check's order), climbed under this objective
            t = start(SF[g])
            if canon(t) == canon(order): seeded = "the same order"
            else:
                s, t, _, m = climb(t, kind="seeded")
                if a.escapes and len(t) > 2: s, t, m = polish(s, t, m, collections.Counter())
                if s > cur + 1e-6: seeded = f"+{s - cur:.1f}"; cur, order, margin = s, t, m
                else: seeded = "the same order" if canon(t) == canon(order) else f"a different order, no better ({s - cur:+.1f})"
        first = cur; wins = 0; runs = []; miss = 0; tm.append(time.monotonic())
        if len(order) > 2:
            rg = np.random.default_rng(zlib.crc32(g.encode()))
            for st in range(a.starts):
                t = [ (use[i], "+-"[int(rg.integers(2))]) for i in rg.permutation(len(use)) ]
                s, t, _, m = climb(t, kind="restart"); runs.append(canon(t))
                if s > cur + 1e-6: cur, order, margin = s, t, m; wins += 1; miss = 0
                else: miss += 1
                if miss >= a.patience: break
        if cur > first + 1e-6: print(f"# {g}: restarts improved the score by {cur - first:.1f}", file=sys.stderr)
        if runs: print(f"# {g}: restarts {len(runs)} of at most {a.starts} (patience {a.patience}), improved {wins}, reached the best order {sum(r == canon(order) for r in runs)}", file=sys.stderr)
        tm.append(time.monotonic()); stage2[0] = True
        nlow = sum(c in lowinfo for c, _ in order)
        if nlow: cur, order, _, _ = climb(order, only_low=True, kind="stage 2", movable=nlow)   # none: nothing stage 2 may move
        stage2[0] = False; tm.append(time.monotonic())
        if capped: print(f"# {g}: climbs stopped by the round cap (max({a.minRounds}, {a.roundsPerChain} x chains)): "
                         + ", ".join(f"{k} {capped[k]}" for k in ("greedy", "escape", "kick", "seeded", "restart", "stage 2") if capped[k]), file=sys.stderr)
        if len(order) > 1:   # how settled the first search is: no restart count, which means little on large groups
            ids = { c for c, _ in order }
            H = sum(1 for k in bonus if bonus[k] > 0 and len(k) == 2 and all(c in ids for c, _ in k))
            h = sum(joined(x, y) for x, y in zip(order, order[1:]))
            T = sum(1 for c in ids if "T" in tel.get(c, ""))
            t_ = tel_out_left(*order[0]) + tel_out_left(*rv(order[-1:])[0])
            ex = (f"escapes improved the first climb by {escaped - greedy:.1f} (telomere {esc['telomere']}, double reversal {esc['double reversal']}, "
                  f"link kick {esc['link kick']} of {esc['kicks tried']} tried)" if a.escapes else "escapes off") + (f"; climb from --seedFrom: {seeded}" if seeded else "")
            margin = 0.0 if abs(margin) < 0.05 else margin   # a tie within the acceptance threshold, without a -0.0
            print(f"# {g}: search: {ex}; margin {margin:.1f} (the best single block move scores this much lower); "
                  f"links honoured {h} of {H}; telomeric ends facing out {t_}, telomeric chains {T}", file=sys.stderr)
        res[g] = {"order": order, "rest": rest, "cs": cs, "it": it}
        if KLOG and K: KLOG.write(f"{g}\t{len(use)}\t{it}\t" + "\t".join(map(str, K.stats())) + "\t"
                                  + "\t".join(f"{y - x:.1f}" for x, y in zip(tm, tm[1:])) + "\n"); KLOG.flush()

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
    LL = {}
    for g in res:
        if len(res) > 1: fresh()
        LL[g] = run_llrs(RU[g])
    blind = {g: [min(x) < a.blindLLR for x in LL[g]] for g in res}

    # Stage 3 (--alleleBlocks). Where Hi-C cannot see a junction between runs, or the runs themselves, the homologs' graph-joined sequence
    # may propose the order; D09 accepts a proposal as order edits. The rules came from the 17Q015 chr2 case, two external reviews and
    # synthetic inversions on 17Q015 and a triploid (review/17Q015_chr2):
    #  - only runs with less than --maxInformative of their bp in unique (unshared) informative chains move: Hi-C can see the others,
    #    and their own pairs cannot be trusted to protect a real inversion whose breakpoints Hi-C cannot map (on the triploid a 3.2 Mb
    #    run with 6152 own pairs had no orientation signal once 500 kb at each breakpoint was masked); the chr2 runs are 0-10%;
    #  - a junction the move breaks shows no measured cross pair in --window bp each side (kept inside the two runs), or one where Hi-C
    #    could not see it (q90 expectation < 5) or contradicts it (q10 expectation >= 5, P(X <= 1) < 0.01);
    #  - a junction the move creates needs homolog support, Hi-C confirmation, or a run with no homolog lift on one side; it is refused
    #    if Hi-C could see it and shows too few pairs (q10 expectation >= 5, P(X <= cross) < 0.01) or a homolog contradicts it;
    #  - homolog support counts only a homolog's graph-joined run, so two Hi-C guesses never support each other; a homolog contradicts
    #    when its run holds both ends in another arrangement, or when either end lifts inside a different homolog run with > --homMaxDist
    #    of graph-joined sequence continuing past it; every contradicted junction is listed;
    #  - a run with no homolog lift keeps every other run on the same side of it, so a haplotype-specific insertion is never ejected
    #    (except < 500 kb stage-2 low-information runs, which stage 1 did not place);
    #  - link and telomere terms must not drop.
    # An earlier version also vetoed moves by the moved runs' own pairs; with the informativeness gate it never decided a case, real or
    # synthetic, and was removed (review/17Q015_chr2/PLAN.md).
    base = lambda c: c.split(".")[0]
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
    def surer(n, m):
        """whether n pairs against m is more than chance would split them, one-sided at 0.05"""
        return n > m and sum(math.comb(n + m, i) for i in range(m + 1)) * 20 <= 1 << (n + m)
    def judge(g, x, y):
        """a junction by its cross pairs. Half of what neighbours show confirms it only if neither run would show as many turned round in place: a
        run of a few Mb beside its true neighbour does, either way round (sign test at 0.05 on the pairs of the two ways)"""
        sL, sR, cr = jstat(g, x, y); r = math.sqrt(sL * sR); tu = max(jstat(g, (x[0], not x[1]), y)[2], jstat(g, x, (y[0], not y[1]))[2])
        e90, e50, e10 = CAL["ratio_q90"] * r, CAL["ratio_q50"] * r, CAL["ratio_q10"] * r
        blind = e90 < 5 and cr <= 1
        contradicted = e10 >= 5 and pcdf(cr, e10) < 0.01
        breakable = (cr == 0) or (cr == 1 and (e90 < 5 or contradicted))
        return {"self_L": sL, "self_R": sR, "cross": cr, "e90": e90, "e50": e50, "e10": e10,
                "blind": blind, "breakable": breakable,
                "confirmed": e50 >= 5 and cr >= max(3, 0.5 * e50) and surer(cr, tu), "turned": tu, "either": e50 >= 5 and cr >= max(3, 0.5 * e50) and not surer(cr, tu),
                "contradicted": contradicted}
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
    final = {}; moved = {}; PROP = {}; alarms = []; RU_g = [None]; nvis = collections.Counter()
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
                if c:
                    j = judge(g, x, y)
                    alarms.append(f"# CONTRADICTED {g}: {R[x[0]][-1][0]}|{R[y[0]][0][0]}: {c} homolog(s) contradict, {s} agree; "
                                  f"{j['cross']} measured cross pairs, {j['turned']} with a run beside it turned ({'Hi-C confirms' if j['confirmed'] else 'blind' if j['blind'] else 'Hi-C fits either way round' if j['either'] else 'Hi-C weak'})")
            h0 = hom(arr0); o0 = mat(arr0); pc = priors(o0); hcur = h0; chosen = None
            unbrk = {k for k, xy in J0.items() if not judge(g, *xy)["breakable"]}
            d2_warned = False
            if os.environ.get("S3DEBUG"):
                for x, y in zip(arr0, arr0[1:]): print(f"# DEBUG {g} current {x}|{y}: {judge(g, x, y)}", file=sys.stderr)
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
                    pick = (ht, t, broken, created, M); break
                if pick is None: break
                hcur, arr = pick[0], pick[1]; chosen = pick
            if chosen:
                ht, t, broken, created, M = chosen
                PROP[g] = {"from": arr0, "to": t, "broken": broken, "created": created, "moved": M, "h": (h0, ht)}
                print(f"# {g}: stage 3 {'moved' if a.applyHomolog else 'proposes moving'} runs {sorted(k+1 for k in M)}: homolog-supported "
                      f"junctions {h0[0]} -> {ht[0]}", file=sys.stderr)
        use_arr = PROP[g]["to"] if (g in PROP and a.applyHomolog) else arr0
        final[g] = mat(use_arr); moved[g] = PROP[g]["moved"] if g in PROP else set()
    for m in alarms: print(m, file=sys.stderr)
    for g, n in sorted(nvis.items()): print(f"# {g}: {n} homolog-supported candidate orders would move a run Hi-C can see (>= --maxInformative); not proposed", file=sys.stderr)

    out = whole(a.out)
    out.write("#group\trank\tchain\torientation\tlength\tlinks\torientation_llr\tposition_llr\tend_link\n")
    stage2[0] = True
    for g in sorted(res):
        if len(res) > 1: fresh()
        order = final[g]; rest = res[g]["rest"]; cs = res[g]["cs"]; cur = total(order); n = len(order)
        alt = K.llr(order, stage2[0]) if K else None
        # a low-information chain that no link joins to a neighbour, and with no telomere, is also judged without the shorter ones of its kind: a swap with one of
        # those says nothing about where it lies, and the builder would leave it out for a small chain beside it. Taken only where any other place
        # then costs a link or a telomere. A larger figure from Hi-C alone is no proof: of made-up chains with 5 or 10% of their pairs left, 27 of 129 were in the right place at 500 or more
        def llr(v, q, alt=None):
            c, o = v[q]; t = total(v)
            if alt is None and K: alt = K.llr(v, stage2[0])
            if alt: return t - alt[q][1], t - alt[q][0]
            rest_ = v[:q] + v[q + 1:]
            return t - total(v[:q] + [(c, "-" if o == "+" else "+")] + v[q + 1:]), t - max((total(rest_[:x] + [(c, o2)] + rest_[x:]) for x in range(len(v)) if x != q for o2 in "+-"), default=float("-inf"))
        tied = {c for x, y in zip(order, order[1:]) if joined(x, y) for c in (x[0], y[0])}; dim = {c for c, _ in order if c in lowinfo and c not in tied and "T" not in tel.get(c, "")}
        for r, (c, o) in enumerate(order):
            ollr, pllr = llr(order, r, alt)
            v = [x for x in order if x[0] == c or x[0] not in dim or (L[x[0]], x[0]) > (L[c], c)] if c in dim else order
            if len(v) < n and pllr < min(a.linkBonus, a.telBonus) / 2 and (p2 := llr(v, v.index((c, o)))[1]) >= min(a.linkBonus, a.telBonus) / 2: pllr = p2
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
        with whole(a.runsOut) as o:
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
        with whole(a.junctionsOut) as o:
            o.write("#group\torder\tleft_end\tright_end\tset_by\tself_L\tself_R\tcross\texp_q90\texp_q50\tblind\thic_confirmed\thomolog_agree\thomolog_contradict\n")
            for g in sorted(res):
                arr0 = [(k, False) for k in range(len(RU[g]))]
                for x, y in zip(arr0, arr0[1:]): o.write(jrow(g, "current", x, y, "hic"))
                if g in PROP:
                    t = PROP[g]["to"]; J0 = {canon_j(x, y) for x, y in zip(arr0, arr0[1:])}
                    for x, y in zip(t, t[1:]): o.write(jrow(g, "proposed", x, y, "hic" if canon_j(x, y) in J0 else "homolog"))
    def cj(g, x, y):
        """a created junction for the proposals table: chain ends, homolog support, measured cross pairs"""
        R = RU[g]; le = (R[x[0]][0] if x[1] else R[x[0]][-1]); ri = (R[y[0]][-1] if y[1] else R[y[0]][0])
        le = (le[0], flip1(le[1]) if x[1] else le[1]); ri = (ri[0], flip1(ri[1]) if y[1] else ri[1])
        s, c = support(g, x, y); j = judge(g, x, y)
        why = "homolog" if s else ("Hi-C" if j["confirmed"] else "no-lift run")
        return f"{le[0]}{le[1]}|{ri[0]}{flip1(ri[1])}:{why},support={s},cross={j['cross']}"
    if a.proposalsOut:
        with whole(a.proposalsOut) as o:
            o.write("#group\tapplied\tmoved_runs\thomolog_support_before\thomolog_support_after\tcreated_junctions\torder_before\torder_after\tchains_after\n")
            for g in sorted(PROP):
                Pg = PROP[g]; R = RU[g]
                fmt = lambda arr: " ".join(f"run{k+1}{'-' if f else '+'}" for k, f in arr)
                o.write(f"{g}\t{'yes' if a.applyHomolog else 'no'}\t{','.join(str(k+1) for k in sorted(Pg['moved']))}\t{Pg['h'][0][0]}\t{Pg['h'][1][0]}\t"
                        + ";".join(cj(g, x, y) for x, y in Pg["created"]) + f"\t{fmt(Pg['from'])}\t{fmt(Pg['to'])}\t"
                        + ",".join(f"{c}{o_}" for k, f in Pg["to"] for c, o_ in (flipr(R[k]) if f else R[k])) + "\n")
    finish()


if __name__ == "__main__":
    main()
