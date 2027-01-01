#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Order and orient the chains of every haplotype group: the replacement for hic_order.py (settings.order_method: count). All groups in one
process, so the pairs are read once.

1. Links first. A chain end with one link partner is joined to it for good: Hi-C never breaks such a link, and one it speaks against is flagged.
   Where links compete for an end, at least one is false. Each set of them that can stand together is tried. A set with fewer hand-made links, or
   as many of those and fewer links, is never taken; among the rest, the one whose best order of the whole group scores highest is. The Hi-C
   across the one junction is not enough to choose by: a short chain between two long ones fits both. Chains joined by links form rigid runs.
2. Hi-C orders and turns the runs. The score of an order is the log-likelihood of the pair counts (hic_model.py): for each pair seen, the
   log of the rate expected at the distance the order gives it, minus the number of pairs the order expects in all. The second term is what
   hic_order.py lacks. Without it, an order is never charged for contacts it predicts and Hi-C does not show, so pushing a chain that Hi-C
   sees badly out of the way always looks good.
   Chains Hi-C hardly sees (--faint: satellites mostly) are held back until the rest is ordered, unless a link or a telomere places them. In the
   search they would be free spacers: two true neighbours often show somewhat fewer pairs than expected, and a chain that expects none itself
   mends that by standing between them, whatever its own pairs say. Each is then put where its own pairs fit best. What the others lose by
   standing further apart there is charged to it, and what they gain is not credited. How sure its place is, is judged without the shorter ones of its kind.
3. A telomeric end faces out, as far as a scaffold's two ends allow; if Hi-C disagrees it is flagged.
4. Every junction between runs gets a confidence: the score lost by the best other arrangement that breaks it, divided by phi (hic_model.py).
   An arrangement here is any move of a block of runs, either way round, any one or two turns in place, and any other choice of competing
   links: a junction is no surer than the links it rests on.
5. --alleleBlocks: among the arrangements Hi-C cannot tell from the best one (confidence under --tie), the one the homologs' joined runs
   support best is proposed, never applied (D09).

6. --rdnaEnds: two free ends in ribosomal DNA that could be the two sides of one array, and that the order found keeps apart. The assembly breaks off on
   both sides of an array, so 1 to 8 Mb can be missing between them, and as neighbours with nothing missing they are charged for all the pairs
   that far-off sequence lacks. So the best order that joins them with 1, 2, 4 or 8 Mb between is looked for. If it scores higher by twice --tie it is
   proposed (rdna_proposal, --rdnaJoins); if not, what it loses or gains is given (rdna_apart). It is never applied: a distance left free makes some
   wrong joins look good. One pair a group, and never an end with a link or a telomere, nor one that already faces the other side of an array.

The search climbs from a greedy start and from --kicks disturbed copies of the best order, with a fixed seed, so it gives the same result
each time. The log says how many climbs came back to the best order: few of many means the group is hard, and its order less certain than
its junctions say.

Where a patch of two chains holds many times the pairs any order could put there (copies of one sequence, whose reads fell on both, or a
misjoin), its weight is cut to what the best order would show, and 100 pairs or more of that are flagged (pile_up: the three largest of a group, and the number of others).

A shared chain's copy carries its pairs with other shared chains in every haplotype that has a copy. Nothing says which haplotype a pair is
from, so it counts as an equal share of one in each.

--decisionsOut records each physical join (also within runs), and chains left out, before edits.
Out files, in the columns of hic_order.py: OUT.raw.tsv style order (out), --runsOut, --junctionsOut, --proposalsOut; and --flagsOut, one line
for each thing an agent should look at. LLRs are divided by phi: 3 is weak, 10 is firm.

Usage: order_count.py groups.tsv pairs.tsv.gz[,more.tsv.gz] chains.fai out.tsv --endLinks order_links.tsv --telomeres telomeres.tsv
       order_count.py groups.tsv pairs.tsv.gz chains.fai out.tsv --scoreOrders orders.tsv   (name, group, chain+,chain-,...: score these and stop;
              gap:N between two chains sets them N bp apart in place of --gap: is it missing sequence that costs a join its score?)
'''
import argparse, collections, ctypes, hashlib, math, multiprocessing, os, shutil, subprocess, sys, tempfile, time
import numpy as np
import hic_model
from hic_model import COPY
HERE = os.path.dirname(os.path.abspath(__file__)); FL = {"+": "-", "-": "+"}; BIG = 1e7
OFF = 65536; NB = 16                                                                          # as in order_count.c


def library(d):
    """order_count.c, compiled into directory d (or a temporary one) unless it is there"""
    src = os.path.join(HERE, "order_count.c"); cc = next((c for c in (os.environ.get("CC"), "gcc", "cc") if c and shutil.which(c)), None)
    if not cc: sys.exit("order_count.py needs a C compiler (gcc, cc or $CC), which environment.yml installs; or set order_method: search")
    tag = hashlib.sha1(open(src, "rb").read() + cc.encode()).hexdigest()[:12]; tmp = None
    if not d: d = tmp = tempfile.mkdtemp()
    os.makedirs(d, exist_ok=True); so = os.path.join(d, f"order_count.{tag}.so")
    if not os.path.exists(so):
        part = f"{so}.{os.getpid()}"; r = subprocess.run([cc, "-O2", "-shared", "-fPIC", "-o", part, src, "-lm"], capture_output=True, text=True)
        if r.returncode: sys.exit(f"order_count.c did not compile:\n{r.stderr}")
        os.replace(part, so)
    lib = ctypes.CDLL(so); lib.oc_total.restype = lib.oc_insert.restype = ctypes.c_double
    if tmp: shutil.rmtree(tmp, ignore_errors=True)
    return lib


P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
I_ = lambda v: np.ascontiguousarray(v, dtype=np.int32)


class Search:
    """Scores and climbs for one set of rigid units. An order is (units, turned) as two int32 arrays."""
    def __init__(self, lib, table, kn, length, gap, out_bonus):
        self.lib = lib; self.keep = (table, np.ascontiguousarray(length, dtype=np.int64), np.ascontiguousarray(out_bonus, dtype=np.float64)); self.kn = kn; self.gap = gap
        self.bonus(self.keep[2])
    def bonus(self, b):
        self.tb = np.ascontiguousarray(b, dtype=np.float64); self.lib.oc_setup(self.kn, P_(self.keep[0]), P_(self.keep[1]), P_(self.tb), ctypes.c_int64(self.gap))
    def total(self, o): return self.lib.oc_total(len(o[0]), P_(o[0]), P_(o[1]))
    def insert(self, o, v):
        p, t = ctypes.c_int(), ctypes.c_int(); self.lib.oc_insert(len(o[0]), P_(o[0]), P_(o[1]), int(v), ctypes.byref(p), ctypes.byref(t))
        if p.value < 0: sys.exit("order_count: out of memory")
        return I_(np.insert(o[0], p.value, v)), I_(np.insert(o[1], p.value, t.value))
    def places(self, o, v):
        """unit v before each place of an order without it: (n + 1, 2) scores of its own pairs, as it is and turned, and what the others gain by making room"""
        n = len(o[0]); own = np.zeros(2 * (n + 1)); shift = np.zeros(n + 1); self.lib.oc_place(n, P_(o[0]), P_(o[1]), int(v), P_(own), P_(shift)); return own.reshape(-1, 2), shift
    def climb(self, o, maxscan):
        o = (o[0].copy(), o[1].copy()); s = ctypes.c_double(); d = ctypes.c_int(); r = self.lib.oc_climb(len(o[0]), P_(o[0]), P_(o[1]), ctypes.byref(s), maxscan, ctypes.byref(d))
        if r < 0: sys.exit("order_count: " + ("out of memory" if r == -1 else "a move's score is not its order's total: a bug, please report it"))
        return s.value, o, r, bool(d.value)
    def apply(self, o, move):
        o = (o[0].copy(), o[1].copy()); self.lib.oc_apply(P_(o[0]), P_(o[1]), *map(int, move)); return o
    def losses(self, o, thr=-1.0, cap=0):
        """(loss of the best arrangement that breaks the junction before each place, that move, (n, 2) losses of each unit turned and moved,
        [(loss, move)] under thr)"""
        n = len(o[0]); jl = np.zeros(n + 1); jg = np.zeros(n + 1); jt = np.zeros(4 * (n + 1), np.int32); ul = np.zeros(max(2 * n, 1)); ag = np.zeros(cap + 1); at = np.zeros(4 * (cap + 1), np.int32)
        m = self.lib.oc_losses(n, P_(o[0]), P_(o[1]), P_(jl), P_(jg), P_(jt), P_(ul), ctypes.c_double(thr), cap, P_(ag), P_(at))
        if m < 0: sys.exit("order_count: out of memory")
        return jl, jt.reshape(-1, 4), ul.reshape(-1, 2), [(-ag[x], tuple(int(v) for v in at[4 * x:4 * x + 4])) for x in range(m)]


class Wide:
    """The same search for groups of many runs. A full scan costs about n^4, so above FULL runs it is done on lumps: runs packed into rigid blocks,
    with exact tables (oc_lump). Two kinds of packing: every run of a window of WIN on its own, and all before and after it as two lumps, for each
    window in turn; and cuts at the LUMPS weakest junctions of the whole group, so that blocks of any size can move any distance. What this can
    miss is a move of over WIN runs that also cuts a firm junction."""
    FULL = 110; WIN = 80; LUMPS = 90
    def __init__(self, S): self.S = S; self.quiet = set()
    def packed(self, o, cuts):
        S = self.S; m = len(cuts) - 1; c = I_(cuts); T = np.zeros((max(m * (2 * m - 1), 1), S.kn), np.float32); ln = np.zeros(m, np.int64); tb = np.zeros(2 * m)
        if S.lib.oc_lump(len(o[0]), P_(o[0]), P_(o[1]), m, P_(c), P_(T), P_(ln), P_(tb)): sys.exit("order_count: out of memory")
        return Search(S.lib, T, S.kn, ln, S.gap, tb)                                            # the library now works on the lumps, until S.bonus(S.tb)
    def windows(self, n):
        s = list(range(0, max(n - self.WIN, 0) + self.WIN // 2, self.WIN // 2))
        for a in s:
            a = max(min(a, n - self.WIN), 0); b = min(a + self.WIN, n); yield sorted({0, n, *range(a, b + 1)})
    def weakest(self, jl):
        n = len(jl) - 1; return sorted({0, n, *(1 + np.argsort(jl[1:n], kind="stable")[:self.LUMPS - 1]).tolist()})
    def unpack(self, o, cuts, q):
        ix = np.concatenate([np.arange(cuts[x], cuts[x + 1])[::-1 if t else 1] for x, t in zip(*q)]); f = np.concatenate([np.full(cuts[x + 1] - cuts[x], t) for x, t in zip(*q)])
        return I_(o[0][ix]), I_(o[1][ix] ^ f)
    def improve(self, o, cur, cuts, cap):
        """the order after a climb on the lumps, if its own total is better"""
        key = (tuple(cuts), o[0].tobytes(), o[1].tobytes()) if len(cuts) < 3 else tuple(zip(o[0][cuts[1]:cuts[-2]].tolist(), o[1][cuts[1]:cuts[-2]].tolist())) + tuple(cuts[1:-1])
        if key in self.quiet: return cur, o, 0
        R = self.packed(o, cuts); m = len(cuts) - 1; _, q, sc, ok = R.climb((I_(np.arange(m)), I_(np.zeros(m))), cap); self.S.bonus(self.S.tb); o2 = self.unpack(o, cuts, q); v = self.S.total(o2)
        if v > cur + 1e-2 + 1e-9 * abs(cur): return v, o2, sc
        self.quiet.add(key); return cur, o, sc
    def climb(self, o, cap):
        cur = self.S.total(o); n = len(o[0]); sc = 0
        for rnd in range(30):
            was = cur; jl = self.rough(o); cur, o, s = self.improve(o, cur, self.weakest(jl), cap); sc += s      # far moves first: they are cheap
            for c in self.windows(n): cur, o, s = self.improve(o, cur, c, cap); sc += s
            if cur <= was + 1e-2: return cur, o, sc, True
        return cur, o, sc, False
    def rough(self, o):
        """how much each junction is worth at once: the Hi-C between the few runs either side of it, as they stand against much further apart"""
        n = len(o[0]); r = np.zeros(n + 1); self.S.lib.oc_rough(n, P_(o[0]), P_(o[1]), 6, P_(r)); return r
    def losses(self, o, thr=-1.0, cap=0):
        n = len(o[0]); jl = np.full(n + 1, np.inf); ul = np.full((n, 2), np.inf); alt = {}
        def take(cuts):
            R = self.packed(o, cuts); m = len(cuts) - 1; a, _, b, t = R.losses((I_(np.arange(m)), I_(np.zeros(m))), thr, cap); self.S.bonus(self.S.tb); c = np.array(cuts)
            jl[c] = np.minimum(jl[c], a); w = np.where(np.diff(c) == 1)[0]; ul[c[w]] = np.minimum(ul[c[w]], b[w])
            for x, (ty, i, j, k) in t: alt[(ty, int(c[i]), int(c[j]), int(c[k]))] = x
        for c in self.windows(n): take(c)
        take(self.weakest(np.where(np.isfinite(jl), jl, 1e300))); return jl, None, ul, [(x, m) for m, x in alt.items()]


class Grid:
    """The score tables. A table row holds, for two unit sides, the score at knots of their separation: seen pairs by log rate, minus expected
    pairs, both less their value at the background rate (so 0 means no evidence that they are near)."""
    def __init__(self, decay, span):
        self.octaves = max(1, int(math.log2(span + OFF)) - 16 + 1); self.kn = self.octaves * (NB + 2)
        sep = np.concatenate([2.0 ** (16 + o) * (1 + np.arange(NB + 2) / NB) - OFF for o in range(self.octaves)])
        e = [0.0]
        while e[-1] < span: e.append(e[-1] + max(5000.0, 0.06 * e[-1]))
        self.edge = np.array(e); self.mid = (self.edge[1:] + self.edge[:-1]) / 2; self.C = len(self.mid)                  # exposure cells, by distance from a unit's side
        d = [0.0]
        while d[-1] < 2 * span + 1e5: d.append(d[-1] + max(5000.0, 0.06 * d[-1]))
        self.d = np.array(d); self.D = len(d); r = decay.rate(self.d[:, None] + sep[None]); far = decay.bg         # the same for every table, so that totals compare
        self.logr = np.log(r) - np.log(far); self.rate = (r - far)
        t = self.mid[:, None] + self.mid[None]; k, f = self.slot(t); z = np.arange(self.C)[None] * self.D
        self.key = np.concatenate([(z + k).ravel(), (z + k + 1).ravel()]); self.wt = np.concatenate([(1 - f).ravel(), f.ravel()])
    def slot(self, d):
        k = np.clip(np.searchsorted(self.d, d, side="right") - 1, 0, self.D - 2); return k, (d - self.d[k]) / (self.d[k + 1] - self.d[k])
    def table(self, expo, length, pairs):
        """expo: per unit (positions, running integral of v); pairs: unit a, position, unit b, position, weight, with a < b"""
        n = len(expo); S = 2 * n; T = np.zeros((max(S * (S - 1) // 2, 1), self.kn), dtype=np.float32); X = np.zeros((S, self.C))
        for u, (x, cum) in enumerate(expo):
            X[2 * u] = np.diff(np.interp(self.edge, x, cum)); X[2 * u + 1] = np.diff(cum[-1] - np.interp(length[u] - self.edge, x, cum))
        a, xa, b, xb, w = pairs; o = np.argsort(b, kind="stable"); a, xa, b, xb, w = a[o], xa[o], b[o], xb[o], w[o]; cut = np.searchsorted(b, np.arange(n + 1))
        for u in range(1, n):
            s = slice(cut[u], cut[u + 1]); ua = a[s].astype(np.int64)
            for side in (0, 1):
                q = 2 * u + side; M = np.bincount(self.key, weights=np.tile(np.repeat(X[q], self.C), 2) * self.wt, minlength=self.C * self.D)
                R = -(X[:2 * u] @ M.reshape(self.C, self.D)) @ self.rate
                if len(ua):
                    du = xb[s] if side == 0 else length[u] - xb[s]; H = np.zeros(2 * u * self.D)
                    for t in (0, 1):
                        k, f = self.slot(du + (xa[s] if t == 0 else length[ua] - xa[s])); z = (2 * ua + t) * self.D + k
                        H += np.bincount(z, weights=w[s] * (1 - f), minlength=len(H)) + np.bincount(z + 1, weights=w[s] * f, minlength=len(H))
                    H = H.reshape(2 * u, self.D); k = H.any(1); R[k] += H[k] @ self.logr
                T[q * (q - 1) // 2:q * (q - 1) // 2 + 2 * u] = R
        return T


def put_faint(S, tb, order, faint, R):
    """Puts the units `faint` into an order of the others, one at a time as given, each where its own score less any harm it does the others is best,
    and never outside a telomere (tb). R: jl (n + 1), hu and ul (n, 2), and ties of the order without them; returned for the whole order. A junction
    beside a faint unit is as sure as that unit's place."""
    u, o = order; jl, hu, ul, ties = R; at = list(range(len(u) + 1))                         # at: each old cut's place in the new order
    for v in faint:
        own, shift = S.places((u, o), v); n = len(u); val = own + np.minimum(shift, 0.0)[:, None]
        if n and tb[2 * u[0] + o[0]] > 0: val[0] = -np.inf
        if n and tb[2 * u[-1] + 1 - o[-1]] > 0: val[n] = -np.inf
        if not np.isfinite(val).any(): val = own.copy()                                       # a telomere at either end of a single run: no place is right
        p, t = divmod(int(np.argmax(val)), 2); best = val[p, t]; else_ = np.delete(val, p, 0); lose = np.array([best - val[p, 1 - t], best - else_.max() if else_.size else np.inf])
        u = I_(np.insert(u, p, v)); o = I_(np.insert(o, p, t)); ul = np.insert(ul, p, lose, 0); hu = np.insert(hu, p, lose, 0)
        jl = np.concatenate([jl[:p], [lose[1], lose[1]], jl[p + 1:]]); at = [x + (x >= p and x > 0) for x in at]
    at[0], at[-1] = 0, len(u)
    return (u, o), (jl, hu, ul, [(x, (m[0], *(at[c] for c in m[1:]))) for x, m in ties])


def faint_sure(S, tb, order, faint, R):
    """How sure the place and the turn of each unit of `faint` are in the whole order, for R of put_faint. Each is judged without the faint units shorter than it: Hi-C
    hardly sees those either, so a swap with one of them says nothing about where the longer one lies, and it would be left out for it. Where the
    rest is one run with a telomere at both ends there is no place for them (put_faint puts them beyond a telomere): that place is worth 0. A junction
    beside faint units is as sure as the least sure of them."""
    u, o = order; jl, hu, ul, ties = R; f = np.isin(u, list(faint)); L = S.keep[1][u]; r = np.flatnonzero(~f); shut = len(r) == 1 and min(tb[2 * u[r[0]]], tb[2 * u[r[0]] + 1]) > 0
    for q in np.flatnonzero(f).tolist():
        keep = ~f | (L > L[q]) | ((L == L[q]) & (u < u[q])); keep[q] = False; x, t = I_(u[keep]), I_(o[keep]); p = int(keep[:q].sum()); n = len(x); own, shift = S.places((x, t), u[q]); val = own + np.minimum(shift, 0.0)[:, None]; here = val[p, o[q]]; turned = val[p, 1 - o[q]]
        if n and tb[2 * x[0] + t[0]] > 0: val[0] = -np.inf
        if n and tb[2 * x[-1] + 1 - t[-1]] > 0: val[n] = -np.inf
        val[p] = -np.inf
        if n and p in (0, n): val[n - p, 1 - o[q]] = -np.inf                                    # the others turned as one, not a move
        hu[q] = ul[q] = max(here - turned, 0.0), 0.0 if shut else max(here - val.max(), 0.0)
    for m in range(1, len(u)):
        if f[m - 1] or f[m]: jl[m] = min(ul[q][1] for q in (m - 1, m) if f[q])
    return jl, hu, ul, ties


def canon(o):
    f = tuple(zip(o[0].tolist(), o[1].tolist())); return min(f, tuple((u, 1 - t) for u, t in reversed(f)))


def tangles(edges):
    """(links that nothing competes with, [the links of each tangle, where every one shares a chain end with another])"""
    by = collections.defaultdict(list)
    for e in edges:
        for x in set(e): by[x].append(e)
    seen = set(); one = []; many = []
    for e0 in sorted(edges):
        if e0 in seen: continue
        comp = []; st = [e0]; seen.add(e0)
        while st:
            e = st.pop(); comp.append(e)
            for x in e:
                for f in by[x]:
                    if f not in seen: seen.add(f); st.append(f)
        if len(comp) == 1: one += comp
        else: many.append(sorted(comp))
    return one, many


def choices(comp, val, most=16):
    """The sets of links of a tangle that can stand together and leave no room for another of its links, best by val {link: tuple} first. Above
    `most` links only the greedy set."""
    if len(comp) > most:
        pick = []; used = set()
        for e in sorted(comp, key=lambda e: (tuple(-v for v in val[e]), e)):
            if not used & set(e): pick.append(e); used |= set(e)
        return [tuple(sorted(pick))]
    out = []
    def rec(k, used, chosen):
        if k == len(comp):
            if all(used & set(e) for e in comp): out.append(tuple(chosen))
            return
        e = comp[k]
        if not used & set(e): rec(k + 1, used | set(e), chosen + [e])
        rec(k + 1, used, chosen)
    rec(0, frozenset(), []); return sorted(out, key=lambda c: (tuple(-sum(val[e][q] for e in c) for q in range(3)), c))


def swapped(comp, now, e, val):
    """the set `now` of a large tangle with link e put in, what it competes with taken out, and what then fits added"""
    pick = [f for f in now if not set(f) & set(e)] + [e]; used = {x for f in pick for x in f}
    for f in sorted(comp, key=lambda f: (tuple(-v for v in val[f]), f)):
        if not used & set(f): pick.append(f); used |= set(f)
    return tuple(sorted(pick))


def choose_links(edges, junction):
    """edges: {(end, end): hand}. One partner per end: every link that nothing competes with, and a first choice in each tangle of competing links:
    the set with the most hand links, then the most links, then the most Hi-C (junction(end, end), a log-likelihood). Returns (chosen, left out)."""
    one, many = tangles(edges); keep = list(one)
    for comp in many: keep += choices(comp, {e: (int(edges[e]), 1, junction(*e)) for e in comp})[0]
    k = set(keep); return keep, [e for c in many for e in c if e not in k]


def without_stubs(edges, seen):
    """the links {(end, end): hand} but for those to a stub that compete with another: a chain Hi-C does not see, with links at one end only. It leads
    nowhere, and between two chains that the graph joins it would have their overlap written twice"""
    sides = collections.defaultdict(set); at = collections.Counter()
    for e in edges:
        for c, s in e: sides[c].add(s)
    stub = lambda e, i: not edges[e] and len(sides[e[i][0]]) == 1 and not seen(e[i][0])
    for e in edges:
        for i in (0, 1):
            if not stub(e, 1 - i): at[e[i]] += 1                                                # links at this end that do not lead to a stub
    return {e: h for e, h in edges.items() if not any(stub(e, 1 - i) and at[e[i]] for i in (0, 1))}


def make_runs(chains, links, weakest):
    """chains joined by links ((chain, side), (chain, side)), as [(chain, orientation), ...]; a ring is opened at weakest(its links)"""
    at = {}
    for x, y in links: at[x] = y; at[y] = x
    runs = []; done = set(); cut = []
    def walk(c, o):
        r = [(c, o)]; done.add(c)
        while True:
            nx = at.get((c, o))                                                               # side '+': the chain's end as it is read
            if nx is None or nx[0] in done: return r, nx is not None and nx[0] == r[0][0]
            c, o = nx[0], FL[nx[1]]; r.append((c, o)); done.add(c)
    for c in chains:
        if c in done: continue
        if (c, "-") not in at: runs.append(walk(c, "+")[0])
        elif (c, "+") not in at: runs.append(walk(c, "-")[0])
    for c in chains:
        if c in done: continue
        ring, _ = walk(c, "+"); E = [((a, oa), (b, FL[ob])) for (a, oa), (b, ob) in zip(ring, ring[1:] + ring[:1])]; w = weakest(E); cut.append(E[w]); runs.append(ring[w + 1:] + ring[:w + 1])
    return runs, cut


class Relink:
    """Competing links, chosen by the whole order each choice allows. The units here are the runs of the links nothing competes with, so one table
    serves every choice: a choice is a way to lump units. A set of links is worth the total of the best order found with it, plus `bonus` for each
    link it honours. But links outrank Hi-C: a set with fewer hand-made links, or as many of those and fewer links, is never taken. (A chain that Hi-C
    hardly sees scores best out of the way, and a false link that skips it would be taken for two true ones.)

    A climb costs about n^4 and packing a table n^2, so each choice is tried on FEW lumps, cut at the runs it changes and at the weakest junctions, and
    on MORE where that comes close. In a large group the tangles are taken in batches, each on one packed table of MID lumps or so."""
    FEW = 30; MORE = 60; MID = 90; FULL = 110
    def __init__(self, S, units, many, val, bonus, climbs):
        self.S, self.units, self.val, self.bonus, self.climbs = S, units, val, bonus, climbs; self.loc = {c: (u, q, o) for u, r in enumerate(units) for q, (c, o) in enumerate(r)}; self.end = {}; self.tries = 0
        for u, r in enumerate(units): self.end[(r[0][0], FL[r[0][1]])] = (u, "-"); self.end[r[-1]] = (u, "+")
        self.many = [c for c in ([e for e in c if e[0] in self.end and e[1] in self.end] for c in many) if len(c) > 1]; self.sets = []; self.known = {}; self.alts = []
        for c in self.many:
            A = choices(c, val) if len(c) <= 16 else None; k = dict.fromkeys(A[:4]) if A else {}
            if A:
                for e in c: k.update(dict.fromkeys([t for t in A if e in t][:2]))              # every link in two sets at least, where it can be
            self.sets.append(list(k) if A else None)
    def units_of(self, v):
        """an order of oriented chains as (units, turned)"""
        u = [(self.loc[c][0], int(self.loc[c][2] != o)) for c, o in v]; w = [x for q, x in enumerate(u) if not q or x != u[q - 1]]; return I_([x for x, _ in w]), I_([t for _, t in w])
    def chains(self, o): return [(c, q if not t else FL[q]) for u, t in zip(*(x.tolist() for x in o)) for c, q in (self.units[u] if not t else reversed(self.units[u]))]
    def lined_up(self, S, end, o, M):
        """the runs that the links M make of the units, in the order o as nearly as may be: (order, [where each run starts], links that a ring cost)"""
        n = len(o[0]); at = np.empty(n, int); at[o[0]] = np.arange(n); turn = np.empty(n, int); turn[o[0]] = o[1]; back = {tuple(sorted((end[e[0]], end[e[1]]))): self.val[e] for e in M}; ln = S.keep[1]; R = []
        v = lambda t: back[tuple(sorted(t))]; runs, cut = make_runs(o[0].tolist(), [(end[e[0]], end[e[1]]) for e in M], lambda E: min(range(len(E)), key=lambda q: (v(E[q])[0], v(E[q])[2])))
        for r in runs:
            a, d = max(r, key=lambda x: (ln[x[0]], -x[0])); R.append((at[a], [(u, FL[q]) for u, q in reversed(r)] if (d == "-") != bool(turn[a]) else r))
        R = [r for _, r in sorted(R, key=lambda t: t[0])]; return (I_([u for r in R for u, _ in r]), I_([q == "-" for r in R for _, q in r])), np.r_[0, np.cumsum([len(r) for r in R])].tolist(), len(cut)
    def near(self, o, cuts, hot, most, wide=2):
        """`most` of the cuts, if so many: those by the units `hot`, and then the weakest junctions"""
        if len(cuts) - 1 <= most: return cuts
        m = len(cuts) - 1; run = np.searchsorted(cuts, np.flatnonzero(np.isin(o[0], list(hot))), side="right") - 1; k = {q for x in run.tolist() for q in range(x + 1 - wide, x + wide + 1) if 0 < q < m}; r = np.zeros(len(o[0]) + 1)
        self.lib.oc_rough(len(o[0]), P_(o[0]), P_(o[1]), 6, P_(r))
        for q in (1 + np.argsort(r[cuts[1:-1]], kind="stable")).tolist():
            if len(k) >= most - 1: break
            k.add(q)
        return [cuts[q] for q in sorted(k | {0, m})]
    @property
    def lib(self): return self.S.lib
    def best(self, S, end, o, M, touched, floor=None):
        """(worth, order) of the best order found with the links M, from order o. At `floor` or above it is worth a closer look"""
        o, cuts, lost = self.lined_up(S, end, o, M); self.lost = lost; W = Wide(S); extra = self.bonus * (len(M) - lost); hot = {end[x][0] for e in touched for x in e}; self.tries += 1
        def climb(cuts): m = len(cuts) - 1; P = W.packed(o, cuts); _, q, _, _ = P.climb((I_(np.arange(m)), I_(np.zeros(m))), self.climbs); S.bonus(S.tb); w = W.unpack(o, cuts, q); return S.total(w) + extra, w
        few = self.near(o, cuts, hot, self.FEW); w = climb(few)
        if len(cuts) - 1 <= self.FEW or (floor is not None and w[0] < floor): return w
        return max(w, climb(self.near(o, cuts, hot, self.MORE)), key=lambda t: t[0])
    def round(self, S, end, o, M, batch, whole):
        """tries every other set of the batch's tangles; whole(o): the order in the group's units. Returns (links, order, whether any was taken)"""
        hand = lambda A: sum(self.val[e][0] for e in A); far = 40 * self.bonus; won = False; cur, o = self.best(S, end, o, M, M); lost = self.lost
        for x in batch:
            c, A = self.many[x], self.sets[x]; now = tuple(e for e in c if e in M)
            for t in A if A is not None else [swapped(c, now, e, self.val) for e in c if e not in M]:
                k = (now, t)
                if set(t) == set(now): continue
                if self.known.get(k, (0,))[0] <= far:                                          # what lost more is not tried again while its tangle stays as it is
                    N = (M - set(now)) | set(t); w, q = self.best(S, end, o, N, set(t) ^ set(now), cur - 6 * self.bonus); more = (hand(t) - hand(now), len(t) - self.lost - len(now) + lost)
                    if more > (0, 0) or (more == (0, 0) and w > cur + 1e-2 + 1e-9 * abs(cur)): M, o, cur, now, won, lost = N, q, w, tuple(sorted(t)), True, self.lost; continue
                    self.known[k] = (cur - w, whole(q), more < (0, 0))
        return M, o, won
    def improve(self, v, M):
        """(changed, links, order) after trying every other set of each tangle in the order v, with links M. self.alts: what each one loses"""
        S = self.S; S.bonus(S.tb); M = {e for c in self.many for e in c} & set(M); o = self.units_of(v); changed = False; far = 40 * self.bonus
        for _ in range(4):
            won = False; todo = [x for x, c in enumerate(self.many) if self.open(c, self.sets[x], M, far)]
            if len(o[0]) <= self.FULL:
                if todo: M, o, won = self.round(S, self.end, o, M, todo, lambda q: q)
            while todo and len(o[0]) > self.FULL:
                o, cuts, _ = self.lined_up(S, self.end, o, M); at = {u: p for p, u in enumerate(o[0].tolist())}; run = lambda x: {int(np.searchsorted(cuts, at[self.end[y][0]], side="right")) for e in self.many[x] for y in e}
                batch = [todo.pop(0)]; hot = run(batch[0])
                while todo and len(hot | run(todo[0])) <= self.MID // 5: hot |= run(todo[0]); batch.append(todo.pop(0))
                E = {e for x in batch for e in self.many[x]}; inner = [max(at[self.end[e[0]][0]], at[self.end[e[1]][0]]) for e in M & E if abs(at[self.end[e[0]][0]] - at[self.end[e[1]][0]]) == 1]
                cuts = sorted(set(self.near(o, cuts, {self.end[y][0] for e in E for y in e}, self.MID)) | set(inner)); W = Wide(S); P = W.packed(o, cuts); m = len(cuts) - 1; end = {}; e2 = {w: y for y, w in self.end.items()}
                for q in range(m):
                    for p, sd in ((cuts[q], "-"), (cuts[q + 1] - 1, "+")):
                        y = e2.get((int(o[0][p]), sd if not o[1][p] else FL[sd]))
                        if y: end[y] = (q, sd)
                was = o; whole = lambda q, was=was, cuts=cuts: W.unpack(was, cuts, q); part = M & E; got, q, w = self.round(P, end, (I_(np.arange(m)), I_(np.zeros(m))), part, batch, whole)
                M = (M - part) | got; o = whole(q); won |= w; S.bonus(S.tb)
            changed |= won
            if not won: break
        self.alts = [(loss, set(t), set(now), less, q) for (now, t), (loss, q, less) in self.known.items() if set(now) <= M]; return changed, M, self.chains(o)
    def open(self, c, A, M, far):
        """whether a tangle has a set of links still worth trying"""
        now = tuple(e for e in c if e in M); return any(set(t) != set(now) and self.known.get((now, t), (0,))[0] <= far for t in (A if A is not None else [swapped(c, now, e, self.val) for e in c if e not in M]))


def pile_ups(M, X, U, Y, Z, W, gcut, L, w=50000):
    """{(group, chain, chain): pairs}: pairs in a patch of w x w bp that holds many times what any order could put there. The two chains carry copies
    of one sequence and the reads of one place fell on both, or one is misjoined. W of such a patch is cut to what the best order would show"""
    out = collections.Counter(); L = np.asarray(L); cum = {}
    def seen(c, b):
        """(integral of v in bins b of chain c, their least distance to an end of it)"""
        e = np.empty(len(c)); d = np.minimum(b * w, np.maximum(L[c] - (b + 1) * w, 0))
        for q in np.unique(c).tolist():
            if q not in cum: cum[q] = M.exposure(q)
            k = c == q; x, y = cum[q]; e[k] = np.interp((b[k] + 1) * w, x, y) - np.interp(b[k] * w, x, y)
        return e, d
    for g in range(len(gcut) - 1):
        s = slice(gcut[g], gcut[g + 1])
        if s.start == s.stop: continue
        id_, x = np.unique(np.concatenate([X[s], Y[s]]), return_inverse=True); n = len(x) // 2; B = int(max(U[s].max(), Z[s].max())) // w + 1
        key = ((x[:n].astype(np.int64) * len(id_) + x[n:]) * B + U[s] // w) * B + Z[s] // w; x = None; o = np.argsort(key, kind="stable"); k = key[o]; key = None
        at = np.flatnonzero(np.r_[True, k[1:] != k[:-1]]); t = np.add.reduceat(W[s][o], at); many = np.flatnonzero(t > 20)
        if not len(many): continue
        q = k[at[many]]; b2 = q % B; q //= B; b1 = q % B; q //= B; c1, c2 = id_[q // len(id_)], id_[q % len(id_)]; e1, d1 = seen(c1, b1); e2, d2 = seen(c2, b2); m = e1 * e2 * M.decay.rate(d1 + d2 + 1.0)
        end = np.r_[at[1:], n]
        for j in np.flatnonzero(t[many] > 20 + 10 * m).tolist():
            u = many[j]; W[s.start + o[at[u]:end[u]]] *= m[j] / t[u]; out[(g, int(c1[j]), int(c2[j]))] += float(t[u])
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "groups pairs fai out".split(): p.add_argument(x)
    p.add_argument("--endLinks", help="order_links.tsv: end_a end_b kind; a kind other than direct, bridge or cut_skip is a hand-made link"); p.add_argument("--telomeres", help="telomeres.py output for the chains")
    p.add_argument("--gap", type=int, default=20000, help="assumed gap between runs, bp"); p.add_argument("--minLen", type=int, default=20000); p.add_argument("--minPairs", type=int, default=10)
    p.add_argument("--kicks", type=int, default=12, help="climbs from disturbed copies of the best order; fewer above 60 runs"); p.add_argument("--threads", type=int, default=1)
    p.add_argument("--alleleBlocks"); p.add_argument("--repeat", help="chain_repeat.tsv: chains over --maxRepeat are not lifted to a homolog"); p.add_argument("--maxRepeat", type=float, default=0.5)
    p.add_argument("--tie", type=float, default=5.0, help="arrangements losing less than this (LLR / phi) are ones Hi-C cannot tell from the best")
    p.add_argument("--rdnaEnds", help="rdna_edges.py --ends: chain ends in ribosomal DNA, with the gene copies that read towards the end and away from it")
    p.add_argument("--rdnaJoins", help="write the best order that joins two of --rdnaEnds, per group, with the bp missing between them and the score it gains (D09)")
    p.add_argument("--faint", type=float, default=0.13, help="chains with under this share of a typical chain's pairs per bp inside them, and no link or telomere, are put in after the rest is ordered (0.13: as settings.min_within); 0: never")
    p.add_argument("--window", type=int, default=500000, help="bp each side of a junction for its count of seen and expected pairs")
    p.add_argument("--runsOut"); p.add_argument("--junctionsOut"); p.add_argument("--proposalsOut"); p.add_argument("--flagsOut"); p.add_argument("--decisionsOut"); p.add_argument("--scoreOrders"); p.add_argument("--kernelDir")
    a = p.parse_args(); t0 = time.time(); lib = library(a.kernelDir); log = lambda s: print(s, file=sys.stderr, flush=True)
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) if l.strip()}; gr = collections.defaultdict(list); of = {}
    for l in open(a.groups):
        if l[0] == "#" or not l.strip(): continue
        c, _, g = l.rstrip("\n").split("\t")[:3]
        if g != "unassigned" and c in L: gr[g].append(c); of[c] = g
    names = sorted(of); ix = {c: k for k, c in enumerate(names)}; gs = sorted(gr); gi = np.array([gs.index(of[c]) for c in names], dtype=np.int32)
    M = hic_model.Model(names, [L[c] for c in names]); keep = []; G = len(gs); cross = np.zeros(G * G); plain = np.array([not COPY.search(c) for c in names])
    cuts = made_up_junctions(M, a.window); by = collections.defaultdict(list)
    for c, x in cuts: by[c].append(x)
    cc = np.zeros(len(names), bool); cc[list(by)] = True
    # ---- pairs, once
    for fi, x, u, y, v in hic_model.read_pairs(a.pairs.split(","), {c.encode(): k for c, k in ix.items()}):
        s = x == y; M.add_within(x[s], u[s], v[s]); t = s & cc[x]; count_across(cuts, by, x[t], u[t], v[t], a.window); x, u, y, v = x[~s], u[~s], y[~s], v[~s]; s = gi[x] == gi[y]; t = ~s & plain[x] & plain[y]
        cross += np.bincount(gi[x[t]].astype(np.int64) * G + gi[y[t]], minlength=G * G)
        x, u, y, v = x[s], u[s], y[s], v[s]; f = x > y; keep.append((np.where(f, y, x).astype(np.int32), np.where(f, v, u).astype(np.int32), np.where(f, x, y).astype(np.int32), np.where(f, u, v).astype(np.int32)))
    X, U, Y, Z = (np.concatenate(v) for v in zip(*keep)) if keep else (np.zeros(0, np.int32),) * 4; keep = None
    M.fit(); ex = np.zeros(G)
    for c, k in ix.items():
        if plain[k]: ex[gi[k]] += M.exposure(k)[1][-1]
    cross = cross.reshape(G, G); r = [(cross[i, j] + cross[j, i]) / (ex[i] * ex[j]) for i in range(G) for j in range(i) if ex[i] > 0 and ex[j] > 0]
    bare = M.V * np.sqrt(M.copies)                                                             # how well Hi-C sees each chain, copies apart: 1 for a typical one
    lam = M.decay; lam.bg = max(float(np.median(r)) if len(r) else 0.0, float(lam.lam(1e8)) * 0.05)
    cop = collections.defaultdict(set)
    for c in names: cop[COPY.sub("", c)].add(of[c])
    W = np.ones(len(X), dtype=np.float32); sh = np.where(~plain[X] & ~plain[Y])[0]
    if len(sh):
        key = X[sh].astype(np.int64) * len(names) + Y[sh]; uq, inv = np.unique(key, return_inverse=True)
        W[sh] = np.array([1.0 / max(1, len(cop[COPY.sub("", names[k // len(names)])] & cop[COPY.sub("", names[k % len(names)])])) for k in uq.tolist()], dtype=np.float32)[inv]
    go = np.argsort(gi[X], kind="stable"); X, U, Y, Z, W = X[go], U[go], Y[go], Z[go], W[go]; gcut = np.searchsorted(gi[X], np.arange(G + 1))
    piled = pile_ups(M, X, U, Y, Z, W, gcut, [L[c] for c in names])
    log(f"# hic_model: {len(names)} chains, {int(M.hist.sum())} pairs within chains, {len(X)} between chains of one group; contact falls as distance^{lam.slope:.2f} past {np.exp(lam.lx[-1]) / 1e6:.1f} Mb; "
        f"background {lam.bg / max(lam.lam(1e6), 1e-300):.3f} of the rate at 1 Mb; phi {M.phi:.1f}; visibility pulled to its average by {M.pull[0]:.0f} pairs (chains), {M.pull[1]:.0f} (bins); {time.time() - t0:.0f} s")
    links = {}
    if a.endLinks:
        for l in open(a.endLinks):
            s = l.split()
            if l[0] == "#" or len(s) < 2: continue
            e = tuple(sorted(((s[0][:-1], s[0][-1]), (s[1][:-1], s[1][-1]))))
            if e[0][0] != e[1][0] and e[0][0] in of and of.get(e[1][0]) == of[e[0][0]]: links[e] = links.get(e, False) or (len(s) > 2 and s[2] not in ("direct", "bridge", "cut_skip"))
    tel = {}
    if a.telomeres:
        for l in open(a.telomeres):
            r = l.rstrip("\n").split("\t")
            if l[0] != "#" and len(r) > 4 and "T" in r[4]: tel[r[0]] = r[4]
    expo = lambda c: M.exposure(ix[c]); rdna = {}
    if a.rdnaEnds:
        for l in open(a.rdnaEnds):
            if l[0] != "#" and l.strip(): e, x, y = l.split()[:3]; rdna[(e[:-1], e[-1])] = int(x) >= int(y)      # whether the genes read towards the end
    def side_cum(c, e, w):
        """expected-pair weight within w bp of a chain end, in 10 steps: (distances from the end, integral of v in each step)"""
        x, cum = expo(c); t = np.linspace(0, min(w, L[c]), 11); s = np.interp(t, x, cum) if e == "-" else cum[-1] - np.interp(L[c] - t, x, cum); return (t[1:] + t[:-1]) / 2, np.diff(s)
    def junction_counts(g, e1, e2, gap=0):
        """pairs seen and expected within --window of two chain ends that face each other, and the log-likelihood gained over the two being far apart"""
        (c1, s1), (c2, s2) = e1, e2; i, j = ix[c1], ix[c2]
        if i > j: i, j, c1, c2, s1, s2 = j, i, c2, c1, s2, s1
        s = slice(gcut[gs.index(g)], gcut[gs.index(g) + 1]); k = (X[s] == i) & (Y[s] == j); d1 = U[s][k] if s1 == "-" else L[c1] - U[s][k]; d2 = Z[s][k] if s2 == "-" else L[c2] - Z[s][k]
        n = (d1 <= a.window) & (d2 <= a.window); w = W[s][k][n]; t1, p1 = side_cum(c1, s1, a.window); t2, p2 = side_cum(c2, s2, a.window); d = t1[:, None] + t2[None] + gap
        e = float((p1[:, None] * p2[None] * lam.rate(d)).sum()); seen = float(w.sum()); bg = float((p1[:, None] * p2[None]).sum() * lam.bg)
        return seen, e, float((w * np.log(lam.rate(d1[n] + d2[n] + gap) / lam.bg)).sum() - e + bg)
    def build(g, units, empty=()):
        """the search for rigid units (lists of oriented chains) of group g, and after them units of `empty` bp that Hi-C does not see"""
        where = {}; ln = []; ex_ = []
        for u, r in enumerate(units):
            pos = 0; xs = [np.zeros(1)]; cs = [np.zeros(1)]; tot = 0.0
            for c, o in r:
                if c is None: pos += o; xs.append(np.array([pos])); cs.append(np.array([tot])); continue      # o bp of missing sequence
                x, cum = expo(c)
                if o == "-": x, cum = L[c] - x[::-1], cum[-1] - cum[::-1]
                where[ix[c]] = (u, pos, o); xs.append(pos + x[1:]); cs.append(tot + cum[1:]); pos += L[c]; tot += cum[-1]
            ln.append(pos); ex_.append((np.concatenate(xs), np.concatenate(cs)))
        for m in empty: ln.append(m); ex_.append((np.array([0.0, m]), np.zeros(2)))
        k = gs.index(g); s = slice(gcut[k], gcut[k + 1]); n = len(names); wu = np.full(n, -1); wp = np.zeros(n); wo = np.zeros(n, bool); wl = np.zeros(n)
        for i, (u, pos, o) in where.items(): wu[i] = u; wp[i] = pos; wo[i] = o == "+"; wl[i] = L[names[i]]
        x, y = X[s], Y[s]; ua, ub = wu[x], wu[y]; z = (ua >= 0) & (ub >= 0) & (ua != ub); x, y, ua, ub = x[z], y[z], ua[z], ub[z]
        pa = wp[x] + np.where(wo[x], U[s][z], wl[x] - U[s][z]); pb = wp[y] + np.where(wo[y], Z[s][z], wl[y] - Z[s][z]); f = ua > ub
        grid = Grid(lam, float(sum(ln) + a.gap * len(ln))); ln = np.array(ln, dtype=np.float64)
        T = grid.table(ex_, ln, (np.where(f, ub, ua), np.where(f, pb, pa), np.where(f, ua, ub), np.where(f, pa, pb), W[s][z].astype(np.float64)))
        return Search(lib, T, grid.kn, ln, a.gap, np.zeros(2 * len(ln))), [e[1][-1] for e in ex_]
    if a.scoreOrders:
        with open(a.out + ".part", "w") as o:
            o.write("#name\tgroup\tchains\tobjective\tpriors\thic_all_pairs\n"); last = (None, None, None)
            for l in open(a.scoreOrders):
                if l[0] == "#" or not l.strip(): continue
                nm, g, v = l.rstrip("\n").split("\t")[:3]; at = []; empty = []; v = [x for x in v.split(",") if x]
                for x in v:
                    if x.startswith("gap:"):
                        if int(x[4:]) > 1.5 * a.gap: empty.append(max(int(x[4:]) - 2 * a.gap, 1)); at.append((None, "+"))      # it has --gap on either side
                    else: at.append((x[:-1], x[-1]))
                v = [x for x in at if x[0]]
                if any(of.get(c) != g for c, _ in v): sys.exit(f"{nm}: a chain is not in group {g}")
                key = (g, tuple(sorted(c for c, _ in v)), tuple(empty))
                if last[0] != key: last = (key, build(g, [[(c, "+")] for c in key[1]], empty)[0], {c: k for k, c in enumerate(key[1])})
                e = iter(range(len(v), len(at))); t = last[1].total((I_([last[2][c] if c else next(e) for c, _ in at]), I_([x == "-" for _, x in at])))
                h = sum(tuple(sorted((x, (y[0], FL[y[1]])))) in links for x, y in zip(v, v[1:])); o.write(f"{nm}\t{g}\t{len(v)}\t{t:.1f}\t{h}\t{t:.1f}\n")
        os.replace(a.out + ".part", a.out); return
    def join_rdna(g, runs, order, S, tb, cur, cap, faint):
        """the best order that joins two ends across a ribosomal DNA array the order found keeps apart: (end, end, bp missing, score gained, oriented chains), or None"""
        E = []; n = len(runs); of_ = lambda c, s: rdna.get((COPY.sub("", c), s)); best = None
        for u, r in enumerate(runs):
            for right, (c, s) in ((0, (r[0][0], FL[r[0][1]])), (1, r[-1])):
                if of_(c, s) is not None and tb[2 * u + right] <= 0: E.append((u, right, (c, s), of_(c, s)))
        turn = lambda u, t: [(c, o if not t else FL[o]) for c, o in (runs[u] if not t else reversed(runs[u]))]; edges = lambda v: {frozenset((x, (y[0], FL[y[1]]))) for x, y in zip(v, v[1:])}
        flat_ = lambda o, U: [(c, x if not t else FL[x]) for u, t in zip(*(v.tolist() for v in o)) for c, x in (U[u] if not t else reversed(U[u])) if c]
        met = edges(flat_(order, runs)); near = {p for e in E for f in E if e[0] != f[0] and e[3] and not f[3] and (p := frozenset((e[2], f[2]))) in met}      # arrays the order has already, scored without what they lack
        E = [e for e in E if not any(e[2] in p for p in near)]
        for x, e in enumerate(E):
            for f in E[:x]:
                if e[0] == f[0] or e[3] == f[3]: continue                                    # one run, or genes that do not run one way
                two = ((e[0], 1 - e[1]), (f[0], f[1])); ids = [u for u in range(n) if u not in (e[0], f[0])]; new = {u: q for q, u in enumerate(ids)}; m = len(ids)
                tb2 = np.concatenate([np.ravel([tb[[2 * u, 2 * u + 1]] for u in ids]), [tb[2 * e[0] + 1 - e[1]], tb[2 * f[0] + 1 - f[1]]]])
                for miss in (1_000_000, 2_000_000, 4_000_000, 8_000_000):
                    I, _ = build(g, [turn(*two[0]), turn(*two[1])], (miss - 2 * a.gap,)); own = I.total((I_([0, 2, 1]), I_([0, 0, 0])))      # what the two show each other: not in a table that has them as one unit
                    U = [runs[u] for u in ids] + [turn(*two[0]) + [(None, miss)] + turn(*two[1])]; T, _ = build(g, U); T.bonus(tb2); K = Wide(T) if m + 1 > Wide.FULL else T
                    for gone in (f, e):                                                        # from the joined runs at either one's place
                        w = [(new.get(u, m), t if u in new else int(t != dict(two)[u])) for u, t in zip(*(v.tolist() for v in order)) if u != gone[0]]
                        s, o, _, _ = K.climb((I_([u for u, _ in w]), I_([t for _, t in w])), cap)
                        if (best is None or s + own > best[0]) and near <= edges(flat_(o, U)): best = (s + own, e[2], f[2], miss, U, tb2, o)
        S.bonus(tb)
        if best is None: return None
        s, x, y, miss, U, tb2, o = best
        if faint:
            k = len(U); U = U + [[(c, "+")] for c in faint]; T, mass = build(g, U)
            o, _ = put_faint(T, np.concatenate([tb2, np.zeros(2 * len(faint))]), o, sorted(range(k, len(U)), key=lambda q: (-mass[q], q)), (np.zeros(k + 1), np.zeros((k, 2)), np.zeros((k, 2)), []))
        return x, y, miss, (s - cur) / M.phi, flat_(o, U)
    # ---- one group
    def solve(g):
        t1 = time.time(); cs = sorted(gr[g], key=lambda c: (-L[c], c)); k = gs.index(g); s = slice(gcut[k], gcut[k + 1]); cnt = np.bincount(X[s], minlength=len(names)) + np.bincount(Y[s], minlength=len(names)); flags = []; pu = sorted(((v, names[i], names[j]) for (q, i, j), v in piled.items() if q == k and v >= 100), reverse=True)
        for v, i, j in pu[:3]: flags.append(("pile_up", f"{i} and {j}: {v:.0f} pairs lie where no order of the two could put them, and were left out: they carry copies of one sequence (is one a duplicate?), or one is misjoined"))
        if len(pu) > 3: flags.append(("pile_up", f"{len(pu) - 3} more such pairs of chains, {sum(x[0] for x in pu[3:]):.0f} pairs left out"))
        mine = {e: h for e, h in links.items() if of[e[0][0]] == g}; J = {}
        def jn(x, y):
            e = tuple(sorted((x, y)))
            if e not in J: J[e] = junction_counts(g, *e)
            return J[e][2]
        seen = lambda c: c in tel or (L[c] >= a.minLen and cnt[ix[c]] >= a.minPairs); live = without_stubs(mine, seen)
        chosen, out = choose_links(live, jn); linked = {x[0] for e in live for x in e}
        use = cs if len(cs) == 1 else [c for c in cs if c in linked or seen(c)]; us = set(use); rest = [c for c in cs if c not in us]      # a chain Hi-C hardly sees is ordered by its links, so it takes part until they are chosen
        faint = [c for c in use if a.faint and c not in linked and c not in tel and bare[ix[c]] ** 2 < a.faint]; faint = faint if len(faint) < len(use) else []; use = [c for c in use if c not in set(faint)]
        if not use:
            # No usable links, telomeres or visible Hi-C. Preserve every member
            # as unplaced_in_group without passing an empty order to the kernel.
            return dict(order=[], runs=[], rest=cs, jl=np.zeros(1), hu=np.empty((0, 2)), ul=np.empty((0, 2)),
                        cnt={c: int(cnt[ix[c]]) for c in cs}, flags=flags, chosen=[], out=sorted(mine), ties=[], left={},
                        array=None, piled={c for _, i, j in pu for c in (i, j)}, hand={e for e, h in mine.items() if h},
                        stat=f"0 chains in 0 runs, {len(cs)} not ordered (no usable links or Hi-C)")
        single, many = tangles(live); free = set(single)
        met = set()                                                                            # the junctions of the order in hand: a ring is opened where it already is
        weak = lambda E: min(range(len(E)), key=lambda q: (frozenset(E[q]) in met, tuple(sorted(E[q])) in free, bool(mine.get(tuple(sorted(E[q])))), jn(*E[q])))
        def facing_out(runs):
            """(bonus of each run's two ends, flags)"""
            tb = np.zeros(2 * len(runs)); fl = []
            for u, r in enumerate(runs):
                for q, (c, o) in enumerate(r):
                    t = tel.get(c, "--"); t = t if o == "+" else t[::-1]
                    if t[0] == "T":
                        if q == 0: tb[2 * u] = BIG
                        else: fl.append(("telomere_inside", f"{c}{o} has a telomere at a linked end, inside a run: the link or the telomere call is wrong"))
                    if t[1] == "T":
                        if q == len(r) - 1: tb[2 * u + 1] = BIG
                        elif t[0] != "T" or q: fl.append(("telomere_inside", f"{c}{o} has a telomere at a linked end, inside a run: the link or the telomere call is wrong"))
            return tb, fl
        def set_up(begin):
            """the runs of the links chosen, their table, and an order of them: begin's (oriented chains), or a greedy one"""
            met.clear(); met.update(frozenset((x, (y[0], FL[y[1]]))) for x, y in zip(begin or [], (begin or [])[1:]))
            runs, cut = make_runs(use, chosen, weak); S, mass = build(g, runs); tb, inside = facing_out(runs); S.bonus(tb)
            if begin is None:
                order = (I_([]), I_([]))
                for u in sorted(range(len(runs)), key=lambda u: (-mass[u], u)): order = S.insert(order, u)
                return runs, cut, S, tb, inside, order
            at = {c: (u, o) for u, r in enumerate(runs) for c, o in r}; w = [(at[c][0], int(at[c][1] != o)) for c, o in begin]; w = [x for q, x in enumerate(w) if not q or x[0] != w[q - 1][0]]
            if len(w) != len(runs): sys.exit(f"order_count: {g}: the runs do not fit the order they came from: a bug, please report it")
            return runs, cut, S, tb, inside, (I_([u for u, _ in w]), I_([t for _, t in w]))
        Q = None; begin = None; scans = back = tried = switched = 0; lead = []; rg = np.random.default_rng(7)
        kicked = False
        for again in range(8):
            runs, cut, S, tb, inside, order = set_up(begin); n = len(runs)
            H = Wide(S) if n > Wide.FULL else S; cap = 60 + 4 * n; cur, order, k, ok = H.climb(order, cap); scans += k; back = tried = 0; last = len(lead)
            kicks = 0 if n < 3 else max(3, int(a.kicks * min(1.0, (60 / n) ** 2)))
            while tried < kicks and (kicked or not many):
                u, o = order[0].copy(), order[1].copy()
                for _ in range(2 if n > 4 else 1):                                             # swap two neighbouring blocks and turn each at random
                    x, y, z = np.sort(rg.choice(n + 1, 3, replace=False)); u2, o2 = S.apply((u, o), (int(rg.integers(1, 5)), x, y, z)); u, o = u2, o2
                v, t, sc, k2 = H.climb((u, o), cap); tried += 1; scans += sc
                if v > cur + 1e-2 + 1e-9 * abs(cur): lead.append(v - cur); cur, order, ok = v, t, k2; back = 0
                elif canon(t) == canon(order): back += 1
            if not many or (kicked and len(lead) == last and Q): break
            if Q is None:
                units, _ = make_runs(use, single, weak); F, _ = build(g, units); F.bonus(facing_out(units)[0]); Q = Relink(F, units, many, {e: (int(mine[e]), 1, jn(*e)) for c in many for e in c}, a.tie * M.phi, cap)
            new, pick, begin = Q.improve([(c, o if not t else FL[o]) for u, t in zip(*(x.tolist() for x in order)) for c, o in (runs[u] if not t else reversed(runs[u]))], chosen); S.bonus(tb)
            if new: chosen = single + sorted(pick); switched += 1
            elif kicked: break
            kicked = not new or again > 4
        k = {x[0] for e in chosen for x in e}; idle = {c for c in use if c not in k and not seen(c)} if len(cs) > 1 else set()
        if idle:                                                                               # no link chosen and no Hi-C: not ordered
            v = [(c, o if not t else FL[o]) for u, t in zip(*(x.tolist() for x in order)) for c, o in (runs[u] if not t else reversed(runs[u])) if c not in idle]
            use = [c for c in use if c not in idle]; rest = [c for c in cs if c not in set(use) | set(faint)]; runs, cut, S, tb, inside, order = set_up(v); n = len(runs)
            H = Wide(S) if n > Wide.FULL else S; cap = 60 + 4 * n; cur, order, k, ok = H.climb(order, cap); scans += k
        k = set(chosen); out = [e for e in sorted(mine) if e not in k]; flags += inside
        for e in cut: flags.append(("ring", f"links close a ring; opened at {e[0][0]}{e[0][1]} {e[1][0]}{e[1][1]}, where Hi-C supports it least"))
        thr = a.tie * M.phi; jl, _, ul, _ = H.losses(order); S.bonus(np.zeros(2 * n)); hj, _, hu, ties = H.losses(order, thr, 100000); S.bonus(tb)
        array = join_rdna(g, runs, order, S, tb, cur, cap, faint) if rdna else None
        if array:                                                                              # with the distance free a join gains a little by chance: it has to be as firm as any junction
            x, y, miss, gain, _ = array; flags.append(("rdna_proposal" if gain >= 2 * a.tie else "rdna_apart", f"{x[0]}{x[1]} and {y[0]}{y[1]}, both in ribosomal DNA that reads one way, could be the two sides of one array: the best order that joins them, with "
                                                       + (f"{miss / 1e6:.0f} Mb missing between, scores {gain:.0f} more" if gain >= 2 * a.tie else f"1 to 8 Mb missing between, loses {-gain:.0f}" if gain <= 0 else f"1 to 8 Mb missing between, gains only {gain:.0f}")))
        left = {}
        if Q:                                                                                  # a junction is no surer than the choice of links it rests on
            v = [(c, o if not t else FL[o]) for u, t in zip(*(x.tolist() for x in order)) for c, o in (runs[u] if not t else reversed(runs[u]))]; pos = np.cumsum([0] + [len(runs[u]) for u in order[0].tolist()])
            for loss, t, now, less, q in Q.alts:
                w = [x for x in Q.chains(q) if x[0] not in idle]; has = {frozenset((x, (y[0], FL[y[1]]))) for x, y in zip(w, w[1:])}
                for e in t - now:
                    if e not in left or (less, loss) < left[e][:2]: left[e] = (less, loss, now - t)
                if not less:
                    for m in range(1, n):
                        x, y = v[pos[m] - 1], v[pos[m]]
                        if loss < jl[m] and frozenset((x, (y[0], FL[y[1]]))) not in has: jl[m] = max(loss, 0.0)
        if not ok: flags.append(("not_converged", f"the climb stopped after {cap} scans without reaching an order no move improves"))
        if tried >= 4 and back * 4 < tried: flags.append(("hard_search", f"only {back} of {tried} climbs from disturbed orders came back to the best one: other orders score nearly as well, or are hard to leave"))
        facing = lambda q: int(tb[2 * q[0][0] + q[1][0]] > 0) + int(tb[2 * q[0][-1] + 1 - q[1][-1]] > 0)
        outw = facing(order); T = int((tb > 0).sum()); ties = [x for x in ties if facing(S.apply(order, x[1])) >= outw]   # a proposal never turns a telomere in
        net = (cur - BIG * outw) / M.phi
        if T > outw: flags.append(("telomeres", f"{T} free telomeric ends, {outw} facing out: a chain from another group, an interstitial telomere repeat, or two chromosomes"))
        worst = float(min(hj[1:n].min() if n > 1 else 0, 0))
        if n > 1 and (tb > 0).any():
            b = int(np.argmin(hj[1:n])) + 1
            if hj[b] < -10 * M.phi: flags.append(("telomere_against_hic", f"Hi-C alone prefers another order by {-hj[b] / M.phi:.0f}: the telomeric ends facing out hold this one"))
        if faint:
            m = len(runs); runs = runs + [[(c, "+")] for c in faint]; S, mass = build(g, runs); tb = np.concatenate([tb, np.zeros(2 * len(faint))])
            order, (jl, hu, ul, ties) = put_faint(S, tb, order, sorted(range(m, len(runs)), key=lambda q: (-mass[q], q)), (jl, hu, ul, ties)); jl, hu, ul, ties = faint_sure(S, tb, order, range(m, len(runs)), (jl, hu, ul, ties))
        return dict(order=[(int(u), int(o)) for u, o in zip(*order)], runs=runs, rest=rest, jl=jl / M.phi, hu=hu / M.phi, ul=ul / M.phi, cnt={c: int(cnt[ix[c]]) for c in cs}, flags=flags, chosen=chosen, out=out, ties=[(x / M.phi, m) for x, m in ties], left={e: (x, y / M.phi, z) for e, (x, y, z) in left.items()},
                    array=array, piled={c for _, i, j in pu for c in (i, j)}, hand={e for e, h in mine.items() if h}, stat=f"{len(use) + len(faint)} chains in {len(runs)} runs, {len(faint)} of them Hi-C hardly sees and put in last ({len(chosen)} links used, {len(out)} competing ones left out; the choice of them changed {switched} times), {len(rest)} not ordered; {scans} scans; kicks won {len(lead)} (by {sum(lead) / M.phi:.1f} in all), came back {back} of {tried}; score {net:.0f}; {time.time() - t1:.1f} s")
    todo = sorted(gs, key=lambda g: -len(gr[g])); res = {}
    if a.threads > 1 and len(todo) > 1:
        global _solve; _solve = solve
        with multiprocessing.get_context("fork").Pool(min(a.threads, len(todo)), maxtasksperchild=1) as pool:
            for g, r in pool.imap_unordered(_run, todo, chunksize=1):
                if isinstance(r, str): sys.exit(r)
                res[g] = r
    else:
        for g in todo: res[g] = solve(g)
    for g in gs: log(f"# {g}: {res[g]['stat']}")
    # ---- junctions: what Hi-C shows at every one, against what adjacent sequence shows inside chains of this library
    def flat(g, arr=None):
        R = res[g]; return [(c, o if not t else FL[o]) for u, t in (arr or R["order"]) for c, o in (R["runs"][u] if not t else reversed(R["runs"][u]))]
    ctl = control(M, cuts, a.window)
    # how much of a chain Hi-C sees: its pairs per bp against a typical long chain's. Reads of a satellite, or of a connector that repeats its
    # neighbours, place nowhere uniquely, so that no pairs across its junctions is what there would be in any order
    rate = sorted((res[g]["cnt"][c] / L[c], L[c]) for g in gs for c, _ in flat(g) if L[c] >= 1e6) or sorted((res[g]["cnt"][c] / L[c], L[c]) for g in gs for c, _ in flat(g)); half = sum(n for _, n in rate) / 2; mid = 0.0
    for r, n in rate:
        mid = r; half -= n
        if half <= 0: break
    vis = lambda g, c: min(1.0, res[g]["cnt"][c] / L[c] / mid) if mid > 0 else 1.0
    Jn = {}
    def junc(g, x, y):
        """x, y: oriented chains, x first"""
        k = (g, x, (y[0], FL[y[1]]))
        if k not in Jn:
            lk = tuple(sorted((x, (y[0], FL[y[1]])))) in set(res[g]["chosen"]); s, e, _ = junction_counts(g, x, (y[0], FL[y[1]]), 0 if lk else a.gap)
            unseen = e * vis(g, x[0]) * vis(g, y[0]) < 3 and s < 0.5 * e                                         # at the rate these two show anywhere, none is no surprise
            Jn[k] = dict(seen=s, exp=e, blind=e < 5 or unseen, against=not unseen and e >= 10 and s < ctl * e and tail(s, e) < 1e-3, for_=e >= 5 and s >= 0.5 * e, link=lk)
        return Jn[k]
    genes = lambda c, s: rdna.get((COPY.sub("", c), s)); both = lambda x, y: {genes(*x), genes(y[0], FL[y[1]])} == {True, False}
    for g in gs:
        v = flat(g)
        for x, y in zip(v, v[1:]):
            j = junc(g, x, y)
            if j["against"] and j["link"]: res[g]["flags"].append(("link_against_hic", f"{x[0]}{x[1]}|{y[0]}{y[1]}: {j['seen']:.0f} Hi-C pairs across a linked junction that should show {j['exp']:.0f}"))
            elif j["against"]: res[g]["flags"].append(("few_pairs", f"{x[0]}{x[1]}|{y[0]}{y[1]}: {j['seen']:.0f} Hi-C pairs where neighbours should show {j['exp']:.0f}: the best place found, but these two may not be neighbours (sequence missing between them, or one misplaced)" + ("; both ends are ribosomal DNA and read one way, so the first is likely" if both(x, y) else "")))
    # ---- homologs, where Hi-C cannot tell
    prop = {}; hom = None
    if a.alleleBlocks:
        hom = Homologs(a, L, res, flat); dead = a.tie
        for g in gs:
            R = res[g]; n = len(R["order"])
            if n < 2: continue
            h0 = hom.tally(g, flat(g), R); best = None; u = I_([x for x, _ in R["order"]]); o = I_([t for _, t in R["order"]])
            for loss, m in sorted(R["ties"]):
                uu, oo = u.copy(), o.copy(); lib.oc_apply(P_(uu), P_(oo), *m); arr = list(zip(uu.tolist(), oo.tolist())); h = hom.tally(g, flat(g, arr), R)
                if h[0] > h0[0] and h[1] <= h0[1] and (best is None or (h[0] - h[1], -loss) > best[0]): best = ((h[0] - h[1], -loss), arr, h, loss)
            if best: prop[g] = (h0, best)
            v = flat(g)
            for x, y in zip(v, v[1:]):
                s = hom.support(g, x, y, R)
                if s[1]: j = junc(g, x, y); either = not j["link"] and min(R["ul"][q][0] for q, (u, _) in enumerate(R["order"]) if {x[0], y[0]} & {c for c, _ in R["runs"][u]}) < 2 * a.tie; R["flags"].append(("homolog_against", f"{x[0]}{x[1]}|{y[0]}{y[1]}: {s[1]} homolog(s) against, {s[0]} for; Hi-C {j['seen']:.0f} pairs of {j['exp']:.0f} expected ("
                                                          + ("sees the junction, but a run beside it fits nearly as well turned round: an order error comes before an SV" if j["for_"] and either else "sees the junction: an SV candidate, D12" if j["for_"] else "cannot see it" if j["blind"] else "weak") + ")" + ("" if not j["link"] else "; a linked junction")))
    write(a, gs, res, flat, junc, hom, prop, L, M, gr); nf = sum(l[0] != "#" for l in open(a.flagsOut)) if a.flagsOut and os.path.exists(a.flagsOut) else sum(len(res[g]['flags']) for g in gs)   # the rows of the flags file: it also lists uncertain turns, links left out and junctions under --tie
    log(f"# done in {time.time() - t0:.0f} s; {nf} flags, {len(prop)} homolog proposals")


def _run(g):
    """a worker that exits leaves its pool waiting for ever, so its message is handed over instead"""
    try: return g, _solve(g)
    except SystemExit as e: return g, str(e)


def tail(k, lam):
    """P(X <= k) for a Poisson count with mean lam"""
    k = int(k); t = s = math.exp(-lam) if lam < 700 else 0.0
    if lam >= 700: return 0.5 * math.erfc((lam - k) / math.sqrt(2 * lam))
    for i in range(1, k + 1): t *= lam / i; s += t
    return min(s, 1.0)


def made_up_junctions(M, w):
    """{(chain, place): 0}: a cut every 2 Mb in the longest chains, 400 at most"""
    cuts = []
    for c in np.argsort(-M.L, kind="stable").tolist():
        if M.L[c] < 2 * w + 1_000_000 or len(cuts) >= 400: break
        if M.first[c]: cuts += [(c, x) for x in range(w, int(M.L[c]) - w, 2_000_000)]
    return dict.fromkeys(cuts[:400], 0)


def count_across(cuts, by, x, u, v, w):
    """adds the pairs within w bp across each cut"""
    lo, hi = np.minimum(u, v), np.maximum(u, v); d = hi - lo <= 2 * w; o = np.argsort(x[d], kind="stable"); x, lo, hi = x[d][o], lo[d][o], hi[d][o]
    for c in np.unique(x).tolist():
        q = slice(*np.searchsorted(x, [c, c + 1])); l_, h_ = lo[q], hi[q]
        for t in by[c]: cuts[(c, t)] += int(((l_ <= t) & (l_ > t - w) & (h_ > t) & (h_ <= t + w)).sum())


def control(M, cuts, w):
    """seen over expected under which Hi-C speaks against a junction: half of the weakest 2% of made-up junctions inside chains, and 0.15 at least.
    On human IMR90 junctions over real gaps showed 0 to 0.11, and all but one of 669 between true neighbours over 0.25"""
    r = []
    for (c, t), n in cuts.items():
        x, cum = M.exposure(c); s = np.linspace(0, w, 11); m = (s[1:] + s[:-1]) / 2; p = np.diff(cum[-1] - np.interp(t - s, x, cum)); q = np.diff(np.interp(t + s, x, cum))
        e = float((p[:, None] * q[None] * M.decay.lam(m[:, None] + m[None])).sum())
        if e >= 10: r.append(n / e)
    v = float(np.quantile(r, 0.02)) if len(r) >= 50 else 0.2
    print(f"# made-up junctions inside chains: {len(r)}; seen over expected, median {np.median(r) if r else float('nan'):.2f}, weakest 2% {v:.2f}", file=sys.stderr); return max(0.15, min(v, 0.5) / 2)


class Homologs:
    """Where the ends of a chain lie on the other haplotypes' joined runs (alleles.blocks.tsv, and the copies of shared chains)"""
    REACH = 300_000; NEAR = 1_000_000
    def __init__(self, a, L, res, flat):
        self.L = L; self.at = collections.defaultdict(list); self.B = collections.defaultdict(list); self.len = {}; self.memo = {}; bad = set()
        if a.repeat: bad = {l.split("\t")[0] for l in open(a.repeat) if l[0] != "#" and float(l.split("\t")[2]) > a.maxRepeat}
        for g, R in res.items():
            for u, r in enumerate(R["runs"]):
                p = 0
                for c, o in r: self.at[COPY.sub("", c)].append((g, u, p, o, L[c])); p += L[c]
                self.len[(g, u)] = p
        for l in open(a.alleleBlocks):
            if l[0] == "#" or not l.strip(): continue
            x, s1, e1, y, s2, e2, _, st = l.rstrip("\n").split("\t")[:8]
            if x in bad or y in bad: continue
            s1, e1, s2, e2 = map(int, (s1, e1, s2, e2)); self.B[x].append((s1, e1, y, s2, e2, st)); self.B[y].append((s2, e2, x, s1, e1, st))
        self.bad = bad
    def lift(self, g, c, side):
        """chain c's end (side '+': its end, '-': its start) on each other group: {group: (run, position, direction there that leads out of the end)}"""
        k = (g, c, side)
        if k in self.memo: return self.memo[k]
        b = COPY.sub("", c); n = self.L[c]; best = {}; out = side == "+"
        def add(ov, name, pos, d, off):
            for h, u, p, o, m in self.at.get(name, ()):
                if h != g and (h not in best or ov > best[h][0]): q = d if o == "+" else -d; best[h] = (ov, u, p + (pos if o == "+" else m - pos) + q * off, q)
        if b not in self.bad: add(min(n, self.REACH), b, n if out else 0, 1 if out else -1, 0)
        lo, hi = (max(0, n - self.REACH), n) if out else (0, min(n, self.REACH))
        for s1, e1, y, s2, e2, st in self.B.get(b, ()):
            ov = min(e1, hi) - max(s1, lo)
            if ov <= 0: continue
            x = min(e1, hi) if out else max(s1, lo); f = (x - s1) / max(e1 - s1, 1); pos = s2 + f * (e2 - s2) if st == "+" else e2 - f * (e2 - s2)
            add(ov, y, pos, (1 if out else -1) * (1 if st == "+" else -1), (hi - x) if out else (x - lo))
        self.memo[k] = {h: v[1:] for h, v in best.items()}; return self.memo[k]
    def support(self, g, x, y, R):
        """homologs for and against oriented chain x being followed by y. Only a homolog's joined run counts, never its own Hi-C guesses"""
        a, b = self.lift(g, *x), self.lift(g, y[0], FL[y[1]]); n = m = 0
        for h in a:
            if h not in b: continue
            (r1, p1, d1), (r2, p2, d2) = a[h], b[h]
            if r1 == r2: ok = d2 == -d1 and (p2 - p1) * d1 >= -self.REACH and abs(p2 - p1) <= self.NEAR; n += ok; m += not ok
            else:                                                                             # two runs there: against only if one of them goes on well past the end
                left = lambda r, p, d: (self.len[(h, r)] - p) if d > 0 else p
                m += left(r1, p1, d1) > self.NEAR or left(r2, p2, d2) > self.NEAR
        return n, m
    def tally(self, g, v, R):
        ch = set(R["chosen"]); s = [self.support(g, x, y, R) for x, y in zip(v, v[1:]) if tuple(sorted((x, (y[0], FL[y[1]])))) not in ch]; return sum(n for n, _ in s), sum(m for _, m in s)


def competing(R, e, tie):
    less, loss, _ = R["left"].get(e, (False, math.inf, ()))
    return e in R["hand"] or loss < (0 if less else 2 * tie)


def decisions(g, R, flat, junc, hom, alternative, tie):
    """Audit physical ends, invariant to reversing an entire scaffold.
    A run turn only affects its outside edges. A proposed order only
    challenges edges it would remove. Search failures affect the whole group.
    """
    global_flags = {k for k, _ in R["flags"] if k not in {"link_against_hic", "few_pairs", "homolog_against", "pile_up", "rdna_proposal", "rdna_apart"}}
    rivals = {x for e in R["out"] if competing(R, e, tie) for x in e}
    def edge(x, y):
        return frozenset((x, (y[0], FL[y[1]])))
    alt = {edge(x, y) for x, y in zip(alternative, alternative[1:])}
    v = R.get("array"); array = {edge(x, y) for x, y in zip(v[4], v[4][1:])} if v and v[3] >= 2 * tie else set()
    prev = None
    for q, run in enumerate(R["order"]):
        for i, y in enumerate(flat(g, [run])):
            x, prev = prev, y
            if x is None:
                continue
            why = global_flags.copy()
            j = junc(g, x, y)
            pair = edge(x, y)
            if x[0] in R["piled"] or y[0] in R["piled"]:
                why.add("pile_up")
            if pair & rivals:
                why.add("link_left_out")
            if alt and pair not in alt:
                why.add("homolog_proposal")
            if hom and hom.support(g, x, y, R)[1]:
                why.add("homolog_against")
            if array and pair not in array:
                why.add("rdna_proposal")
            if j["against"]:
                why.add("link_against_hic" if j["link"] else "few_pairs")
            elif j["blind"]:
                why.add("blind")
            elif not j["link"] and not j["for_"]:
                why.add("unconfirmed")
            if i == 0:
                if R["jl"][q] < tie:
                    why.add("uncertain")
                if min(R["ul"][r][0] for r in (q-1, q)) < 2 * tie:
                    why.add("uncertain_turn")
            yield (g, x[0]+x[1], y[0]+FL[y[1]], "review" if why else "accepted",
                   ",".join(sorted(why)) or ".", "link" if j["link"] else "hic",
                   f"{R['jl'][q]:.2f}" if i == 0 else ".", f"{j['seen']:.0f}", f"{j['exp']:.1f}")
    for c in R["rest"]:
        yield (g, c, ".", "unplaced", "unplaced_in_group", ".", ".", ".", ".")


def write(a, gs, res, flat, junc, hom, prop, L, M, gr):
    parts = []
    def whole(p): parts.append(p); return open(p + ".part", "w")
    f1 = lambda v: "inf" if v > 9e5 else f"{v:.1f}"                                            # a telomere holds it: no figure
    sgn = lambda x: f"{x[0]}{x[1]}"
    with whole(a.out) as o:
        o.write("#group\trank\tchain\torientation\tlength\tlinks\torientation_llr\tposition_llr\tend_link\n")
        for g in gs:
            R = res[g]; k = 0; prev = None
            for q, (u, t) in enumerate(R["order"]):
                for c, ori in flat(g, [(u, t)]):
                    k += 1; e = "." if prev is None else "yes" if junc(g, prev, (c, ori))["link"] else "no"; prev = (c, ori)
                    o.write(f"{g}\t{k}\t{c}\t{ori}\t{L[c]}\t{R['cnt'][c]}\t{f1(R['ul'][q][0])}\t{f1(R['ul'][q][1])}\t{e}\n")
            for c in R["rest"]: o.write(f"{g}\t.\t{c}\t.\t{L[c]}\t{R['cnt'][c]}\t.\t.\tunplaced_in_group\n")
    if a.runsOut:
        with whole(a.runsOut) as o:
            o.write("#group\trun\tfirst\tlast\tchains\tbp\thic_orientation_llr\thic_position_llr\thic_blind\tmoved\n")
            for g in gs:
                for q, (u, t) in enumerate(res[g]["order"]):
                    v = flat(g, [(u, t)]); h = res[g]["hu"][q]; o.write(f"{g}\t{q + 1}\t{sgn(v[0])}\t{sgn(v[-1])}\t{len(v)}\t{sum(L[c] for c, _ in v)}\t{h[0]:.1f}\t{h[1]:.1f}\t{'yes' if min(h) < a.tie else 'no'}\tno\n")
    def jrow(g, which, x, y, by, conf):
        j = junc(g, x, y); s = hom.support(g, x, y, res[g]) if hom else (".", "."); sd = ("", "")
        return f"{g}\t{which}\t{sgn(x)}\t{y[0]}{FL[y[1]]}\t{by}\t{conf}\t.\t{j['seen']:.0f}\t.\t{j['exp']:.1f}\t{'yes' if j['blind'] else 'no'}\t{'yes' if j['for_'] else 'no'}\t{s[0]}\t{s[1]}\n"
    if a.junctionsOut:
        with whole(a.junctionsOut) as o:
            o.write("#group\torder\tleft_end\tright_end\tset_by\tconfidence\t.\tcross\t.\texpected\tblind\thic_confirmed\thomolog_agree\thomolog_contradict\n")
            for g in gs:
                R = res[g]; arr = R["order"]
                for q in range(1, len(arr)): o.write(jrow(g, "current", flat(g, [arr[q - 1]])[-1], flat(g, [arr[q]])[0], "hic", f1(R["jl"][q])))
                if g in prop:
                    new = prop[g][1][1]; old = {frozenset((flat(g, [x])[-1], (lambda z: (z[0], FL[z[1]]))(flat(g, [y])[0]))) for x, y in zip(arr, arr[1:])}
                    for x, y in zip(new, new[1:]):
                        e1, z = flat(g, [x])[-1], flat(g, [y])[0]; o.write(jrow(g, "proposed", e1, z, "hic" if frozenset((e1, (z[0], FL[z[1]]))) in old else "homolog", "."))
    if a.proposalsOut:
        with whole(a.proposalsOut) as o:
            o.write("#group\tapplied\tmoved_runs\thomolog_support_before\thomolog_support_after\tcreated_junctions\torder_before\torder_after\tchains_after\n")
            for g, (h0, (_, arr, h, loss)) in sorted(prop.items()):
                R = res[g]; num = {u: q + 1 for q, (u, _) in enumerate(R["order"])}; was = dict(R["order"]); fmt = lambda v: " ".join(f"run{num[u]}{'+' if was[u] == t else '-'}" for u, t in v)
                old = {(x, y) for x, y in zip(flat(g), flat(g)[1:])}; old |= {((y[0], FL[y[1]]), (x[0], FL[x[1]])) for x, y in old}; v = flat(g, arr); new = [(x, y) for x, y in zip(v, v[1:]) if (x, y) not in old]
                mv = [num[u] for q, (u, t) in enumerate(arr) if R["order"][q] != (u, t)]
                o.write(f"{g}\tno\t{','.join(map(str, sorted(mv)))}\t{h0[0]}\t{h[0]}\t" + ";".join(f"{sgn(x)}|{sgn(y)}:support={hom.support(g, x, y, R)[0]},cross={junc(g, x, y)['seen']:.0f}" for x, y in new)
                        + f";hic_loss={loss:.1f}\t{fmt(R['order'])}\t{fmt(arr)}\t{','.join(sgn(x) for x in v)}\n")
    if a.rdnaJoins:
        with whole(a.rdnaJoins) as o:
            o.write("#group\tend_a\tend_b\tbp_missing\tscore_gained\torder\n")
            for g in gs:
                if res[g]["array"]: x, y, miss, gain, v = res[g]["array"]; o.write(f"{g}\t{sgn(x)}\t{sgn(y)}\t{miss}\t{gain:.1f}\t{','.join(sgn(c) for c in v)}\n")
    if a.decisionsOut:
        with whole(a.decisionsOut) as o:
            print("#group", "left_end", "right_end", "status", "reasons", "source", "confidence", "seen", "expected", sep="\t", file=o)
            for g in gs:
                alt = flat(g, prop[g][1][1]) if g in prop else []
                for row in decisions(g, res[g], flat, junc, hom, alt, a.tie):
                    print(*row, sep="\t", file=o)
    if a.flagsOut:
        with whole(a.flagsOut) as o:
            o.write("#group\tflag\twhat\n")
            for g in gs:
                R = res[g]; arr = R["order"]
                for k, t in R["flags"]: o.write(f"{g}\t{k}\t{t}\n")
                for q in range(len(arr)):                                                      # a junction under --tie is flagged below, and says as much
                    if len(arr) > 1 and R["ul"][q][0] < 2 * a.tie and (q == 0 or R["jl"][q] >= a.tie) and (q + 1 == len(arr) or R["jl"][q + 1] >= a.tie):
                        v = flat(g, [arr[q]]); o.write(f"{g}\tuncertain_turn\t{sgn(v[0])}" + (f"..{sgn(v[-1])}" if len(v) > 1 else "") + f" ({sum(L[c] for c, _ in v) / 1e6:.2f} Mb): turned round in place it loses only {R['ul'][q][0]:.1f}\n")
                for e in R["out"]:                                                             # only the ones worth a look: a close call, a hand-made link, and one Hi-C wants
                    less, loss, now = R["left"].get(e, (False, math.inf, ())); hand = " (this one is hand-made)" if e in R["hand"] else ""
                    if not competing(R, e, a.tie): continue             # one that costs a link is never taken, so it is news only if Hi-C wants it
                    over = " and ".join(f"{sgn(x[0])} {sgn(x[1])}" for x in sorted(now)) or "another link"; tail_ = "not tried" if math.isinf(loss) else f"Hi-C prefers this one by {-loss:.1f}, but fewer links would be honoured" if less and loss < 0 else f"this one loses only {loss:.1f}" if loss < 2 * a.tie else f"this one loses {loss:.0f}"
                    o.write(f"{g}\tlink_left_out\t{sgn(e[0])} {sgn(e[1])}{hand}: it competes with {over}, which the order uses; {tail_}\n")
                for q in range(1, len(arr)):
                    if R["jl"][q] < a.tie:
                        x, y = flat(g, [arr[q - 1]])[-1], flat(g, [arr[q]])[0]; j = junc(g, x, y); o.write(f"{g}\tuncertain\t{sgn(x)}|{sgn(y)}: the best other arrangement loses only {R['jl'][q]:.1f}; {j['seen']:.0f} pairs of {j['exp']:.0f} expected across it\n")
    for p in reversed(parts): os.replace(p + ".part", p)


if __name__ == "__main__": main()
