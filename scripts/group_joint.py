#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Group chains into chromosome sets and haplotypes with one score: the replacement for hic_group.py (settings.group_method: joint). Ploidy 1 and 2.

Every chain has a state: a set, and within it haplotype 0, haplotype 1, or both (a shared, collapsed chain: --shared). The score of a
grouping is the sum over all pairs of chains in one set of the log-odds of what is seen between them against their being on different
chromosomes:

  Hi-C       the pair count, negative binomial, against the count expected of chains on different chromosomes: each chain's total contact with
             chains now in other sets, and the pattern that is left between chromosomes (gene-rich ones lie together). How far above that
             chains of one haplotype, of two homologs, and of a shared chain lie is learned from the grouping and refitted, so a flat library
             gives weak log-odds and a sharp one strong ones. Nothing is switched at a flatness cut. No pair of chains counts for more than a
             fixed amount, so one misjoined or repetitive chain cannot decide alone.
  alleles    two chains that align as alleles are on different haplotypes of one set. Where that is worth --minMargin, Hi-C between them is ignored: much of it is
             mis-mapped. A shorter match does not silence it.
  graph      a graph or read link joins chains of one haplotype (or a shared chain and either). So do the two sides of a unitig cut
             (--cutLinks, cut_links.py: an arm and the 2x core cut out of its unitig at D04), which have no overlap and few reads across
             them, and count for more (--cutOdds): they were one unitig. A cut core is a shared chain, so its link says which set an
             arm is in, not which haplotype; an arm with no Hi-C of its own then has a set and no haplotype (leans_to), for the rescue or D06.

Shared chains take part from the start: where a chromosome is mostly collapsed they are what holds it together. Groups merge while a merge
raises the score, and no further, so the number of sets is a result. Then single chains move, sets are cut in two where that raises the
score, sets merge again, and haplotypes are phased from many starts. Only while there are more sets than --chroms, two sets also join when
all the Hi-C between them, taken together, is clearly above the background (--poolZ); a join on less than that is a warning. Nothing is
joined or cut to get up to --chroms. With fewer sets than that, the rates are fitted again from higher starting floors: where chains are whole
chromosomes, few pairs share one, and the first fit can mistake the strongest pairs of different chromosomes for contact within one.

A set with almost no alleles (under --hemiAllelic of its bp) is given one haplotype if Hi-C holds its halves together: without alleles nothing
contrasts the two, and Hi-C would split it by distance. That is X or Z in a heterogametic sample, a chromosome with no homolog, or a wrong set.
If Hi-C does not hold them, they stay two haplotypes: X with Y, which share only their ends. A D05 warning either way.

Each chain's margin is the score it loses in its best other set, and on the other haplotype. Under --minMargin it is unassigned, with the
set or haplotype it leans to in OUT.margins.tsv. So is a chain that is an allele of a longer
chain on its own haplotype (--ownAllele). turn_margin there is what a chain loses by changing haplotype together with a block of others: two arms
can each be phased well and not to each other, and no chain's own margin shows it. Those rows, and the warnings, are what the agent has to decide.

Chains under --coreLen, satellite chains (--repeat) and the ones with least Hi-C when there are over --maxCore are placed at the end against the
finished sets: they follow the grouping and cannot change it.

Usage: group_joint.py links.tsv alleles.pairs.tsv chains.fai OUT --chroms N --ploidy P [--shared shared.txt] [--endLinks end_links.tsv] [--cutLinks cut_links.tsv] [--repeat chain_repeat.tsv]
Output: OUT.tsv (chain, length, group), OUT.chroms.tsv, OUT.shared.tsv, OUT.margins.tsv; a log with one "# WARNING (D05)" or "(D06)" line per alarm.
'''
import argparse, collections, math, sys, time
import numpy as np


def balanced(T, rounds=2000):
    """b with b[i] x (sum(b) - b[i]) = T[i]: the count expected between chains i and j, if partners were random, is b[i] b[j]"""
    T = np.maximum(T, 1e-9); b = T / math.sqrt(T.sum())
    for _ in range(rounds):
        r = T / np.maximum(b * (b.sum() - b), 1e-12); b *= np.sqrt(r)
        if abs(np.log(r)).max() < 1e-6: break
    return b


class NB:
    """log-odds of counts n over means m x rate (a mixture of rates) against mean m, negative binomial with dispersion phi"""
    def __init__(self, phi): self.a = 1.0 / phi
    def logodds(self, n, m, rates):
        """1-d arrays, in pieces that fit the processor's cache: this is most of the work of a run"""
        a = np.float32(self.a); out = np.empty(len(n), np.float32); q = np.asarray(rates, np.float32)[:, None]; lq = np.log(q)
        for k in range(0, len(n), 16384):
            x = n[k:k + 16384].astype(np.float32)[None]; y = m[k:k + 16384].astype(np.float32)[None]; w = x * lq - (x + a) * np.log((a + y * q) / (a + y)); top = w.max(0); out[k:k + 16384] = top + np.log(np.exp(w - top).mean(0))
        return out


def empty_level(e, empty, far):
    """The background where most pairs of chains have so few Hi-C pairs that the middle one says nothing: the level at which as many pairs of
    chains would have none as do. e: expected counts at level 1; empty: which have none; far: the share of them on different chromosomes."""
    lo, hi = 1e-4, 10.0
    for _ in range(50):
        m = math.sqrt(lo * hi); lo, hi = (m, hi) if far * np.exp(-e * m).sum() > empty.sum() else (lo, m)
    return math.sqrt(lo * hi)


def robust(hc, hh, hs, stray=1e-3, missed=0.03):
    """No pair of chains may decide alone. Any pair on different chromosomes may show strong contact with probability `stray` (a misjoined chain, a
    repeat), and any two homologous chains with probability `missed` (mis-mapped reads between alleles the alignment did not find). So one
    pair is worth at most -log(stray) = 6.9 for a set, and -log(missed) = 3.5 for a haplotype."""
    hh = np.logaddexp(math.log(1 - missed) + hh, math.log(missed) + np.maximum(hc, hh)); cap = lambda v: v - np.logaddexp(math.log(1 - stray), math.log(stray) + v)
    return cap(hc), cap(hh), cap(hs)


def background(n, E, far, rng, rank=3):
    """(factor per chain, log-factor per pair): what chains on different chromosomes (far) show above a flat background. Chromosomes are not
    mixed at random in a nucleus: gene-rich, small ones lie together, and in human IMR90 show each other several times the mean contact.
    Read against a flat background, they are one chromosome. First each chain's total is balanced again on far pairs alone, as it was
    balanced on all; then the leading patterns of what is left are fitted on the far pairs, and stand for the near ones too. A pattern counts
    by what it has over noise, so that a library without one gets none."""
    N = len(n); f = np.ones(N); o = (n * far).sum(1); e0 = E * far
    for _ in range(30): f *= np.sqrt((o + 5) / (f * (e0 @ f) + 5))
    G = E * np.outer(f, f); Z = np.where(far, np.clip((n - G) / (G + 10), -1, 3), 0.0)
    def top(M, V):
        for _ in range(12): V = np.linalg.qr(M @ V)[0]
        w, U = np.linalg.eigh(V.T @ M @ V); return w, V @ U
    V = np.linalg.qr(rng.normal(size=(N, rank + 5)))[0] if N > 40 else None; fit = np.zeros((N, N))
    if V is None: return f, fit
    sg = np.triu(rng.choice([-1.0, 1.0], (N, N)), 1); noise = 1.2 * abs(top(Z * (sg + sg.T), V)[0]).max()
    for _ in range(8):
        w, U = top(np.where(far, Z, fit), V); V = U; k = np.argsort(-abs(w))[:rank]; w, U = w[k], U[:, k]; t = np.sign(w) * np.sqrt(np.maximum(w * w - noise * noise, 0)); fit = (U * t) @ U.T
    return f, np.log(np.clip(1 + fit * (1 + 10 / np.maximum(G, 10)), 0.4, 5))


def blocks(W, z):
    """[(the score lost by turning these chains together, them)]. A phase switch holds a run of chains that agree with each other and not with the
    rest, and no one of them gains by turning alone. The blocks tried are the branches of the tree of strongest agreements, joined strongest first"""
    n = len(z); Q = W * z[:, None] * z[None]; np.fill_diagonal(Q, 0); far = np.full(n, -np.inf); frm = np.zeros(n, int); out = np.ones(n, bool); x = 0; T = []
    for _ in range(n - 1):
        out[x] = False; up = out & (Q[x] > far); far[up] = Q[x][up]; frm[up] = x; x = int(np.where(out, far, -np.inf).argmax()); T.append((far[x], int(frm[x]), x))
    cut = Q.sum(1); R = Q.copy(); mem = {k: [k] for k in range(n)}; of = list(range(n)); res = []
    for _, a, b in sorted(T, key=lambda t: -t[0])[:-1]:
        a, b = of[a], of[b]
        if len(mem[a]) < len(mem[b]): a, b = b, a
        cut[a] += cut[b] - 2 * R[a, b]; R[a] += R[b]; R[:, a] += R[:, b]; mem[a] += mem.pop(b)
        for y in mem[a]: of[y] = a
        res.append((float(cut[a]), list(mem[a])))
    return res


def phase(W, z0, rng, starts):
    """signs z (+1/-1) that make z W z large: single flips from z0, from the leading eigenvector and from random starts, then flips of whole blocks"""
    def climb(z):
        g = W @ z
        while True:
            d = -z * g; i = int(d.argmax())
            if d[i] <= 1e-6: return z, float(z @ g)
            z[i] *= -1; g += 2 * z[i] * W[:, i]
    S = [z0.astype(float), np.where(np.linalg.eigh(W)[1][:, -1] >= 0, 1.0, -1.0)] + [rng.choice([-1.0, 1.0], len(z0)) for _ in range(starts)]
    r = [climb(z.copy()) for z in S]; o = sorted(range(len(r)), key=lambda k: (-round(r[k][1], 3), k)); done = []
    for k in o[:6]:
        z, v = r[k]
        while len(z) > 3:
            v, b = min(blocks(W, z), key=lambda t: t[0])
            if v >= -1e-6: break
            z = z.copy(); z[b] *= -1; z, v = climb(z)
        done.append((round(v, 3), -len(done), z))
    return max(done, key=lambda t: t[:2])[2]


class Grouping:
    """chains 0..N-1; c: set, h: haplotype. S, D: the score of a pair in one set on the same and on different haplotypes (equal when one is shared)"""
    def __init__(self, S, D, shared, ln, ploidy, rng):
        self.S, self.D, self.shared, self.ln, self.rng = S, D, shared, ln, rng; self.N = len(ln); self.two = ploidy > 1
    def agglomerate(self):
        N = self.N; S, D = self.S.copy(), self.D.copy(); np.fill_diagonal(S, -np.inf); np.fill_diagonal(D, -np.inf)
        if not self.two: D[:] = -np.inf
        mem = {i: [(i, 0)] for i in range(N)}; M = np.maximum(S, D); bj = M.argmax(1); bv = M[np.arange(N), bj]
        while True:                                                                            # bv: each cluster's best merge, refreshed only where it may have changed
            i = int(bv.argmax()); j = int(bj[i])
            if bv[i] <= 0: break
            f = D[i, j] > S[i, j]; mem[i] += [(x, y ^ int(f)) for x, y in mem.pop(j)]
            s, d = (D[j], S[j]) if f else (S[j], D[j]); S[i] += s; D[i] += d
            if not self.two: D[i] = -np.inf
            S[i, i] = D[i, i] = -np.inf; S[:, i] = S[i]; D[:, i] = D[i]; S[j] = D[j] = -np.inf; S[:, j] = D[:, j] = -np.inf; M[i] = np.maximum(S[i], D[i]); M[:, i] = M[i]; M[j] = -np.inf; M[:, j] = -np.inf
            bv[j] = -np.inf; redo = np.where((bj == i) | (bj == j))[0]
            up = M[i] > bv; up[j] = False; bj[up] = i; bv[up] = M[i][up]
            for x in set(redo.tolist()) | {i}:
                if x != j and x in mem: bj[x] = int(M[x].argmax()); bv[x] = M[x, bj[x]]
        self.c = np.zeros(N, int); self.h = np.zeros(N, int)
        for k, v in enumerate(mem.values()):
            for x, y in v: self.c[x] = k; self.h[x] = y
        self.tidy()
    def tidy(self):
        sz = np.bincount(self.c, weights=self.ln); u = np.unique(self.c); o = sorted(u.tolist(), key=lambda k: (-sz[k], k)); m = np.zeros(len(sz), int); m[o] = np.arange(len(o)); self.c = m[self.c]
    def table(self, rows=None):
        """(chain, set, haplotype) -> score of that state with all others as they are; one empty set at the end"""
        S, D = (self.S, self.D) if rows is None else (self.S[rows], self.D[rows]); K = int(self.c.max()) + 2; H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1
        s, d = S @ H, D @ H; Z = np.empty((len(S), K, 2)); Z[:, :, 0] = s[:, 0::2] + d[:, 1::2]; Z[:, :, 1] = s[:, 1::2] + d[:, 0::2]
        if not self.two: Z[:, :, 1] = -np.inf
        return Z
    def total(self):
        e = self.c[:, None] == self.c[None]; return float(np.where(self.h[:, None] == self.h[None], self.S, self.D)[e].sum() / 2)
    def moves(self, rounds=100):
        """single chains to their best state, the largest gain first, until none gains"""
        for _ in range(rounds):
            Z = self.table(); x = np.arange(self.N); cur = Z[x, self.c, self.h]; F = Z.reshape(self.N, -1); best = F.argmax(1); gain = F[x, best] - cur; o = [i for i in np.argsort(-gain, kind="stable").tolist() if gain[i] > 1e-6]
            if not o: break
            n = 0
            for i in o:                                                                        # each is checked again, as the ones before it may have changed it
                z = self.table([i])[0]; k, y = np.unravel_index(int(z.argmax()), z.shape)
                if z[k, y] > z[self.c[i], self.h[i]] + 1e-6: self.c[i], self.h[i] = k, y; n += 1
            self.tidy()
            if not n: break
    def rephase(self, starts=40):
        if not self.two: return
        for k in range(int(self.c.max()) + 1):
            m = np.where((self.c == k) & ~self.shared)[0]
            if len(m) > 2: W = (self.S - self.D)[np.ix_(m, m)].astype(float); self.h[m] = (phase(W, np.where(self.h[m] == 0, 1, -1), self.rng, starts if len(m) < 400 else 8) < 0).astype(int)
    def split(self):
        """cuts a set in two where its parts hold each other back"""
        n = 0
        for k in range(int(self.c.max()) + 1):
            m = np.where(self.c == k)[0]
            if len(m) < 4: continue
            h = self.h[m]; Q = np.where(h[:, None] == h[None], self.S[np.ix_(m, m)], self.D[np.ix_(m, m)]).astype(float); z = phase(Q, np.ones(len(m)), self.rng, 6); cross = Q[np.ix_(z > 0, z < 0)].sum()
            if (z > 0).any() and (z < 0).any() and cross < -1e-6: self.c[m[z < 0]] = int(self.c.max()) + 1; n += 1
        self.tidy(); return n
    def join(self):
        """merges whole sets, either way round, while that raises the score"""
        n = 0
        while True:
            K = int(self.c.max()) + 1; H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1; s, d = H.T @ self.S @ H, H.T @ self.D @ H
            same = s[0::2, 0::2] + s[1::2, 1::2] + d[0::2, 1::2] + d[1::2, 0::2]; turn = s[0::2, 1::2] + s[1::2, 0::2] + d[0::2, 0::2] + d[1::2, 1::2]
            for q in (same, turn): np.fill_diagonal(q, -np.inf)
            b = np.maximum(same, turn) if self.two else same; i, j = np.unravel_index(int(b.argmax()), b.shape)
            if K < 2 or b[i, j] <= 1e-6: return n
            m = self.c == j
            if self.two and turn[i, j] > same[i, j]: self.h[m] ^= 1
            self.c[m] = i; self.tidy(); n += 1
    def join_pooled(self, n, E, phi, zmin, most=None):
        """joins sets by all their Hi-C together. Pair by pair, distant chains of one chromosome look much like chains of two, and the sum of
        weak log-odds can fall either side of 0; but the pooled ratio of seen to expected is precise. n, E: counts and background with allele
        pairs left out. A pair of sets joins when each is the other's best and the ratio is over 1 by zmin standard errors, the error being the
        spread of chain pairs or of the sets' own ratios, whichever is larger. Of those
        that pass, the best is the one with the highest ratio less two errors: two whole chromosomes have four times the contacts of two arms, so by
        significance a slight excess between them would come before a clear one between the arms. With most, sets stop joining once no more than
        that many hold 0.2 of a typical one. Returns [(Mb, Mb, ratio, z, a chain of them)]"""
        out = []
        while True:
            K = int(self.c.max()) + 1; size = np.bincount(self.c, self.ln)
            if K < 3 or (most and (size >= 0.2 * np.median(np.sort(size)[::-1][:most])).sum() <= most): return out
            H = np.zeros((self.N, K)); H[np.arange(self.N), self.c] = 1; o, e, v = H.T @ n @ H, H.T @ E @ H, H.T @ (E * E) @ H; e = np.maximum(e, 1e-9); r = o / e; z = (r - 1) / np.sqrt(1 / e + phi * v / e ** 2)
            iu = np.triu_indices(K, 1); u = z[iu][e[iu] >= 50]
            if len(u) >= 10: z = z / max(1.0, (np.quantile(u, 0.5) - np.quantile(u, 0.1)) / 1.28)
            np.fill_diagonal(z, -np.inf); z[e < 20] = -np.inf; low = np.where(z >= zmin, 1 + (r - 1) * (1 - 2 / np.maximum(z, 1e-9)), -np.inf); b = low.argmax(1); K2 = np.zeros((self.N, 2 * K)); K2[np.arange(self.N), 2 * self.c + self.h] = 1; d = K2.T @ (self.S - self.D) @ K2
            for i in np.argsort(-low.max(1), kind="stable").tolist():
                j = int(b[i])
                if z[i, j] < zmin: return out
                if b[j] != i: continue
                dd = d[2 * i, 2 * j] + d[2 * i + 1, 2 * j + 1] - d[2 * i, 2 * j + 1] - d[2 * i + 1, 2 * j]
                m = self.c == j; out.append((self.ln[self.c == i].sum() / 1e6, self.ln[m].sum() / 1e6, r[i, j], z[i, j], int(np.where(m)[0][0])))
                if self.two and dd < 0: self.h[m] ^= 1
                self.c[m] = i; self.tidy(); break
            else: return out
    def settle(self):
        for _ in range(8):
            self.moves(); self.rephase(); self.moves()
            if not self.split() + self.join() and not self.join_rephased(): break
    def join_rephased(self, near=3):
        """joins two sets where that raises the score only once the chains of both are phased anew: one chain on the wrong haplotype of its set can
        hold off the alleles of the other. Each set is tried with the few it comes nearest to joining"""
        if not self.two: return 0
        K = int(self.c.max()) + 1
        if K < 2: return 0
        H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1; s, d = H.T @ self.S @ H, H.T @ self.D @ H; J = H[:, 0::2] + H[:, 1::2]; most = J.T @ np.maximum(self.S, self.D) @ J
        b = np.maximum(s[0::2, 0::2] + s[1::2, 1::2] + d[0::2, 1::2] + d[1::2, 0::2], s[0::2, 1::2] + s[1::2, 0::2] + d[0::2, 0::2] + d[1::2, 1::2]); np.fill_diagonal(b, -np.inf); b[most <= 0] = -np.inf
        for i, j in sorted({(min(i, j), max(i, j)) for i in range(K) for j in np.argsort(-b[i], kind="stable")[:near].tolist() if b[i, j] > -np.inf}, key=lambda t: (-b[t], t)):
            m = np.where((self.c == i) | (self.c == j))[0]; f = m[~self.shared[m]]
            if len(f) < 3 or len(m) > 1500: continue
            part = lambda h, e: float(np.where(h[:, None] == h[None], self.S[np.ix_(m, m)], self.D[np.ix_(m, m)])[e].sum() / 2); was = part(self.h[m], self.c[m][:, None] == self.c[m][None]); h = self.h.copy()
            h[f] = (phase((self.S - self.D)[np.ix_(f, f)].astype(float), np.where(h[f] == 0, 1, -1), self.rng, 12) < 0).astype(int)
            if part(h[m], np.ones((len(m), len(m)), bool)) > was + 1e-6: self.h = h; self.c[m] = i; self.tidy(); return 1
        return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "links alleles fai out".split(): p.add_argument(x)
    p.add_argument("--chroms", type=int, required=True); p.add_argument("--ploidy", type=int, required=True); p.add_argument("--shared"); p.add_argument("--endLinks"); p.add_argument("--repeat"); p.add_argument("--connectors", help="connector_chains.tsv: chains restored as bridge paths, which are never put in a group: one can serve both haplotypes")
    p.add_argument("--maxRepeat", type=float, default=0.5); p.add_argument("--maxUnique", type=float, default=5e6, help="a chain over --maxRepeat is still no satellite if it has this much that is not repeated, as a whole human Y has"); p.add_argument("--minOverlap", type=int, default=5000, help="graph links with a shorter overlap and under 3 reads are ignored, as in make_order_links.py")
    p.add_argument("--minAllele", type=int, default=20000, help="bp under which an alignment between two chains says nothing")
    p.add_argument("--alleleOdds", type=float, default=12.0, help="log-odds that two chains aligned over 40%% or more of the shorter are alleles; in proportion below that, and half as much again for each doubling of the aligned length over 1 Mb")
    p.add_argument("--linkOdds", type=float, default=3.5, help="log-odds that a graph or read link joins chains of one haplotype (3.5: 3%% of links are false)")
    p.add_argument("--cutLinks", help="cut_links.tsv (cut_links.py): chain ends that meet at a unitig cut are linked, whatever their overlap and reads")
    p.add_argument("--cutOdds", type=float, default=7.0, help="log-odds for a link across a unitig cut (7: 1 in 1,000 is false; the two sides were one unitig)")
    p.add_argument("--poolZ", type=float, default=5.0, help="standard errors over background at which two sets join by their pooled Hi-C"); p.add_argument("--minMargin", type=float, default=3.0); p.add_argument("--coreLen", type=int, default=100000); p.add_argument("--maxCore", type=int, default=3000); p.add_argument("--hemiAllelic", type=float, default=0.1); p.add_argument("--ownAllele", type=float, default=0.4, help="share of a chain aligned as an allele to longer chains of its own haplotype at which it is left out")
    a = p.parse_args(); t0 = time.time()
    if a.ploidy not in (1, 2): p.error("ploidy 1 and 2 only; use hic_group.py (settings.group_method: cluster)")
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) if l.strip()}; names = sorted(L, key=lambda c: (-L[c], c)); ix = {c: i for i, c in enumerate(names)}; N = len(names); ln = np.array([L[c] for c in names], dtype=float)
    li, lj, lv = [], [], []
    for l in open(a.links):
        x, y, k = l.rstrip("\n").split("\t")
        if y != "." and x in ix and y in ix and x != y: li.append(ix[x]); lj.append(ix[y]); lv.append(int(k))
    li, lj, lv = np.array(li, int), np.array(lj, int), np.array(lv, float)
    if not len(lv): sys.exit("group_joint: no Hi-C pairs between chains")
    T = np.bincount(li, lv, N) + np.bincount(lj, lv, N); sat = np.zeros(N, bool); shared = np.zeros(N, bool)
    if a.repeat:
        for l in open(a.repeat):
            s = l.split("\t")
            if l[0] != "#" and s[0] in ix and float(s[2]) > a.maxRepeat and ln[ix[s[0]]] * (1 - float(s[2])) < a.maxUnique: sat[ix[s[0]]] = True
    if a.shared:
        for l in open(a.shared):
            if l.strip() and l[0] != "#" and l.split()[0] in ix: shared[ix[l.split()[0]]] = True
    if a.ploidy == 1: shared[:] = False
    conn = np.zeros(N, bool)
    if a.connectors:
        for l in open(a.connectors):
            if l.strip() and l[0] != "#" and l.split()[0] in ix: conn[ix[l.split()[0]]] = True
    links = set()
    if a.endLinks:
        for l in open(a.endLinks):
            s = l.rstrip("\n").split("\t")
            if l[0] == "#" or len(s) < 5 or s[0][:-1] not in ix or s[1][:-1] not in ix: continue
            e = tuple(sorted((ix[s[0][:-1]], ix[s[1][:-1]])))
            if e[0] != e[1] and not conn[list(e)].any() and (int(s[4]) >= a.minOverlap or int(s[2]) >= 3): links.add(e)
    cuts = set()
    if a.cutLinks:
        for l in open(a.cutLinks):
            s = l.rstrip("\n").split("\t")
            if l[0] == "#" or len(s) < 2 or s[0][:-1] not in ix or s[1][:-1] not in ix: continue
            e = tuple(sorted((ix[s[0][:-1]], ix[s[1][:-1]])))
            if e[0] != e[1] and not conn[list(e)].any(): cuts.add(e)
    links |= cuts; odds = lambda e: a.cutOdds if e in cuts else a.linkOdds; iscut = {i for e in cuts for i in e}
    al = []
    for l in open(a.alleles):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t")
        if s[0] in ix and s[1] in ix and not (sat | conn)[[ix[s[0]], ix[s[1]]]].any():
            i, j = ix[s[0]], ix[s[1]]; bp = min(int(s[2]), int(s[3])); de = float(s[4]) if len(s) > 4 and s[4] != "nan" else 0.0
            if bp >= a.minAllele: al.append((i, j, bp, bp / min(ln[i], ln[j]), de))
    # alleles far more divergent than this genome's own are paralogs or homeologs: their weight falls with the excess
    good = [(x[4], x[2]) for x in al if x[3] >= 0.4 and x[2] >= 100000]; md = float("nan")
    if good:
        v = sorted(good); w = np.cumsum([b for _, b in v]); md = v[int(np.searchsorted(w, w[-1] / 2))][0]
    lo = max(3 * md, 0.02) if good else math.inf
    # ---- the core, and the Hi-C background
    ok = np.where((ln >= a.coreLen) & ~sat & ~conn & (T >= 20))[0]; core = np.sort(ok[np.argsort(-T[ok], kind="stable")][:a.maxCore]); C = len(core); rest = np.setdiff1d(np.flatnonzero(~conn), core)
    if C < 2: sys.exit("group_joint: fewer than two chains with enough Hi-C")
    pos = np.full(N, -1); pos[core] = np.arange(C); b = balanced(T); n = np.zeros((C, C)); k = (pos[li] >= 0) & (pos[lj] >= 0); n[pos[li[k]], pos[lj[k]]] = lv[k]; n += n.T
    E = np.outer(b[core], b[core]); iu = np.triu_indices(C, 1); e, r = E[iu], n[iu] / np.maximum(E[iu], 1e-12); least = min(20.0, np.quantile(e, 0.9)); k = e >= least; e, r = e[k], r[k]
    q = max(0.05, 0.5 * (1 - 1.0 / a.chroms)); th = float(np.quantile(r, q)); sparse = th * float(np.median(e)) < 3
    if sparse: th = empty_level(e, r == 0, 1 - 1.0 / a.chroms)
    k = r <= th; phi = 0.01 if sparse else float(np.clip(np.mean((r[k] / th - 1) ** 2 - 1 / (e[k] * th)), 1e-3, 1.0)); b *= math.sqrt(th); E *= th; nb = NB(phi); top = r / th
    print(f"# {N} chains, {ln.sum() / 1e6:.1f} Mb; {C} in the core, {ln[core].sum() / 1e6:.1f} Mb ({int(shared[core].sum())} shared, {ln[core][shared[core]].sum() / 1e6:.1f} Mb); {len(al)} allele pairs (median divergence {md:.4f}), {len(links)} links" + (f" ({len(cuts)} across unitig cuts)" if cuts else "") + (f"; {int(conn.sum())} connectors left for the bridges" if conn.any() else ""))
    print(f"# Hi-C background: {th:.3f} of balanced expectation{' (from the pairs of chains with no Hi-C: few have enough to show it)' if sparse else ''}, spread beyond counting {math.sqrt(phi):.3f} (as a fraction); the top 5% of chain pairs at {np.quantile(top, 0.95):.2f} x background")
    sh = shared[core]; mix = sh[:, None] | sh[None]; A = np.zeros((C, C)); AB = np.zeros((C, C)); G = np.zeros((C, C))
    def allele(f, de, bp): return a.alleleOdds * min(1.0, f / 0.4) * (1.0 if de <= lo else lo / de) * (1 + 0.5 * math.log2(max(1.0, bp / 1e6)))   # a long one is hardly ever a stray copy
    for i, j, bp, f, de in al:
        if pos[i] >= 0 and pos[j] >= 0: AB[pos[i], pos[j]] = AB[pos[j], pos[i]] = max(AB[pos[i], pos[j]], bp); A[pos[i], pos[j]] = A[pos[j], pos[i]] = max(A[pos[i], pos[j]], allele(f, de, bp))
    for i, j in links:
        if pos[i] >= 0 and pos[j] >= 0: G[pos[i], pos[j]] = G[pos[j], pos[i]] = odds((i, j))
    hide = A >= a.minMargin;                                                          # Hi-C between alleles is ignored, but a short shared stretch must not silence it
    np.fill_diagonal(E, 0); t98 = float(np.quantile(top, 0.98)); E0 = E.copy(); up = np.triu(~hide, 1); half = np.flatnonzero(up)
    def full(v): Q = np.zeros(C * C, np.float32); Q[half] = v; Q = Q.reshape(C, C); return Q + Q.T
    first = (E, nb, phi)
    def substantial(g): z = np.bincount(g.c, ln[core]); return int((z >= 0.2 * np.median(np.sort(z)[::-1][:a.chroms])).sum())
    def without(g, E, rng, most=12):
        """(E, [(ratio, set, set)]): the background of the likeliest pairs of sets, each fitted again with that pair left out. The background is learned
        from chains in different sets, so where a chromosome is in two sets its own contact is learned as background, and the two look like strangers"""
        K = int(g.c.max()) + 1; size = np.bincount(g.c, ln[core]); big = np.where(size >= 0.1 * np.median(np.sort(size)[::-1][:a.chroms]))[0]; H = np.zeros((C, K)); H[np.arange(C), g.c] = 1
        o, e0 = (H.T @ np.where(hide, 0, v) @ H for v in (n, E0)); apart = (g.c[:, None] != g.c[None]) & ~hide; np.fill_diagonal(apart, False); E = E.copy(); out = []
        for _, i, j in sorted(((-o[i, j] / e0[i, j], i, j) for x, i in enumerate(big.tolist()) for j in big[:x].tolist() if e0[i, j] >= 20))[:most]:
            m = (g.c == i)[:, None] & (g.c == j)[None]; m |= m.T; f, pat = background(n, E0, apart & ~m, rng); v = E0[m] * np.outer(f, f)[m] * np.exp(pat[m]); w = ~hide[m]; E[m] = v; out.append((float((n[m] * w).sum() / max((v * w).sum(), 1e-9)), i, j))
        return E, sorted(out, reverse=True)
    def fit(low):
        """the grouping and its parameters, refitted in turn. low: contact within a chromosome is never taken to be under this, x background"""
        E, nb, phi = first; fc = np.ones(C); spread = 0.0; rng = np.random.default_rng(1); fl = max(low, 1.0); lows = (fl, fl, (fl + 1) / 2); grid = lambda t, f: np.geomspace(max(1.05, f), max(t, 1.3 * f), 8); rates = [grid(t, f) for t, f in zip((t98, max(1.1, t98 ** 0.5), t98 ** 0.8), lows)]
        for rnd in range(8):
            x, y = n[up], np.maximum(E[up], 1e-9); hc, hh, hs = (full(v) for v in robust(*(nb.logodds(x, y, q) for q in rates)))
            if low: hh = np.logaddexp(hh, 0) - math.log(2)                                     # homologs may touch, but well phased ones hardly do: its absence counts for nothing
            S = np.where(mix, hs + G - A, hc - A + G).astype(np.float32); D = np.where(mix, hs + G - A, hh + A - G).astype(np.float32); np.fill_diagonal(S, 0); np.fill_diagonal(D, 0)
            g = Grouping(S, D, sh, ln[core], a.ploidy, rng); g.agglomerate(); g.settle(); pooled = g.join_pooled(np.where(hide, 0, n), np.where(hide, 0, without(g, E, rng)[0] if rnd and substantial(g) > a.chroms else E), phi, a.poolZ, a.chroms); g.rephase()
            one = np.triu(g.c[:, None] == g.c[None], 1) & (E >= min(10.0, least)) & ~hide; y = g.h[:, None] == g.h[None]; old = rates; rates = []
            for o, m in zip(old, (one & y & ~mix, one & ~y & ~mix, one & mix)): rates.append(np.maximum(np.quantile(n[m] / E[m], np.linspace(0.05, 0.95, 10)), 1.0) if m.sum() >= 20 else o)
            # the background again, level and spread, from chains now in different sets: the first guess took the lower half of all pairs, and what
            # lies above it (noise has two sides) must not read as contact within a chromosome
            apart = (g.c[:, None] != g.c[None]) & ~hide; np.fill_diagonal(apart, False); shift = 1.0; far = np.triu(apart, 1) & (E >= min(10.0, least))
            if far.sum() >= 200:
                f, pat = background(n, E0, apart, rng); E1 = E0 * np.outer(f, f) * np.exp(pat); v = n[far] / E1[far]; v = np.minimum(v, np.quantile(v, 0.99)); w = E1[far]; phi = float(np.clip(np.mean((v - 1) ** 2 - 1 / w), 1e-3, 1.0))
                shift = float(np.exp(np.log(E1[one] / E[one]).mean())) if one.any() else 1.0; E = E1; fc = f; nb = NB(phi); spread = float(np.std(pat[far])); rates = [np.maximum(q / shift, f) for q, f in zip(rates, lows)]
            if abs(shift - 1) < 0.005 and max(abs(np.log(x).mean() - np.log(z).mean()) for x, z in zip(old, rates)) < 0.01: break
        return g, S, D, E, nb, phi, rates, fc, spread, pooled, rnd
    # Where chains are whole chromosomes or arms, few pairs of them lie on one chromosome, and the first guess of contact within one is diluted by
    # the strongest pairs of different ones. Merging those then confirms it. So with too few sets the fit is repeated with a floor under that
    # contact, well clear of the spread between chromosomes, and taken where two floors in turn agree on more sets
    best = fit(0.0); was = substantial(best[0])
    if was < a.chroms:
        steps = []; sets = []
        for k in (2, 3, 4, 5, 6, 8, 10):
            v = 1 + k * math.sqrt(first[2]); steps.append((v, fit(v))); sets.append(substantial(steps[-1][1][0]))
            if sets[-2:] == [a.chroms] * 2: break
        ok = [x for x in range(len(sets) - 1) if sets[x] == sets[x + 1] and was < sets[x] <= a.chroms]
        print(f"# {was} sets for {a.chroms} chromosomes, so fitted again with contact within a chromosome held over " + ", ".join(f"{v:.2f} ({m} sets)" for (v, _), m in zip(steps, sets)) + " x background")
        if ok: x = max(ok, key=lambda x: (sets[x], -x)); best = steps[x][1]; print(f"# the fit over {steps[x][0]:.2f} x background is used")
    g, S, D, E, nb, phi, rates, fc, spread, pooled, rnd = best
    print(f"# {rnd + 1} rounds; contact over background, background spread {math.sqrt(phi):.3f}, pattern between chromosomes {spread:.3f}; median within a haplotype {np.median(rates[0]):.2f}, between homologs {np.median(rates[1]):.2f}, of shared chains {np.median(rates[2]):.2f}; score {g.total():.0f}")
    forced = g.join_pooled(np.where(hide, 0, n), np.where(hide, 0, without(g, E, np.random.default_rng(1))[0] if substantial(g) > a.chroms else E), phi, 0.8 * a.poolZ, a.chroms)
    if forced: g.rephase()
    # two sets whose contact, on a background fitted without them, stands out from that of the other sets or comes near that within a haplotype are one
    # chromosome in two sets: the count can still be right, where two others were merged. (Small human chromosomes touch each other at 1.4-1.6 x)
    inside = float(np.median(rates[0])); near = [(math.log(max(q, 1.0)), q, i, j) for q, i, j in without(g, E, np.random.default_rng(1), 8)[1]]
    split = [(q, i, j) for v, q, i, j in near if q >= 1.35 and v > 0.4 * math.log(max(inside, 1.01)) or q >= 1.75 and v > 2 * max((w for w, _, x, y in near if not {x, y} & {i, j}), default=0.0)]
    if pooled: print(f"# joined by pooled Hi-C: " + "; ".join(f"{x:.1f} + {y:.1f} Mb at {q:.2f} x background (z {z:.1f})" for x, y, q, z, _ in pooled))
    # ---- one haplotype where nothing contrasts two
    warn = lambda d, t: print(f"# WARNING ({d}): {t}"); lc = ln[core]; big = []; hemi = {}; pair = {}; K = int(g.c.max()) + 1; nm = lambda m, k=6: ", ".join(names[core[x]] for x in m[np.argsort(-lc[m], kind="stable")][:k])
    dose = np.where(sh, 2.0, 1.0); size = np.bincount(g.c, lc * dose, K); ref = np.median(np.sort(size)[::-1][:a.chroms])
    for k in range(K):
        m = np.where(g.c == k)[0]
        if size[k] < 0.2 * ref: continue
        big.append(k); u = m[~sh[m]]
        if a.ploidy < 2 or not len(u): continue
        share = np.minimum(AB[np.ix_(u, m)].sum(1), lc[u]).sum() / lc[u].sum()               # by aligned bp: one small allele on X does not give it two haplotypes
        if lc[u].sum() < 0.5 * lc[m].sum() or share >= a.hemiAllelic: continue
        # the halves of one chromosome hold together by Hi-C; X and Y, which share only their ends, do not
        W = np.where(A[np.ix_(u, u)] > 0, 0, g.S[np.ix_(u, u)]).astype(float); z = phase(W, np.where(g.h[u] == 0, 1.0, -1.0), np.random.default_rng(1), 6); one = z > 0; part = min(lc[u][one].sum(), lc[u][~one].sum())
        if part >= 0.1 * ref and W[np.ix_(one, ~one)].sum() < 3 * a.minMargin: g.h[u] = np.where(one, 0, 1); pair[k] = share; k2 = np.ix_(u, u); g.D[k2] = np.where(A[k2] > 0, g.D[k2], 0); continue   # outside their alleles the two are unrelated, not homologs
        g.h[m] = 0; hemi[k] = share; k2 = np.ix_(m, m); g.S[k2] = np.where(A[k2] > 0, 0, g.S[k2]); g.D[k2] = np.where(A[k2] > 0, 0, g.D[k2])   # and its few alleles hold nobody apart
    Z = g.table(); x = np.arange(C); cur = Z[x, g.c, g.h]; alt = Z.max(2); alt[x, g.c] = -np.inf; cm = cur - alt.max(1); hm = cur - Z[x, g.c, 1 - g.h] if a.ploidy > 1 else np.full(C, np.inf); hm[sh] = np.inf; hm[np.isin(g.c, list(hemi))] = np.inf
    # what each chain would lose by turning over with a block of others: where the halves of a chromosome are phased apart, no chain shows it alone
    sw = np.full(C, np.inf); seam = {}
    for k in big if a.ploidy > 1 else ():
        m = np.where((g.c == k) & ~sh)[0]
        if k in hemi or len(m) < 3: continue
        W = (g.S - g.D)[np.ix_(m, m)].astype(float); z = np.where(g.h[m] == 0, 1.0, -1.0); tot = lc[m].sum()
        for v, part in blocks(W, z) + [(float(t), [i]) for i, t in enumerate((W * z[:, None] * z[None]).sum(1) - np.diag(W))]:
            q = np.zeros(len(m), bool); q[part] = True
            if 2 * lc[m][q].sum() > tot: q = ~q
            sw[m[q]] = np.minimum(sw[m[q]], v)
            if lc[m][q].sum() >= 1e6 and v < seam.get(k, (np.inf,))[0]: seam[k] = (v, m[q])
    # ---- the other chains, against the finished sets
    isbig = np.isin(g.c, big); setof = {}; row = {}
    for i in range(C): setof[int(core[i])] = (int(g.c[i]), int(g.h[i])) if isbig[i] else None; row[int(core[i])] = (int(g.c[i]), int(g.h[i]), float(cm[i]), float(hm[i]))
    by_links = 0
    if len(rest):
        by = np.full(N, -1); by[rest] = np.arange(len(rest)); ni = collections.defaultdict(list); ax = collections.defaultdict(dict); gx = collections.defaultdict(dict)
        for s, t, v in zip(li.tolist(), lj.tolist(), lv.tolist()):
            for u, w in ((s, t), (t, s)):
                if by[u] >= 0 and pos[w] >= 0: ni[u].append((pos[w], v))
        for i, j, bp, f, de in al:
            for u, w in ((i, j), (j, i)):
                if by[u] >= 0 and pos[w] >= 0: ax[u][pos[w]] = allele(f, de, bp)
        for i, j in links:
            for u, w in ((i, j), (j, i)):
                if by[u] >= 0 and pos[w] >= 0: gx[u][pos[w]] = odds((i, j))
        Hs = np.zeros((C, 2 * K)); Hs[x, 2 * g.c + g.h] = 1
        for u in rest.tolist():
            if not T[u] and not ax[u] and gx[u] and u not in iscut: by_links += 1; continue   # links alone: it may serve both haplotypes, as a connector does, so it is left for the bridges (a piece of a cut unitig is no connector)
            v = np.zeros(C)
            for w, t in ni[u]: v[w] = t
            m = np.maximum(b[u] * np.median(fc) * b[core] * fc, 1e-9); AA = np.zeros(C); GG = np.zeros(C)
            for w, t in ax[u].items(): AA[w] = 0 if int(g.c[w]) in hemi else t
            for w, t in gx[u].items(): GG[w] = t
            hc, hh, hs = (np.where(AA > 0, 0, t) for t in robust(*(nb.logodds(v, m, q) for q in rates))); mx = sh | shared[u]; s = np.where(mx, hs + GG - AA, hc - AA + GG) @ Hs; d = np.where(mx, hs + GG - AA, hh + AA - GG) @ Hs
            z = np.stack([s[0::2] + d[1::2], s[1::2] + d[0::2]], 1)
            if a.ploidy < 2: z[:, 1] = -np.inf
            for k in hemi: z[k, 1] = -np.inf
            z[[k for k in range(K) if k not in big]] = -np.inf
            if not len(big): break
            k, y = (int(t) for t in np.unravel_index(int(z.argmax()), z.shape)); o = np.delete(z.max(1), k); best = float(z[k, y]); margin = best - max(float(o.max()) if len(o) else -np.inf, 0.0)
            hmar = np.inf if shared[u] or k in hemi or a.ploidy < 2 else best - float(z[k, 1 - y]); setof[u] = (k, y); row[u] = (k, y, margin, hmar)
    # ---- write
    assigned = {u: s for u, s in setof.items() if s is not None and row[u][2] >= a.minMargin and row[u][3] >= a.minMargin}
    # a chain that aligns as an allele to longer chains of its own haplotype would put the same sequence there twice: it is left out, and named
    # (or, where the copies are identical and the other haplotype lacks the sequence, put there: reads of identical copies fall on either, so Hi-C
    # cannot tell them apart, and one copy for each haplotype is what a homozygous stretch looks like)
    own = collections.Counter(); twice = {}; diff = collections.Counter(); near = collections.defaultdict(list); swapped = {}
    for i, j, bp, f, de in al:
        if i in assigned and j in assigned and assigned[i] == assigned[j] and not shared[i] and not shared[j] and assigned[i][0] not in hemi and de <= lo: own[max(i, j)] += bp; diff[max(i, j)] += bp * de   # chains are numbered by length
        near[i].append((j, bp)); near[j].append((i, bp))
    for u, bp in sorted(own.items()):
        if bp < a.ownAllele * ln[u]: continue
        k, y = assigned[u]; there = sum(b for x, b in near[u] if x in assigned and assigned[x][0] == k and (shared[x] or assigned[x][1] != y))
        if diff[u] < 0.001 * bp and there < a.ownAllele * ln[u]: assigned[u] = (k, 1 - y); row[u] = (k, 1 - y, row[u][2], -row[u][3]); swapped[u] = bp
        else: twice[u] = bp; del assigned[u]
    gb = collections.Counter(); has = collections.defaultdict(set)
    for u, (k, y) in assigned.items():
        if not shared[u]: gb[(k, y)] += ln[u]; has[k].add(y)
    for k in {s[0] for u, s in assigned.items() if shared[u]}:                                  # shared chains are on both haplotypes, so both exist, if only as copies
        has[k] |= {0, 1}; gb[(k, 0)] += 0; gb[(k, 1)] += 0
    order = sorted(gb, key=lambda t: (-gb[t], t)); gid = {t: f"g{i + 1:02d}" for i, t in enumerate(order)}; ck = sorted({k for k, _ in gid}, key=lambda k: -size[k]); cid = {k: f"c{i}" for i, k in enumerate(ck)}
    with open(a.out + ".tsv", "w") as o:
        o.write("#chain\tlength\tgroup\n")
        for t in order:
            for u in sorted((u for u, s in assigned.items() if s == t and not shared[u]), key=lambda u: (-ln[u], names[u])): o.write(f"{names[u]}\t{int(ln[u])}\t{gid[t]}\n")
        for u in range(N):
            if not shared[u] and u not in assigned: o.write(f"{names[u]}\t{int(ln[u])}\tunassigned\n")
        for u in range(N):
            if shared[u]: o.write(f"{names[u]}\t{int(ln[u])}\tshared\n")
    with open(a.out + ".chroms.tsv", "w") as o:
        for t in order: o.write(f"{gid[t]}\t{cid[t[0]]}\n")
    if a.shared and a.ploidy > 1:
        with open(a.out + ".shared.tsv", "w") as o:
            o.write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n"); mem = collections.defaultdict(set)
            for u, s in assigned.items(): mem[s[0]].add(u)
            cnt = collections.defaultdict(collections.Counter)
            for s, t, v in zip(li.tolist(), lj.tolist(), lv.tolist()):
                for u, w in ((s, t), (t, s)):
                    if shared[u] and w in assigned: cnt[u][assigned[w][0]] += v
            for u in range(N):
                if not shared[u]: continue
                k = assigned[u][0] if u in assigned and assigned[u][0] in cid else None
                o.write(f"{names[u]}\t{int(ln[u])}\t{cid[k] if k is not None else 'unassigned'}\t{int(cnt[u][k]) if k is not None else 0}\t{','.join(gid[(k, y)] for y in sorted(has[k])) if k is not None else '.'}\t{row[u][2] if u in row else 0:.1f}\n")
    with open(a.out + ".margins.tsv", "w") as o:
        o.write("#chain\tlength\tgroup\tleans_to\tset_margin\thaplotype_margin\tplaced\tturn_margin\n"); f1 = lambda v: "." if not math.isfinite(v) else f"{v:.1f}"
        for u in range(N):
            if u not in row: o.write(f"{names[u]}\t{int(ln[u])}\tunassigned\t.\t.\t.\t{'connector' if conn[u] else 'no Hi-C'}\t.\n"); continue
            k, y, s, t = row[u]; lean = cid.get(k, "small_set") + ("" if shared[u] else f":{gid.get((k, y), '.')}"); o.write(f"{names[u]}\t{int(ln[u])}\t{('shared' if shared[u] else gid[(k, y)]) if u in assigned else 'unassigned'}\t{lean}\t{f1(s)}\t{f1(t)}\t{'own_allele' if u in twice else 'identical' if u in swapped else 'core' if pos[u] >= 0 else 'after'}\t{f1(sw[pos[u]]) if pos[u] >= 0 else '.'}\n")
    # ---- what the agent has to look at
    for q, i, j in split: warn("D05", f"{cid.get(i, 'a small set')} and {cid.get(j, 'a small set')} look like one chromosome in two sets: their Hi-C is {q:.2f} x a background fitted without them (within a haplotype {inside:.2f}); where the number of sets is right, two other chromosomes are in one set")
    for x_, y_, q, z, w in forced: warn("D05", f"two sets of {x_:.1f} and {y_:.1f} Mb were joined ({cid.get(int(g.c[w]), 'a small set')}) because there were more sets than chromosomes: their Hi-C is {q:.2f} x background, only {z:.1f} standard errors above it")
    for t in order: print(f"# {gid[t]} {cid[t[0]]}: {gb[t] / 1e6:.1f} Mb, {sum(1 for u, s in assigned.items() if s == t and not shared[u])} chains")
    for k in ck:
        sb = sum(ln[u] for u, s in assigned.items() if s[0] == k and shared[u]); print(f"# set {cid[k]}: {' + '.join(f'{gb[(k, y)] / 1e6:.1f}' for y in sorted(has[k]))} Mb, shared {sb / 1e6:.1f} Mb")
        if k in hemi: warn("D05", f"{cid[k]} has alleles for only {hemi[k]:.0%} of its own sequence, so it is one haplotype with no homolog: right for X, Y, Z or W; otherwise its homolog is missing or in another set")
        elif k in pair: warn("D05", f"{cid[k]} has two haplotypes with alleles for only {pair[k]:.0%} of their sequence, and Hi-C does not hold them together as one: right for X with Y, or Z with W; otherwise two chromosomes joined by a paralog")
        elif a.ploidy > 1 and not gb[(k, 0)] + gb[(k, 1)]: warn("D05", f"{cid[k]} is shared chains only, {sb / 1e6:.1f} Mb: both haplotypes are collapsed. Its two groups hold nothing but copies of them (D14)")
        elif a.ploidy > 1 and len(has[k]) < 2: warn("D05", f"{cid[k]} has one haplotype's chains only, {gb[(k, min(has[k]))] / 1e6:.1f} Mb, though they have alleles")
        elif a.ploidy > 1:
            w = [max(gb[(k, 0)], 1) + sb, max(gb[(k, 1)], 1) + sb]
            if max(w) > 1.5 * min(w): warn("D05", f"{cid[k]}'s haplotypes differ in size, {w[0] / 1e6:.1f} and {w[1] / 1e6:.1f} Mb with shared chains: a chain on the wrong one, or a large haplotype-specific region")
    if len(ck) != a.chroms: warn("D05", f"{len(ck)} chromosome sets for {a.chroms} chromosomes: " + ("a set holds two chromosomes, or a chromosome has too little Hi-C to form one" if len(ck) < a.chroms else "a chromosome is in two sets, or a set is contamination"))
    sm = [k for k in range(K) if k not in big and size[k] >= 1e6]
    if sm: warn("D05", f"{len(sm)} small sets joined nothing, {sum(lc[g.c == k].sum() for k in sm) / 1e6:.1f} Mb, left unassigned: " + "; ".join(f"{lc[g.c == k].sum() / 1e6:.1f} Mb ({nm(np.where(g.c == k)[0], 3)})" for k in sm[:6]))
    # the weakest seam of each set: the cut that loses least, with 1 Mb or more on each side. A wrong merge of two chromosomes shows here first
    for k in ck:
        m = np.where(g.c == k)[0]
        if len(m) < 4: continue
        h = g.h[m]; Q = np.where(h[:, None] == h[None], S[np.ix_(m, m)], D[np.ix_(m, m)]).astype(float); lap = np.diag(np.maximum(Q, 0).sum(1)) - np.maximum(Q, 0); f = np.linalg.eigh(lap)[1][:, 1]; o = np.argsort(f, kind="stable"); cs = np.cumsum(lc[m][o]); best = None
        P = Q[np.ix_(o, o)]
        for x_ in range(1, len(m)):
            if cs[x_ - 1] >= 1e6 and cs[-1] - cs[x_ - 1] >= 1e6: v = P[:x_, x_:].sum(); best = (v, x_) if best is None or v < best[0] else best
        if best:
            part = o[:best[1]] if cs[best[1] - 1] <= cs[-1] / 2 else o[best[1]:]; per = best[0]; mb = lc[m][part].sum() / 1e6; print(f"# weakest seam of {cid[k]}: {mb:.1f} Mb held by {per:.0f}")
            if per < (4 if len(ck) >= a.chroms else 10) * a.minMargin: warn("D05", f"{cid[k]}: a part of {mb:.1f} Mb is held to the rest by a score of only {per:.0f}: it may be another chromosome's ({nm(m[part])})")
    for k in ck:
        if k in seam:
            v, m = seam[k]; mb = lc[m].sum() / 1e6; print(f"# weakest phase of {cid[k]}: {mb:.1f} Mb would lose {v:.1f} by changing haplotype together")
            if v < a.minMargin: warn("D06", f"{cid[k]}: which haplotype {mb:.1f} Mb belongs to is not known: turning it over together would lose only {v:.1f} ({nm(m)})")
    if by_links: print(f"# {by_links} chains have graph links but no Hi-C and no allele: unassigned, for the bridges")
    if swapped: print(f"# {len(swapped)} chains, {sum(ln[u] for u in swapped) / 1e6:.1f} Mb, are identical to a longer chain of the haplotype Hi-C gave them, and the other haplotype lacks their sequence: put there ('identical' in {a.out}.margins.tsv)")
    if twice: warn("D06", f"{len(twice)} chains, {sum(ln[u] for u in twice) / 1e6:.1f} Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in {a.out}.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: " + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in sorted(twice)[:8]))
    # alleles in another set
    hit = collections.Counter()
    for i, j, bp, f, de in al:
        if i in assigned and j in assigned and assigned[i][0] != assigned[j][0] and f >= 0.4 and bp >= 100000 and de <= lo: s, t = (i, j) if ln[i] <= ln[j] else (j, i); hit[(s, assigned[t][0])] += bp
    for (u, k), bp in sorted(hit.items(), key=lambda t: -t[1])[:12]: warn("D06", f"{names[u]} ({ln[u] / 1e6:.1f} Mb) is in {cid[assigned[u][0]]} but aligns as an allele to {cid[k]} over {bp / 1e6:.2f} Mb: a translocated or duplicated segment, or it is in the wrong set (margin {row[u][2]:.0f})")
    un = [u for u in range(N) if u not in assigned and not sat[u]]; big_un = [u for u in un if ln[u] >= 500000]; leans = [u for u in big_un if u in row and row[u][2] >= a.minMargin > row[u][3]]
    sa = [u for u in range(N) if u not in assigned and sat[u] and ln[u] >= 500000]
    if sa: warn("D05", f"{len(sa)} satellite chains of 500 kb or more unassigned, {sum(ln[u] for u in sa) / 1e6:.1f} Mb (over --maxRepeat): place them by graph links or alleles: " + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in sa[:8]))
    if big_un: warn("D05", f"{len(big_un)} chains of 500 kb or more unassigned, {sum(ln[u] for u in big_un) / 1e6:.1f} Mb; {len(leans)} of them have a set but no clear haplotype (OUT.margins.tsv, leans_to): ".replace("OUT", a.out) + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in big_un[:8]))
    print(f"# assigned {sum(ln[u] for u in assigned) / 1e6:.1f} Mb of {ln.sum() / 1e6:.1f}; {time.time() - t0:.0f} s")


if __name__ == "__main__": main()
