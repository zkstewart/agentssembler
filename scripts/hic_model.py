#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
How many Hi-C pairs to expect between any two stretches of sequence, learned from this library alone (used by order_count.py).

  expected pairs between x and y on one chromosome, d bp apart  =  v(x) v(y) max(lam(d), bg) dx dy

lam(d)  contact against distance, from pairs within chains divided by the chance to see each distance. Chance ligation joins two places of one
        chain as often as two of different chromosomes, so lam holds bg already: adding it again would expect 1.2 to 1.6 times the pairs that
        chains in one linked run show 3 to 30 Mb apart, and an order would gain by standing them further apart than they are.
v(x)    visibility: how well Hi-C reads can be placed there, 1 for a typical chain. A satellite array, or sequence near-identical to its
        homolog, is far below 1. Fitted per chain, then per bin (--bin) within it, each pulled towards the level above by PSEUDO pairs, so a
        chain with few pairs is taken as typical and not as invisible.
bg      pairs between chromosomes: the median rate between groups.
phi     how much further counts stray from their expectation than chance alone (Poisson = 1), from 500 kb blocks within chains. Score
        differences are divided by it before they are reported as confidence, because real Hi-C is never as regular as the model.

A chain name with a `.gNN` suffix is one copy of a shared (collapsed) chain (make_shared_copies.py): its within-chain pairs come from all
its copies together, so each copy's visibility is the fitted one over the square root of their number.
'''
import collections, gzip, re
import numpy as np
NEAR = 10_000        # pairs closer than this do not set visibility: they need only one mappable patch, and say little about long range
EDGES = np.logspace(3, 9, 121)
COPY = re.compile(r"\.g\d+$")


def read_pairs(files, ids, chunk=1 << 24):
    """(file number, chain, position, chain, position) arrays, a chunk at a time; pairs naming an unknown chain are skipped"""
    for fi, f in enumerate(files):
        with gzip.open(f, "rb") as fh:
            rest = b""
            while True:
                buf = fh.read(chunk)
                if not buf: break
                buf = rest + buf; cut = buf.rfind(b"\n") + 1; rest = buf[cut:]
                t = buf[:cut].split()
                if len(t) % 4: raise SystemExit(f"{f}: not four columns per line")
                x = np.array([ids.get(s, -1) for s in t[0::4]], dtype=np.int32); y = np.array([ids.get(s, -1) for s in t[2::4]], dtype=np.int32)
                u = np.array(list(map(int, t[1::4])), dtype=np.int64); v = np.array(list(map(int, t[3::4])), dtype=np.int64)
                k = (x >= 0) & (y >= 0); yield fi, x[k], u[k], y[k], v[k]
            if rest.strip(): raise SystemExit(f"{f}: the last line has no end")


class Decay:
    """lam(d), and the expected pairs between and within bins, from a rate table at distances c"""
    def __init__(self, c, rate, bg=0.0):
        self.lx, self.ly = np.log(c), np.log(rate); self.bg = bg
        dec = self.lx > self.lx[-1] - np.log(10); self.slope = min(np.polyfit(self.lx[dec], self.ly[dec], 1)[0] if dec.sum() > 2 else -1.0, -0.3)
        g = np.concatenate([[0.0], np.logspace(2, 9.4, 4000)]); l = np.where(g < NEAR, 0.0, self.lam(g))
        a = np.concatenate([[0.0], np.cumsum(0.5 * (l[1:] + l[:-1]) * np.diff(g))]); self.g = g
        self.h = np.concatenate([[0.0], np.cumsum(0.5 * (a[1:] + a[:-1]) * np.diff(g))])   # h'' = lam beyond NEAR, 0 below it
    def lam(self, d):
        x = np.log(np.maximum(d, 1000.0)); return np.exp(np.where(x > self.lx[-1], self.ly[-1] + self.slope * (x - self.lx[-1]), np.interp(x, self.lx, self.ly)))
    def rate(self, d): return np.maximum(self.lam(d), self.bg)
    def H(self, x): return np.interp(x, self.g, self.h)
    def within(self, w): return self.H(w)                                                    # pairs inside one stretch of w bp, at visibility 1
    def between(self, sep, a, b): return self.H(sep + a + b) - self.H(sep + a) - self.H(sep + b) + self.H(sep)   # two stretches, sep bp apart


def falling(y, w):
    """the nearest series to y that never rises (pool adjacent violators, weights w)"""
    s = []
    for a, b in zip(y, w):
        s.append([a, b, 1])
        while len(s) > 1 and s[-2][0] < s[-1][0]:
            q = s.pop(); p = s.pop(); t = p[1] + q[1]; s.append([(p[0] * p[1] + q[0] * q[1]) / t, t, p[2] + q[2]])
    return np.concatenate([np.full(n, a) for a, _, n in s])


class Model:
    """Fitted on the chains in `names` (lengths L). pairs within chains are given through add_within(), then fit()."""
    def __init__(self, names, L, binsize=50_000):
        self.names = names; self.L = np.asarray(L, dtype=np.int64); n = len(names)
        self.nb = np.maximum(1, np.ceil(self.L / binsize)).astype(np.int64); self.w = self.L / self.nb
        self.off = np.concatenate([[0], np.cumsum(self.nb)]); self.m = np.zeros(self.off[-1])          # pairs touching each bin, beyond NEAR
        self.hist = np.zeros(len(EDGES) - 1); self.blk = collections.defaultdict(int)
        base = [COPY.sub("", c) for c in names]; k = collections.Counter(base); seen = set()
        self.copies = np.array([k[b] if COPY.search(c) else 1 for c, b in zip(names, base)], dtype=float)
        self.first = np.array([not (b in seen or seen.add(b)) for b in base])                             # one copy stands for all in the fit
    def add_within(self, c, u, v):
        k = self.first[c]; c, u, v = c[k], u[k], v[k]; d = np.abs(u - v); self.hist += np.histogram(d, EDGES)[0]
        k = d >= NEAR; c, u, v = c[k], u[k], v[k]
        for p in (u, v): self.m += np.bincount(self.off[c] + np.minimum((np.maximum(p - 1, 0) / self.w[c]).astype(np.int64), self.nb[c] - 1), minlength=len(self.m))
        k = self.L[c] >= 2_000_000; c = c[k]; a = np.minimum(u[k], v[k]) // 500_000; b = np.maximum(u[k], v[k]) // 500_000; k = b - a >= 2
        key, cnt = np.unique(c[k].astype(np.int64) * (1 << 32) + a[k] * (1 << 16) + b[k], return_counts=True)
        for x, y in zip(key.tolist(), cnt.tolist()): self.blk[x] += y
    def fit(self, rounds=15):
        ok = np.where(self.first & (self.L >= NEAR))[0]; c = np.sqrt(EDGES[:-1] * EDGES[1:]); dw = np.diff(EDGES)
        V = np.ones(len(self.L)); r = np.ones(len(self.m)); npair = np.zeros(len(self.L))
        for x in ok: npair[x] = self.m[self.off[x]:self.off[x + 1]].sum() / 2
        prof = lambda x: V[x] * r[self.off[x]:self.off[x + 1]]
        small = [x for x in ok if self.nb[x] == 1]; big = [x for x in ok if self.nb[x] > 1]; sm = np.array(small, dtype=np.int64)
        kc = kb = 10.0                                                                                   # pull towards the level above, in pairs
        def spread(seen, e):
            """1 / variance of the true ratios seen / e, beyond counting noise: the pull a gamma prior of that variance has"""
            k = e >= 20
            if k.sum() < 10: return 10.0
            x = np.clip(seen[k] / e[k], 0, 4); return float(np.clip(1.0 / max(np.mean((x - 1) ** 2 - 1.0 / e[k]), 1e-4), 1.0, 1e4))
        for it in range(rounds):
            free = it >= 3; sn, ex = [], []                                                              # bins differ within a chain only once the chains are roughly right
            opp = np.zeros(len(c))                                                                        # v-weighted bp^2 at which each distance can be seen
            if small: opp += (np.maximum(self.L[sm][:, None] - c[None], 0) * (V[sm] * r[self.off[sm]])[:, None] ** 2).sum(0)
            for x in big:
                p = prof(x); n = len(p); w = self.w[x]
                if n > 256: f = np.fft.rfft(p, 2 * n); ac = np.fft.irfft(f * np.conj(f), 2 * n)[:n]
                else: ac = np.correlate(p, p, "full")[n - 1:]
                opp += w * np.interp(c / w, np.arange(n + 1), np.append(ac, 0.0))
            use = (opp > 0) & (self.hist > 0)
            if use.sum() < 5 or self.hist[c >= NEAR].sum() < 500: raise SystemExit("hic_model: too few Hi-C pairs within chains to learn contact against distance")
            # the last bins hold few places and few pairs: stop where fewer than 20 pairs remain beyond
            tail = np.cumsum((self.hist * use)[::-1])[::-1] >= 20; use &= tail
            lam = falling(self.hist[use] / (opp[use] * dw[use]), opp[use] * dw[use]); self.decay = D = Decay(c[use], np.maximum(lam, 1e-300))
            if small:
                e = D.within(self.L[sm].astype(float)); V[sm] = np.sqrt((npair[sm] + kc) / (e + kc)); r[self.off[sm]] = 1.0
            for x in big:
                n = self.nb[x]; w = self.w[x]; q = r[self.off[x]:self.off[x + 1]]; I = D.between(np.arange(n) * w - w, w, w); I[0] = 2 * D.within(w)   # I[k]: bins k apart
                s = np.convolve(q, np.concatenate([I[:0:-1], I]), "valid") if n == 1 else (np.convolve(q, np.concatenate([I[:0:-1], I]))[n - 1:2 * n - 1] if n <= 256 else
                     np.fft.irfft(np.fft.rfft(q, 4 * n) * np.fft.rfft(np.concatenate([I[:0:-1], I]), 4 * n), 4 * n)[n - 1:2 * n - 1])
                tot = (q * s).sum() / 2; V[x] = np.sqrt((npair[x] + kc) / (tot + kc))
                e = V[x] ** 2 * s; seen = self.m[self.off[x]:self.off[x + 1]]
                if not free:
                    if it == 2: sn.append(seen); ex.append(e)
                    continue
                new = (seen + kb) / (e + kb); q[:] = np.sqrt(np.maximum(q, 1e-9) * new)      # half a step: both ends of a pair move at once
                q /= max(np.average(q), 1e-9)
            if it == 2 and sn: kb = spread(np.concatenate(sn), np.concatenate(ex))
            wt = self.L[ok] * (self.L[ok] >= 100_000) if (self.L[ok] >= 100_000).any() else self.L[ok]; o = np.argsort(V[ok]); cs = np.cumsum(wt[o]); med = V[ok][o][np.searchsorted(cs, cs[-1] / 2)]
            V[ok] /= med
            if it == 2: kc = min(spread(V[ok] ** 2 * npair[ok], npair[ok]), 20.0)                        # V^2 is seen over expected; chains truly Hi-C-blind must stay possible
        # the rates are per bp^2 at visibility 1; refit the scale after the last normalisation
        D.ly = D.ly + 2 * np.log(med); self.decay = Decay(np.exp(D.lx), np.exp(D.ly)); self.V = V; self.r = r; self.pull = (kc, kb)
        self.phi = self._phi(); one = {COPY.sub("", self.names[x]): x for x in np.where(self.first)[0]}
        for x in np.where(~self.first)[0]:
            y = one[COPY.sub("", self.names[x])]; V[x] = V[y]; r[self.off[x]:self.off[x + 1]] = r[self.off[y]:self.off[y + 1]]
        self.V = V / np.sqrt(self.copies); return self
    def _phi(self):
        """mean squared deviation over expectation, trimmed at 5%, of 500 kb blocks 1-20 Mb apart within chains, expecting 5 pairs or more"""
        out = []
        for x in np.where(self.first & (self.L >= 2_000_000))[0]:
            n = int(self.L[x] // 500_000); p = self.V[x] * self.r[self.off[x]:self.off[x + 1]]; cum = np.concatenate([[0], np.cumsum(p * self.w[x])])
            m = np.diff(np.interp(np.arange(n + 1) * 500_000, np.arange(len(p) + 1) * self.w[x], cum))
            a, b = np.triu_indices(n, 2); k = b - a <= 40; a, b = a[k], b[k]; e = m[a] * m[b] * self.decay.lam((b - a) * 500_000.0); k = e >= 5
            o = np.array([self.blk.get((int(x) << 32) + (int(i) << 16) + int(j), 0) for i, j in zip(a[k], b[k])], dtype=float); out.append((o - e[k]) ** 2 / e[k])
        z = np.sort(np.concatenate(out)) if out else np.zeros(0)
        return max(1.0, float(z[:int(len(z) * 0.95)].mean())) if len(z) >= 50 else 1.0
    def exposure(self, x):
        """bp positions and the running integral of v along chain x"""
        p = self.V[x] * self.r[self.off[x]:self.off[x + 1]]; return np.arange(len(p) + 1) * self.w[x], np.concatenate([[0.0], np.cumsum(p * self.w[x])])
