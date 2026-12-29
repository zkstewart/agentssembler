#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orders and what is said of them, on made-up tables: the Hi-C model, ribosomal DNA ends, turned blocks, ready-made joins. Run: python3 tests/test_ordering.py"""
import gzip, os, shutil, subprocess, sys, tempfile, unittest
import numpy as np
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
CC = unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler"); FL = {"+": "-", "-": "+"}; W = 100_000


def draw(layout, chance, depth, seed):
    """pairs (chain, bp, chain, bp) of made-up chromosomes, each a list of (chain, strand, Mb, bp missing before it): contact falls as 1 / distance, plus `chance` of its
    rate at 1 Mb between any two places, on one chromosome or two"""
    r = np.random.default_rng(seed); where = []; pos = []; grp = []
    for g, v in enumerate(layout):
        at = 0
        for c, s, mb, miss in v:
            n = int(mb * 1e6 / W); at += miss; x = np.arange(n) * W + W / 2; where += [(c, i) for i in range(n)]; pos += (at + (x if s == "+" else n * W - x)).tolist(); grp += [g] * n; at += n * W
    pos, grp = np.array(pos), np.array(grp); i, j = np.triu_indices(len(pos)); d = np.maximum(np.abs(pos[i] - pos[j]), W / 3)
    q = r.poisson(depth * (np.where(grp[i] == grp[j], 1e6 / d, 0) + chance) * np.where(i == j, .5, 1)); k = np.flatnonzero(q); k = np.repeat(k, q[k]); u = r.integers(1, W, (2, len(k)))
    return [(where[a][0], where[a][1] * W + int(x), where[b][0], where[b][1] * W + int(y)) for a, b, x, y in zip(i[k].tolist(), j[k].tolist(), u[0].tolist(), u[1].tolist())]


class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt", 1) if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def rows(self, name): return [l.rstrip("\n").split("\t") for l in open(f"{self.w}/{name}") if l[0] != "#"]
    def script(self, name, *a):
        r = subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-900:]); return r.stdout
    def genome(self, layout, chance, depth=.6, seed=1):
        self.put("p.gz", *draw(layout, chance, depth, seed)); L = [(c, int(mb * 1e6), f"g{g:02d}") for g, v in enumerate(layout) for c, _, mb, _ in v]
        self.put("groups", "#", *sorted(L)); self.put("fai", *(x[:2] for x in L)); self.put("links", "#"); self.put("tel", "#")
    def count(self, *more):
        self.script("order_count.py", *(f"{self.w}/{x}" for x in ("groups", "p.gz", "fai", "o")), "--endLinks", f"{self.w}/links", "--telomeres", f"{self.w}/tel", "--kernelDir", self.w, "--flagsOut", f"{self.w}/f",
                    "--decisionsOut", f"{self.w}/d", "--runsOut", f"{self.w}/r", "--junctionsOut", f"{self.w}/j", *more)
        return [r[2] + r[3] for r in self.rows("o") if r[0] == "g00" and r[1] != "."]


class Model(Base):
    def test_chance_counted_once(self):
        """pairs within chains hold chance ligation, so it is not added to what neighbours should show"""
        import hic_model
        lay = [[("a", "+", 14, 0), ("b", "+", 14, 0)], [("c", "+", 14, 0), ("e", "+", 14, 0)]]; L = {x[0]: int(x[2] * 1e6) for v in lay for x in v}; names = sorted(L); M = hic_model.Model(names, [L[c] for c in names]); n = {}
        for x, u, y, v in draw(lay, .2, .5, 3):
            if x == y: n.setdefault(x, []).append((u, v))
            else: n[frozenset((x, y))] = n.get(frozenset((x, y)), 0) + 1
        for i, c in enumerate(names): u, v = np.array(n[c]).T; M.add_within(np.full(len(u), i), u, v)
        M.fit(); mass = {c: M.exposure(i)[1][-1] for i, c in enumerate(names)}; M.decay.bg = np.mean([n[frozenset(p)] / mass[p[0]] / mass[p[1]] for p in ("ac", "ae", "bc", "be")])
        x = np.arange(140) * W + W / 2; e = M.V[0] * M.V[1] * W * W * M.decay.rate(14e6 - x[:, None] + x[None]).sum(); self.assertAlmostEqual(n[frozenset("ab")] / e, 1, delta=.12)
        self.assertAlmostEqual(float(M.decay.rate(1e12)), M.decay.bg, places=12)


if __name__ == "__main__": unittest.main()
