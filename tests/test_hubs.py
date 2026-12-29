#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Chains that hold both haplotypes, and where such a stretch ends, on made-up tables. Run: python3 tests/test_hubs.py"""
import gzip, os, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def script(self, name, *a, fails=False):
        r = subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode != 0, fails, r.stderr[-600:]); return r.stderr if fails else r.stdout
    def table(self, p):
        with open(p) as f: return [l.rstrip("\n").split("\t") for l in f if l[0] != "#"]
    def windows(self, name, **chains):
        """chain -> [(from kb, to kb, depth, unique depth)] as 10 kb windows"""
        return self.put(name, *((c, x * 1000, x * 1000 + 10000, d, u, 0) for c, v in chains.items() for a, b, d, u in v for x in range(a, b, 10)))
class Edges(Base):
    def test_arm_that_overlaps_the_core(self):
        """the arm's unitig a reads 2x only over its overlap with the core's unitig b, which the chain trimmed off b: the break goes between them, and the core gets the overlap back"""
        agp = self.put("agp", *((c, *r) for c, end in (("x", 460), ("y", 350)) for r in ((1, 200000, 1, "W", c + "z", 1, 200000, "+"), (200001, 300000, 2, "W", c + "a", 100001, 200000, "+"), (300001, end * 1000, 3, "W", c + "b", 60001, end * 1000 - 240000, "+"))))
        gfa = self.put("gfa", *(r for c in "xy" for r in (("S", c + "z", "*", "LN:i:200000"), ("S", c + "a", "*", "LN:i:200000"), ("S", c + "b", "*", "LN:i:260000"), ("L", c + "z", "+", c + "a", "+", "100000M"), ("L", c + "a", "+", c + "b", "+", "60000M"))))
        w = self.windows("w", x=[(0, 240, 80, 80), (240, 460, 160, 160)], y=[(0, 240, 80, 80), (240, 350, 160, 160)])
        self.script("review/hub_cores.py", w, agp, "-", f"{self.w}/o", "--sharedLo", 129, "--gfa", gfa); T = {r[0]: r[10:] for r in self.table(f"{self.w}/o")}
        self.assertEqual(T["x"], ["300000", ".", "unitig/end", "1.00", "yes"])
        self.assertEqual(T["y"], ["300000", ".", "unitig/end", "1.00", "yes"])     # the 50 kb left of the 110 kb run are under half of it, but 60 kb come back
class Class(Base):
    def test_core(self):
        """h: a hub whose ends neighbours overlap; n: the same with 10 kb between the overlaps; s: one copy; a: a hub with a long 1x arm"""
        L = dict(h=200, n=200, s=200, a=300); w = self.windows("w", h=[(0, 80, 80, 5), (80, 120, 160, 160), (120, 200, 80, 5)], n=[(0, 100, 80, 5), (100, 110, 160, 160), (110, 200, 80, 5)], s=[(0, 200, 80, 80)], a=[(0, 60, 80, 60), (60, 170, 160, 160), (170, 300, 80, 60)])
        agp = self.put("agp", *((c, 1, n * 1000, 1, "W", "u" + c, 1, n * 1000, "+") for c, n in L.items())); fai = self.put("fai", *((c, n * 1000) for c, n in L.items())); rep = self.put("rep")
        ov = dict(h=(80, 80), n=(100, 90), s=(80, 80), a=(60, 60)); gfa = self.put("gfa", *(r for c, (x, y) in ov.items() for r in (("S", "u" + c, "*", f"LN:i:{L[c]}000"), ("L", "l" + c, "+", "u" + c, "+", f"{x}000M"), ("L", "u" + c, "+", "r" + c, "+", f"{y}000M"))))
        A = [w, fai, rep, f"{self.w}/o", "--oneLo", 51, "--sharedLo", 123, "--sharedHi", 214, "--sharedOut", f"{self.w}/sh"]
        self.script("chain_class.py", *A); self.assertEqual({r[6] for r in self.table(f"{self.w}/o")}, {"specific"})
        self.script("chain_class.py", *A, "--agp", agp, "--gfa", gfa); T = {r[0]: r[6:] for r in self.table(f"{self.w}/o")}
        self.assertEqual(T, dict(h=["shared", "40", "160.0"], n=["specific", "10", "160.0"], s=["specific", "40", "80.0"], a=["shared", "180", "160.0"])); self.assertEqual([r[0] for r in self.table(f"{self.w}/sh")], ["h", "a"])
        # hub_cores.py: h is settled, a still has an arm to take off
        self.script("review/hub_cores.py", w, agp, f"{self.w}/o", f"{self.w}/hc", "--sharedLo", 123); self.assertEqual({r[0]: r[-1] for r in self.table(f"{self.w}/hc")}, {"a": "yes"})
    def test_trial_pieces(self):
        """phase_trial.py: a piece of two hub unitigs, each at 2x only between its overlaps, is shared; one of 1x unitigs is not"""
        from phase_trial import shared_pieces
        w = self.windows("w", a=[(0, 60, 80, 0), (60, 90, 160, 0), (90, 150, 80, 0)], b=[(0, 150, 80, 0)], c=[(0, 50, 160, 0)])
        agp = self.put("agp", ("p", 1, 150000, 1, "W", "a", 1, 150000, "+"), ("q", 1, 150000, 1, "W", "b", 1, 150000, "+"), ("r", 1, 50000, 1, "W", "c", 1, 50000, "-"))
        gfa = self.put("gfa", ("L", "x", "+", "a", "+", "60000M"), ("L", "a", "+", "y", "+", "60000M"), ("L", "x", "+", "c", "+", "50000M"))   # c: nothing clear of its overlap, so all of it speaks
        self.assertEqual(sorted(shared_pieces(agp, w, 123, 214, gfa)), ["p", "r"])
class Arms(Base):
    def choose(self, thin, *edits):
        """one gap between x and y with two arms, a longer one at `thin` and one at 60x, one haplotype being 80x -> path, label"""
        P = self.put; agp = P("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("x", 9000), ("y", 9000), ("a", 60000), ("b", 50000))))
        out = [f"{self.w}/{x}" for x in ("ch", "rep", "dep", "use")]
        args = ["--order", P("o", ("g1", "n", "x", "+", 0), ("g1", "n", "y", "+", 1)), "--bridges", P("br", ("x+", "y-", "yes", "a+"), ("x+", "y-", "yes", "b+")), "--ranked", P("rk", ("x+", "y-", "yes", "b+", 30, 30, 0, 0, "a+:3/3/0")), "--groups", P("g", ("x", 9000, "g1"), ("y", 9000, "g1"), ("a", 60000, "unassigned"), ("b", 50000, "unassigned")),
                "--links", P("lk"), "--agp", agp, "--gfa", P("gfa"), "--paf", P("p.gz", *((f"r{c}{k}", 9, 0, 9, "+", c, n, 0, n, 9, 9, 60, "tp:A:P") for c, n, d in (("a", 60000, thin), ("b", 50000, 60)) for k in range(d))),
                "--out", out[0], "--report", out[1], "--depth", out[2], "--unused", out[3], "--twoX", 120, "--hap", 80, "--ploidy", 2, "--minAllele", 29, "--maxPair", 214]
        if edits: args += ["--edits", P("ed", "#h", *edits)]
        self.args = args; self.script("assign_arms2.py", *args); r = self.table(out[1])[0]; self.state = {u[0]: u[-1] for u in self.table(out[3])}; return r[4], r[3]
    def test_thin_arm(self):
        self.assertEqual(self.choose(2), ("b+", "coverage")); self.assertEqual(self.state, dict(a="thin", b="ok"))
        self.assertEqual(self.choose(40)[0], "a+")                    # an allele in its own right: length decides, as before
    def test_edit(self):
        self.assertEqual(self.choose(40, ("x+", "y-", "b+", "why")), ("b+", "edit")); self.assertEqual(self.choose(40, ("utg:uy-", "utg:ux+", "utg:ub-")), ("b+", "edit"))
        self.args[-1] = self.put("ed", ("x+", "y-", "c+")); self.assertIn("a+ b+", self.script("assign_arms2.py", *self.args, fails=True))
if __name__ == "__main__": unittest.main()
