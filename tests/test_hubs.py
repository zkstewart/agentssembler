#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Chains that hold both haplotypes, and where such a stretch ends, on made-up tables. Run: python3 tests/test_hubs.py"""
import gzip, os, random, shutil, subprocess, sys, tempfile, unittest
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
        os.makedirs(f"{self.w}/10_groups"); C = f"{self.w}/10_groups/shared.core.tsv"; self.script("chain_class.py", *A, "--agp", agp, "--gfa", gfa, "--coreOut", C); T = {r[0]: r[6:] for r in self.table(f"{self.w}/o")}
        self.assertEqual(T, dict(h=["specific", "40", "160.0"], n=["specific", "10", "160.0"], s=["specific", "40", "80.0"], a=["specific", "180", "160.0"])); self.assertEqual(open(f"{self.w}/sh").read(), "\n")   # the class does not follow the core
        self.assertEqual(self.table(C), [["a", "300000", "80.0", "180", "160.0", "18", "70"], ["h", "200000", "80.0", "40", "160.0", "4", "0"]])
        hc = f"{self.w}/10_groups/hub_cores.tsv"; self.script("review/hub_cores.py", w, agp, f"{self.w}/o", hc, "--sharedLo", 123, "--gfa", gfa); self.assertEqual({r[0]: r[-1] for r in self.table(hc)}, {"a": "check"})
        a, = report.core_class_lines(self.w, dict(collapsed="true")); self.assertIn("a (300 kb, core 180 kb at 160x, 70 kb of it under 2x, hub table: check), h (200 kb, core 40 kb at 160x). Classed specific", a)
        self.put("10_groups/groups.tsv", ("a", 300000, "g01"), ("h", 200000, "unassigned")); o = report.core_class_lines(self.w, {}, True); self.assertIn("In no group, so missing from both haplotypes: 1, 0.2 Mb: h", o[0]); self.assertIn("On one haplotype, so missing from the other: 1, 0.3 Mb: a", o[1])
    def test_trial_pieces(self):
        """phase_trial.py: a piece of two hub unitigs, each at 2x only between its overlaps, is shared; one of 1x unitigs is not"""
        from phase_trial import shared_pieces
        w = self.windows("w", a=[(0, 60, 80, 0), (60, 90, 160, 0), (90, 150, 80, 0)], b=[(0, 150, 80, 0)], c=[(0, 50, 160, 0)])
        agp = self.put("agp", ("p", 1, 150000, 1, "W", "a", 1, 150000, "+"), ("q", 1, 150000, 1, "W", "b", 1, 150000, "+"), ("r", 1, 50000, 1, "W", "c", 1, 50000, "-"))
        gfa = self.put("gfa", ("L", "x", "+", "a", "+", "60000M"), ("L", "a", "+", "y", "+", "60000M"), ("L", "x", "+", "c", "+", "50000M"))   # c: nothing clear of its overlap, so all of it speaks
        self.assertEqual(sorted(shared_pieces(agp, w, 123, 214, gfa)), ["p", "r"])
        # one unitig in two pieces: each goes by its own part of it
        w = self.windows("w2", d=[(0, 200, 160, 0), (200, 300, 80, 0)]); agp = self.put("agp2", ("p", 1, 200000, 1, "W", "d", 1, 200000, "+"), ("q", 1, 100000, 1, "W", "d", 200001, 300000, "+")); self.assertEqual(sorted(shared_pieces(agp, w, 123, 214, self.put("gfa2"))), ["p"])
class Tails(Base):
    def test_repeat_guard(self):
        """make_tails.py reads the class by its column: chain h, class high, is under --maxDepth and still no tail; as specific it is one"""
        P = self.put; L = dict(a=300000, h=100000); chains = [(c, n) for c, n in L.items()]; tail = {}
        A = ["--order", P("o", ("g01", "n", "a", "+", 0)), "--junctions", P("j"), "--placement", P("pl", ("a", 300000, "g01", 0, "placed")), "--links", P("lk", ("a+", "h-", 9, 9, 20000)), "--groups", P("g", ("a", 300000, "g01"), ("h", 100000, "unassigned")),
             "--chroms", P("ch", ("g01", "c1")), "--choices", P("co"), "--telomeres", P("te"), "--hic", P("hi"), "--agp", P("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in chains)), "--gfa", P("gfa"),
             "--paf", P("p.gz", *(("r", 9, 0, 9, "+", "h", 100000, 0, 100000, 9, 9, 60, "tp:A:P") for _ in range(84))), "--report", f"{self.w}/r", "--out", f"{self.w}/t", "--twoX", 45, "--maxDepth", 90, "--hap", 30, "--ploidy", 2]
        for k in ("high", "specific"): self.script("make_tails.py", *A, "--class", P("cl", ("h", 100000, 84, 0, 0, 0, k, 100, "84.0"))); tail[k] = [r[0] for r in self.table(f"{self.w}/t")]
        self.assertEqual(tail, dict(high=[], specific=["a+"]))
class Arms(Base):
    def choose(self, thin, *edits):
        """one gap between x and y with two arms, a longer one at `thin` and one at 60x, one haplotype being 80x -> path, label"""
        P = self.put; agp = P("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("x", 9000), ("y", 9000), ("a", 60000), ("b", 50000))))
        out = [f"{self.w}/{x}" for x in ("ch", "rp", "dep", "use")]
        args = ["--order", P("o", ("g1", "n", "x", "+", 0), ("g1", "n", "y", "+", 1)), "--bridges", P("br", ("x+", "y-", "yes", "a+"), ("x+", "y-", "yes", "b+")), "--ranked", P("rk", ("x+", "y-", "yes", "b+", 30, 30, 0, 0, "a+:3/3/0")), "--groups", P("g", ("x", 9000, "g1"), ("y", 9000, "g1"), ("a", 60000, "unassigned"), ("b", 50000, "unassigned")),
                "--links", P("lk"), "--agp", agp, "--gfa", P("gfa"), "--paf", P("p.gz", *((f"r{c}{k}", 9, 0, 9, "+", c, n, 0, n, 9, 9, 60, "tp:A:P") for c, n, d in (("a", 60000, thin), ("b", 50000, 60)) for k in range(d))),
                "--out", out[0], "--report", out[1], "--depth", out[2], "--unused", out[3], "--twoX", 120, "--hap", 80, "--ploidy", 2, "--minAllele", 29, "--maxPair", 214]
        if edits: args += ["--edits", P("ed", "#h", *edits)]
        self.args = args; self.script("assign_arms2.py", *args); r = self.table(out[1])[0]; self.state = {u[0]: u[-1] for u in self.table(out[3])}; return r[4], r[3]
    def test_thin_arm(self):
        self.assertEqual(self.choose(2), ("b+", "coverage")); self.assertEqual(self.state, dict(a="thin", b="ok"))
        self.assertEqual(self.choose(40)[0], "a+")                    # an allele in its own right: length decides, as before
        self.assertEqual(self.choose(28)[0], "b+"); os.makedirs(f"{self.w}/12_shared"); shutil.copy(f"{self.w}/use", f"{self.w}/12_shared/arm_usage.tsv"); self.assertIn("a (28.0x, 0.35 x haplotype depth)", report.thin_arm_lines(self.w, dict(hap_depth=80))[0])
        self.script("assign_arms2.py", *self.args, "--repeat", self.put("rep", ("a", 60000, .3))); self.assertEqual(self.table(f"{self.w}/rp")[0][4], "b+")
        self.script("assign_arms2.py", *self.args, "--repeat", self.put("rep", ("a", 60000, .9))); self.assertEqual(self.table(f"{self.w}/rp")[0][4], "a+")   # satellite: correction loses reads there
    def test_edit(self):
        self.assertEqual(self.choose(40, ("x+", "y-", "b+", "why")), ("b+", "edit")); self.assertEqual(self.choose(40, ("utg:uy-", "utg:ux+", "utg:ub-")), ("b+", "edit"))
        self.args[-1] = self.put("ed", ("x+", "y-", "c+")); self.assertIn("a+ b+", self.script("assign_arms2.py", *self.args, fails=True))
class Satellite(Base):
    def test_repeat_windows(self):
        """chain_repeat.py --windows: 20 kb of unique sequence, then 20 kb of a 500 bp array"""
        random.seed(2); q = lambda n: "".join(random.choices("ACGT", k=n)); fa = self.put("fa", ">c", q(20000) + q(500) * 40, ">d", q(100))
        self.script("chain_repeat.py", fa, f"{self.w}/o", 1, "--windows", f"{self.w}/win"); self.assertEqual([r[1:] for r in self.table(f"{self.w}/win") if r[0] == "c"], [["0", "10000", "0.00"], ["10000", "20000", "0.00"], ["20000", "30000", "1.00"], ["30000", "40000", "1.00"]])
        self.assertAlmostEqual(float(self.table(f"{self.w}/o")[0][2]), .487, 2)
    def edges(self, *raw):
        """a hub of 300 to 500 kb in a 900 kb chain c = unitig p (0 to 600 kb) and q reversed; satellite from 500 to 800 kb"""
        hubs = self.put("hc", ("c", 900000, "specific", 80, 300000, 500000, 200, 160, 160, .9, 300000, 500000, "inside/inside", "1.00", "yes"))
        rep = self.put("rw", *(("c", x, x + 10000, .9 if 500000 <= x < 800000 else .1) for x in range(0, 900000, 10000)))
        self.script("review/hub_edges.py", hubs, rep, f"{self.w}/o", *raw); return {r[1]: r[5:] for r in self.table(f"{self.w}/o")}
    def test_edges(self):
        self.assertEqual(self.edges(), dict(left=["0.10", ".", ".", "ends"], right=["0.90", "800000", ".", "satellite"]))
        agp = self.put("agp", ("c", 1, 600000, 1, "W", "p", 1, 600000, "+"), ("c", 600001, 900000, 2, "W", "q2", 1, 300000, "-")); cuts = self.put("cuts", ("q", "q1", 0, 100000, 0), ("q", "q2", 100000, 400000, 0))
        for beyond, call in ((180, "goes_on"), (90, "ends"), (125, "unsure")):   # q2 is the piece of q from 100 kb, reversed: the chain's 600 to 610 kb are q's 390 to 400
            w = self.windows("raw", p=[(0, 300, 90, 90), (300, 500, 180, 180), (500, 600, beyond, 5)], q=[(0, 400, 10, 10)])
            E = self.edges("--raw", w, "--agp", agp, "--cuts", cuts); self.assertEqual((E["left"][3], E["right"][3]), ("ends", call))
        os.makedirs(f"{self.w}/10_groups"); shutil.copy(f"{self.w}/o", f"{self.w}/10_groups/hub_edges.d04.tsv")
        a, = report.hub_edge_alarms(self.w, ".d04"); self.assertIn("c at 500000 (satellite on to 800,000; raw reads beyond the edge at 0.69 of the depth inside it: unsure)", a); self.assertNotIn("300000", a)
        self.edges(); shutil.copy(f"{self.w}/o", f"{self.w}/10_groups/hub_edges.d04.tsv"); self.assertIn("20 of 24", report.hub_edge_alarms(self.w, ".d04")[0]); self.assertEqual(report.hub_edge_alarms(self.w), [])
    def test_holes(self):
        """c: core to 150 kb, then the arm; the other haplotype's unitig v begins at the equal of 161 kb. d: the core's unitig b lies behind 40 kb it shares with the arm a, and w overlaps its end"""
        agp = self.put("agp", ("c", 1, 400000, 1, "W", "u", 1, 400000, "+"), ("d", 1, 100000, 1, "W", "a", 1, 100000, "+"), ("d", 100001, 200000, 2, "W", "b", 40001, 140000, "+"), ("e", 1, 90000, 1, "W", "v", 1, 90000, "+"), ("f", 1, 90000, 1, "W", "w", 1, 90000, "+"))
        paf = self.put("p.gz", ("u", 400000, 161000, 250000, "+", "v", 90000, 0, 89000, 89000, 89000, 60), ("w", 90000, 60000, 90000, "+", "b", 140000, 0, 30000, 30000, 30000, 60), ("w", 90000, 60000, 90000, "+", "a", 100000, 60000, 90000, 30000, 30000, 60))
        hubs = self.put("hc", ("c", 400000, "specific", 80, 0, 170000, 170, 160, 160, .9, ".", 170000, "end/inside", "1.00", "yes"), ("d", 200000, "specific", 80, 60000, 200000, 140, 160, 160, .9, 100000, ".", "unitig/end", "1.00", "yes"))
        genes = self.put("genes", ("g1", "Single", "u", 155000, 156000), ("g2", "Single", "u", 170000, 171000)); o = f"{self.w}/10_groups/break_holes.tsv"; os.makedirs(f"{self.w}/10_groups")
        self.script("review/break_holes.py", hubs, agp, paf, o, "--genes", genes); self.assertEqual([r[3] for r in self.table(o)], ["covered", "covered"]); self.assertEqual(report.break_hole_lines(self.w), [])
        self.script("review/break_holes.py", hubs, agp, paf, o, "--genes", genes, "--breaks", self.put("br", "# x", "c 150000 inside D04 hub", "c 390000 D04 phase")); self.assertEqual(self.table(o), [["c", "150000", "right", "hole", "v", "11000", "g1"]])
        self.assertIn("c at 150000, 11.0 kb to the right, where v begins, genes g1", report.break_hole_lines(self.w)[0])
    def test_holes_across_indels(self):
        """the other haplotype's unitig v runs across the break with a third of its block in gaps (0.65 of it matches, 0.985 without the gaps): no hole, though its next alignment, at 0.95, begins 80 kb on. One with 0.3 of the stretch matching is no equal of it"""
        agp = self.put("agp", ("c", 1, 400000, 1, "W", "u", 1, 400000, "+"), ("e", 1, 400000, 1, "W", "v", 1, 400000, "+")); hubs = self.put("hc", ("c", 400000, "specific", 80, 0, 170000, 170, 160, 160, .9, ".", 170000, "end/inside", "1.00", "yes"))
        for m, state in ((97000, "covered"), (39000, "hole")):
            paf = self.put("p.gz", ("u", 400000, 120000, 250000, "+", "v", 400000, 0, 117000, m, 150000, 60, "tp:A:P", "de:f:0.015"), ("u", 400000, 250000, 350000, "+", "v", 400000, 200000, 300000, 95000, 100000, 60, "tp:A:P", "de:f:0.01"))
            self.script("review/break_holes.py", hubs, agp, paf, f"{self.w}/o"); self.assertEqual([r[3] for r in self.table(f"{self.w}/o")], [state])
    def test_raw_copies(self):
        """u: unique, one copy; s: satellite that corrected reads show at one copy and raw reads at two; o: four one-copy satellites; t: on both haplotypes"""
        L = dict(u=600, s=500, o1=500, o2=500, o3=500, o4=500, t=200); K = dict(u=100, s=160, o1=80, o2=80, o3=80, o4=82, t=200)
        agp = self.put("agp", *((c, 1, n * 1000, 1, "W", "u" + c, 1, n * 1000, "+") for c, n in L.items()))
        cls = self.put("cls", *((c, n * 1000, 80, 0, 1, ".90" if c[0] in "so" else ".01", "shared" if c == "t" else "specific", n, 40 if c == "s" else 160 if c == "t" else 80) for c, n in L.items()))
        cor = self.windows("cor", **{c: [(0, n, 40 if c == "s" else 80, 40)] for c, n in L.items()})
        sca = self.put("sca", ("x_h1", 1, 600000, 1, "W", "uu", 1, 600000, "+"), ("x_h1", 600001, 1100000, 2, "W", "us", 1, 500000, "-"), ("x_h1", 1100001, 1300000, 3, "W", "ut", 1, 200000, "+"), ("x_h2", 1, 200000, 1, "W", "ut", 1, 200000, "+"))
        r = lambda t, n, x, y, d: [("r", 9, 0, 9, "+", t, n, x, y, 9, 9, 30, "tp:A:P")] * d
        h1 = self.put("h1.gz", *(r("x_h1", 1300000, 0, 600000, 100) + r("x_h1", 1300000, 600000, 1100000, 160) + r("x_h1", 1300000, 1100000, 1300000, 200) + [z for k in range(1, 5) for z in r(f"unplaced_o{k}", 500000, 0, 500000, K[f"o{k}"])])); h2 = self.put("h2.gz", *r("x_h2", 200000, 0, 200000, 200))
        os.makedirs(f"{self.w}/17"); A = [agp, cls, cor, f"{self.w}/17/raw"]; self.assertIn("0.80 of that in satellite", self.script("rawreads/raw_depth.py", *A, h1, h2, "--hap", 80, "--scaffolds", sca)); T = {r[0]: r[4:] for r in self.table(f"{self.w}/17/raw.tsv")}
        self.assertEqual((T["u"], T["s"], T["t"], T["o1"]), (["1.00", "1.00", "1", "fits"], ["1.60", "2.00", "1", "few"], ["2.00", "2.00", "2", "fits"], ["0.80", "1.00", "0", "fits"]))
        Y = dict(collapsed="true"); o, al = report.raw_copy_lines(self.w, "17/raw.tsv", dict(ploidy=2), Y); self.assertEqual(o, []); self.assertIn("s (0.50 Mb, repeat .90, raw 2.00, corrected 0.50)", al[0])
        # the same from raw reads on the unitigs (settings.raw_depth_early), s being a piece of the unitig z that D04 cut
        w = self.windows("rw", **{"u" + c: [(0, n, K[c], 0)] for c, n in L.items() if c != "s"}, z=[(0, 100, 5, 0), (100, 600, 160, 0)]); cuts = self.put("cuts", ("z", "us", 100000, 600000, 0))
        self.script("rawreads/raw_depth.py", *A[:3], f"{self.w}/17/e", w, "--hap", 80, "--cuts", cuts); T = {r[0]: r[5:] for r in self.table(f"{self.w}/17/e.tsv")}; self.assertEqual((T["s"], T["o1"], T["t"]), (["2.00", ".", "two"], ["1.00", ".", "one"], ["2.00", ".", "two"]))
        os.makedirs(f"{self.w}/11_ont_chains"); shutil.copy(cls, f"{self.w}/11_ont_chains/chain_class.tsv"); o, al = report.raw_copy_lines(self.w, "17/e.tsv", dict(ploidy=2), Y); self.assertEqual((o, len(al)), ([], 1)); self.assertIn("1 chains", al[0])
    def test_raw_copies_one_mapping(self):
        """collapsed false: one mapping holds all haplotypes, so the reads of a chain on both are split and its places add up. Ploidy 3: three copies on two haplotypes are one too few"""
        agp = self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("u", 600000), ("t", 400000)))); cor = self.windows("cor", u=[(0, 600, 80, 40)], t=[(0, 400, 80, 40)])
        cls = self.put("cls", ("u", 600000, 80, 0, 1, ".01", "specific", 600, 80), ("t", 400000, 160, 0, 0, ".01", "shared", 400, 160)); f = "17_raw_reads/raw_depth"; os.makedirs(f"{self.w}/17_raw_reads")
        def run(depth, places, ploidy, split=False):
            sca = self.put("sca", ("x_h1", 1, 600000, 1, "W", "uu", 1, 600000, "+"), *((f"y_h{h}", 1, 400000, 1, "W", "ut", 1, 400000, "+") for h in places)); r = lambda t, n, d: [("r", 9, 0, 9, "+", t, n, 0, n, 9, 9, 30, "tp:A:P")] * d
            one = [r("x_h1", 600000, 100)] + [r(f"y_h{h}", 400000, depth) for h in places]; M = [self.put(f"m{i}.gz", *z) for i, z in enumerate(one if split else [sum(one, [])])]
            self.script("rawreads/raw_depth.py", agp, cls, cor, f"{self.w}/{f}", *M, "--hap", 80, "--ploidy", ploidy, "--scaffolds", sca); return {r[0]: r[5:] for r in self.table(f"{self.w}/{f}.tsv")}["t"]
        self.assertEqual(run(100, (1, 2), 2), ["2.00", "2", "fits"]); self.assertEqual(run(50, (1, 2), 2), ["1.00", "2", "many"]); self.assertEqual(run(200, (1, 2), 2, True), ["2.00", "2", "fits"])
        # y_h2 holds the last 120 of 400 kb only: most of t is there once, and has all the reads there
        sca = self.put("sca", ("x_h1", 1, 600000, 1, "W", "uu", 1, 600000, "+"), ("y_h1", 1, 400000, 1, "W", "ut", 1, 400000, "+"), ("y_h2", 1, 120000, 1, "W", "ut", 280001, 400000, "+")); r = lambda t, n, x, y, d: [("r", 9, 0, 9, "+", t, n, x, y, 9, 9, 30, "tp:A:P")] * d
        self.script("rawreads/raw_depth.py", agp, cls, cor, f"{self.w}/{f}", self.put("m.gz", *(r("x_h1", 600000, 0, 600000, 100) + r("y_h1", 400000, 0, 280000, 100) + r("y_h1", 400000, 280000, 400000, 50) + r("y_h2", 120000, 0, 120000, 50))), "--hap", 80, "--scaffolds", sca)
        self.assertEqual({r[0]: r[5:] for r in self.table(f"{self.w}/{f}.tsv")}["t"], ["1.00", "1", "fits"])
        self.assertEqual(run(200, (1,), 2), ["2.00", "1", "few"]); L = lambda p, **s: report.raw_copy_lines(self.w, f + ".tsv", dict(ploidy=p), s)
        o, al = L(2, collapsed="true"); self.assertEqual(o, []); self.assertIn("mark the chain shared (D14)", al[0])
        for p, t in ((2, "With collapsed false no chain can be shared"), (1, "there is no haplotype to share it with")): o, al = L(p, collapsed="false"); self.assertEqual(al, []); self.assertIn(t, o[0]); self.assertNotIn("mark the chain", o[0])
        self.assertEqual(run(300, (1, 2), 3, True), ["3.00", "2", "few"]); self.assertIn("shared_in", L(3, collapsed="true")[1][0]); self.assertEqual(run(300, (1, 2, 3), 3, True), ["3.00", "3", "fits"]); self.assertEqual(run(200, (1, 2), 3, True)[2], "fits")
    @unittest.skipUnless(os.environ.get("MINIMAP2") or shutil.which("minimap2"), "needs minimap2")
    def test_early_mapping(self):
        """stage 03 with raw_depth_early maps the raw reads to the unitigs, keeps their depth and not the mapping; off, it does nothing"""
        random.seed(4); d = self.w; s = "".join(random.choices("ACGT", k=40000)); [os.makedirs(f"{d}/{x}") for x in ("00_inputs", "02_ont_map", "03_unitig_align", "b")]
        self.put("00_inputs/unitigs.fasta", ">u", s); self.put("00_inputs/unitigs.fasta.fai", ("u", 40000, 3, 40000, 40001)); self.put("02_ont_map/ont_vs_unitigs.paf.gz", ("r", 40000, 0, 40000, "+", "u", 40000, 0, 40000, 9, 9, 60, "tp:A:P")); self.put("03_unitig_align/unitigs_self.paf.gz")
        self.put("raw.fastq", *(z for k in range(6) for z in (f"@r{k}", s[k * 4000:k * 4000 + 20000], "+", "I" * 20000)))
        sk = f"{d}/b/seqkit"; open(sk, "w").write("#!/bin/bash\ncase $1 in seq) cat \"${@: -1}\";; fx2tab) awk 'NR%4==1{n=substr($1,2)} NR%4==2{print n\"\\t\"$0\"\\t30\"}';; esac\n"); os.chmod(sk, 0o755); open(f"{d}/b/sleep", "w").write("#!/bin/bash\nexec /bin/sleep 0.1\n"); os.chmod(f"{d}/b/sleep", 0o755)   # map_stream looks every 30 s
        e = dict(os.environ, AS_WORK=d, AS_REPO=R, AS_MINIMAP2=os.environ.get("MINIMAP2") or shutil.which("minimap2"), AS_SAMTOOLS="samtools", AS_SEQKIT=sk, AS_GUARD_PATH=d, AS_MIN_FREE_GB="0", AS_THREADS="1", AS_RAW_PRESET="map-ont", AS_RAW_READS=f"{d}/raw.fastq")
        for on in ("false", "true"):
            r = subprocess.run(["bash", f"{R}/stages/03_depth.sh"], env=dict(e, AS_RAW_DEPTH_EARLY=on), capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-800:]); self.assertEqual(os.path.exists(f"{d}/02_ont_map/raw.windows.tsv"), on == "true")
        self.assertEqual([round(float(r[3])) for r in self.table(f"{d}/02_ont_map/raw.windows.tsv")], [2, 4, 4, 2]); self.assertFalse([f for f in os.listdir(f"{d}/02_ont_map") if f.startswith("raw_vs")])
if __name__ == "__main__": unittest.main()
