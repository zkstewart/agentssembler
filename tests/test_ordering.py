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


@CC
class Counts(Base):
    LAY = [[("a", "+", 9, 0), ("b", "-", 3, 50_000), ("c", "+", 8, 5_000_000)], [("x", "+", 9, 0), ("y", "+", 7, 50_000)]]     # an array of 5 Mb is missing between b's start and c's
    def test_gap_in_scored_orders(self):
        """gap:N sets two chains N bp apart; the default gap changes nothing, and the true distance scores best"""
        self.genome(self.LAY, .05); G = (20_000, 5_000_000, 30_000_000); self.put("q", *((f"d{g}", "g00", f"a+,b-,gap:{g},c+") for g in G), ("plain", "g00", "a+,b-,c+"))
        self.script("order_count.py", *(f"{self.w}/{x}" for x in ("groups", "p.gz", "fai", "s")), "--kernelDir", self.w, "--scoreOrders", f"{self.w}/q"); s = {r[0]: float(r[3]) for r in self.rows("s")}
        self.assertAlmostEqual(s["d20000"], s["plain"], delta=2); self.assertEqual(max(G, key=lambda g: s[f"d{g}"]), 5_000_000)
    def rdna(self, *ends):
        """order, table and flags with these ends in ribosomal DNA"""
        self.put("ends", "#", *ends); v = self.count("--rdnaEnds", f"{self.w}/ends", "--rdnaJoins", f"{self.w}/rj"); return v, self.rows("rj"), [r[1] for r in self.rows("f") if r[1].startswith("rdna")]
    def test_rdna(self):
        """ends in one array are tried with megabases missing between: a better order is proposed, never applied; ends that cannot be one array are not tried"""
        self.genome(self.LAY, .05, .12, 2); true = ("a+,b-,c+", "c-,b+,a-"); was = self.count(); o = open(f"{self.w}/o").read(); j = open(f"{self.w}/j").read(); self.assertNotIn(",".join(was), true)
        v, (r,), f = self.rdna(("b-", 9, 0), ("c-", 0, 9)); self.assertEqual((v, open(f"{self.w}/o").read(), open(f"{self.w}/j").read(), f), (was, o, j, ["rdna_proposal"]))
        self.assertEqual((r[0], set(r[1:3])), ("g00", {"b-", "c-"})); self.assertIn(r[5], true); self.assertGreaterEqual(float(r[4]), 10); self.assertIn(int(r[3]), (1_000_000, 2_000_000, 4_000_000, 8_000_000))
        d = [x for x in self.rows("d") if "rdna_proposal" in x[4]]; self.assertTrue(d); self.assertEqual({x[3] for x in d}, {"review"})      # the junctions it would undo
        for e in ((("b+", 0, 9), ("c-", 9, 0)), (("b-", 0, 9), ("c-", 0, 9))):                # b's other end, and the right end with its genes reading the other way
            _, t, f = self.rdna(*e); self.assertNotIn("rdna_proposal", f); self.assertFalse([x for x in t if float(x[4]) >= 10])
    def test_rdna_two_arrays(self):
        """an end that already faces the other side of an array is not tried with a third end"""
        self.genome([[("a", "+", 9, 0), ("b", "+", 5, 3_000_000), ("c", "+", 7, 50_000), ("e", "+", 9, 3_000_000)], self.LAY[1]], .02, .6, 3); self.assertIn(self.count(), (["a+", "b+", "c+", "e+"], ["e-", "c-", "b-", "a-"]))
        self.assertEqual(self.rdna(("a+", 9, 0), ("b-", 0, 9), ("c+", 9, 0), ("e-", 0, 9))[1:], ([], [])); self.assertEqual(self.rdna(("a+", 9, 0), ("b-", 0, 9), ("e-", 0, 9))[1:], ([], []))
    def test_rdna_edit_scored(self):
        """an order edit that takes the proposal is scored with the megabases it was proposed with, so it shows the gain and not a loss"""
        self.genome(self.LAY, .05, .12, 2); _, (r,), _ = self.rdna(("b-", 9, 0), ("c-", 0, 9)); D = self.w; self.put("ed", "#", (".", "order", "g00", r[5], ".", "why")); gain = {}
        self.script("apply_order_edits.py", f"{D}/ed", f"{D}/o", f"{D}/groups", f"{D}/fin", f"{D}/gfin")
        for k, more in (("with", [f"{D}/rj"]), ("without", [])):
            self.script("review/order_edit_check.py", f"{D}/o", f"{D}/fin", f"{D}/links", f"{D}/groups", f"{D}/{k}", *more); self.script("order_count.py", *(f"{D}/{x}" for x in ("groups", "p.gz", "fai", "s")), "--endLinks", f"{D}/links", "--kernelDir", D, "--scoreOrders", f"{D}/{k}.orders.tsv")
            s = {x[0]: float(x[3]) for x in self.rows("s")}; gain[k] = s["edited"] - s["raw"]
        self.assertGreater(gain["with"], 10); self.assertGreater(gain["with"], gain["without"] + 10); self.assertIn(f"gap:{r[3]}", open(f"{D}/with.orders.tsv").read().splitlines()[1]); self.assertNotIn("gap:", open(f"{D}/with.orders.tsv").read().splitlines()[0])
    def test_rdna_report(self):
        """the report names the ready-made row until the group has an order edit"""
        os.makedirs(f"{self.w}/12_shared"); self.put("12_shared/order_flags.tsv", "#", ("g1", "rdna_proposal", "a+ and b-, x")); say = lambda: [x for x in report.count_report(self.w)[1] if "g1: a+ and b-" in x]
        a, = say(); self.assertIn("order_proposals.edits.tsv", a); os.makedirs(f"{self.w}/edits"); self.put("edits/order_edits.tsv", "#", (".", "order", "g1", "a+,b+", ".", "why")); self.assertEqual(say(), [])


class Rdna(Base):
    def test_ends(self):
        """the ends of chains in ribosomal DNA, with the copies that read towards the end first"""
        m = "GTAGTCATATGCTTGTCTC"; s = "ACGT" * 300 + (m + "A" * 21) * 3; self.put("c.fa", ">c1", s, ">c2", "ACGT" * 300); self.put("c.fa.fai", ("c1", len(s), 4, len(s), len(s) + 1), ("c2", 1200, len(s) + 9, 1200, 1201)); self.put("g", "#", ("c1.g01", 1, "g01"), ("c1.g02", 1, "g02"), ("c2", 1, "g01"))
        self.assertEqual(self.script("review/rdna_edges.py", "--ends", f"{self.w}/g", f"{self.w}/c.fa", "--window", 400).splitlines()[1:], ["c1+\t3\t0"])


class Search(Base):
    def test_turned_block(self):
        """hic_order.py: a junction a homolog contradicts is not confirmed by pairs that the run turned round has as well"""
        L = {"A": 3_000_000, "B": 1_500_000, "C": 3_000_000, "Z": 9_000_000}; r = np.random.default_rng(1); D = self.w
        near = lambda c, end, n: [int(x) if end == "-" else L[c] - int(x) for x in r.integers(1000, 400_000, n)]
        self.put("g", "#", *((c, n, "g02" if c == "Z" else "g01") for c, n in L.items())); self.put("fai", *L.items()); self.put("t", "#"); self.put("l", "#"); self.put("ord", "#", *(("g01", i + 1, c, "+", L[c], 0, 9, 9, "no") for i, c in enumerate("ABC")), ("g02", 1, "Z", "+", L["Z"], 0, 9, 9, "."))
        self.put("cal", ("ratio_q10", .2), ("ratio_q50", .5), ("ratio_q90", .9), ("bg", 0)); self.put("bl", "#", ("A", 0, 3_000_000, "Z", 0, 3_000_000, 0, "+"), ("B", 0, 1_500_000, "Z", 3_000_000, 4_500_000, 0, "-"), ("C", 0, 3_000_000, "Z", 4_500_000, 7_500_000, 0, "+"))
        for other, want in ((30, "no"), (6, "yes")):
            P = [(c, x, c, y) for c, e in ("A+", "B-", "B+", "C-") for x, y in zip(near(c, e, 100), near(c, e, 100))] + [("A", x, "B", y) for x, y in zip(near("A", "+", 28), near("B", "-", 28))] + [("A", x, "B", y) for x, y in zip(near("A", "+", other), near("B", "+", other))]
            P += [("Z", int(x), "Z", int(min(x + d, L["Z"]))) for x, d in zip(r.integers(1, L["Z"], 3000), 10 ** r.uniform(3, 6.8, 3000))]; self.put("p.gz", *P)
            log = subprocess.run([sys.executable, f"{R}/scripts/hic_order.py", f"{D}/g", f"{D}/p.gz", f"{D}/fai", f"{D}/o", "--orderIn", f"{D}/ord", "--endLinks", f"{D}/l", "--telomeres", f"{D}/t", "--alleleBlocks", f"{D}/bl", "--calibration", f"{D}/cal", "--junctionsOut", f"{D}/j"], capture_output=True, text=True)
            self.assertEqual(log.returncode, 0, log.stderr[-900:]); j, = [x for x in self.rows("j") if x[2:4] == ["A+", "B-"]]; self.assertEqual((j[7], j[11]), ("28", want)); self.assertIn("either way round" if want == "no" else "Hi-C confirms", [l for l in log.stderr.splitlines() if "CONTRADICTED g01: A|B" in l][0])


class Joins(Base):
    def look(self, order, links=()):
        self.put("fai", *((c, 900_000) for c in "ABCD")); self.put("o", "#", *(("g1", i + 1, c[0], c[1], 1) for i, c in enumerate(order))); self.put("l", "#", *links); self.put("g", "#", *((c, 9, "g1" if c in "AB" else "g2") for c in "ABCD"))
        self.put("e", "#", ("B-", "s-", 0, "NA", 9000)); self.put("b", "#", ("A+", "C+", "no", "s+,t-", 9, 9000)); self.put("dv", "#", ("A", 800_000, 900_000, "B", 0, 100_000, 0.0, "+"))
        D = self.w; self.script("review/written_twice.py", *(f"{D}/{x}" for x in "ole"), f"{D}/fai", "--dovetails", f"{D}/dv", "--proposals", f"{D}/12_shared/overlap_joins.edits.tsv", "--turns", f"{D}/12_shared/order_turns.tsv", "--groups", f"{D}/g", "--bridges", f"{D}/b")
        return self.rows("12_shared/overlap_joins.edits.tsv"), self.rows("12_shared/order_turns.tsv")
    def test_ready_made(self):
        """a ready-made join names the free chain of the other group that the graph leads to; one that has a neighbour of its own is not named"""
        os.makedirs(f"{self.w}/12_shared"); (p,), t = self.look(["A+", "B+"]); self.assertEqual((p[:3], t), (["A+", "B-", "overlap:100000"], [])); self.assertIn("CHECK: the graph leads from A+ to C+ in g2", p[3]); self.assertTrue(any("other haplotype's chain: A+ B-" in x for x in report.r_order(self.w, {}, {})[1]))
        (p,), _ = self.look(["A+", "B+"], [("C+", "D-", "direct")]); self.assertNotIn("CHECK", p[3]); self.assertFalse(any("other haplotype's chain" in x for x in report.r_order(self.w, {}, {})[1]))
    def test_turns(self):
        """neighbours that would share their ends if one were turned"""
        os.makedirs(f"{self.w}/12_shared"); p, t = self.look(["A+", "B-"]); self.assertEqual((p, t), ([], [["g1", "A+", "B-", "100000", "B", "sequence"]])); self.assertTrue(any("g1 A+|B-, 100 kb with B turned" in x for x in report.r_order(self.w, {}, {})[1]))
        self.assertEqual(self.look(["A+", "B-"], [("A+", "B+", "direct")])[1], [])


if __name__ == "__main__": unittest.main()
