#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Names, labels and counts in the reports of stages 07, 10, 13 and 15, on made-up tables. Run: python3 tests/test_leftover.py"""
import gzip, os, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R]
from agentssembler import report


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


class AuditBreaks(Base):
    """a join of L and R with a 60 kb fill (or none); reads of 40 kb that stop on it"""
    def audit(self, fill, *reads, files=1):
        n = 100000; self.put("s.agp", ("c_h1", 1, n, 1, "W", "L", 1, n, "+"), *([("c_h1", n + 1, n + fill, 2, "W", "rf_1", 1, fill, "+")] if fill else []), ("c_h1", n + fill + 1, 2 * n + fill, 3, "W", "R", 1, n, "+"))
        self.put("rep.tsv", "#gap_id\tleft\tright\tmethod\tfilled\ttrim_left\ttrim_right\tfill_bp", ("c_h1:100001", "L+", "R+", "reads", "yes", 0, 0, fill))
        P = [self.put(f"a{k}.paf.gz", *((r, ql, qs, qe, "+", "c_h1", 2 * n + fill, ts, ts + qe - qs, qe - qs, qe - qs, 60, "tp:A:P", f"cg:Z:{qe - qs}=") for r, ql, qs, qe, ts in reads)) for k in range(files)]
        self.script("rawreads/audit_joins.py", "--agp", f"{self.w}/s.agp", "--paf", *P, "--report", f"raw={self.w}/rep.tsv", "--hapDepth", 30, "--out", f"{self.w}/o.tsv")
        H = open(f"{self.w}/o.tsv").readline().rstrip("\n").split("\t"); return dict(zip(H, self.rows("o.tsv")[0]))
    THRU = [(f"t{i}", 80000, 0, 80000, 90000) for i in range(2)]
    def test_chance_ends_over_a_long_fill(self):
        r = self.audit(60000, *self.THRU, *((f"b{i}", 40000, 0, 30000, 75000 + 9000 * i) for i in range(6)))   # six chimeric reads, 9 kb apart
        self.assertEqual((r["through"], r["breaks"], r["suggest"]), ("2", "1", "pass"))
    def test_reads_that_turn_away_at_one_place(self):
        for at in (100000, 130000, 160000):   # either edge of the fill, or a fault inside it
            with self.subTest(at): r = self.audit(60000, *self.THRU, *((f"b{i}", 40000, 0, 30000, at - 30000 - 100 * i) for i in range(4))); self.assertEqual((r["breaks"], r["suggest"]), ("4", "reads_break_here"))
    def test_reads_that_end_there(self):
        r = self.audit(0, *((f"t{i}", 40000, 0, 40000, 80000) for i in range(2)), *((f"e{i}", 30500, 0, 30000, 70000) for i in range(9)))   # 500 bp left over: the read's own end
        self.assertEqual((r["breaks"], r["suggest"]), ("0", "pass"))
    def test_read_that_folds_back_is_one(self):
        r = self.audit(0, ("t0", 80200, 0, 40000, 80000), ("t0", 80200, 40200, 80200, 80000)); self.assertEqual((r["through"], r["through_q20_clean"], r["suggest"]), ("1", "1", "under_2_clean_q20_reads"))
    def test_one_read_in_two_files_is_one(self):
        r = self.audit(0, ("t0", 40000, 0, 40000, 80000), ("b0", 40000, 0, 30000, 70000), files=2)
        self.assertEqual((r["through"], r["through_q20"], r["through_q20_clean"], r["breaks"], r["suggest"]), ("1", "1", "1", "1", "under_2_clean_q20_reads"))


class RawBeside(Base):
    """stage 15: raw reads of stage 13 beside the corrected ones"""
    H = "#scaffold\tfirst\tlast\tend_a\tend_b\toverlap\tt2\tt10\tp1\tp2\tx1\tx2\tflag"
    def lines(self, raw):
        self.put("16_validate/o.tsv", self.H, ("c_h1", 1, 9, "A+", "B-", 15000, 0, 0, 9, 9, 0, 0, "unspanned"), ("c_h2", 1, 9, "C+", "D-", 90000, 0, 0, 9, 9, 0, 0, "unspanned"))
        f = self.put("17_raw_reads/o.tsv", self.H, *raw); return report.overlap_join_reads(f"{self.w}/16_validate/o.tsv", "n", "corrected", f)[0][0]
    def test_overlap_joins(self):
        x = self.lines([("c_h1", 1, 9, "A+", "B-", 15000, 24, 9, 9, 9, 0, 0, "ok"), ("c_h2", 1, 9, "C+", "D-", 90000, 0, 0, 9, 9, 0, 0, "unspanned")])
        self.assertIn("A+|B- 15 kb: 0 through (24 raw)", x); self.assertIn("No corrected read reaches across A+|B-, but raw reads do", x); self.assertIn("No corrected read reaches across C+|D-, and no raw read: for those", x); self.assertNotIn("No read reaches", x)
    def test_without_raw_reads(self):
        x = self.lines([]); self.assertIn("No corrected read reaches across A+|B-, C+|D-: for those", x); self.assertNotIn("raw", x)
    def test_stage_13_keeps_its_words(self):
        self.lines([]); self.assertIn(" No read reaches across A+|B-, C+|D-", report.overlap_join_reads(f"{self.w}/16_validate/o.tsv", "n", "raw")[0][0])
    def test_weak_merged_join(self):
        self.put("16_validate/join_reads.tsv", ("c_h1", 500, "u1+", "u2-", 0, 0, 0, 0, 9, 9, "weak"), ("c_h1", 900, "u3+", "u4-", 1, 0, 0, 0, 9, 9, "weak"), *(("c_h1", 1000 + i, "v+", "w+", 20, 9, 9, 9, 9, 9, "ok") for i in range(30)))
        self.put("17_raw_reads/overlap_joins.merged.tsv", ("c_h1", 480, "u1+", "u2-", 37, 9, 4, 0, 9, 9, "ok")); a = report.weak_join_lines(self.w)[1][0]
        self.assertIn("u1+|u2- 0, 0 (raw reads: 37, 4)", a); self.assertIn("u3+|u4- 1, 0.", a)


class OnlyGroup(Base):
    def test_call_has_a_name(self):
        """x's Hi-C goes to chromosome A, which has one group"""
        self.put("g.tsv", "#chain\tlength\tgroup", ("a", 10**6, "g01"), ("b", 10**6, "g02"), ("b2", 10**6, "g03"), ("x", 10**5, "unassigned")); self.put("g.chroms.tsv", ("g01", "A"), ("g02", "B"), ("g03", "B"))
        self.put("r.gz", *[("x", 1, "a", 1, "ua")] * 40); self.put("u.gz"); self.put("al.tsv", "#"); self.put("rep.tsv", *((c, 1, 0) for c in ("a", "b", "b2", "x")))
        o = self.script("rescue/rescue_groups.py", f"{self.w}/g", *(f"{self.w}/{f}" for f in ("r.gz", "u.gz", "al.tsv", "rep.tsv")))
        self.assertEqual(self.rows("g.rescued.tsv")[0][:5], ["x", "100000", "A", "g01", "only_group"]); self.assertNotIn("None", o)


class LostSame(Base):
    """chain X = a + h (a 2x hub); its other exit leads through d to Y (unitigs t, 100 kb, and s, 50 kb), unplaced. Unitig p is written into both haplotypes."""
    def forks(self, *self_rows, pre=(("c_h1", "p"), ("c_h2", "p"))):
        self.put("c.agp", ("X", 1, 1000, 1, "W", "a", 1, 1000, "+"), ("X", 1001, 2000, 2, "W", "h", 1, 1000, "+"), ("Y", 1, 100000, 1, "W", "t", 1, 100000, "+"), ("Y", 100001, 150000, 2, "W", "s", 1, 50000, "-"), ("P", 1, 200000, 1, "W", "p", 1, 200000, "+"))
        self.put("g.gfa", "L\ta\t+\th\t+\t0M", "L\td\t+\th\t+\t0M", "L\ts\t-\td\t+\t0M"); self.put("cn.tsv", "#", *((u, n, 30, 0, 0, k) for u, n, k in (("h", 1000, 60), ("a", 1000, 30), ("d", 1000, 30), ("t", 100000, 30), ("s", 50000, 30))))
        self.put("gr.tsv", "#", ("X", 2000, "unassigned"), ("Y", 150000, "unassigned"), ("P", 200000, "unassigned")); self.put("ch.tsv", ("g01", "c1"))
        self.put("pl.tsv", "#", ("X", 2000, "unassigned", "c_h1", "placed:bridge"), ("Y", 150000, "unassigned", ".", "unplaced:no_group"), ("P", 200000, "unassigned", "c_h2", "placed:bridge")); self.put("cls.tsv", "#", ("X", 2000, 45), ("Y", 150000, 30))
        self.put("pre.agp", *((sc, 1, 200000, 1, "W", u, 1, 200000, "+") for sc, u in pre)); self.put("s.paf.gz", *self_rows)
        o = self.script("review/chain_forks.py", *(f"{self.w}/{f}" for f in ("c.agp", "g.gfa", "cn.tsv", "gr.tsv", "ch.tsv")), "--hap", 30, "--placement", f"{self.w}/pl.tsv", "--chainClass", f"{self.w}/cls.tsv", "--oneLo", 19, "--oneHi", 46, "--scaffolds", f"{self.w}/pre.agp", "--self", f"{self.w}/s.paf.gz")
        self.put("12_shared/chain_forks.tsv", o.rstrip("\n")); r = [l.split("\t") for l in o.splitlines()]; self.assertEqual((r[1][0], r[1][9]), ("LOST", "Y")); return r[1][17:]
    hit = staticmethod(lambda u, n, de=0.0, at=0: (u, n, 0, n, "+", "p", 200000, at, at + n, n, n, 0, "tp:A:P", f"de:f:{de}", f"cg:Z:{n}="))
    def alarm(self): return " ".join(report.r_arms(self.w, dict(sample="s", ploidy=2), {})[1])
    def test_both_haplotypes_hold_it(self):
        self.assertEqual(self.forks(self.hit("t", 100000), self.hit("s", 50000, at=120000)), ["c_h1:1.00,c_h2:1.00", "P:1.00", "1.0000", "."]); self.assertIn("X->Y (150 kb, every haplotype holds most of it: c_h1 1.00, c_h2 1.00)", self.alarm()); self.assertIn("a break gains only the part a scaffold lacks", self.alarm())
    def test_every_haplotype_but_not_all_of_it(self):
        """20 kb in the middle of Y, and 8 kb at its end, are nowhere"""
        self.assertEqual(self.forks(self.hit("t", 90000), ("s", 50000, 18000, 50000, "+", "p", 200000, 120000, 152000, 32000, 32000, 0, "tp:A:P", "de:f:0.0", "cg:Z:32000=")), ["c_h1:0.81,c_h2:0.81", "P:0.81", "1.0000", "90001-100000,132001-150000"])
        self.assertIn("X->Y (150 kb, every haplotype holds most of it: c_h1 0.81, c_h2 0.81; 28 kb on no scaffold)", self.alarm())
    def test_one_haplotype(self):
        self.assertEqual(self.forks(self.hit("t", 100000, 0.001), self.hit("s", 50000, at=120000), pre=[("c_h2", "p")])[::2], ["c_h2:1.00", "0.9993"]); self.assertIn("(150 kb, held by c_h2 1.00)", self.alarm()); self.assertNotIn("a break gains", self.alarm())
    def test_shares_are_given(self):
        """a homolog just under the line, or another chromosome's scaffold, is named as well"""
        f = lambda on: report.lost_same([*"." * 17, on, "P:1", "1", "."], 2)
        self.assertEqual(f("c12_h2:0.98,c12_h1:0.74"), ", held by c12_h2 0.98, c12_h1 0.74"); self.assertEqual(f("c5_h2:0.95,c1_h1:0.90"), ", held by c5_h2 0.95, c1_h1 0.90")
    def test_part_of_it_and_a_diverged_copy(self):
        self.assertEqual(self.forks(self.hit("t", 100000, 0.01), self.hit("s", 50000))[0], "c_h1:0.33"); self.assertIn("held by c_h1 0.33, 100 kb on no scaffold", self.alarm().replace(";", ","))
        self.assertEqual(self.forks(self.hit("t", 100000, 0.01)), [".", ".", ".", "1-150000"]); self.assertIn("(150 kb, no copy placed)", self.alarm())
    def test_old_table(self):
        self.put("12_shared/chain_forks.tsv", ("LOST", "X", ".", 1, 2, "h", 60, 60, "d", "Y", ".", "ungrouped", 1, 150000, 30, 60, 60)); self.assertIn("X->Y (150 kb).", self.alarm())


class PinnedNames(Base):
    """g01 = A (3 Mb) B (2 Mb) S (shared, 9 Mb); g02 = C, S. Names pinned on one writing of the order"""
    def names(self, order, pinned=None, groups=(("A", 3, "g01"), ("B", 2, "g01"), ("S.g01", 9, "g01"), ("C", 4, "g02"), ("S.g02", 9, "g02")), ref=False, more={}):
        self.put("g.tsv", "#", *((c, n * 10**6, g) for c, n, g in groups)); self.put("ch.tsv", ("g01", "c1"), ("g02", "c1")); self.put("o.tsv", "#", *((g, i, c[:-1], c[-1]) for g, v in order.items() for i, c in enumerate(v)))
        a = ["--groups", f"{self.w}/g.tsv", "--chroms", f"{self.w}/ch.tsv", "--order", f"{self.w}/o.tsv", "--out", f"{self.w}/n.tsv"]
        if ref:   # every chain runs forward on the reference as unitig u<chain>, A at 0, B at 4 Mb
            self.put("c.agp", *((c, 1, n * 10**6, 1, "W", "u" + c, 1, n * 10**6, "+") for c, n in (("A", 3), ("B", 2), *((c, v[1]) for c, v in more.items()))))
            self.put("r.paf.gz", *((("u" + c), n * 10**6, k * 500000, (k + 1) * 500000, "+", "ref1", 2 * 10**7, at + k * 500000, at + (k + 1) * 500000, 1, 1, 60, "tp:A:P") for c, n, at in (("A", 3, 0), ("B", 2, 4 * 10**6), *((c, v[1], v[0] * 10**6) for c, v in more.items())) for k in range(2 * n))); a += ["--agp", f"{self.w}/c.agp", "--paf", f"{self.w}/r.paf.gz"]
        if pinned: self.put("p.tsv", "#", *pinned); self.put("12_shared/names.check.tsv"); a += ["--pinned", f"{self.w}/p.tsv", "--check", f"{self.w}/12_shared/names.check.tsv"]
        self.script("auto_names.py", *a); return self.rows("n.tsv")
    O = {"g01": ["A+", "S.g01+", "B-"], "g02": ["C+", "S.g02-"]}; T = {"g01": ["B+", "S.g01-", "A-"], "g02": ["C+", "S.g02-"]}
    def test_column(self): self.assertEqual({r[0]: r[3] for r in self.names(self.O)}, {"g01": "A+,B-", "g02": "C+"})   # not the shared chain
    def test_flip_follows_the_order(self):
        pin = [("g01", "x_h1", "flip", "A+,B-"), ("g02", "x_h2", ".", "C+")]
        self.assertEqual([r[:3] for r in self.names(self.O, pin)], [["g01", "x_h1", "flip"], ["g02", "x_h2", "."]]); self.assertEqual(report.pinned_names(self.w), ([], []))
        n = self.names(self.T, pin); self.assertEqual(n, [["g01", "x_h1", ".", "A-,B+", "."], ["g02", "x_h2", ".", "C+", "."]]); o, al = report.pinned_names(self.w); self.assertIn("x_h1 (g01)", o[0]); self.assertEqual(al, [])
        self.assertEqual([r[4] for r in (self.names(self.T, n), self.rows("12_shared/names.check.tsv"))[1]], ["ok", "ok"])   # the written table can be pinned again
    def test_groups_renumbered(self):
        self.names({"g02": self.O["g01"], "g01": self.O["g02"]}, [("g01", "x_h1", ".", "A+,B-"), ("g02", "x_h2", ".", "C+")]); self.assertIn("x_h1 (g01, its chains are in g02)", report.pinned_names(self.w)[1][0])
    def test_file_without_the_column(self):
        pin = [("g01", "x_h1", "."), ("g02", "x_h2", ".")]
        self.assertEqual([r[:3] for r in self.names(self.T, pin)], [list(p) for p in pin]); self.assertEqual(report.pinned_names(self.w), ([], []))   # no reference: nothing to compare with
        self.assertEqual([r[:3] for r in self.names({**self.T, "g01": ["B-", "A-"]}, pin, ref=True)], [list(p) for p in pin]); al = report.pinned_names(self.w)[1]; self.assertEqual(len(al), 1); self.assertIn("x_h1 (g01)", al[0]); self.assertNotIn("x_h2", al[0])
    def pin(self, said, flip, *order, chains="A+,B+", **k):
        """g01 pinned with this flip and column 5, used on this order; names.tsv, the call, and the report"""
        n = self.names({**self.O, "g01": list(order)}, [("g01", "x_h1", flip, chains, *([said] if said else [])), ("g02", "x_h2", ".", "C+", ".")], **k); return n[0], self.rows("12_shared/names.check.tsv")[0][4], report.pinned_names(self.w)
    def test_flip_set_against_the_reference_follows_too(self):
        a = self.names({**self.O, "g01": ["A+", "B+"]}, ref=True)[0]; self.assertEqual(a[2:], [".", "A+,B+", "keep"])   # what the reference gives
        for f, g in (("flip", "."), (".", "flip")):
            with self.subTest(f): n, call, (out, al) = self.pin(a[4], f, "B-", "A-", ref=True); self.assertEqual((n[2:], call, al), ([g, "A-,B-", "flip"], "turned", [])); self.assertIn("x_h1 (g01)", out[0])
    def test_long_chain_turned_inside_the_order(self):
        """A (3 Mb) and B (2 Mb) were turned, but not D, E, F and H (8 Mb together): the reference gives the same direction as before"""
        R = {c: (6 + 3 * i, 2) for i, c in enumerate("DEFH")}; G = (("A", 3, "g01"), ("B", 2, "g01"), *((c, 2, "g01") for c in R), ("C", 4, "g02"))
        for f in ("flip", "."):
            with self.subTest(f): n, call, (out, al) = self.pin("keep", f, "A-", "B-", *(c + "+" for c in R), groups=G, ref=True, more=R); self.assertEqual((n[2:], call, out), ([f, "A+,B+", "keep"], "unclear", [])); self.assertIn("x_h1 (g01)", al[0])
    def test_column_5_missing(self):
        """nothing says what the reference gave: a flip that it gives now is left, and the alarm names both readings"""
        n, call, (_, al) = self.pin(None, "flip", "B-", "A-", ref=True); self.assertEqual((n[2], call), ("flip", "unclear")); self.assertIn("set against the reference", al[0])
    def test_chains_that_are_gone(self):
        for ref in (True, False):
            with self.subTest(ref): n, call, (_, al) = self.pin("keep", ".", "B-", "A-", chains="Z+", ref=ref); self.assertEqual((n[2], call), (".", "gone")); self.assertIn("x_h1 (g01)", al[0]); self.assertNotIn("no `chains` column", al[0])
        self.assertEqual(self.pin("keep", ".", "A+", "B+", chains="Z+", ref=True)[1], "ok")   # the reference gives what it gave
    def test_builder_reads_four_columns(self):
        for f in ("build_scaffolds.py", "review/tel_ends.py"): self.assertIn('split("\\t")[:3]; names[g] = n', open(f"{R}/scripts/{f}").read())


if __name__ == "__main__": unittest.main()
