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


if __name__ == "__main__": unittest.main()
