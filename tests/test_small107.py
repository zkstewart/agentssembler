#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A graph link the builder takes before a path the reads favour (direct_or_path.py, stages 08 to 11), and reference tables that failed. Run: python3 tests/test_small107.py"""
import gzip, os, random, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
import direct_or_path
MM = os.environ.get("MINIMAP2") or shutil.which("minimap2"); SK = os.environ.get("SEQKIT") or shutil.which("seqkit")
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt", 1) if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def rows(self, name): return [l.rstrip("\n").split("\t") for l in open(f"{self.w}/{name}") if l[0] != "#"]


class Counts(Base):
    """A and B overlap by 6 kb; p overlaps A by 12 kb and B by 14 kb and holds 20 kb of its own, so the link cuts that out. p is written backwards"""
    def make(self, link=6000):
        g = random.Random(3); s = lambda n: "".join(g.choices("ACGT", k=n)); end = s(link); a = s(60000 - link) + end; b = end + s(60000 - link)
        own = s(20000); p = a[-12000:] + own + b[:14000]
        self.way = {"link": a + b[link:], "path": a + own + b}
        self.put("c.fa", ">A", a, ">B", rc(b), ">p", rc(p)); self.put("l.tsv", ("A+", "B+", 0, "NA", link), ("A+", "p+", 0, "NA", 12000), ("B+", "p-", 0, "NA", 14000))
        self.put("b.tsv", ("A+", "B+", "yes", "p-", len(p), 6000)); self.put("r.tsv", ("A+", "B+", "yes", "p-", 9, 9, 0, len(p), "."))
        return a, b, p
    def run_it(self, *more, seqkit=SK, **reads):
        rng = random.Random(4); fa = []; paf = []
        for way, n in reads.items():
            s = self.way[way]
            for i in range(n):
                x = 38000 + (len(s) - 96000) * i // max(n - 1, 1); q = s[x:x + 20000]; name = f"{way}{i}"; fa += [">" + name, q if rng.random() < .5 else rc(q)]; paf.append((name, 20000, 0, 20000, "+", "A", 60000, 40000, 60000, 1, 1, 60))
        self.put("reads.fa", *fa); self.put("m.paf.gz", *paf); w = self.w
        return subprocess.run([sys.executable, f"{R}/scripts/direct_or_path.py", f"{w}/b.tsv", f"{w}/l.tsv", f"{w}/c.fa", f"{w}/m.paf.gz", f"{w}/reads.fa", f"{w}/d", "--ranked", f"{w}/r.tsv", "--out", f"{w}/o.tsv",
                               "--minimap2", MM or "none", "--seqkit", seqkit or "none", *more], capture_output=True, text=True)
    def test_both_ways_are_written_right(self):
        a, b, p = self.make(); ov = {frozenset(r[:2]): int(r[4]) for r in self.rows("l.tsv")}; seqs = direct_or_path.sequences(f"{self.w}/c.fa", {"A", "B", "p"})
        (d, i), (t, (j, k)), spans = direct_or_path.write_out(seqs, ov, "A+", "B+", 6000, ["p-"], 30000)
        self.assertIn(d, self.way["link"]); self.assertIn(t, self.way["path"]); self.assertEqual((len(t) - len(d), d[:i[0]], t[:j], t[k:]), (26000, a[-42000:], a[-42000:], b[:44000]))
        self.assertEqual(dict(spans), {"A": (18000, 60000), "B": (16000, 60000), "p": (0, 46000)})
    @unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
    def test_reads_name_the_way_they_came_from(self):
        self.make()
        for way in ("link", "path"):
            with self.subTest(way):
                r = self.run_it(**{way: 16}); self.assertEqual(r.returncode, 0, r.stderr); o = self.rows("o.tsv")[0]; self.assertEqual(o[:6] + o[12:], ["A+", "B+", "6000", "p-", "46000", "26000", way])
                n = [int(x) for x in o[6:9]]; self.assertTrue(n[0] == 0 < min(n[1:]) if way == "path" else n[0] > 0 == max(n[1:]), n)
    def test_pairs_are_named_when_the_mapping_fails(self):
        self.make(); r = self.run_it(seqkit="/no/seqkit", link=2); self.assertNotEqual(r.returncode, 0); self.assertEqual(self.rows("o.tsv")[0], ["A+", "B+", "6000", "p-", "46000", "26000"] + ["."] * 7)
    def test_short_links_cuts_and_other_groups_are_no_pair(self):
        for what in ("short", "cut", "other"):
            with self.subTest(what):
                self.make(4999 if what == "short" else 6000); more = ()
                if what == "cut": more = ("--cutLinks", self.put("cut.tsv", ("A+", "B+", "u1")))
                if what == "other": self.put("b.tsv", ("A+", "B+", "no", "p-", 46000, 6000))
                r = self.run_it(*more, seqkit="/no/seqkit"); self.assertEqual((r.returncode, self.rows("o.tsv")), (0, []), r.stderr)
    def test_favours(self):
        for v, x in (((0, 3, 3), "path"), ((0, 9, 2), "few"), ((5, 9, 10), "both"), ((5, 10, 10), "path"), ((6, 3, 9), "link"), ((2, 2, 2), "few")): self.assertEqual(direct_or_path.favours(*v), x, v)


class Reports(Base):
    O = lambda self, *v: self.put("12_shared/order.tsv", *((g, i, c, o, 1000000, 9, 9, 9, "yes") for i, (g, c, o) in enumerate(v)))
    def table(self, *r): self.put("13_scaffold/bridges/direct.tsv", "#end_a", *r)
    ROW = ("chain1-", "chain2-", 5549, "chain3-,chain8+", 189127, 60657, 1, 21, 27, 3, 24, 31, "path")
    def test_alarm_names_the_edit(self):
        self.table(self.ROW); [self.put(f"{x}/groups.tsv", ("chain1", 9, "g04"), ("chain2", 9, "g04")) for x in ("10_groups", "12_shared")]; self.O(("g04", "chain2", "-"), ("g04", "chain1", "+")); o, a = report.passed_paths(self.w)
        self.assertEqual((o, len(a)), ([], 1)); [self.assertIn(x, a[0]) for x in ("chain1- to chain2- in g04: link 5,549 bp", "60.7 kb longer", "1 over the link, 21 and 27 on the path", "`chain3<TAB>group<TAB>with:chain1<TAB>reason`, `chain8<TAB>group<TAB>with:chain1<TAB>reason`")]
    def test_the_edit_puts_the_chain_beside_an_end_an_edit_moved(self):
        # with: means the group at stage 07: it may name only an end that no edit moved
        L = {"chain1": 9, "chain2": 9, "chain3": 9, "chain8": 9, "chain5": 9}
        for one, two, want in (("g04", "g04", "with:chain1"), ("unassigned", "g04", "with:chain2"), ("g01", "g04", "with:chain2"), ("unassigned", "g01", "g04"), ("g01", "unassigned", "g04")):
            with self.subTest(one=one, two=two):
                was = {"chain1": one, "chain2": two, "chain3": "unassigned", "chain8": "unassigned", "chain5": "g04"}; self.put("10_groups/groups.tsv", *((c, n, was[c]) for c, n in L.items())); self.put("10_groups/groups.chroms.tsv", ("g01", "c1"), ("g04", "c2"))
                E = [f"{c}\tgroup\tg04\tmoved" for c in ("chain1", "chain2") if was[c] != "g04"]; self.put("12_shared/groups.tsv", *((c, n, "g04" if c in ("chain1", "chain2") else was[c]) for c, n in L.items()))
                self.table(self.ROW); self.O(("g04", "chain2", "-"), ("g04", "chain1", "+")); a = report.passed_paths(self.w)[1][0]; self.assertIn(f"`chain3<TAB>group<TAB>{want}<TAB>reason`", a)
                e = self.put("e.tsv", *E, *(x.replace("<TAB>", "\t") for x in a.split("`") if "<TAB>group<TAB>" in x)); r = subprocess.run([sys.executable, f"{R}/scripts/apply_group_edits.py", f"{self.w}/10_groups/groups", e, f"{self.w}/final"], capture_output=True, text=True)
                self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual({x[0]: x[2] for x in self.rows("final.tsv")}, dict.fromkeys(L, "g04")); self.assertEqual(self.rows("final.with_moved.tsv"), [])
    def test_a_hand_made_link_over_a_ranked_path_is_listed(self):
        self.put("13_scaffold/bridges/choices.tsv", ("chain1-", "chain2-", "yes", "chain3-", 27, 8, 8, 67288, "."), ("chain1-", "chain2-", "no", "chain4-", 1, 0, 0, 9, ".")); self.O(("g04", "chain2", "-"), ("g04", "chain1", "+"))
        self.put("12_shared/order_links.tsv", ("chain1-", "chain2-", "bridge")); self.assertEqual(report.passed_paths(self.w), ([], []))
        self.put("12_shared/order_links.tsv", ("chain1-", "chain2-", "bridge"), ("chain2-", "chain1-", "overlap:4396")); o, a = report.passed_paths(self.w); self.assertEqual((len(o), a), (1, []))
        for x in ("chain1- to chain2- in g04", "4,396 bp", "path chain3- (67 kb)", "27 and 8 reads"): self.assertIn(x, o[0])
        J = self.put("j.tsv", ("chr1_h1", 5, "chain2-", "chain1+", "direct", 4396, 0, ".", ".", ".", ".")); self.assertEqual(report.passed_paths(self.w, J, "09_order"), ([], []))
        self.table(self.ROW); o, a = report.passed_paths(self.w); self.assertEqual((o, len(a)), ([], 1))   # the graph has the link too: counted, and named once
    def test_only_neighbours_joined_there(self):
        self.table(self.ROW)
        for v in ([("g04", "chain2", "+"), ("g04", "chain1", "+")], [("g04", "chain2", "-"), ("g04", "chain9", "+"), ("g04", "chain1", "+")], [("g04", "chain2", "-"), ("g05", "chain1", "+")]):
            self.O(*v); self.assertEqual(report.passed_paths(self.w), ([], []))
        self.put("12_shared/order.left_out.tsv", ("chain9", 9)); self.O(("g04", "chain2", "-"), ("g04", "chain9", "+"), ("g04", "chain1", "+")); self.assertEqual(len(report.passed_paths(self.w)[1]), 1)   # the builder leaves chain9 out
    def test_no_alarm_where_reads_do_not_favour_the_path(self):
        self.O(("g04", "chain2", "-"), ("g04", "chain1", "+"))
        for x in ("link", "both", "few", "."):
            self.table(self.ROW[:6] + (".",) * 6 + (x,) if x == "." else self.ROW[:-1] + (x,)); o, a = report.passed_paths(self.w); self.assertEqual((len(o), a), (1, []), x)
        self.assertIn("reads not counted", o[0])
    def test_copies_in_two_haplotypes(self):
        self.table(self.ROW); self.put("12_shared/groups.tsv", ("chain1.g04", 9, "g04"), ("chain1.g07", 9, "g07")); two = [("g04", "chain2.g04", "-"), ("g04", "chain1.g04", "+")]
        self.O(*two); self.assertIn("`chain3<TAB>group<TAB>g04<TAB>", report.passed_paths(self.w)[1][0])
        self.O(*two, ("g07", "chain1.g07", "-"), ("g07", "chain2.g07", "+")); a = report.passed_paths(self.w)[1]; self.assertEqual(len(a), 1); self.assertIn("in g04 and g07", a[0]); self.assertIn("`chain3<TAB>shared_in<TAB>g04,g07<TAB>", a[0])
    def test_a_build_names_only_what_is_new(self):
        self.table(self.ROW); [self.put(f"{x}/groups.tsv", ("chain1", 9, "g04")) for x in ("10_groups", "12_shared")]; J = self.put("j.tsv", ("chr1_h1", 5, "chain2-", "chain1+", "direct", 5549, 0, ".", ".", ".", ".")); self.O(("g04", "chain2", "-"), ("g04", "chain1", "+"))
        self.assertEqual(report.passed_paths(self.w, J, "09_order"), ([], [])); self.O(("g04", "chain2", "+"), ("g04", "chain1", "+"))
        a = report.passed_paths(self.w, J, "09_order")[1]; self.assertEqual(len(a), 1); self.assertIn("in chr1_h1", a[0]); self.assertIn("with:chain1", a[0]); self.assertEqual(report.passed_paths(self.w, J, J), ([], []))
    def test_empty_reference_tables(self):
        self.O(("g04", "chain2", "-")); self.put("12_shared/eval_order.txt"); o, _ = report.r_order(self.w, dict(ploidy=2, sample="s"), {}); self.assertTrue(any("eval_order.py failed" in x for x in o), o)
        self.put("12_shared/eval_order.txt", "g04 x", "collinear adjacent pairs: 1/2 = 0.500"); o, _ = report.r_order(self.w, dict(ploidy=2, sample="s"), {}); self.assertIn("Reference alarm: collinear adjacent pairs: 1/2 = 0.500", o)


if __name__ == "__main__": unittest.main()
