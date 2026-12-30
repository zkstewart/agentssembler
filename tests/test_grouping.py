#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""What puts a chain on a chromosome, on made-up tables: the Hi-C allele rescue, foreign sequence, Hi-C pile-ups. Run: python3 tests/test_grouping.py"""
import gzip, os, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report


class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt", 1) if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def rows(self, name): return [l.rstrip("\n").split("\t") for l in open(f"{self.w}/{name}") if l[0] != "#"]
    def script(self, name, *a, stdin=None):
        r = subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], input=stdin, capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-900:]); return r


class Rescue(Base):
    """chain x (100 kb) is loose; its allele al is on chromosome A, and B and C are others. Each has two haplotypes of 1 Mb. The columns
    chrom_by, own_allele_links and graph_to describe the call; they never change it"""
    def rescue(self, pairs, links=(), partners=("al",), alen=400000, dove=()):
        C = [("al", alen, "g01"), ("a1", 10**6 - alen, "g01"), ("a2", 10**6, "g02"), ("b1", 10**6, "g03"), ("b2", 10**6, "g04"), ("c1", 10**6, "g05"), ("c2", 10**6, "g06"), ("x", 10**5, "unassigned"), ("free", 10**5, "unassigned"), ("sh", 10**5, "shared")]
        self.put("10_groups/groups.tsv", "#chain\tlength\tgroup", *C); self.put("10_groups/groups.shared.tsv", "#", ("sh", 10**5, "A", 9, "g01,g02", "."))
        self.put("10_groups/groups.chroms.tsv", *((f"g0{i + 1}", "AABBCC"[i]) for i in range(6)))
        self.put("al.tsv", "#", *(("x", y, 90000 if y == "al" else 7000, 90000 if y == "al" else 7000, .001) for y in partners)); self.put("rep.tsv", *((c[0], 1, 0) for c in C))
        self.put("r.gz", *(r for y, n in pairs.items() for r in [("x", 1, y, 1, "ua")] * n)); self.put("u.gz"); self.put("el.tsv", "#", *links); self.put("dv.tsv", "#", *(("x", 0, 80000, y, 0, 80000, 0) for y in dove))
        self.script("rescue/rescue_groups.py", f"{self.w}/10_groups/groups", *(f"{self.w}/{f}" for f in ("r.gz", "u.gz", "al.tsv", "rep.tsv")), "--endLinks", f"{self.w}/el.tsv", "--dovetails", f"{self.w}/dv.tsv")
        q = {r[0]: r for r in self.rows("10_groups/groups.rescued.tsv")}.get("x"); return q and (q[2], q[8], int(q[5]), int(q[9]))
    def said(self): return " ".join(report.rescue_alarms(self.w))
    def test_own_allele_is_no_witness(self):
        # 100 pairs with its own allele, and the rest lead to B: named as following the allele, and said in the report
        self.assertEqual(self.rescue({"al": 100, "b1": 9, "b2": 5, "c1": 8}), ("A", "allele_follows", 100, 100))
        self.assertIn("1 chain placed by the Hi-C allele rescue only follows its allele", self.said()); self.assertIn("x (100 kb, A, 100 of 100 pairs", self.said())
    def test_other_pairs_against_the_call(self):
        # the other pairs name B by themselves: the chain stays, under a name of its own, and is raised
        self.assertEqual(self.rescue({"al": 200, "b1": 50, "b2": 30, "c1": 10}), ("A", "hic_against", 200, 200)); self.assertIn("name another chromosome", self.said())
    def test_a_few_background_pairs_do_not_outvote_hundreds(self):
        self.assertEqual(self.rescue({"al": 300, "a1": 200, "a2": 250, "c1": 12}, partners=("al", "a1", "a2"))[:3], ("A", "hic_against", 750))
        self.assertEqual(self.rescue({"al": 60, "b1": 300, "c1": 10, "c2": 2}, partners=("al", "b1"))[:3], ("B", "hic_against", 300))
    def test_other_pairs_lead_there_too(self): self.assertEqual(self.rescue({"al": 100, "a1": 40, "a2": 44, "b1": 50}), ("A", "hic_leads", 184, 100)); self.assertEqual(self.said(), "")
    def test_one_pair_is_no_lead(self): self.assertEqual(self.rescue({"al": 200, "a2": 1})[1], "allele_follows"); self.assertEqual(self.rescue({"al": 200, "a2": 8})[1], "hic_leads")
    def test_dovetail_partner_is_no_witness(self): self.assertEqual(self.rescue({"a2": 100, "b1": 4}, partners=(), dove=("a2",))[:2], ("A", "allele_follows"))
    def test_graph_is_said_and_moves_nothing(self):
        p = {"al": 100, "b1": 9, "b2": 5, "c1": 8}; L = lambda y, n: ("x+", y + "-", 0, "NA", n)
        for links, to in (([], "."), ([L("c1", 20000)], "C"), ([L("c1", 20000), L("free", 20000)], "C,?"), ([L("c1", 20000), L("sh", 20000)], "A,C"), ([L("c1", 2000)], ".")):
            self.assertEqual(self.rescue(p, links)[:2], ("A", "allele_follows")); self.assertEqual({r[0]: r for r in self.rows("10_groups/groups.rescued.tsv")}["x"][10], to)
            self.assertEqual("graph links to C" in self.said(), to[0] == "C")
    def test_few_pairs(self):
        self.assertEqual(self.rescue({"a1": 7, "a2": 6, "b1": 6})[:2], ("A", "few")); self.assertIn("so few pairs", self.said())
        self.assertEqual(self.rescue({"a1": 70, "a2": 60, "b1": 60})[:2], ("A", "hic"))


class Foreign(Base):
    """twelve 1 Mb chains of the genome at one haplotype's depth, and n loose ones, 1.8 Mb together"""
    def table(self, gc, depth, links=(), n=12, ploidy=2, step=.002):
        import random
        r = random.Random(1); seq = lambda n, g: "".join(r.choices("GCAT", (g / 2, g / 2, (1 - g) / 2, (1 - g) / 2), k=n)); C = [(f"own{i}", 10**6, 30, .34 + .002 * i) for i in range(12)] + [(f"odd{i}", 1800000 // n, 30 * depth, gc + step * i) for i in range(n)]
        fa = self.put("c.fa", *(x for c, n, d, g in C for x in (">" + c, seq(20000, g)))); self.put("cl.tsv", "#", *((c, n, d, 0, 0, 0, "specific") for c, n, d, g in C)); self.put("rep.tsv", "#", *((c, n, 0) for c, n, d, g in C))
        self.put("al.tsv", "#", *((f"own{i}", f"own{i + 1}", 9 * 10**5, 9 * 10**5, .01) for i in range(0, 12, 2))); self.put("el.tsv", "#", *links); os.makedirs(f"{self.w}/10_groups", exist_ok=True)
        o = self.script("review/foreign_chains.py", fa, *(f"{self.w}/{f}" for f in ("cl.tsv", "rep.tsv", "al.tsv", "10_groups/foreign.tsv")), "--hap", 30, "--ploidy", ploidy, "--endLinks", f"{self.w}/el.tsv").stdout; self.put("10_groups/foreign.txt", o)
        self.put("10_groups/groups.tsv", "#", *((c, n, "g01" if c == "odd3" else "unassigned") for c, n, d, g in C)); v = [r[4] for r in self.rows("10_groups/foreign.tsv")]; return v.count("foreign"), v.count("unclear")
    def said(self): return " ".join(report.foreign_alarm(self.w))
    def test_foreign(self): self.assertEqual(self.table(.45, .15), (12, 0)); self.assertIn("12 chains, 1.8 Mb, are probably another organism's", self.said()); self.assertIn("odd3 g01", self.said()); self.assertIn("Nothing was left out", self.said())
    def test_same_gc_is_unclear(self): self.assertEqual(self.table(.35, .15), (0, 12)); self.assertNotIn("probably another", self.said())
    def test_few_chains_are_unclear(self):   # the middle half of one to seven chains says little: an ordinary chain lies outside the genome's half of the time
        for n in (1, 2, 7): self.assertEqual(self.table(.45, .15, n=n), (0, n))
        self.assertEqual(self.table(.45, .15, n=8), (8, 0))
    def test_own_chain_among_them(self):   # one of the list has the genome's GC: it is not named with the rest
        self.assertEqual(self.table(.37, .15, step=.006, n=20), (17, 3)); self.assertIn("3 more", self.said())
    def test_one_copy_at_ploidy_1(self): self.assertEqual(self.table(.45, .48, ploidy=1), (0, 0)); self.assertEqual(self.table(.45, .48), (12, 0)); self.assertEqual(self.table(.45, .15, ploidy=1), (12, 0))
    def test_a_chromosome_without_homolog_is_not_listed(self): self.assertEqual(self.table(.45, 1), (0, 0)); self.assertEqual(self.said(), "")
    def test_linked_chains_are_not_loose(self): self.assertEqual(self.table(.45, .15, [("odd0+", "own0-", 0, "NA", 9000)] + [(f"odd{i}+", f"odd{i + 1}-", 0, "NA", 9000) for i in range(6)]), (0, 0))   # five are left, under 1 Mb


class PileUp(Base):
    """pairs with an end that is one base repeated: counted by the base the machine called, never dropped"""
    def sam(self, i, r, c, p, cig, q, c2, p2, rev=0): return "\t".join(map(str, (f"r{i}", (65 if r == 1 else 129) + rev, c, p, 5, cig, c2, p2, 0, q, "*", "NM:i:0"))) + "\n"
    def pairs(self, P): s = ("ACGTTGCA" * 13)[:101]; return self.script("hic_pairs.py", stdin="".join(self.sam(i, 1, "a", 5040031, c, q, "b", 7 + i, v) + self.sam(i, 2, "b", 7 + i, "101M", s, "a", 5040031) for i, (c, q, v) in enumerate(P)))
    def said(self, o): self.put("09_hic_map/pairs.log", o.stderr); return " ".join(report.one_base_line(self.w))
    def test_reads_without_signal(self):
        s = ("ACGTTGCA" * 13)[:101]; g = "G" * 101; t = s[:63] + "G" * 38; u = "C" * 60 + s[:41]
        # all G; the same on the other strand; ordinary; an ordinary read with a tail of G, clipped; one clipped before; one laid down by its tail alone
        o = self.pairs([("38M63S", g, 0), ("38M63S", "C" * 101, 16), ("101M", s, 0), ("63M38S", t, 0), ("60S41M", u, 0), ("63S38M", t, 0)])
        self.assertEqual(len(o.stdout.splitlines()), 6); self.assertIn("one_base=3 one_base_G=3 ", o.stderr); self.assertIn("one_base_top=a:5040000:3:G", o.stderr)
        t = self.said(o); self.assertIn("3 of 6 (50.00%)", t); self.assertIn("read as G", t); self.assertIn("3 within 1 kb of a:5,040,000", t); self.assertIn("mean nothing", t)
        os.remove(f"{self.w}/09_hic_map/pairs.log"); self.assertEqual(report.one_base_line(self.w), [])
    def test_a_true_run_of_another_base(self):
        o = self.pairs([("101M", "A" * 101, 0)] * 5 + [("101M", "C" * 101, 0)]); self.assertIn("one_base=6 one_base_G=0 ", o.stderr); self.assertIn("one_base_top=a:5040000:5:A", o.stderr)
        t = self.said(o); self.assertIn("6 of 6", t); self.assertNotIn("mean nothing", t); self.assertIn("run of A", t)


if __name__ == "__main__": unittest.main()
