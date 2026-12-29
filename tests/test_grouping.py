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
    """twelve 1 Mb chains of the genome at one haplotype's depth, and twelve loose ones of 150 kb"""
    def table(self, gc, depth, links=()):
        import random
        r = random.Random(1); seq = lambda n, g: "".join(r.choices("GCAT", (g / 2, g / 2, (1 - g) / 2, (1 - g) / 2), k=n)); C = [(f"own{i}", 10**6, 30, .34 + .002 * i) for i in range(12)] + [(f"odd{i}", 150000, 30 * depth, gc + .002 * i) for i in range(12)]
        fa = self.put("c.fa", *(x for c, n, d, g in C for x in (">" + c, seq(20000, g)))); self.put("cl.tsv", "#", *((c, n, d, 0, 0, 0, "specific") for c, n, d, g in C)); self.put("rep.tsv", "#", *((c, n, 0) for c, n, d, g in C))
        self.put("al.tsv", "#", *((f"own{i}", f"own{i + 1}", 9 * 10**5, 9 * 10**5, .01) for i in range(0, 12, 2))); self.put("el.tsv", "#", *links); os.makedirs(f"{self.w}/10_groups", exist_ok=True)
        o = self.script("review/foreign_chains.py", fa, *(f"{self.w}/{f}" for f in ("cl.tsv", "rep.tsv", "al.tsv", "10_groups/foreign.tsv")), "--hap", 30, "--endLinks", f"{self.w}/el.tsv").stdout; self.put("10_groups/foreign.txt", o)
        self.put("10_groups/groups.tsv", "#", *((c, n, "g01" if c == "odd3" else "unassigned") for c, n, d, g in C)); return {r[4] for r in self.rows("10_groups/foreign.tsv")}, len(self.rows("10_groups/foreign.tsv"))
    def test_foreign(self):
        self.assertEqual(self.table(.45, .15), ({"foreign"}, 12)); t = report.foreign_alarm(self.w, True); self.assertIn("12 chains, 1.8 Mb, are probably another organism's", t[0]); self.assertIn("are in a group now (odd3 g01)", t[0])
    def test_same_gc_is_unclear(self): self.assertEqual(self.table(.35, .15), ({"unclear"}, 12)); self.assertIn("Nothing was set aside", report.foreign_alarm(self.w, True)[0])
    def test_a_chromosome_without_homolog_is_not_listed(self): self.assertEqual(self.table(.45, 1), (set(), 0)); self.assertEqual(report.foreign_alarm(self.w, True), [])
    def test_linked_chains_are_not_loose(self): self.assertEqual(self.table(.45, .15, [("odd0+", "own0-", 0, "NA", 9000)] + [(f"odd{i}+", f"odd{i + 1}-", 0, "NA", 9000) for i in range(6)]), (set(), 0))   # five are left, under 1 Mb
    def test_rescue_leaves_them_out(self):
        self.put("f.tsv", "#", ("x", 10**5, .5, .1, "foreign")); a = [f"{self.w}/{f}" for f in ("g", "r.gz", "u.gz", "al.tsv", "rep.tsv")]
        for more, n in (((), 1), (("--setAside", f"{self.w}/f.tsv"), 0)):
            self.put("g.tsv", ("a", 10**6, "g01"), ("b", 10**6, "g02"), ("x", 10**5, "unassigned")); self.put("g.chroms.tsv", ("g01", "A"), ("g02", "B")); self.put("al.tsv", "#"); self.put("rep.tsv", "#"); self.put("u.gz"); self.put("r.gz", *[("x", 1, "a", 1, "ua")] * 50)
            self.script("rescue/rescue_groups.py", *a, *more); self.assertEqual(len(self.rows("g.rescued.tsv")), n)

    def test_joint_leaves_them_out(self):
        C = [(f"c{k}h{h}{i}", k, h) for k in range(3) for h in (0, 1) for i in range(3)] + [(f"f{i}", 9, 0) for i in range(3)]; f = lambda *x: [f"{self.w}/{y}" for y in x]
        self.put("fai", *((c, 5 * 10**6) for c, *_ in C)); self.put("al", "#", *((f"c{k}h0{i}", f"c{k}h1{i}", 4 * 10**6, 4 * 10**6, .01) for k in range(3) for i in range(3)))
        self.put("links", *((a, b, 3000 if (k, h) == (q, z) else 900 if k == q else 300) for x, (a, k, h) in enumerate(C) for b, q, z in C[:x])); self.put("aside", "#", *((c, 5 * 10**6, .5, .1, "foreign") for c, k, _ in C if k == 9))
        for more, n in (((), 7), (("--setAside", *f("aside")), 6)):
            t = self.script("group_joint.py", *f("links", "al", "fai", "g"), "--chroms", 3, "--ploidy", 2, *more).stdout; G = {r[0]: r[2] for r in self.rows("g.tsv")}; self.assertEqual(len(set(G.values()) - {"unassigned"}), n); self.assertEqual(G["f0"] == "unassigned", n == 6)
        self.assertIn("# set aside: 3 chains, 15.0 Mb", t); self.assertEqual({r[6] for r in self.rows("g.margins.tsv") if r[0][0] == "f"}, {"set_aside"})


class PileUp(Base):
    def test_one_base_reads_are_counted(self):
        sam = lambda i, r, c, p, cig, q, c2, p2: "\t".join(map(str, (f"r{i}", 65 if r == 1 else 129, c, p, 5, cig, c2, p2, 0, q, "*", "NM:i:0"))) + "\n"; s = ("ACGTTGCA" * 13)[:101]; g = "G" * 101; t = s[:63] + "G" * 38; u = "C" * 60 + s[:41]
        P = [("38M63S", g), ("101M", s), ("63M38S", t), ("60S41M", u), ("63S38M", t)]   # all G; ordinary; an ordinary read with a tail of G, clipped; one clipped before; one laid down by its tail alone
        o = self.script("hic_pairs.py", stdin="".join(sam(i, 1, "a", 5040031, c, q, "b", 7 + i) + sam(i, 2, "b", 7 + i, "101M", s, "a", 5040031) for i, (c, q) in enumerate(P)))
        self.assertEqual(len(o.stdout.splitlines()), 5); self.assertIn("kept=5", o.stderr); self.assertIn("one_base=2 ", o.stderr); self.assertIn("one_base_top=a:5040000:2", o.stderr)
        self.put("09_hic_map/pairs.log", o.stderr); self.assertIn("2 of 5 (40.00%), 2 of them within 1 kb of a:5,040,000", report.one_base_line(self.w)[0]); os.remove(f"{self.w}/09_hic_map/pairs.log"); self.assertEqual(report.one_base_line(self.w), [])


if __name__ == "__main__": unittest.main()
