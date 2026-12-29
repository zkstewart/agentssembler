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
    """chain x (100 kb) is loose; its allele al is on chromosome A, and B and C are others. Each has two haplotypes of 1 Mb"""
    def rescue(self, pairs, links=(), alen=400000):
        self.put("10_groups/groups.tsv", "#chain\tlength\tgroup", ("al", alen, "g01"), ("a1", 10**6 - alen, "g01"), ("a2", 10**6, "g02"), ("b1", 10**6, "g03"), ("b2", 10**6, "g04"), ("c1", 10**6, "g05"), ("c2", 10**6, "g06"), ("x", 10**5, "unassigned"))
        self.put("10_groups/groups.chroms.tsv", *((f"g0{i + 1}", "AABBCC"[i]) for i in range(6)))
        self.put("al.tsv", "#", ("x", "al", 90000, 90000, .001)); self.put("rep.tsv", *((c, 1, 0) for c in ("al", "a1", "a2", "b1", "b2", "c1", "c2", "x")))
        self.put("r.gz", *(r for y, n in pairs.items() for r in [("x", 1, y, 1, "ua")] * n)); self.put("u.gz"); self.put("el.tsv", "#", *links)
        self.script("rescue/rescue_groups.py", f"{self.w}/10_groups/groups", *(f"{self.w}/{f}" for f in ("r.gz", "u.gz", "al.tsv", "rep.tsv")), "--endLinks", f"{self.w}/el.tsv")
        q = {r[0]: r for r in self.rows("10_groups/groups.rescued.tsv")}.get("x"); return q and (q[2], q[3], q[8], int(q[9]))
    def test_own_allele_is_no_witness(self):
        # 100 pairs with its own allele, and the rest lead to B: named as following the allele, and said in the report
        self.assertEqual(self.rescue({"al": 100, "b1": 9, "b2": 5, "c1": 8}), ("A", "g02", "allele_follows", 100))
        t = " ".join(report.rescue_alarms(self.w)); self.assertIn("1 chain placed by the Hi-C allele rescue only follows its allele", t); self.assertIn("x (100 kb, A, 100 of 100 pairs", t)
    def test_other_pairs_decide(self):
        # without the allele B wins outright; with it A does
        self.assertEqual(self.rescue({"al": 200, "b1": 50, "b2": 30, "c1": 10}), ("B", "g03", "hic", 0))
    def test_other_pairs_lead_there_too(self): self.assertEqual(self.rescue({"al": 100, "a1": 12, "a2": 14, "b1": 20}), ("A", "g02", "hic_leads", 100)); self.assertEqual(report.rescue_alarms(self.w), [])
    def test_graph_over_allele(self):
        p = {"al": 100, "b1": 9, "b2": 5, "c1": 8}; L = lambda y, n: ("x+", y + "-", 0, "NA", n)
        self.assertEqual(self.rescue(p, [L("c1", 20000)])[::2], ("C", "graph"))
        self.assertEqual(self.rescue(p, [L("c1", 20000), L("b1", 20000)])[::2], ("A", "allele_follows"))   # links to two others say nothing
        self.assertEqual(self.rescue({"a1": 60, "a2": 60, "c1": 5}, [L("c1", 20000)])[::2], ("A", "hic"))   # Hi-C of its own stands
    def test_few_pairs(self):
        self.assertEqual(self.rescue({"a1": 7, "a2": 6, "b1": 6})[::2], ("A", "few")); self.assertIn("so few pairs", report.rescue_alarms(self.w)[0])
        self.assertEqual(self.rescue({"a1": 70, "a2": 60, "b1": 60})[::2], ("A", "hic"))


if __name__ == "__main__": unittest.main()
