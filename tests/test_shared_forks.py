#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A group in which nothing can be ordered (order_count.py and the stages after it), and collapsed chains shared at a fork of the graph (place_cores.py). Run: python3 tests/test_shared_forks.py"""
import os, sys, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from agentssembler import report
from test_ordering import CC, Base as Orders


@CC
class EmptyGroup(Orders):
    LAY = [[("a", "+", 9, 0), ("b", "-", 3, 50_000), ("c", "+", 8, 50_000)]]
    def work(self):
        """group g00 can be ordered; m and n, in g01, have no link, no telomere and no pair"""
        self.genome(self.LAY, .05, .12, 2)
        for f, x in (("groups", ("g01",)), ("fai", ())):
            with open(f"{self.w}/{f}", "a") as o: o.writelines("\t".join((c, "50000", *x)) + "\n" for c in "mn")
    def test_count(self):
        """its chains are listed as not ordered, with or without homologs and threads; the other group's order is what it was"""
        self.genome(self.LAY, .05, .12, 2); self.count(); was = self.rows("o"); self.work(); self.put("al", "#", ("a", 0, 900000, "m", 0, 50000, 0.01, "+"))
        for more in (("--threads", 2), ("--threads", 1), ("--alleleBlocks", f"{self.w}/al", "--proposalsOut", f"{self.w}/p")):
            self.count(*more); o = self.rows("o"); self.assertEqual([r for r in o if r[0] == "g00"], was); self.assertEqual([(r[1], r[2], r[-1]) for r in o if r[0] == "g01"], [(".", "m", "unplaced_in_group"), (".", "n", "unplaced_in_group")])
            self.assertEqual([r[1:5] for r in self.rows("d") if r[0] == "g01"], [["m", ".", "unplaced", "unplaced_in_group"], ["n", ".", "unplaced", "unplaced_in_group"]]); self.assertFalse([r for f in "rjf" for r in self.rows(f) if "g01" in r])
    def test_search(self):
        """the other ordering method lists them the same way"""
        self.work(); self.script("hic_order.py", *(f"{self.w}/{x}" for x in ("groups", "p.gz", "fai", "s")), "--minWithin", 1); self.assertEqual([(r[1], r[2], r[-1]) for r in self.rows("s") if r[0] == "g01"], [(".", "m", "unplaced_in_group"), (".", "n", "unplaced_in_group")])
    def test_later(self):
        """stages 09 to 11: an alarm names the group; the builder writes the other scaffold and lists the group's chains as unplaced"""
        self.work(); self.count(); L = [x[:2] for x in self.rows("groups")]; self.put("12_shared/order.tsv", *("\t".join(x) for x in self.rows("o")))
        a, = [x for x in report.r_order(self.w, dict(sample="s", ploidy=2), {})[1] if "no scaffold" in x]; self.assertIn("1 group has no chain that can be ordered", a); self.assertIn("g01 (2 chains, 0.1 Mb)", a)
        self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in L)); self.put("chroms", ("g00", "c0"), ("g01", "c0")); self.put("u.fa", *(x for c, n in L for x in (">u" + c, "ACGT" * (int(n) // 4)))); self.put("none", "#"); self.put("st", *((c, n, 9e5, 9e5) for c, n in L))
        self.script("auto_names.py", "--groups", f"{self.w}/groups", "--chroms", f"{self.w}/chroms", "--out", f"{self.w}/names", "--order", f"{self.w}/o")
        self.script("build_scaffolds.py", "--order", f"{self.w}/o", "--agp", f"{self.w}/agp", "--links", f"{self.w}/none", "--choices", f"{self.w}/none", "--stats", f"{self.w}/st", "--names", f"{self.w}/names", "--unitigs", f"{self.w}/u.fa", "--minConf", 20, "--minWithin", 0, "--out", f"{self.w}/b")
        with open(f"{self.w}/b.fasta") as f: self.assertEqual(len([l for l in f if l[0] == ">"]), 1)
        with open(f"{self.w}/b.unplaced.fasta") as f: self.assertEqual({l[1:].split()[0].split("_")[-1] for l in f if l[0] == ">"} & {"m", "n"}, {"m", "n"})


del Orders
if __name__ == "__main__": unittest.main()
