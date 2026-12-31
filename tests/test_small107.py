#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference tables whose script failed, in the reports of stages 07 and 09. Run: python3 tests/test_small107.py"""
import gzip, os, sys, tempfile, unittest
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


class Reports(Base):
    O = lambda self, *v: self.put("12_shared/order.tsv", *((g, i, c, o, 1000000, 9, 9, 9, "yes") for i, (g, c, o) in enumerate(v)))
    def test_empty_reference_tables(self):
        self.O(("g04", "chain2", "-")); self.put("12_shared/eval_order.txt"); o, _ = report.r_order(self.w, dict(ploidy=2, sample="s"), {}); self.assertTrue(any("eval_order.py failed" in x for x in o), o)
        self.put("12_shared/eval_order.txt", "g04 x", "collinear adjacent pairs: 1/2 = 0.500"); o, _ = report.r_order(self.w, dict(ploidy=2, sample="s"), {}); self.assertIn("Reference alarm: collinear adjacent pairs: 1/2 = 0.500", o)


if __name__ == "__main__": unittest.main()
