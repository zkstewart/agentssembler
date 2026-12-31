#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Edits that do what the person means: rows that do nothing say so, a chain taken out of the order is out before the search, and chains left out of a build are named. Run: python3 tests/test_edits.py"""
import gzip, os, re, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
def script(name, *a): return subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True)
class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        """a table under the work directory: rows of columns, or whole lines"""
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def rows(self, name): return [l.split("\t") for l in open(f"{self.w}/{name}").read().splitlines() if l and l[0] != "#"]


class JoinDecisions(Base):
    """99: a row in join_decisions.tsv for a join that is not made any more"""
    def go(self, cand, *dec):
        W = lambda u, o="+": ("s", 1, 100, 1, "W", u, 1, 100, o); G = ("s", 1, 10, 1, "U", 10, "scaffold", "yes", "p"); f = lambda v: [G if u == "-" else W(u) for u in v]
        self.put("pre.agp", *f("a-b-c-d")); self.put("cand.agp", *f(cand)); self.put("dec.tsv", *dec)
        return script("apply_join_decisions.py", *(f"{self.w}/{x}" for x in ("cand.agp", "pre.agp", "dec.tsv", "o.agp", "15_final_raw/join_decisions.applied.tsv")))
    def test_open_gap_is_done(self):
        os.makedirs(f"{self.w}/15_final_raw"); r = self.go("a-bc-d", ("s", "a", "b", "why 1"), ("s", "b", "c", "why 2")); self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual([x[5] for x in self.rows("o.agp")], ["a", "10", "b", "10", "c", "10", "d"]); self.assertEqual([x[3:] for x in self.rows("15_final_raw/join_decisions.applied.tsv")], [["open_already", "why 1"], ["reopened", "why 2"]])
        t = " ".join(report.r_apply(self.w, {}, {})[0]); self.assertIn("1 of 2 rows", t); self.assertIn("s a|b.", t); self.assertNotIn("s b|c", t)
        r = self.go("d-cb-a", ("s", "a", "b", "why 1")); self.assertEqual(r.returncode, 0, r.stderr)                 # the scaffold turned since
    def test_a_slip_still_stops(self):
        os.makedirs(f"{self.w}/15_final_raw")
        for row in (("s", "a", "x", "why"), ("s", "b", "a2", "why")): self.assertNotEqual(self.go("a-bc-d", row).returncode, 0)
        self.assertIn("not found", self.go("acbd", ("s", "a", "b", "why")).stderr)


if __name__ == "__main__": unittest.main()
