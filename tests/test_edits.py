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


class KeepJoins(Base):
    """100: a row in join_breaks.txt that holds a join the rule would break"""
    def go(self, *edits):
        """stage 04's own lines: the breaks they write"""
        src = open(f"{R}/stages/04_chains.sh").read(); blk = src[src.index("[ -s 08_final_chains/chains.agp ] || rm"):src.index("step 08_final_chains/chains.agp")]
        self.put("07_chains2/joins.verify.tsv", ("c1", 10, "u1+", "u2+", 9000, 30), ("c1", 20, "u3+", "u4+", 9000, 2), ("c2", 10, "u5+", "u6-", 9000, 50))
        self.put("07_chains2/joins.phase.tsv", *((c, x, a, b, 9000, v, *"......", 30000, 4, 0, 4) for c, x, a, b, v in (("c1", 10, "u1+", "u2+", "phased"), ("c1", 20, "u3+", "u4+", "unphased"), ("c2", 10, "u5+", "u6-", "reads_switch"))))
        os.makedirs(f"{self.w}/08_final_chains", exist_ok=True); self.put("edits/join_breaks.txt", "# comment", *edits)
        r = subprocess.run(["bash", "-c", 'set -euo pipefail; has_rows() { [ -s "$1" ] && grep -qv "^#" "$1"; }; PJ=07_chains2/joins.phase.tsv\n' + blk], cwd=self.w, capture_output=True, text=True)
        return r, open(f"{self.w}/08_final_chains/breaks.txt").read().splitlines()
    def test_stage04(self):
        self.assertEqual(self.go()[1], ["u3+ u4-", "u5+ u6+"]); self.assertEqual(self.go("u1+ u2-\twhy")[1], ["u3+ u4-", "u5+ u6+", "u1+ u2-"])
        r, b = self.go("keep u6+ u5+\t9 reads stay", "u1+ u2-\twhy"); self.assertEqual((r.returncode, b), (0, ["u3+ u4-", "u1+ u2-"]))      # either end first
        r, b = self.go("keep u5+ u6-\twhy"); self.assertEqual((r.returncode, b), (0, ["u3+ u4-", "u5+ u6+"])); self.assertIn("does nothing: keep u5+ u6-", r.stderr)
        r, _ = self.go("keep u5+ u6+"); self.assertNotEqual(r.returncode, 0); self.assertIn("no reason", r.stderr)
    def test_report(self):
        self.go("keep u5+ u6+\twhy", "keep u3+ u4-\twhy"); o, a = report.r_chains(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), {}); t = " ".join(o)
        self.assertIn("broken by rule, but for 1 kept", t); self.assertIn("broken by rule (D03): 0. Kept by edits/join_breaks.txt: c2 at 10.", t); self.assertFalse([x for x in a if "keep" in x])
        self.go("keep u5+ u6-\twhy"); o, a = report.r_chains(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), {}); self.assertIn("name", " ".join(x for x in a if "`keep` row in" in x)); self.assertIn("(D03): 1.", " ".join(o))


class SharedRows(Base):
    """101: with collapsed false no chain is shared, and the report and stage 08 say so"""
    def test_stage08_refuses(self):
        src = open(f"{R}/stages/08_bridges.sh").read(); blk = src[src.index("if ! collapsed && has_rows"):src.index("\nif has_rows edits/group_edits.tsv")]
        def go(collapsed, *rows):
            self.put("edits/group_edits.tsv", "#chain\taction\tvalue\treason", *rows)
            return subprocess.run(["bash", "-c", 'set -euo pipefail; has_rows() { [ -s "$1" ] && grep -qv "^#" "$1"; }; collapsed() { [ "$C" = true ]; }\n' + blk + "\necho on"], cwd=self.w, env=dict(os.environ, C=collapsed), capture_output=True, text=True)
        a, b = ("chain1", "shared_in", "g01,g02", "why"), ("chain2", "group", "g01", "it was shared before")
        for c, v, ok in (("false", (a, b), 0), ("true", (a, b), 1), ("false", (b,), 1), ("false", (), 1)): r = go(c, *v); self.assertEqual((r.returncode == 0, "on" in r.stdout), (bool(ok),) * 2)
        r = go("false", a, b); self.assertIn("chain1", r.stderr); self.assertNotIn("chain2", r.stderr); self.assertIn("`group` row", r.stderr)
    def test_report07(self):
        self.put("10_groups/groups.tsv", ("a", 900000, "g01"), ("b", 90000, "unassigned")); self.put("11_ont_chains/depth.windows.tsv", *(("b", k * 10000, k * 10000 + 10000, 60) for k in range(9)))
        for c, want, no in (("false", "is refused", "hub_depth.py"), ("true", "hub_depth.py", "is refused")):
            t = " ".join(report.r_group(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), dict(hap_depth=30, collapsed=c))[0]); self.assertIn("b (60x)", t); self.assertIn(want, t); self.assertNotIn(no, t)


if __name__ == "__main__": unittest.main()
