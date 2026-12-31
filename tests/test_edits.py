#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Edits that do what the person means: rows that do nothing say so, a chain taken out of the order is out before the search, and chains left out of a build are named. Run: python3 tests/test_edits.py"""
import gzip, os, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from agentssembler import report
from test_ordering import draw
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
        for row in ("keep\tu5+ u6+\twhy", "Keep  u5+  u6+\twhy", "  keep u6+ u5+\twhy"): r, b = self.go(row, " u1+  u2- \twhy"); self.assertEqual((r.returncode, b), (0, ["u3+ u4-", "u1+ u2-"]), row)       # a tab for a space, a capital, spaces
        for row in ("keep u5+\tu6+\twhy", "u1+\tu2-\twhy", "hold u5+ u6+\twhy", "u1 u2\twhy"): r, _ = self.go(row); self.assertNotEqual(r.returncode, 0, row); self.assertIn("not two unitig ends", r.stderr)      # it was a break of that name
    def test_report(self):
        self.go("keep u5+ u6+\twhy", "keep u3+ u4-\twhy"); o, a = report.r_chains(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), {}); t = " ".join(o)
        self.assertIn("broken by rule, but for 1 kept", t); self.assertIn("broken by rule (D03): 0. Kept by edits/join_breaks.txt: c2 at 10.", t); self.assertFalse([x for x in a if "keep" in x])
        self.go("Keep\tu5+ u6+\twhy"); self.assertIn("(D03): 0. Kept", " ".join(report.r_chains(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), {})[0]))
        self.go("keep u5+ u6-\twhy"); o, a = report.r_chains(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), {}); self.assertIn("name", " ".join(x for x in a if "`keep` row in" in x)); self.assertIn("(D03): 1.", " ".join(o))
    def test_trial(self):
        """stage 05 does not propose to break what D03 kept: such a join is tested by Hi-C like one the reads leave open"""
        import collections, phase_trial as pt
        self.put("t", ("c2", 10, "u5+", "u6-", 9000, "reads_switch", *"......", 30000, 4, 0, 4), ("c2", 20, "u6-", "u7+", 9000, "reads_switch", *"......", 30000, 4, 0, 4)); self.put("a", *(("c", k * 10 + 1, k * 10 + 10, k + 1, "W", u, 1, 10, o) for k, (u, o) in enumerate((("u5", "+"), ("u6", "-"), ("u7", "+")))))
        self.put("k", "# x", "keep u6+ u5+\twhy"); go = lambda *k: [j.verdict for j in pt.open_joins(f"{self.w}/t", f"{self.w}/a", *k)]; self.assertEqual(go(), ["reads_switch"] * 2); self.assertEqual(go(f"{self.w}/k"), ["kept", "reads_switch"])
        J = list(pt.open_joins(f"{self.w}/t", f"{self.w}/a", f"{self.w}/k")); f = lambda g: [r[-1] for r in pt.call(J, ["a", "b", "d"], dict.fromkeys("abd", 10 ** 6), g, dict(g1="c0", g2="c0"), dict.fromkeys("abd", 99.), collections.defaultdict(lambda: collections.defaultdict(dict)), 3, 100000)]
        self.assertEqual(f(dict(a="g1", b="g1", d="g1")), ["same", "break"]); self.assertEqual(f(dict(a="g1", d="g2")), ["between", "break"])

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
        self.put("10_groups/groups.tsv", ("a", 900000, "g01"), ("b", 90000, "unassigned"), ("p", 90000, "unassigned"), ("t", 90000, "unassigned")); self.put("11_ont_chains/depth.windows.tsv", *((c, k * 10000, k * 10000 + 10000, 60) for c in "bpt" for k in range(9)))
        self.put("10_groups/end_links.tsv", ("a+", "b-", 0, "NA", 9000), ("b+", "a-", 1, "NA", 800), ("a+", "p-", 0, "NA", 9000), ("a-", "p+", 4, "NA", 0), ("a+", "t-", 0, "NA", 9000), ("a-", "t+", 0, "NA", 9000)); self.put("16_validate/telomeres.chains.tsv", ("t", 90000, 0, 9, "-T"))
        for c, want, no in (("false", "is refused", "hub_depth.py"), ("true", "hub_depth.py", "is refused")):
            t = " ".join(report.r_group(self.w, dict(sample="s", chromosomes=1, ploidy=3, inputs={}), dict(hap_depth=30, collapsed=c))[0]); self.assertIn("b (60x)", t); self.assertIn(want, t); self.assertNotIn(no, t)
            if c == "false": self.assertIn("leave these unassigned: p (60x).", t); self.assertIn("with a `group` row: b (60x), t (60x).", t)      # a path is written in every haplotype it joins; a tip or a telomere's end is not one


class OutBeforeTheSearch(Base):
    """104: a chain that order_edits.tsv takes out is out before the search, in both methods"""
    LAY = [[("a", "+", 4, 0), ("c", "-", 3, 0), ("d", "+", .4, 0), ("e", "+", 3, 0)], [("x", "+", 4, 0), ("y", "+", 3, 0)]]
    def genome(self):
        P = draw(self.LAY, .05, .5, 1); self.put("12_shared/pairs.tsv.gz", *P); L = {c: int(m * 1e6) for v in self.LAY for c, _, m, _ in v}; n = {c: 0 for c in L}
        for x, _, y, _ in P: n[x] += x == y
        self.G = [(c, L[c], f"g0{g + 1}") for g, v in enumerate(self.LAY) for c, *_ in v]; self.put("12_shared/groups.tsv", "#chain\tlength\tgroup", *self.G); self.put("12_shared/chains.fasta.fai", *((c, x, 0, 60, 61) for c, x in L.items()))
        self.put("12_shared/chain_stats.tsv", "#", *((c, L[c], round(n[c] / L[c] * 1e6)) for c in L)); self.put("12_shared/chains.agp", *((c, 1, L[c], 1, "W", "u" + c, 1, L[c], "+") for c in L))
        for f in ("graph.bridges.tsv", "telomeres.tsv"): self.put("12_shared/" + f, "#")
        self.put("12_shared/end_links.tsv", ("x+", "y-", 9, 9, 9000))
        self.put("10_groups/final.chroms.tsv", ("g01", "c0"), ("g02", "c1")); os.makedirs(f"{self.w}/12_broken"); os.makedirs(f"{self.w}/edits")
    def stage(self, method):
        e = {f"AS_{k}": v for k, v in dict(WORK=self.w, REPO=R, ORDER_METHOD=method, PLOIDY="1", COLLAPSED="false", HOMOLOG_ORDER="false", THREADS="1", LINK_BONUS="20000", TEL_BONUS="20000", MIN_WITHIN="1", BLIND_LLR="20", MINIMAP2="x/m", SAMTOOLS="x/s", SEQKIT="x/s").items()}
        r = subprocess.run(["bash", f"{R}/stages/09_order.sh"], env=dict(os.environ, **e), capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-900:]); return self.rows("12_shared/order.tsv")
    def reset(self):
        for f in os.listdir(f"{self.w}/12_shared"):
            if f.startswith(("order", "by_chrom")): p = f"{self.w}/12_shared/{f}"; shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    def both(self, method):
        """an unplace row gives what the chain unassigned in the groups gives, and an order made before the row was written is made again"""
        self.genome(); H = "#chain\taction\tgroup\twhere\torientation\treason"; first = self.stage(method); self.assertIn("d", [r[2] for r in first])
        self.put("edits/order_edits.tsv", H, ("d", "unplace", "g01", ".", ".", "a spare copy")); row = self.stage(method); self.assertNotIn("d", [r[2] for r in row]); self.assertIn(["d", "400000", "unassigned"], self.rows("12_shared/groups.edited.tsv"))
        self.reset(); self.put("edits/order_edits.tsv", H); self.put("12_shared/groups.tsv", "#", *((c, n, "unassigned" if c == "d" else x) for c, n, x in self.G)); self.assertEqual(self.stage(method), row)
        self.assertFalse(os.path.exists(f"{self.w}/12_shared/groups.edited.tsv"))                      # left from the row, it kept the chain out of the tails and names
        return first, row
    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_count(self): a, b = self.both("count"); self.assertNotEqual([r[6:8] for r in a if r[2] == "e"], [r[6:8] for r in b if r[2] == "e"])      # its neighbour's confidence is worked out without it
    def test_search(self): self.both("search")
    def test_rows(self):
        """a chain put at a group's end leaves the group it was in, and an order row written when a chain was still there passes over it"""
        self.put("g", "#h", *((c, 10, "g1" if c in "abc" else "g2") for c in "abcxy")); self.put("o", "#h", *((g, k, c, "+", 10, 5, 9, 9, "no") for g, k, c in (("g1", 1, "a"), ("g1", 2, "b"), ("g1", 3, "c"), ("g2", 1, "x"), ("g2", 2, "y"))))
        self.put("e", "#h", (".", "order", "g1", "c-,b+,a+", ".", "why"), ("b", "append", "g2", ".", "-", "why"), ("x", "unplace", ".", ".", ".", "why"))
        r = script("apply_order_edits.py", *(f"{self.w}/{f}" for f in ("e", "o", "g", "oo", "go"))); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual([(r[0], r[1], r[2] + r[3]) for r in self.rows("oo")], [("g1", "1", "c-"), ("g1", "2", "a+"), ("g2", "1", "y+"), ("g2", "2", "b-")])
        r = script("apply_order_edits.py", "--takeOut", *(f"{self.w}/{f}" for f in ("e", "g", "gs"))); self.assertEqual([x[0] for x in self.rows("gs") if x[2] == "unassigned"], ["b", "x"])


class LeftOut(Base):
    """104: the chains that a build leaves out, with the rule, and what an edit changed"""
    def test_builder(self):
        """the table before the names are known, and of the build: the same chains"""
        C = "ABCDE"; self.put("u.fa", *(x for c in C for x in (f">u{c}", "ACGT" * 5000))); self.put("c.agp", *((c, 1, 20000, 1, "W", "u" + c, 1, 20000, "+") for c in C)); self.put("l.tsv", ("B+", "C-", 0, 0, 6000)); self.put("n.tsv", ("g1", "chr1_h1", "keep"))
        self.put("o.tsv", *(("g1", k + 1, c, "+", 20000, 9, 50, q, "no") for k, (c, q) in enumerate(zip("ABCD", (90, 3, 4, 2.6)))), ("g1", ".", "E", ".", 20000, 1, ".", ".", "unplaced_in_group")); self.put("s.tsv", *((c, 20000, 900 if c == "A" else 5) for c in C)); self.put("ch.tsv", "#")
        a = [x for f, k in (("o.tsv", "order"), ("c.agp", "agp"), ("l.tsv", "links"), ("ch.tsv", "choices"), ("s.tsv", "stats")) for x in ("--" + k, f"{self.w}/{f}")] + ["--minConf", 20]
        r = script("build_scaffolds.py", *a, "--leftOutOnly", f"{self.w}/t"); self.assertEqual(r.returncode, 0, r.stderr); t = self.rows("t"); self.assertEqual([(x[0], x[3], x[4], x[5], x[8]) for x in t], [("B", "hic_not_decisive", "3", "20", "1"), ("C", "hic_not_decisive", "4", "20", "1"), ("D", "hic_not_decisive", "2.6", "20", "0"), ("E", "too_few_pairs", ".", ".", "0")])
        r = script("build_scaffolds.py", *a, "--names", f"{self.w}/n.tsv", "--unitigs", f"{self.w}/u.fa", "--out", f"{self.w}/b"); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(self.rows("b.left_out.tsv"), t); self.assertEqual(sorted(x[0] for x in self.rows("b.placement.tsv") if x[4].startswith("unplaced")), list("BCDE"))
        self.assertNotEqual(script("build_scaffolds.py", *a, "--out", f"{self.w}/b").returncode, 0)
    def test_report(self):
        order = lambda *v: [("g1", k + 1, c, "+", n, 9, 50, q, "no") for k, (c, n, q) in enumerate(v)]; out = lambda c, n, q: (c, n, "g1", "hic_not_decisive", q, 500, 25, 727, 0)
        self.put("12_shared/groups.tsv", ("big", 1450000, "g1"), ("spare", 150000, "g1"), ("small", 50000, "g1"), ("back", 200000, "g1")); self.put("12_shared/order.tsv", *order(("big", 1450000, 2.6), ("small", 50000, 1), ("back", 200000, 900))); self.put("12_shared/order.left_out.tsv", out("big", 1450000, 2.6), out("small", 50000, 1))
        say = lambda: report.left_out(self.w, "12_shared/order.left_out.tsv", "s"); o, a = say(); self.assertEqual(a, []); self.assertEqual(len(o), 1); self.assertIn("big 1.45 Mb in g1: its place has confidence 3, 500 needed", o[0]); self.assertNotIn("small", o[0])      # no run before
        self.put("archive/20260101_000000/12_shared/pre/s.placement.tsv", ("big", 1, "g1", "n", "unplaced:hic_not_decisive")); A = "archive/20260102_000000/12_shared/"
        self.put(A + "order.tsv", *order(("big", 1450000, 5412), ("small", 50000, 900), ("spare", 150000, 900), ("back", 200000, 5))); self.put(A + "order.left_out.tsv", out("back", 200000, 5))
        o, a = say(); t = " ".join(o); self.assertEqual(len(a), 1); self.assertIn("big 1.45 Mb", a[0]); self.assertNotIn("small", a[0]); self.assertIn("in no group's order now: spare 0.15 Mb", t); self.assertIn("placed now: back 0.20 Mb", t)
        self.put("13_scaffold/s.graph.left_out.tsv", out("big", 1450000, 2.6)); o, a = report.left_out(self.w, "13_scaffold/s.graph.left_out.tsv", "s"); self.assertEqual(a, []); self.assertIn("as the 09 report says: big", " ".join(o))      # raised once
    def test_renumbered(self):
        """a reset to stage 04 or 06 gives chains other names: the run before is compared by the unitigs a chain holds, whichever way it is written"""
        def agp(f, **C): self.put(f, *((c, k * 200000 + 1, k * 200000 + 200000, 2 * k + 1, "W", u[:-1], 1, 200000, u[-1]) for c, v in C.items() for k, u in enumerate(v.split())))
        order = lambda *v: [("g1", k + 1, c, "+", n, 9, 50, 900, "no") for k, (c, n) in enumerate(v)]; out = lambda c, n: (c, n, "g1", "hic_not_decisive", 5, 500, 25, 727, 0); A = "archive/20260101_000000/"; B = "archive/20260102_000000/"
        agp("12_broken/chains.agp", c1="u1+ u2+", c1b="u3+", c2="u5-", c3="u4+", c4="u6+", c5="u7-"); self.put("12_shared/groups.tsv", *((c, n, "g1") for c, n in (("c1", 400000), ("c1b", 200000), ("c2", 200000), ("c3", 200000), ("c4", 200000), ("c5", 200000))))
        self.put("12_shared/order.tsv", *order(("c1", 400000), ("c1b", 200000), ("c2", 200000), ("c3", 200000), ("c5", 200000))); self.put("12_shared/order.left_out.tsv", out("c2", 200000), out("c5", 200000))
        old = dict(c1="u1+ u2+ u3+", c2="u4-", c3="u5+", c4="u6-", c5="u7+"); P = (A + "13_scaffold/s.graph.placement.tsv", *((c, 1, "g1", "n", w) for c, w in (("c1", "placed"), ("c2", "placed"), ("c3", "unplaced:hic_not_decisive"), ("c4", "placed"), ("c5", "placed")))); self.put(*P)
        for f in (A, B):                                                                                 # the chains are in the archive of that reset, or of a later one to an earlier stage
            agp(f + "12_broken/chains.agp", **old); o, a = report.left_out(self.w, "12_shared/order.left_out.tsv", "s"); t = " ".join(o); self.assertEqual(len(a), 1, a); self.assertIn("1 chain that", a[0]); self.assertIn("c5 0.20 Mb", a[0]); self.assertNotIn("c2", a[0])      # c2 was left out before too, as c3
            self.assertIn("in no group's order now: c4 0.20 Mb. ", t); self.assertNotIn("placed now", t); self.assertIn("1 chain of 0.1 Mb or more (0.6 Mb) that it had in the build is made of other unitigs now", t); os.remove(f"{self.w}/{f}12_broken/chains.agp")
        a = report.left_out(self.w, "12_shared/order.left_out.tsv", "s")[1]; self.assertIn("2 chains that", a[0])                             # no chains in the archive: the same chains, by name
    def test_path_in_build(self):
        """stages 10 and 11 say which chain out of every order is a path or a tail of the build; stage 09 has no build to look at"""
        self.put("12_shared/groups.tsv", ("p", 200000, "unassigned"), ("q", 200000, "unassigned"), ("t", 200000, "unassigned")); self.put("12_shared/order.tsv", ("g1", 1, "a", "+", 200000, 9, 9, 900, "no")); self.put("12_shared/order.left_out.tsv", "#"); f = "13_scaffold/s.graph."
        self.put(f"archive/20260101_000000/{f}placement.tsv", *((c, 1, "g1", "n", "placed") for c in "apqt")); say = lambda p: " ".join(report.left_out(self.w, p, "s")[0])
        self.put(f + "left_out.tsv", "#"); self.put(f + "junctions.tsv", ("#",), ("x_h1", 9, "a+", "b-", "bridge", ".", ".", "p+,c-", 1, 1, "."), ("x_h2", 9, "d+", "e-", "bridge", ".", ".", "p-", 1, 1, "."), ("x_h2", 90, "e+", "f-", "hic", ".", 0, ".", ".", ".", ".")); self.put(f + "placement.tsv", ("a", 1, "g1", "x_h1", "placed"), ("p", 1, "unassigned", "x_h1", "placed:bridge"), ("t", 1, "unassigned", ".", "placed"), ("q", 1, "unassigned", ".", "unplaced"))
        t = say(f + "left_out.tsv"); self.assertIn("p 0.20 Mb (a path in x_h1 and x_h2)", t); self.assertIn("t 0.20 Mb (a tail)", t); self.assertRegex(t, r"q 0\.20 Mb[,.]"); self.assertNotIn("can still be", t); self.assertIn("one can still be in the build", say("12_shared/order.left_out.tsv"))
    def test_taken_out(self):
        """the search never saw a chain an edit takes out, so its lost links are named from the links themselves"""
        self.put("edits/order_edits.tsv", "#", (".", "order", "g1", "a+,b+", ".", "why"), ("p", "unplace", "g1", ".", ".", "why"), ("q.g01", "unplace", "g1", ".", ".", "why"), ("m", "append", "g2", ".", "+", "why"), ("n", "append", "g2", ".", "+", "why"), ("z", "unplace", "g1", ".", ".", "why"))
        self.put("12_shared/groups.tsv", *((c, 200000, g) for c, g in (("a", "g1"), ("b", "g1"), ("p", "g1"), ("q.g01", "g1"), ("m", "g1"), ("n", "g2"), ("x", "g2"), ("z", "unassigned")))); self.put("12_shared/order.tsv", *((g, k, c, "+", 9, 9, 9, 9, "no") for g, k, c in (("g1", 1, "a"), ("g1", 2, "b"), ("g2", 1, "x"), ("g2", 2, "n"), ("g2", 3, "m"))))
        self.put("12_shared/end_links.tsv", ("a+", "p-", 0, "NA", 9000), ("p+", "b-", 4, "NA", 0), ("p-", "x+", 9, "NA", 9000), ("p+", "a-", 1, "NA", 800), ("q.g01+", "b-", 0, "NA", 7000), ("m+", "b+", 0, "NA", 8000), ("x+", "n-", 0, "NA", 9000), ("z+", "a-", 0, "NA", 9000))
        self.put("12_shared/graph.bridges.tsv", ("q.g01-", "a-", "yes", "c-", 9, 9), ("q.g01-", "a-", "yes", "d-", 9, 9), ("q.g01-", "x-", "no", "c-", 9, 9)); self.put("12_broken/cut_links.tsv", ("#a", "b"), ("q-", "b+")); l = report.taken_out(self.w); self.assertEqual(len(l), 1)
        for t in ("p (unplaced, g1): p-/a+ 9,000 bp, p+/b- 4 reads", "q.g01 (unplaced, g1): q.g01-/b+ one unitig, cut, q.g01+/b- 7,000 bp, q.g01-/a- bridge", "m (added to g2, from g1): m+/b+ 8,000 bp", "z (unplaced, in no group before)"): self.assertIn(t, l[0])
        self.assertIn("n (added to g2): none lost", l[0]); self.assertNotIn("800", l[0]); os.remove(f"{self.w}/edits/order_edits.tsv"); self.assertEqual(report.taken_out(self.w), [])
    def test_path(self):
        """an unplaced chain that is the way between its two neighbours"""
        self.put("edits/order_edits.tsv", "#", ("p", "unplace", "g1", ".", ".", "why"), ("q", "unplace", "g1", ".", ".", "why")); self.put("12_shared/order.tsv", ("g1", 1, "a", "+", 9, 9, 9, 9, "."), ("g1", 2, "b", "-", 9, 9, 9, 9, "no"))
        self.put("12_shared/end_links.tsv", ("a+", "p-", 0, 0, 9000), ("b+", "p+", 0, 0, 9000), ("a+", "q-", 0, 0, 9000), ("b-", "q+", 0, 0, 9000)); l, = report.unplaced_paths(self.w); self.assertIn("p between a+ and b+", l); self.assertNotIn("q between", l)


class IdenticalCopies(Base):
    """102: one stretch assembled twice is not two haplotypes' copies"""
    def test_copies(self):
        """depth is added over every place that holds the stretch, each place once, and only the part that is shared counts"""
        import identical_copies as ic
        L = dict(a=1000000, b=100000, n=300000, u=1000000); w = lambda c, d: [(c, k * 10000, k * 10000 + 10000, d(k)) for k in range(L[c] // 10000)]
        self.put("w", *w("a", lambda k: 20 if 50 <= k < 60 else 30), *w("b", lambda k: 5 if k < 7 else 3), *w("n", lambda k: 2 if k >= 27 else 30), *w("u", lambda k: 30)); self.put("bl", ("a", 500000, 600000, "b", 0, 100000, "0.0", "-"), ("b", 0, 100000, "u", 0, 100000, "0.01", "+")); self.put("cl", ("a", 505000, 600000, "b", 0, 95000, "0.0", "-", "allele"))
        self.put("e", ("n+", "b+", 0, "NA", 30000)); go = lambda want, *f: ic.copies(want, L, f"{self.w}/w", f"{self.w}/e", 30.0, [f"{self.w}/{x}" for x in f])
        self.assertAlmostEqual(go({"b": {"a"}}, "bl")["b"], 25 / 30); self.assertEqual(go({"b": {"a"}}, "bl", "cl"), go({"b": {"a"}}, "bl"))      # u differs by 1%: another haplotype, whose reads are its own
        self.assertAlmostEqual(go({"a": {"b"}}, "bl")["a"], 25 / 30); self.assertEqual(go({"b": {"u"}}, "bl"), {})
    def test_joint(self):
        """a chain identical to a longer one of its haplotype goes to the haplotype that lacks the sequence with two copies' reads, or no depth given, and to none with one copy's"""
        import test_units
        spans = [(k, h, 10.0 * x, 10.0 * x + 10) for k in range(4) for h in (0, 1) for x in range(5) if (k, h, x) != (0, 1, 2)] + [(0, 0, 20.0, 23.0)]; last = f"c{len(spans) - 1:03d}"; d = self.w
        host = next(c for c in vars(test_units).values() if isinstance(c, type) and "test_group_joint_identical_copies" in vars(c)); C = host("test_group_joint_identical_copies").model(d, spans, 100, extra=f"c002\t{last}\t2700000\t2700000\t0.00001\n")
        self.put("e", "#"); self.put("bl", ("c002", 0, 2700000, last, 0, 2700000, "0.0", "+")); n = lambda c: next(int(l.split("\t")[1]) for l in open(f"{d}/fai") if l.startswith(c + "\t"))
        for dep, want in ((15, "one_copy"), (30, "identical"), (None, "identical")):
            if dep: self.put("w", *((c, k * 10000, k * 10000 + 10000, dep) for c in ("c002", last) for k in range(n(c) // 10000)))
            r = script("group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 2, "--endLinks", f"{d}/e", *(["--copyDepth", f"{d}/w", f"{d}/bl", "--hap", 30] if dep else [])); self.assertEqual(r.returncode, 0, r.stderr[-900:])
            G = {x[0]: x[2] for x in self.rows("g.tsv")}; self.assertEqual({x[0]: x[6] for x in self.rows("g.margins.tsv")}[last], want, r.stdout); self.assertEqual(G[last] == "unassigned", want == "one_copy")
            if dep == 15: self.assertEqual([x[:3] + x[6:] for x in self.rows("g.one_copy.tsv")], [[last, str(n(last)), "1.00", "left_out", "2"]])
    def test_third_copy(self):
        """above ploidy 2 a third haplotype gets the sequence only where the reads make a third copy: two that hold it already use up two"""
        import test_units
        spans = [(k, h, 10.0 * x, 10.0 * x + 10) for k in range(4) for h in range(3) for x in range(5) if (k, x) != (0, 2) or not h] + [(0, 0, 20.0, 23.0), (0, 0, 20.0, 22.9)]; b, c = (f"c{len(spans) - i:03d}" for i in (2, 1)); T = [("c002", b), ("c002", c), (b, c)]; d = self.w
        host = next(x for x in vars(test_units).values() if isinstance(x, type) and "test_group_joint_identical_copies" in vars(x)); host("test_group_joint_identical_copies").model(d, spans, 100, extra="".join(f"{x}\t{y}\t2700000\t2700000\t0.00001\n" for x, y in T))
        self.put("e", "#"); self.put("bl", *((x, 0, 2700000, y, 0, 2700000, "0.0", "+") for x, y in T)); L = {r[0]: int(r[1]) for r in self.rows("fai")}
        for cop, want, state in ((2, "one_copy", ["2.00", "left_out", "3"]), (2.6, "identical", ["2.60", "close", "3"]), (3, "identical", None)):
            self.put("w", *((x, k * 10000, k * 10000 + 10000, 10 * cop) for x in ("c002", b, c) for k in range(L[x] // 10000)))
            r = script("group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 3, "--endLinks", f"{d}/e", "--copyDepth", f"{d}/w", f"{d}/bl", "--hap", 30); self.assertEqual(r.returncode, 0, r.stderr[-900:])
            M = {x[0]: x for x in self.rows("g.margins.tsv")}; self.assertEqual(M[c][6], want, (cop, r.stdout)); self.assertEqual(len({M[x][2] for x in ("c002", b, c)} - {"unassigned"}), 2 if want == "one_copy" else 3); self.assertEqual([[x[2], *x[6:]] for x in self.rows("g.one_copy.tsv") if x[0] == c], [state] if state else [])
    def test_report(self):
        self.put("10_groups/groups.one_copy.tsv", ("a", 120000, "0.90", "unassigned", "b", "g02", "left_out", 2), ("c", 90000, "1.10", "g03", "d", "g01", "placed", 2), ("e", 80000, "1.48", "unassigned", "b", "g02", "left_out", 2), ("f", 70000, "1.55", "g04", "b", "g02", "close", 2))
        x, y, z = report.one_copy_lines(self.w); self.assertIn("a (120 kb, 0.90 copies for 2 haplotypes, the same as b in g02)", x); self.assertIn("e (80 kb, 1.48 copies for 2 haplotypes, near the limit, the same as b in g02)", x); self.assertIn("now in g03", y); self.assertNotIn("a (", y); self.assertIn("f (70 kb, 1.55", z)


class FaintBesideFaint(Base):
    """98: a long chain that Hi-C hardly sees is not left out because a shorter one of its kind could change places with it"""
    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_confidence(self):
        import random
        lay = [[("a", "+", 7, 0), ("big", "+", 1.4, 0), ("small", "+", 1.0, 0), ("b", "+", 7, 0)], [("x", "+", 8, 0), ("y", "+", 7, 0)]]; rr = random.Random(1); keep = dict(big=.01, small=.05); L = {c: int(m * 1e6) for v in lay for c, _, m, _ in v}
        self.put("p.gz", *(r for r in draw(lay, .05, 2, 1) if rr.random() < min(keep.get(r[0], 1), keep.get(r[2], 1)))); self.put("g", *((c, L[c], f"g{k}") for k, v in enumerate(lay) for c, *_ in v)); self.put("fai", *L.items()); self.put("l", "#")
        def conf(*tel):
            self.put("t", *tel); r = script("order_count.py", *(f"{self.w}/{x}" for x in ("g", "p.gz", "fai", "o")), "--endLinks", f"{self.w}/l", "--telomeres", f"{self.w}/t", "--kernelDir", self.w, "--decisionsOut", f"{self.w}/d"); self.assertEqual(r.returncode, 0, r.stderr[-900:]); return {r[2]: float(r[7]) for r in self.rows("o") if r[1] != "."}
        a, b = ("a", 1, 90, 0, "T-"), ("b", 1, 0, 90, "-T"); q = conf(a, b)
        self.assertEqual(q["big"], float("inf"), q); self.assertLess(q["small"], 20)                          # between two telomeres there is one place for the long chain; the short one can be on either side of it
        j = {(r[1][:-1], r[2][:-1]): float(r[6]) for r in self.rows("d") if r[6] != "."}; self.assertTrue(all(v < 20 for k, v in j.items() if "small" in k), j)
        q = conf(); self.assertTrue(all(v >= 0 for v in q.values()), q)

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_no_place(self):
        """a group that is one run with a telomere at both ends has no place for such a chain: whatever stands beyond a telomere is not sure of it, and is left out"""
        import random
        lay = [[("a", "+", 9, 0), ("f0", "+", 1.4, 0), ("f1", "+", 1.0, 0)], [("x", "+", 8, 0), ("y", "+", 7, 0)]]; rr = random.Random(1); keep = dict(f0=.01, f1=.02); L = {c: int(m * 1e6) for v in lay for c, _, m, _ in v}
        self.put("p.gz", *(r for r in draw(lay, .05, 2, 1) if rr.random() < min(keep.get(r[0], 1), keep.get(r[2], 1)))); self.put("g", *((c, L[c], f"g{k}") for k, v in enumerate(lay) for c, *_ in v)); self.put("fai", *L.items()); self.put("l", "#"); self.put("t", ("a", 1, 90, 90, "TT"))
        r = script("order_count.py", *(f"{self.w}/{x}" for x in ("g", "p.gz", "fai", "o")), "--endLinks", f"{self.w}/l", "--telomeres", f"{self.w}/t", "--kernelDir", self.w, "--decisionsOut", f"{self.w}/d"); self.assertEqual(r.returncode, 0, r.stderr[-900:])
        q = {r[2]: float(r[7]) for r in self.rows("o") if r[1] != "."}; self.assertEqual((q["f0"], q["f1"]), (0, 0), q); self.assertEqual({float(r[6]) for r in self.rows("d") if r[0] == "g0" and r[6] != "."}, {0.0})

    def test_search(self):
        """the same for hic_order.py, with the kernel and without: taken only where every other place would cost a telomere or a link"""
        import random
        lay = [[("a", "+", 7, 0), ("big", "+", 1.4, 0), ("small", "+", 1.0, 0), ("b", "+", 7, 0)]]; rr = random.Random(1); keep = dict(big=.01, small=.05); L = {c: int(m * 1e6) for v in lay for c, _, m, _ in v}; P = [r for r in draw(lay, .05, 1, 1) if rr.random() < min(keep.get(r[0], 1), keep.get(r[2], 1))]
        self.put("p.gz", *P); self.put("g", *((c, L[c], "g0") for c in L)); self.put("fai", *L.items()); self.put("s", *((c, L[c], 10 if c in keep else 5000) for c in L)); a, b = ("a", 1, 90, 0, "T-"), ("b", 1, 0, 90, "-T")
        def conf(tel, *more):
            self.put("t", *tel); r = script("hic_order.py", *(f"{self.w}/{x}" for x in ("g", "p.gz", "fai", "o")), "--telomeres", f"{self.w}/t", "--stats", f"{self.w}/s", "--minWithin", 700, *more); self.assertEqual(r.returncode, 0, r.stderr[-900:]); return {r[2]: float(r[7]) for r in self.rows("o") if r[1] != "."}
        q = conf((a, b)); self.assertGreater(q["big"], 15000, q); self.assertLess(q["small"], 500); self.assertEqual(q, conf((a, b), "--noKernel")); q = conf(()); self.assertLess(q["big"], 10000, q)


if __name__ == "__main__": unittest.main()
