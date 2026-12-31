#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""What the stage reports, the driver and the small review scripts say, on made-up tables. Run: python3 tests/test_reports.py"""
import ast, contextlib, gzip, io, glob, os, re, subprocess, sys, tempfile, types, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, R)
from agentssembler import cli, report
from agentssembler.stages import STAGES
C2 = dict(sample="s", chromosomes=1, ploidy=2, inputs={})
def script(name, *a): return subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True)
class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        """a table under the work directory: rows of columns, or whole lines"""
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
GENOMES = r"14Q0\d\d|13Q010|17Q0\d\d|\b292\b|IP21|IrPhSD|[Mm]inneola|Watsons|\bBusk\b|soy123|HG002|human_v2|\birma\b"
class Names(Base):
    def test_inputs_ploidy(self):
        self.put("00_inputs/unitigs.fasta.fai", ("u1", 1000, 0, 60, 61)); self.put("01_genes/summary.txt", "S:1.0%, 1", "D:99.0%, 99")
        for p, want in ((1, "at ploidy 1, most genes are S"), (2, "at ploidy 2 with distinct"), (3, "at ploidy 3 with distinct")):
            self.assertIn(want, " ".join(report.r_inputs(self.w, dict(C2, ploidy=p), {})[0]))
    def test_no_genome_named(self):
        """text a report can print names no genome: it may be the one being built. Comments and docstrings are not printed."""
        for f in ("report.py", "compare.py"):
            t = ast.parse(open(f"{R}/agentssembler/{f}").read())
            doc = {id(n.body[0].value) for n in ast.walk(t) if isinstance(n, (ast.Module, ast.FunctionDef)) and n.body and isinstance(n.body[0], ast.Expr)}
            for n in ast.walk(t):
                if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in doc: self.assertIsNone(re.search(GENOMES, n.value), f"{f}:{n.lineno}")
class Guides(unittest.TestCase):
    def test_no_answers(self):
        """no guide an agent must read places a chain, a unitig or a coordinate in a genome of the trial"""
        for f in glob.glob(f"{R}/docs/decisions/*.md"):
            for i, l in enumerate(open(f), 1):
                l = re.sub(r"\]\([^)]*\)", "]", l)                                             # link targets keep RECORD's headings
                self.assertIsNone(re.search(r"14Q044|IrPhSD_3252|minneola|IP21|13Q010", l), f"{f}:{i}")
class Depth(Base):
    def test_core_outside_overlaps(self):
        """u2 reads 2x between two long overlaps and 1x over the whole; u3 is 1x throughout; u4 is 2x throughout"""
        L = dict(u1=2000000, u2=200000, u3=200000, u4=200000); self.put("00_inputs/unitigs.fasta.fai", *((u, n, 0, 60, 61) for u, n in L.items()))
        d = {"u1": lambda k: 50, "u2": lambda k: 100 if 6 <= k < 14 else 50, "u3": lambda k: 50, "u4": lambda k: 100}
        self.put("04_copynumber/class_depth.tsv", *((u, k * 10000, d[u](k), 0, 0, 1, d[u](k), ".") for u in L for k in range(L[u] // 10000)))
        self.put("00_inputs/unitigs.gfa", "L\tu1\t+\tu2\t+\t60000M", "L\tu2\t+\tu3\t+\t60000M", "L\tu2\t-\tu1\t-\t60000M", "L\tu3\t-\tu2\t-\t60000M")
        o = "\n".join(report.r_depth(self.w, C2, {})[0]); a, b = o.split("only outside the graph overlaps")
        self.assertIn("- u4 0.2 Mb at 100x", a); self.assertNotIn("- u2", a); self.assertRegex(b, r"u2 0\.2 Mb at 50x, 100x in the 80 kb"); self.assertNotIn("- u3", b); self.assertNotIn("- u4", b); self.assertIn("1 more unitigs", b)
class Hubs(Base):
    def test_stage06_names_hubs(self):
        row = lambda c, y: (c, 900000, "specific", 60, 100000, 200000, 100, 120, 120, 0.9, 100000, 200000, "unitig/unitig", "1.00", y)
        self.put("10_groups/hub_cores.d04.tsv", row("chain0001", "yes"), row("chain0003", "no")); self.put("10_groups/hub_cores.tsv", row("chain0001b", "yes"), row("chain0002", "yes"), row("chain0003", "yes"), row("chain0004", "no"))
        a, = report.new_hub_alarms(self.w); new, left = a.split("on chains D04 was already asked about")
        self.assertIn("3 breakable", a); self.assertIn("chain0002 at 100000/200000", new); self.assertIn("chain0003", new); self.assertNotIn("chain0001b", new); self.assertIn("chain0001b", left); self.assertNotIn("chain0004", a)
        self.assertIn(a, report.r_evidence(self.w, C2, {})[1])
        self.put("10_groups/hub_cores.tsv", row("chain0004", "no")); self.assertEqual(report.new_hub_alarms(self.w), [])
class Bridges(Base):
    def table(self, tips=(), outer=()):
        self.put("12_shared/graph.bridges.tsv", "#"); self.put("12_shared/graph.tips.tsv", "#", *tips); self.put("12_shared/telomeres.tsv", ("t1", 1, 0, 90, "-T"), ("t2", 1, 90, 0, "T-"), ("t3", 1, 90, 0, "T-"))
        if outer: self.put("13_scaffold/bridges/outer/anchors.tsv", "#", *outer)
        return [" ".join(x) for x in report.r_bridges(self.w, dict(C2, ploidy=1), {})]
    def test_telomeric_tips(self):
        """a tip counts if the telomere is at its free end: t1+ and t2- are, t3+ carries it at the joined end"""
        o, _ = self.table([("a+", "g1", "x+,t1+", 9, 9), ("a+", "g1", "y+,t1+", 9, 9), ("b-", "g2", "t2-", 9, 9), ("c-", "g2", "t3+", 9, 9), ("c-", "g2", "x+", 9, 9)])
        self.assertIn("Telomeric tips: 2 chains", o); self.assertIn("t1 from a+ (g1); t2 from b- (g2)", o); self.assertNotIn("t3 from", o)
        self.assertIn("None of them ends in a telomere", self.table([("c-", "g2", "x+", 9, 9)])[0])
    def test_ranking_alarm_needs_a_read(self):
        """another winner on the wide targets is an alarm only where some read reaches both outer flanks"""
        r = lambda x, p, ranked, best, outer: (x, "z-", p, ranked, best, "known", 9000, 9000, 1, 5, 5, 0, outer, "t")
        o, a = self.table(outer=[r("a+", "p", 1, 0, 0), r("a+", "q", 0, 1, 0), r("b+", "p", 1, 0, 0), r("b+", "q", 0, 1, 2), r("c+", "p", 1, 1, 3)])
        self.assertIn("change the ranking at 1 junction (b+ to z-)", a); self.assertNotIn("a+ to z-", a); self.assertIn("also change the ranking at 1 junctions", o)
    def test_rank_without_a_read(self):
        self.put("13_scaffold/bridges/choices.tsv", "#", ("a+", "b-", "yes", "p", 9, 9, 0, 1, "q:3/3/0"), ("c+", "d-", "yes", "p", 9, 9, 4, 1, "q:3/3/0"), ("e+", "f-", "yes", "p", 9, 9, 0, 1, "."))
        self.assertRegex(self.table()[0], r"more than one path: 2\. At 1 of them no read runs through")
    def test_paths_past_the_limit(self):
        """a-s1-s2-s3-b needs 3 hops: at 2 it is named, not used, and the other outputs are as before"""
        self.put("groups.tsv", *((c, 10, g) for c, g in (("a", "g1"), ("b", "g1"), ("c", "g1"), ("s1", "unassigned"), ("s2", "unassigned"), ("s3", "unassigned"), ("u", "unassigned"))))
        self.put("el.tsv", ("a+", "s1-", 9, 9, 9000), ("s1+", "s2-", 9, 9, 9000), ("s2+", "s3-", 9, 9, 9000), ("s3+", "b-", 9, 9, 9000), ("b+", "u-", 9, 9, 9000), ("u+", "c-", 9, 9, 9000))
        run = lambda *x: (script("chain_bridges.py", f"{self.w}/el.tsv", f"{self.w}/groups.tsv", f"{self.w}/o", *x), [[l.split("\t")[:4] for l in open(f"{self.w}/o.{k}.tsv").read().splitlines()[1:]] for k in ("bridges", "beyond")])[1]
        near, far = run("--hops", 2); self.assertEqual([r[:2] for r in near], [["b+", "c-"]]); self.assertEqual(far, [["a+", "b-", "yes", "3"]])
        self.assertEqual(run("--hops", 2, "--beyond", 0), [near, []]); near, far = run("--hops", 3); self.assertEqual(len(near), 2); self.assertEqual(far, [])
        self.put("12_shared/graph.beyond.tsv", "#", ("a+", "b-", "yes", 3, "s1+,s2+,s3+", 2000000, 2), ("a+", "z-", "no", 3, "s1+,s2+,s3+", 2, 2), ("d+", "e-", "yes", 3, "s1+", 2, 0)); a = self.table()[1]
        self.assertIn("short of 1 pair of ends", a); self.assertIn("a+ to b- (3 chains, 2.0 Mb)", a); self.assertNotIn("z-", a); self.assertNotIn("d+", a)
    def test_paths_past_the_limit_between_joined_ends(self):
        """free_ends: how many of the two ends no link or bridge joins to a chain of their group. a+ has a link and b- a bridge; f+ is joined to another group only"""
        self.put("groups.tsv", *((c, 10, g) for c, g in dict(a="g1", b="g1", c="g1", d="g1", e="g1", f="g1", h="g2", s1="unassigned", s2="unassigned", s3="unassigned", u="unassigned").items()))
        way = [("s1+", "s2-", 9, 9, 9000), ("s2+", "s3-", 9, 9, 9000)]; run = lambda *L: (self.put("el.tsv", *way, *L), script("chain_bridges.py", f"{self.w}/el.tsv", f"{self.w}/groups.tsv", f"{self.w}/o", "--hops", 2), [[r[0], r[1], r[6]] for r in (l.split("\t") for l in open(f"{self.w}/o.beyond.tsv").read().splitlines()[1:])])[2]
        ab = [("a+", "s1-", 9, 9, 9000), ("s3+", "b-", 9, 9, 9000)]; bridge = [("b-", "u-", 9, 9, 9000), ("u+", "c-", 9, 9, 9000)]
        self.assertEqual(run(*ab), [["a+", "b-", "2"]]); self.assertEqual(run(*ab, ("a+", "d-", 9, 9, 9000)), [["a+", "b-", "1"]]); self.assertEqual(run(*ab, *bridge, ("a+", "d-", 9, 9, 9000)), [["a+", "b-", "0"]])
        self.assertEqual(run(("f+", "s1-", 9, 9, 9000), ("s3+", "e-", 9, 9, 9000), ("f+", "h-", 9, 9, 9000)), [["f+", "e-", "2"]])
    def test_search_past_the_limit_stops(self):
        """8 layers of 3 chains, all linked: 3^8 paths from a. The search stops at a twentieth of --most from one end, says so, and still finds the pair c-d at the other end of the table"""
        n = [f"s{k}{x}" for k in range(8) for x in "xyz"]; self.put("groups.tsv", *((c, 10, "g1") for c in "abcd"), *((c, 10, "unassigned") for c in [*n, "t1", "t2", "t3"]))
        self.put("el.tsv", *(("a+", f"s0{x}-", 9, 9, 9000) for x in "xyz"), *((f"s{k}{x}+", f"s{k + 1}{y}-", 9, 9, 9000) for k in range(7) for x in "xyz" for y in "xyz"), *((f"s7{x}+", "b-", 9, 9, 9000) for x in "xyz"),
                 ("c+", "t1-", 9, 9, 9000), ("t1+", "t2-", 9, 9, 9000), ("t2+", "t3-", 9, 9, 9000), ("t3+", "d-", 9, 9, 9000))
        def run(*x):
            r = script("chain_bridges.py", f"{self.w}/el.tsv", f"{self.w}/groups.tsv", f"{self.w}/o", "--hops", 2, "--beyond", 6, *x); self.assertEqual(r.returncode, 0, r.stderr)
            return [l for l in open(f"{self.w}/o.beyond.tsv") if l[0] != "#"], [l for l in open(f"{self.w}/o.beyond.tsv") if l.startswith("# ")], open(f"{self.w}/o.bridges.tsv").read() + open(f"{self.w}/o.tips.tsv").read()
        full, s, near = run(); self.assertEqual([len(full), s], [2, []]); cut, s, same = run("--most", 1000); self.assertEqual(near, same)
        self.assertIn(["c+", "d-"], [l.split("\t")[:2] for l in cut]); self.assertIn("2 of 4 ends", s[0]); os.makedirs(f"{self.w}/12_shared", exist_ok=True); os.rename(f"{self.w}/o.beyond.tsv", f"{self.w}/12_shared/graph.beyond.tsv")
        o, a = self.table(); self.assertIn("not searched in full from 2 of 4 ends", o); self.assertIn("c+ to d-", a)
class Order(Base):
    def test_edit_score_uses_every_group(self):
        """order_count.py learns contact against distance from the chains it is given, so the edited groups alone are not enough"""
        l, = [l for l in open(f"{R}/stages/09_order.sh") if "order_count.py" in l and "--scoreOrders" in l]
        self.assertIn("order_count.py\" $GS ", l); self.assertNotIn("order_edit_check.groups.tsv", l)
    def test_placed_on_density_alone(self):
        """named: x (dense, unsure, no link). Not: thin (the builder leaves it out), lk (linked), sure, tel (telomere), moved by hand"""
        o = lambda g, k, c, conf, link: (g, k, c, "+", 100000, 9, conf, conf, link)
        self.put("12_shared/order.tsv", o("g1", 1, "big", "inf", "."), o("g1", 2, "x", 3.0, "no"), o("g1", 3, "thin", 1.0, "no"), o("g1", 4, "sure", 30.0, "no"), o("g1", 5, "lk", 2.0, "yes"), o("g1", 6, "tel", 1.0, "no"), o("g2", 1, "hand", "0", "."), ("g2", ".", "out", ".", 5, 0, ".", ".", "unplaced_in_group"))
        self.put("12_shared/chain_stats.tsv", *((c, 100000, 50 if c == "thin" else 5000, 0) for c in "big x thin sure lk tel hand out".split())); self.put("12_shared/telomeres.tsv", ("tel", 1, 0, 9, "-T"))
        self.put("edits/order_edits.tsv", (".", "order", "g2", "hand+", ".", "why")); a, = report.density_only(self.w, dict(min_within=700))
        self.assertIn("1 chain, 0.1 Mb", a); self.assertIn("x in g1 (100 kb, confidence 3)", a)
        for c in ("thin in", "sure in", "lk", "tel in", "hand", "big"): self.assertNotIn(c, a)
        self.assertEqual(report.density_only(self.w, {}), [])                                      # no threshold known: nothing to say
class Weak(Base):
    def test_unplaced_row_and_copy_names(self):
        o = lambda g, k, c, x="+": (g, k, c, x, 10)
        a = [self.put("order.tsv", o("g1", 1, "a"), o("g1", 2, "b.g1"), o("g1", ".", "n", ".")), self.put("el.tsv", ("q+", "r-", 1, 1, 1)), self.put("ch.tsv", ("q+", "r-", 1, 1, 1)), self.put("gr.tsv", ("a", 1000, "g1"), ("b.g1", 1000, "g1"), ("n", 1000, "g1"))]
        r = script("review/weak_placed.py", *a, self.put("p.tsv.gz", ("a", 1, "b", 2), ("a", 1, "n", 2))); self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual([l.split("\t")[:6] for l in r.stdout.splitlines()[1:]], [["a", "g1", "1/2", "1", "1", "1"], ["b.g1", "g1", "2/2", "1", "1", "0"]])
        r = script("review/weak_placed.py", *a, self.put("q.tsv.gz", ("a", 1, "b.g1", 2))); self.assertNotEqual(r.returncode, 0); self.assertIn("12_broken/pairs.tsv.gz", r.stderr)
class Flip(Base):
    def alarms(self, fw, rv, *flip):
        self.put("d.tsv", ("#scaffold",), ("c_h2", "c_h1", fw, rv, "inverted" if rv > fw else "forward" if fw else "no_alignment")); self.put("edits/flip.txt", "#scaffold\treason", *((f, "why") for f in flip))
        return " | ".join(report.direction_alarms(self.w, "d.tsv"))
    def test_direction(self):
        self.assertEqual(self.alarms(20e6.__int__(), 100000), ""); self.assertEqual(self.alarms(0, 0), "")
        self.assertIn("A direction flag, not biology", self.alarms(100000, 20000000)); self.assertEqual(self.alarms(100000, 20000000, "c_h2"), ""); self.assertEqual(self.alarms(100000, 20000000, "c_h1"), "")
        a = self.alarms(9200000, 10500000); self.assertIn("not a simple writing direction", a); self.assertNotIn("not biology", a)
        self.assertIn("flip.txt turns c_h2 round, but it is written forward against c_h1", self.alarms(20000000, 100000, "c_h2")); self.assertIn("turns c_h1 round, but it is written forward against c_h2", self.alarms(20000000, 100000, "c_h1"))
        self.assertIn("turns both round", self.alarms(100000, 20000000, "c_h1", "c_h2")); self.assertEqual(self.alarms(20000000, 100000, "c_h1", "c_h2"), "")
class Validate(Base):
    def test_small_inverted_blocks(self):
        paf = lambda a, n, s="-": ("q_h2", 9000000, a, a + n, s, "q_h1", 9000000, a, a + n, n, n, 60)
        p = self.put("x.paf", paf(0, 500000), paf(2000000, 250000), paf(4000000, 60000), paf(6000000, 300000, "+")); r = script("merge_inverted.py", "--small", f"{self.w}/small", p)
        self.assertEqual((r.returncode, r.stdout), (0, script("merge_inverted.py", p).stdout), r.stderr); self.assertEqual(r.stdout.split()[0], "q_h2:0:500000"); self.assertEqual(len(r.stdout.splitlines()), 1)
        self.assertEqual(open(f"{self.w}/small").read(), "q_h2:2000000:2250000\tq_h1:2000000:2250000\taligned 250 kb\n")
        self.put("16_validate/sv/inv/merged.tsv", r.stdout.strip()); self.put("16_validate/sv/inv/small.tsv", open(f"{self.w}/small").read().strip()); self.put("16_validate/sv/inv/a_vs_b.paf", paf(0, 5))
        o = " ".join(report.r_validate(self.w, C2, {})[0]); self.assertIn("of 400 kb aligned or more: 1 ", o); self.assertIn("1: q_h2:2000000:2250000 (250 kb)", o)
    def test_reset_takes_tail_joins(self):
        """files a stage names with --out, not by redirect, are covered by a reset too"""
        self.put("config.yaml", "sample: s", "chromosomes: 1", "ploidy: 2", "inputs: {}"); self.put("state/15_validate.done", "{}"); f = [self.put(f"16_validate/tail_joins.{x}", "a") for x in ("tsv", "log")]
        with contextlib.redirect_stdout(io.StringIO()): cli.cmd_reset(types.SimpleNamespace(work=self.w, stage="15_validate", remap=False, keepDecision=False))
        for x in f: self.assertFalse(os.path.exists(x), x)
class Decide(Base):
    def decide(self, *sets):
        o = io.StringIO()
        with contextlib.redirect_stdout(o): cli.cmd_decide(types.SimpleNamespace(work=self.w, decision="D04", by="x", reason="r", set=list(sets)))
        return o.getvalue()
    def test_dropped_setting_is_said(self):
        self.put("config.yaml", "sample: s", "chromosomes: 1", "ploidy: 2", "inputs: {}"); os.makedirs(f"{self.w}/decisions"); on = "hic_allele_rescue=true"
        self.assertNotIn("WARNING", self.decide(on)); self.assertNotIn("WARNING", self.decide(on)); o = self.decide()
        self.assertIn("WARNING: the last record of D04 (decisions/D04.yaml) set hic_allele_rescue=True; this one does not, so it is now False", o); self.assertIs(cli.settings(self.w)["hic_allele_rescue"], False); self.assertNotIn("WARNING", self.decide())
        self.decide(on); os.makedirs(f"{self.w}/archive/1/decisions"); os.rename(f"{self.w}/decisions/D04.yaml", f"{self.w}/archive/1/decisions/D04.yaml"); self.assertIn("archive/1/decisions/D04.yaml", self.decide())   # after a reset
        os.remove(f"{self.w}/decisions/D04.yaml"); self.put("config.yaml", "sample: s", "chromosomes: 1", "ploidy: 2", "inputs: {}", "settings: {hic_allele_rescue: true}"); self.assertNotIn("WARNING", self.decide())    # it holds from the config
G18 = "GTAGTCATATGCTTGTCTC"; RC = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
class Rdna(Base):
    def fasta(self, name, **S):
        self.put(name, *(x for n, s in S.items() for x in (">" + n, *(s[i:i + 60] for i in range(0, len(s), 60))))); at = 0; F = []
        for n, s in S.items(): at += len(n) + 2; F.append((n, len(s), at, 60, 61)); at += len(s) + -(-len(s) // 60)
        self.put(name + ".fai", *F); return f"{self.w}/{name}"
    def look(self, layout, fa): r = script("review/rdna_edges.py", layout, fa, "--window", 400); self.assertEqual(r.returncode, 0, r.stderr); return [l.split("\t") for l in r.stdout.splitlines()[1:]]
    def test_edges(self):
        """a and b end in one array (genes run through the gap), c does not; d carries it reversed"""
        n = "ACCTTGAC" * 100; arr = (G18 + "ACGTAC" * 5) * 4
        fa = self.fasta("c.fa", a=n + arr, b=arr + n, c=n, d=RC(arr) + n); o = lambda *v: self.put("o.tsv", *(("g1", k + 1, c[:-1], c[-1], 9, 9, 1, 1, "no") for k, c in enumerate(v)), ("g1", ".", "c", ".", 9, 0, ".", ".", "x"))
        self.assertEqual(self.look(o("a+", "b.g1+", "c+"), fa), [["g1", "a+", "b.g1-", "joined", "4/0", "0/4", "one"]])
        self.assertEqual(self.look(o("b-", "a-"), fa), [["g1", "b-", "a+", "joined", "0/4", "4/0", "one"]])
        self.assertEqual([r[3::3] for r in self.look(o("a+", "d+"), fa)], [["joined", "turned"]])
        self.assertEqual([r[1:4] for r in self.look(o("a+", "c+", "b+"), fa)], [["a+", "b-", "apart"]]); self.assertEqual(self.look(o("a+", "c+"), fa), [])
        linked = self.put("o.tsv", ("g1", 1, "a", "+", 9, 9, 1, 1, "."), ("g1", 2, "b", "+", 9, 9, 1, 1, "yes"), ("g1", 3, "c", "+", 9, 9, 1, 1, "yes"))
        self.assertEqual(self.look(linked, fa), [["g1", "a+", "b-", "linked", "4/0", "0/4", "one"]])                       # and b's left end is not free
        ag = self.put("s.agp", ("s", 1, len(n + arr), 1, "W", "u", 1, 9, "+"), ("s", len(n + arr) + 1, len(n + arr) + 100, 2, "N", 100, "scaffold", "yes", "x"), ("s", len(n + arr) + 101, 2 * len(n + arr) + 100, 3, "W", "v", 1, 9, "+"))
        self.assertEqual([r[1:] for r in self.look(ag, self.fasta("s.fa", s=n + arr + "N" * 100 + arr + n))], [[f"s:{len(n + arr)}", f"s:{len(n + arr) + 101}", "joined", "4/0", "0/4", "one"]])
    def test_reads_the_edges_only(self):
        """stage 11 writes a chromosome on one line: only the windows may be read (a sparse file of 3 GB, under 1 GB of memory)"""
        n = 3 * 10**9; arr = (G18 + "ACGTAC" * 5) * 4; h = n // 2; self.put("s.fa.fai", ("s", n, 3, n, n + 1)); ag = self.put("s.agp", ("s", 1, h, 1, "W", "u", 1, h, "+"), ("s", h + 1, h + 100, 2, "N", 100, "scaffold", "yes", "x"), ("s", h + 101, n, 3, "W", "v", 1, 9, "+"))
        with open(f"{self.w}/s.fa", "wb") as o: o.write(b">s\n"); o.seek(3 + h - len(arr)); o.write((arr + "N" * 100 + arr).encode()); o.truncate(n + 4)
        r = subprocess.run(["bash", "-c", 'ulimit -v 1000000; exec "$@"', "x", sys.executable, f"{R}/scripts/review/rdna_edges.py", ag, f"{self.w}/s.fa"], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-300:])
        self.assertEqual(r.stdout.splitlines()[1:], [f"s\ts:{h}\ts:{h + 101}\tjoined\t4/0\t0/4\tone"])
    def test_report(self):
        self.assertEqual(report.rdna_alarms(self.w), []); self.put("12_shared/order_rdna.tsv", "#", ("g1", "a+", "b-", "joined", "7/0", "0/9", "one"), ("g2", "c+", "d-", "apart", "7/0", "0/9", "one"))
        a, = report.rdna_alarms(self.w); self.assertIn("g1 a+ with b-", a.split("not joined")[0]); self.assertIn("g2 c+ with d-", a.split("not joined")[1]); self.assertIn("plant", a); self.assertNotIn("a link", a)
        self.put("12_shared/order_rdna.tsv", "#", ("g3", "e+", "f-", "linked", "7/0", "0/9", "one")); a, = report.rdna_alarms(self.w); self.assertIn("joined by a link", a); self.assertIn("g3 e+ with f-", a)
        self.put("13_scaffold/rdna_gaps.tsv", "#", ("s", "s:10", "s:111", "joined", "7/0", "0/9", "one"), ("s", "s:1", "s:90", "apart", "7/0", "0/9", "one")); g, = report.rdna_gaps(self.w); self.assertIn("(13_scaffold/rdna_gaps.tsv): s:10.", g)
if __name__ == "__main__": unittest.main()
