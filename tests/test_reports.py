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
if __name__ == "__main__": unittest.main()
