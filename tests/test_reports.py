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
if __name__ == "__main__": unittest.main()
