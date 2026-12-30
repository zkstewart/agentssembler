#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Overlaps that are not in the sequence, the wrong allele beside a gap, twins left out, and gene copies on one scaffold. Run: python3 tests/test_late.py"""
import gzip, os, random, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
def seq(n, r): return "".join(r.choices("ACGT", k=n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def mutate(s, every, r): return "".join(r.choice([x for x in "ACGT" if x != c]) if i % every == every // 2 else c for i, c in enumerate(s))
class T(unittest.TestCase):
    def setUp(self): self.w = tempfile.mkdtemp(); self.addCleanup(shutil.rmtree, self.w)
    def put(self, p, *L):
        p = f"{self.w}/{p}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open if p.endswith(".gz") else open)(p, "wt") as f: f.writelines((l if isinstance(l, str) else "\t".join(map(str, l))) + "\n" for l in L)
        return p
    def fasta(self, p, S, w=80):
        with open(f"{self.w}/{p}", "w") as o, open(f"{self.w}/{p}.fai", "w") as f:
            for n, s in S.items(): o.write(f">{n}\n"); f.write(f"{n}\t{len(s)}\t{o.tell()}\t{w}\t{w + 1}\n"); o.writelines(s[i:i + w] + "\n" for i in range(0, len(s), w))
        return f"{self.w}/{p}"
    def run_(self, s, *a):
        r = subprocess.run([sys.executable, f"{R}/scripts/{s}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr); return r.stdout
    def table(self, p): return [l.rstrip("\n").split("\t") for l in open(f"{self.w}/{p}") if l[0] != "#"]
    def links(self):
        """a+ meets b+ exactly, c with 1 difference in 300, d turned round, and e, another array of the same satellite; f is short"""
        r = random.Random(3); unit = seq(171, r); array = lambda: "".join(mutate(unit, r.randrange(12, 40), r) for _ in range(40)); body = lambda: seq(3000, r); ov = array(); n = len(ov)
        U = dict(a=body() + ov, b=ov + body(), c=mutate(ov, 300, r) + body(), d=rc(ov + body()), e=array() + body()); U["f"] = seq(500, r) + body()
        self.fasta("u.fa", U); L = [("L", "a", "+", x, "-" if x == "d" else "+", f"{500 if x == 'f' else n}M") for x in "bcdef"] + [("L", "b", "+", "c", "-", "0M"), ("L", "e", "-", "a", "-", f"{n}M")]
        self.put("u.gfa", *(("S", k, "*", f"LN:i:{len(s)}") for k, s in U.items()), *L)
        return self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/00_inputs/links.check.tsv", "--out", f"{self.w}/ok.gfa")
    def test_link_check(self):
        os.makedirs(f"{self.w}/00_inputs"); o = self.links(); C = {(r[0], r[2]): r[8] for r in self.table("00_inputs/links.check.tsv")}
        self.assertEqual(C, {("a", "b"): "exact", ("a", "c"): "same", ("a", "d"): "exact", ("a", "e"): "failed", ("a", "f"): "unjudged", ("b", "c"): "none"}); self.assertIn("graph links 6: ", o)
        a, b = ([l for l in open(f"{self.w}/{x}.gfa")] for x in ("u", "ok")); self.assertEqual([l.split("\t")[1:4:2] for l in a if l not in b], [["a", "e"], ["e", "a"]])   # both sides of the link go, all else stays
        out, al = report.link_check_lines(self.w); self.assertIn("too short or too repetitive to judge for 1", out[0]); self.assertIn("may not belong together", al[0])   # 1 of 4 is no stray link
    def test_link_check_alarm(self):
        self.put("00_inputs/links.check.tsv", "#", *((f"u{i}", "+", "v", "-", 9, 9, "NA", 1, "exact") for i in range(99)), ("x", "+", "y", "-", 92304, 92304, 3354, "0.189", "failed"))
        out, al = report.link_check_lines(self.w); self.assertEqual(len(al), 1); self.assertIn("x+ to y-, 92,304 bp, 19%", al[0]); self.put("00_inputs/links.check.tsv", "#"); self.assertEqual(report.link_check_lines(self.w), ([], []))
    def test_link_overlap_longer_than_a_unitig(self):
        r = random.Random(5); s = seq(9000, r); self.fasta("u.fa", dict(a=s[:8000], b=s[2000:6000], c=s[1000:])); self.put("u.gfa", ("L", "a", "+", "b", "+", "6000M"), ("L", "b", "+", "c", "+", "5000M"))
        self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/t.tsv", "--out", f"{self.w}/ok.gfa"); self.assertEqual([(r[5], r[8]) for r in self.table("t.tsv")], [("4000", "exact")] * 2); self.assertFalse(os.path.exists(f"{self.w}/ok.gfa"))
    def test_stage_01_replaces_the_link_not_the_input(self):
        """00_inputs/unitigs.gfa is a symlink: a filtered graph takes its place, and the input stays as it was"""
        os.makedirs(f"{self.w}/00_inputs"); self.links(); before = open(f"{self.w}/u.gfa").read(); os.symlink("../u.gfa", f"{self.w}/00_inputs/unitigs.gfa"); os.symlink("../u.fa", f"{self.w}/00_inputs/unitigs.fasta"); os.symlink("../u.fa.fai", f"{self.w}/00_inputs/unitigs.fasta.fai")
        L = [l for l in open(f"{R}/stages/01_inputs.sh") if "unitigs.checked.gfa" in l]; self.assertEqual(len(L), 2)
        subprocess.run(["bash", "-ec", "".join(L)], cwd=self.w, env=dict(os.environ, S=f"{R}/scripts"), check=True, capture_output=True)
        self.assertFalse(os.path.islink(f"{self.w}/00_inputs/unitigs.gfa")); self.assertEqual(open(f"{self.w}/u.gfa").read(), before); self.assertEqual(before.count("\n") - open(f"{self.w}/00_inputs/unitigs.gfa").read().count("\n"), 2)
if __name__ == "__main__": unittest.main()
