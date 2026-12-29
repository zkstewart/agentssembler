#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Chains that hold both haplotypes, and where such a stretch ends, on made-up tables. Run: python3 tests/test_hubs.py"""
import gzip, os, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def script(self, name, *a, fails=False):
        r = subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode != 0, fails, r.stderr[-600:]); return r.stderr if fails else r.stdout
    def table(self, p):
        with open(p) as f: return [l.rstrip("\n").split("\t") for l in f if l[0] != "#"]
    def windows(self, name, **chains):
        """chain -> [(from kb, to kb, depth, unique depth)] as 10 kb windows"""
        return self.put(name, *((c, x * 1000, x * 1000 + 10000, d, u, 0) for c, v in chains.items() for a, b, d, u in v for x in range(a, b, 10)))
class Edges(Base):
    def test_arm_that_overlaps_the_core(self):
        """the arm's unitig a reads 2x only over its overlap with the core's unitig b, which the chain trimmed off b: the break goes between them, and the core gets the overlap back"""
        agp = self.put("agp", *((c, *r) for c, end in (("x", 460), ("y", 350)) for r in ((1, 200000, 1, "W", c + "z", 1, 200000, "+"), (200001, 300000, 2, "W", c + "a", 100001, 200000, "+"), (300001, end * 1000, 3, "W", c + "b", 60001, end * 1000 - 240000, "+"))))
        gfa = self.put("gfa", *(r for c in "xy" for r in (("S", c + "z", "*", "LN:i:200000"), ("S", c + "a", "*", "LN:i:200000"), ("S", c + "b", "*", "LN:i:260000"), ("L", c + "z", "+", c + "a", "+", "100000M"), ("L", c + "a", "+", c + "b", "+", "60000M"))))
        w = self.windows("w", x=[(0, 240, 80, 80), (240, 460, 160, 160)], y=[(0, 240, 80, 80), (240, 350, 160, 160)])
        self.script("review/hub_cores.py", w, agp, "-", f"{self.w}/o", "--sharedLo", 129, "--gfa", gfa); T = {r[0]: r[10:] for r in self.table(f"{self.w}/o")}
        self.assertEqual(T["x"], ["300000", ".", "unitig/end", "1.00", "yes"])
        self.assertEqual(T["y"], ["300000", ".", "unitig/end", "1.00", "yes"])     # the 50 kb left of the 110 kb run are under half of it, but 60 kb come back
if __name__ == "__main__": unittest.main()
