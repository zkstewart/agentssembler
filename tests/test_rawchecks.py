#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Checks with raw reads (stages 13 and 15) and the report lines they feed, on made-up tables."""
import csv, gzip, os, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); S = f"{R}/scripts"
sys.path.insert(0, R)
from agentssembler import report

def put(p, text):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.write(text)
    return p
def run(*a): return subprocess.run([sys.executable, *map(str, a)], capture_output=True, text=True, check=True).stdout
def table(p):
    with open(p) as f: return [{k.lstrip("#"): v for k, v in r.items()} for r in csv.DictReader(f, delimiter="\t")]
def agp(*rows):
    '''(scaffold, [(unitig, first, last, strand) or a gap length])'''
    out = []
    for t, v in rows:
        x = 0
        for i, c in enumerate(v, 1):
            n = c if isinstance(c, int) else c[2] - c[1] + 1
            out.append(f"{t}\t{x + 1}\t{x + n}\t{i}\t" + (f"U\t{n}\tscaffold\tyes\tproximity_ligation" if isinstance(c, int) else f"W\t{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}")); x += n
    return "\n".join(out) + "\n"
def paf(*rows):
    '''(read, its length, start, end, strand, target, its length, start, end[, MAPQ[, CIGAR]])'''
    return "".join("\t".join(map(str, (*r[:9], 100, 100, r[9] if len(r) > 9 else 60, "tp:A:P", *([f"cg:Z:{r[10]}"] if len(r) > 10 else [])))) + "\n" for r in rows)

class PhaseReads(unittest.TestCase):
    """Arms of 50 kb at 150-200 kb on both haplotypes. With `flank`, both hold the unitig F before the arm; without it nothing is common."""
    def call(self, reads, flank=True):
        with tempfile.TemporaryDirectory() as d:
            v = {h: [(f"A{h}", 1, 100000, "+"), ("F" if flank else f"F{h}", 1, 50000, "+"), (f"a{h}", 1, 50000, "+"), (f"B{h}", 1, 400000, "+")] for h in "12"}
            put(f"{d}/s.agp", agp(("c_h1", v["1"]), ("c_h2", v["2"])))
            put(f"{d}/ch.agp", agp(*[(f"chain{u}", [(u, 1, 50000, "+")]) for u in ("A1", "A2", "F", "a1", "a2", "B1", "B2")]))
            put(f"{d}/g.tsv", "".join(f"chain{u}\t1\t{g}\n" for u, g in (("A1", "g1"), ("B1", "g1"), ("A2", "g2"), ("B2", "g2"), ("F", "shared"), ("a1", "unassigned"), ("a2", "unassigned"))))
            put(f"{d}/j.tsv", "c_h1\t150000\tchainA1+\tchainB1+\tbridge\t.\t.\tchaina1+\t1\t1\tarbitrary:chaina2+\n")
            put(f"{d}/r.paf.gz", paf(*reads)); run(f"{S}/review/phase_reads.py", f"{d}/s.agp", f"{d}/ch.agp", f"{d}/j.tsv", f"{d}/g.tsv", f"{d}/o.tsv", "--paf", f"{d}/r.paf.gz", "--suffix", "_h1")
            return table(f"{d}/o.tsv")[0]
    def switch(self, n=3):
        '''reads that leave arm a1 at its right edge and go on in B2, as they do where the arm is on the wrong haplotype; every second one is on the other strand'''
        return [x for i in range(n) for x in ((f"s{i}", 40000, *((0, 20000, "+") if i % 2 else (20000, 40000, "-")), "c_h1", 600000, 180000, 200000), (f"s{i}", 40000, *((20000, 40000, "+") if i % 2 else (0, 20000, "-")), "c_h2", 600000, 200000, 220000))]
    def test_switch_is_found(self):
        r = self.call(self.switch()); self.assertEqual((r["trans"], r["trans_unfit"], r["class"], r["homolog_arm"]), ("3", "0", "conflict", "c_h2:150000-200000"))
    def test_switch_is_found_with_no_common_unitig(self):
        r = self.call(self.switch(), flank=False); self.assertEqual((r["trans"], r["class"], r["homolog_arm"]), ("3", "conflict", "."))
    def test_chimeric_reads_are_no_conflict(self):
        arm = lambda i: (f"x{i}", 40000, 0, 20000, "+", "c_h1", 600000, 180000, 200000)
        for what, other in (("far away", (20000, 40000, "+", "c_h2", 600000, 500000, 520000)), ("wrong strand", (20000, 40000, "-", "c_h2", 600000, 200000, 220000)),
                            ("before the arm", (20000, 40000, "+", "c_h2", 600000, 60000, 80000)), ("same part of the read", (1000, 20000, "+", "c_h2", 600000, 201000, 220000))):
            for flank in (True, False):
                if not flank and what in ("far away", "before the arm"): continue   # with no common unitig, reads that agree on a place count: nothing says where the arm is
                with self.subTest(what, flank=flank):
                    r = self.call([x for i in range(3) for x in (arm(i), (f"x{i}", 40000, *other))], flank); self.assertEqual((r["trans"], r["trans_unfit"], r["class"]), ("0", "3", "no_reads"))
    def test_scattered_reads_with_no_common_unitig(self):
        r = self.call([x for i in range(4) for x in ((f"x{i}", 40000, 0, 20000, "+", "c_h1", 600000, 180000, 200000), (f"x{i}", 40000, 20000, 40000, "+", "c_h2", 600000, 220000 + 50000 * i, 240000 + 50000 * i))], flank=False)
        self.assertEqual((r["trans"], r["trans_unfit"], r["class"]), ("1", "3", "thin"))

class OverlapJoins(unittest.TestCase):
    """chain S is on both haplotypes; the join S|B was made on h2 only, and the unitig of the overlap is S's"""
    def test_scaffold_of_the_join(self):
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/s.agp", agp(("c_h1", [("S", 1, 100000, "+"), 100, ("C", 1, 50000, "+")]), ("c_h2", [("A", 1, 30000, "+"), ("S", 1, 100000, "+"), ("B", 20001, 80000, "+")])))
            put(f"{d}/oj.tsv", "#scaffold\tend_a\tend_b\toverlap\tfirst_unitig\tfirst_base\tlast_unitig\tlast_base\nc_h2\tchainS.g2+\tchainB-\t20000\tS\t80001\tS\t100000\n")
            put(f"{d}/r.paf.gz", paf(("r1", 60000, 0, 60000, "+", "c_h2", 190000, 90000, 150000), ("r2", 60000, 0, 60000, "+", "c_h1", 150100, 40000, 100000)))
            run(f"{S}/validate/join_reads.py", f"{d}/s.agp", f"{d}/m.tsv", f"{d}/r.paf.gz", "--overlaps", f"{d}/oj.tsv", "--overlapsOut", f"{d}/o.tsv"); r = table(f"{d}/o.tsv")[0]
            self.assertEqual((r["scaffold"], r["first"], r["last"], r["through_10000"]), ("c_h2", "110001", "130000", "1"))
    def test_stage_counts_a_read_once(self):
        """each raw_vs_target.hN holds both haplotypes, so the stage gives the ones with the other haplotype taken out"""
        with open(f"{R}/stages/13_rawreads.sh") as f: st = f.read()
        i = st.index("validate/join_reads.py"); block = st[st.rindex("if collapsed", 0, i):i + 200]
        self.assertIn("OP=($A/raw.h*.paf.gz)", block); self.assertIn('"${OP[@]}"', block); self.assertNotIn("raw_vs_target*", block); self.assertLess(st.index("$A/raw.$h.paf.gz"), i)

if __name__ == "__main__": unittest.main()
