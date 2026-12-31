#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Which arm of a bubble is built (bubble_arms.py, stage 08), on made-up data. Run: python3 tests/test_arms.py"""
import os, random, shutil, unittest
from test_chains import Base, R
from agentssembler import report
import bubble_arms as ba
MM = os.environ.get("MINIMAP2") or shutil.which("minimap2"); SK = os.environ.get("SEQKIT") or shutil.which("seqkit")
TR = str.maketrans("ACGT", "TGCA")


def dna(n, seed): r = random.Random(seed); return "".join(r.choices("ACGT", k=n))
def snv(s, at): return s[:at] + "CATG"["ACGT".index(s[at])] + s[at + 1:]


class Rank(unittest.TestCase):
    """order() on given differences and reads: no program needed"""
    def go(self, found, votes, seams, names):
        found = dict(found); found.update({(j, i): ba.turned(d) for (i, j), d in found.items()}); return ba.order(found, votes, seams, names)

    def test_rule(self):
        big, snp = {(0, 1): [(9, 9, 9, 3009)]}, {(0, 1): [(9, 10, 9, 10)]}
        self.assertEqual(self.go(big, {(0, 1): 7.5, (1, 0): 22}, [5, 4], "ab"), [1, 0])       # the seams said the other one
        self.assertEqual(self.go(big, {(0, 1): 0, (1, 0): 0}, [4, 5], "ab"), [1, 0])           # no read there: the seams, as before
        self.assertEqual(self.go(snp, {(0, 1): 12, (1, 0): 9}, [5, 9], "ab"), [0, 1]); self.assertEqual(self.go(snp, {(0, 1): 9, (1, 0): 12}, [5, 9], "ab"), [0, 1])
        self.assertEqual(self.go(snp, {(0, 1): 2, (1, 0): 15}, [9, 5], "ab"), [1, 0])
        self.assertEqual(self.go({(0, 1): []}, {(0, 1): 0, (1, 0): 0}, [9, 5], "ba"), [1, 0])

    def test_edges(self):
        """an insert counts by its two edges; a read with a deletion there holds neither, and one that ends short of side bases does not count"""
        r = [(0, 9000, "9000M"), (0, 21000, "5000M10000D6000M"), (13000, 30000, "17000M"), (4000, 30000, "26000M")]
        self.assertEqual([sum(ba.holds(x, at, 2000) for x in r) for at in (5000, 15000)], [1, 2])
        self.assertEqual(ba.lift([(10, 10, 10, 60), (100, 130, 150, 150)], 200), 220)

    def test_one_difference_needs_no_alignment(self):
        a = dna(9000, 1); self.assertEqual(ba.align("/nonexistent", a, a), []); self.assertEqual(ba.align("/nonexistent", a, snv(a, 4000)), [(4000, 4001, 4000, 4001)])
        (x, y, u, v), = ba.align("/nonexistent", a, a[:4000] + dna(700, 2) + a[4000:]); self.assertEqual((y - x, v - u), (0, 700))


@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Bubbles(Base):
    """a - arms - b, with reads drawn from each arm as given; the answer is the arm with more reads"""
    def bubble(self, mids, depth, names=None, seed=1, turn=False):
        a, b, rnd = dna(26000, 11), dna(26000, 12), random.Random(seed); names = names or [f"m{i}" for i in range(len(mids))]
        chains = {"a": a, "b": b, **{n: a[-6000:] + m + b[:6000] for n, m in zip(names, mids)}}; reads = []
        for m, d in zip(mids, depth):
            s = a + m + b; reads += [s[p:p + 11000] for p in (rnd.randrange(8000, 26000 + len(m) + 6000) for _ in range(d * (24000 + len(m)) // 11000))]
        reads = [s if rnd.random() < .5 else s.translate(TR)[::-1] for s in reads]
        fa = lambda name, d: self.put(name, *(f">{k}\n{s}" for k, s in d.items()))
        ends = ("b-", "a+") if turn else ("a+", "b-"); path = lambda n: n + ("-" if turn else "+")
        self.put("p", *((*ends, "yes", path(n), len(chains[n]), 6000) for n in names)); self.put("l", *(x for n in names for x in (("a+", n + "-", 0, "NA", 6000), (n + "+", "b-", 0, "NA", 6000))))
        self.put("z.gz", *((f"r{i}", len(s), 0, 9, "+", "a", 26000, 0, 26000, 9, 9, 60) for i, s in enumerate(reads)))
        self.put("agp", *((n, 1, len(chains[n]), 1, "W", f"u{i}", 1, len(chains[n]), "+") for i, n in enumerate(names)))
        shutil.rmtree(f"{self.w}/o", ignore_errors=True)
        self.script("choose_bridges.py", f"{self.w}/p", f"{self.w}/l", fa("c.fa", chains), f"{self.w}/z.gz", fa("r.fa", {f"r{i}": s for i, s in enumerate(reads)}), f"{self.w}/o",
                    "--minimap2", MM, "--seqkit", SK, "--threads", 2, "--agp", f"{self.w}/agp")
        (row,), arms = self.table(f"{self.w}/o/choices.tsv"), self.table(f"{self.w}/o/arms.tsv"); return row[3][:-1], arms

    def test_insert(self):
        m = dna(4000, 3); long = m[:2000] + dna(5000, 4) + m[2000:]
        for seed in (1, 2, 3):
            got, (r,) = self.bubble([m, long], [24, 8], seed=seed); self.assertEqual(got, "m0"); self.assertEqual((r[4:7], r[9]), (["0", "5000", "1"], "first"))
        got, (r,) = self.bubble([m, long], [8, 24]); self.assertEqual(got, "m1"); self.assertEqual(r[4:6], ["5000", "0"])

    def test_one_base(self):
        m = dna(4000, 5)
        for seed in (1, 2): self.assertEqual(self.bubble([m, snv(m, 2000)], [4, 26], seed=seed), ("m1", []))

    def test_third_arm(self):
        """two arms one base apart share the reads of one version, which has more than the third in all, but neither has alone"""
        m = dna(4000, 6)
        for seed in (1, 2): self.assertIn(self.bubble([m[:2000] + dna(3000, 7) + m[2000:], m, snv(m, 500)], [16, 12, 12], seed=seed)[0], ("m1", "m2"))

    def test_satellite(self):
        """arrays of one unit, 18 and 30 copies: the insert has no place of its own"""
        u = dna(171, 8); m = lambda n: dna(1500, 9) + u * n + dna(1500, 10)
        for depth, want in (([26, 8], "m0"), ([8, 26], "m1")): self.assertEqual(self.bubble([m(18), m(30)], depth)[0], want)

    def test_alike(self):
        """the same sequence twice: always the first by unitig name, whatever the reads, the chain names and the end it is written from"""
        m = dna(4000, 13)
        for names, seed, turn in ((["m5", "m2"], 1, False), (["m2", "m5"], 2, False), (["m5", "m2"], 3, True)): self.assertEqual(self.bubble([m, m], [14, 14], names, seed, turn)[0], names[0])


class Reports(Base):
    def test_stage08_and_10(self):
        """named from 1 kb, or with more reads on the other path; an alarm from twice the reads; none where another junction of the two ends takes the other path"""
        self.put("13_scaffold/bridges/arms.tsv", ("a+", "b-", "m+", "n+", 0, 5000, 1, "22", "7.5", "first"), ("c+", "d-", "p+", "q+", 60, 0, 1, "9", "8", "both"))
        L, al = report.arm_versions(self.w, False); self.assertEqual(al, []); self.assertIn("m+ (0 bp of its own, 22 reads) taken, n+ (5,000 bp, 7.5 reads) not", L[1]); self.assertNotIn("p+", " ".join(L)); self.assertIn("<TAB>drop<TAB>", L[-1])
        ch = lambda *r, how="coverage": self.put("12_shared/choices.tsv", *((x, y, "yes", p, 1, 1, 0, 9, how + ":.") for x, y, p in r)); ch(("a.g01+", "b.g01-", "n+"))
        _, (x,) = report.arm_versions(self.w, True, built=True); self.assertIn("a.g01+ to b.g01-: n+ (5,000 bp of its own, 7.5 reads) taken, m+ (0 bp, 22 reads) not", x); self.assertIn("edits/arms.tsv", x)
        ch(("a.g01+", "b.g01-", "n+"), ("a.g02+", "b.g02-", "m+")); self.assertEqual(report.arm_versions(self.w, True, built=True)[1], [])
        ch(("a.g01+", "b.g01-", "n+"), how="edit"); self.assertEqual(report.arm_versions(self.w, True, built=True)[1], [])
        os.remove(f"{self.w}/13_scaffold/bridges/arms.tsv"); self.assertEqual(report.arm_versions(self.w, True), ([], []))


if __name__ == "__main__": unittest.main()
