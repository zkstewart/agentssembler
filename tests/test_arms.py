#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Which arm of a bubble is built (bubble_arms.py, stage 08), and joins that skip sequence (join_skips.py, stage 05), on made-up data. Run: python3 tests/test_arms.py"""
import os, random, shutil, unittest
from test_chains import Base, R
from agentssembler import report
import bubble_arms as ba, choose_bridges as cb, join_skips as js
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
        for bases, first in ((9, 0), (10, 1), (45, 1)):      # some bases apart: more reads win; a few apart: the names, unless one has twice the reads
            self.assertEqual(self.go({(0, 1): [(9 * k, 9 * k + 1, 9 * k, 9 * k + 1) for k in range(bases)]}, {(0, 1): 9, (1, 0): 14}, [5, 4], "ab")[0], first)
        self.assertEqual(self.go({(0, 1): []}, {(0, 1): 0, (1, 0): 0}, [9, 5], "ba"), [1, 0])

    def test_shared(self):
        """a junction whose rival arm another junction with two other ends can take too; not one that shares an end, nor for a chain that all its paths have"""
        P = {("a+", "b-"): [["m+"], ["n+"]], ("c+", "d-"): [["n+"]], ("e+", "f-"): [["p+", "q+"], ["p+", "r+"]], ("g+", "h-"): [["p-"]], ("e+", "i-"): [["r+"]]}
        self.assertEqual(cb.shared(P), {("a+", "b-")})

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


@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Homologs(Base):
    """a1 - m - b1 and a2 - n - b2: the ends of both haplotypes link to both arms, which are alike near the seams"""
    def test_own_arm(self):
        F, M, O = 36000, 40000, 3000; many = lambda s, n, seed, lo, hi: (lambda t: [t.__setitem__(i, "CATG"["ACGT".index(t[i])]) for i in random.Random(seed).sample(range(lo, hi), n)] and "".join(t))(list(s))
        a, b, m = dna(F, 1), dna(F, 2), dna(M, 3); n = many(m, 160, 7, 0, M); n = n[:M // 2] + dna(60, 8) + n[M // 2:]; a2, b2 = many(a, 140, 5, 0, F - O), many(b, 140, 6, O, F)
        C = {"a1": a, "b1": b, "a2": a2, "b2": b2, "m": a[-O:] + m + b[:O], "n": a[-O:] + n + b[:O]}; w = self.w; fa = lambda name, d: self.put(name, *(f">{k}\n{s}" for k, s in d.items()))
        self.put("p", *((f"a{i}+", f"b{i}-", "yes", c + "+", 9, 9) for i in (1, 2) for c in "mn")); self.put("l", *(x for i in (1, 2) for c in "mn" for x in ((f"a{i}+", c + "-", 0, "NA", O), (c + "+", f"b{i}-", 0, "NA", O))))
        self.put("agp", *((k, 1, len(s), 1, "W", "u" + k, 1, len(s), "+") for k, s in C.items())); fa("c.fa", C)
        for seed in (1, 2):
            rnd = random.Random(seed); reads = [s[p:p + 16000] for s in (a + m + b, a2 + n + b2) for p in (rnd.randrange(len(s) - 16000) for _ in range(25 * len(s) // 16000))]
            fa("r.fa", {f"r{i}": s for i, s in enumerate(reads)}); self.put("z.gz", *((f"r{i}", 16000, 0, 9, "+", "a1", F, 0, F, 9, 9, 60) for i in range(len(reads))))
            self.script("choose_bridges.py", f"{w}/p", f"{w}/l", f"{w}/c.fa", f"{w}/z.gz", f"{w}/r.fa", f"{w}/o", "--minimap2", MM, "--seqkit", SK, "--threads", 2, "--agp", f"{w}/agp")
            self.assertEqual({r[0]: r[3] for r in self.table(f"{w}/o/choices.tsv")}, {"a1+": "m+", "a2+": "n+"}); self.assertEqual({r[9] for r in self.table(f"{w}/o/arms.tsv")}, {"shared"})


class Skips(Base):
    """x and y are joined on 300 bp; the dropped d links both by 20 and 30 kb and has 1,800 bp more"""
    def setUp(self):
        super().setUp(); q = dna(161500, 21); q = q[:81500] + q[79700:80000] + q[81800:]; self.x, self.d, self.y = q[:80000], q[60000:111500], q[81500:]   # a repeat of 300 bp
        self.U = {"x": self.x, "y": self.y, "d": self.d}
        self.put("u.fa", *(f">{k}\n{s}" for k, s in self.U.items())); self.put("u.fa.fai", *((k, len(s), 3, 60, 61) for k, s in self.U.items()))
        self.put("g", ("L", "x", "+", "y", "+", "300M"), ("L", "x", "+", "d", "+", "20000M"), ("L", "d", "+", "y", "+", "30000M")); self.put("keep", "x", "y")
        self.script("build_chains.py", "--keep", self.w + "/keep", "--gfa", self.w + "/g", "--fai", self.w + "/u.fa.fai", "--out", self.w + "/c")

    def reads(self, built, dropped):
        """to the chain, as minimap2 would write them; the dropped version's in one alignment or in two"""
        n = 159700; row = lambda i, q0, q1, t0, t1, cg, st="+": (i, 14000, q0, q1, st, "chain0001", n, t0, t1, 9, 9, 0, "tp:A:P\tcg:Z:" + cg); L = []
        for i in range(built): L.append(row(f"b{i}", 0, 14000, 73000 + i, 87000 + i, "14000M"))
        for i in range(dropped):
            if i % 3 == 0: L += [row(f"d{i}", 0, 7000, 73000, 80000, "7000M"), row(f"d{i}", 8800, 14000, 80000, 85200, "5200M")]
            elif i % 3 == 1: L += [row(f"d{i}", 0, 5200, 80000, 85200, "5200M", "-"), row(f"d{i}", 7000, 14000, 73000, 80000, "7000M", "-")]
            else: L.append(row(f"d{i}", 0, 14000, 73000, 85200, "7000M1800I5200M"))
        self.put("r.gz", *L)

    def go(self, *extra):
        self.script("join_skips.py", *(f"{self.w}/{k}" for k in ("c.agp", "c.joins.tsv", "g", "u.fa.fai", "c.joins.tsv", "r.gz", "o.tsv")), *extra); return self.table(f"{self.w}/o.tsv")

    def test_calls(self):
        for built, dropped, want in ((7, 19, "dropped"), (0, 10, "dropped"), (19, 7, "built"), (9, 11, "both"), (1, 2, "few")):
            self.reads(built, dropped); (r,) = self.go(); self.assertEqual(r[2:], ["x+", "y+", "300", "d", "20000", "1800", str(built), str(dropped), "0", want])
            self.assertEqual([l.split("\t")[:2] for l in open(f"{self.w}/o.txt")], [["chain0001", "80000"]] if want == "dropped" else [])
        self.put("rep", ("chain9", 9, "d+")); self.assertEqual(self.go("--repeat", f"{self.w}/rep"), [])

    def test_no_row(self):
        """a dropped unitig with the same length is only the longer way of writing the same join; one with an overlap no longer than the join's says nothing"""
        self.reads(0, 9); self.put("g", ("L", "x", "+", "y", "+", "300M"), ("L", "x", "+", "d", "+", "20000M"), ("L", "d", "+", "y", "+", "31800M")); self.assertEqual(self.go(), [])
        self.put("g", ("L", "x", "+", "y", "+", "300M"), ("L", "x", "+", "d", "+", "20000M"), ("L", "d", "+", "y", "+", "9000M")); self.assertEqual(self.go(), [])

    def test_less(self):
        """the dropped way can be the shorter one"""
        self.assertEqual(next(iter(js.skips([("c", 9, "x+", "y+", "300")], {("x", "+"): {("d", "-"): 40000}, ("d", "+"): {("y", "-"): 40000}, ("y", "-"): {}}, {"d": 78000}, set(), set(), 1.3, 10000, 3, 50)))[-1], -1700)

    def test_recipe(self):
        """D04: the break from the .txt, then stage 06 gives the unitig back, and it is a path between the two pieces with the lost bases"""
        from bridge_targets import layout, sequence
        self.reads(2, 9); self.go(); self.put("h.gz"); os.mkdir(f"{self.w}/b"); w = self.w
        self.script("break_chain.py", f"{w}/o.txt", f"{w}/c.agp", f"{w}/h.gz", f"{w}/b", f"{w}/u.fa")
        self.put("cn", *((k, len(s), 20, 1, 1, 27, 1, 1, "normal", "redundant") for k, s in self.U.items())); self.put("rep")
        self.script("restore_connectors.py", f"{w}/b/chains.agp", f"{w}/g", f"{w}/cn", f"{w}/rep", f"{w}/con", "--repeat", 100); self.assertEqual([(r[0], r[-1]) for r in self.table(f"{w}/con")], [("d", "chain0001|chain0001b")])
        self.script("add_restored_arms.py", f"{w}/con", f"{w}/u.fa.fai", f"{w}/b/chains.agp", f"{w}/cc", "chain8"); self.script("agp_to_fasta.py", f"{w}/b/chains.agp", f"{w}/u.fa", f"{w}/ch.fa")
        S = {}
        for l in open(f"{w}/ch.fa"):
            if l[0] == ">": k = l[1:].split()[0]; S[k] = ""
            else: S[k] += l.strip()
        L = {k: len(s) for k, s in S.items()}; self.put("fai", *((k, n) for k, n in L.items()))
        self.script("chain_end_links.py", f"{w}/b/chains.agp", f"{w}/g", f"{w}/h.gz", f"{w}/fai", f"{w}/ends"); self.put("gr", *((k, n, "g01" if k[5] != "8" else "unassigned") for k, n in L.items()))
        self.script("chain_bridges.py", f"{w}/ends", f"{w}/gr", f"{w}/br"); (r,) = self.table(f"{w}/br.bridges.tsv"); self.assertEqual(r[:4], ["chain0001+", "chain0001b-", "yes", "chain8001+"])
        ov = {frozenset(x[:2]): int(x[4]) for x in self.table(f"{w}/ends")}; path = [r[3]]; t = layout(L, ov, r[0], r[1], path, 40000)
        self.assertEqual(sequence(S, r[0], r[1], path, t)[20000:60000 + 1800], (self.x + self.d[20000:] + self.y[30000:])[40000:81800])


class Reports(Base):
    def test_stage08_and_10(self):
        """named from 1 kb, or with more reads on the other path; an alarm from twice the reads; none where another junction of the two ends takes the other path"""
        self.put("13_scaffold/bridges/arms.tsv", ("a+", "b-", "m+", "n+", 0, 5000, 1, "22", "7.5", "first"), ("c+", "d-", "p+", "q+", 60, 0, 1, "9", "8", "both"))
        L, al = report.arm_versions(self.w, False); self.assertEqual(al, []); self.assertIn("m+ (0 bp of its own, 22 reads) taken, n+ (5,000 bp, 7.5 reads) not", L[1]); self.assertNotIn("p+", " ".join(L)); self.assertIn("<TAB>drop<TAB>", L[-1])
        self.put("13_scaffold/bridges/arms.tsv", ("a+", "b-", "m+", "m+,n+", 0, 5000, 1, "5", "22", "other"), ("c+", "d-", "p+", "q+", 0, 5000, 1, "5", "22", "shared"))
        L, (x,) = report.arm_versions(self.w, False); self.assertIn("no chain of its own", x); self.assertNotIn("p+", x); self.assertIn("p+ (0 bp of its own, 5 reads) taken, q+ (5,000 bp, 22 reads) not; another junction can take the same arm", " ".join(L))
        self.put("13_scaffold/bridges/arms.tsv", ("a+", "b-", "m+", "n+", 0, 5000, 1, "22", "7.5", "first"))
        ch = lambda *r, how="coverage": self.put("12_shared/choices.tsv", *((x, y, "yes", p, 1, 1, 0, 9, how + ":.") for x, y, p in r)); ch(("a.g01+", "b.g01-", "n+"))
        _, (x,) = report.arm_versions(self.w, True, built=True); self.assertIn("a.g01+ to b.g01-: n+ (5,000 bp of its own, 7.5 reads) taken, m+ (0 bp, 22 reads) not", x); self.assertIn("edits/arms.tsv", x)
        ch(("a.g01+", "b.g01-", "n+"), ("a.g02+", "b.g02-", "m+")); self.assertEqual(report.arm_versions(self.w, True, built=True)[1], [])
        ch(("a.g01+", "b.g01-", "n+"), how="edit"); self.assertEqual(report.arm_versions(self.w, True, built=True)[1], [])
        os.remove(f"{self.w}/13_scaffold/bridges/arms.tsv"); self.assertEqual(report.arm_versions(self.w, True), ([], []))

    def test_stage05(self):
        self.assertEqual(report.skip_lines(self.w), ([], [])); r = lambda a, b, k: ("c1", 80000, "x+", "y+", 300, "d", 20000, 1800, a, b, 0, k)
        self.put("10_groups/join_skips.d04.tsv", r(9, 1, "built")); self.assertEqual(report.skip_lines(self.w)[1], [])
        self.put("10_groups/join_skips.d04.tsv", r(9, 1, "built"), r(7, 19, "dropped")); L, (x,) = report.skip_lines(self.w); self.assertEqual(len(L), 2); self.assertIn("+1,800 bp; reads with the chain's length 7, with the other 19", x)


if __name__ == "__main__": unittest.main()
