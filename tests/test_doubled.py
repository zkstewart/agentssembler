#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Sequence written twice, or left out, and the reports that say so. Run: python3 tests/test_doubled.py"""
import gzip, os, random, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
def run(script, *a): return subprocess.run([sys.executable, f"{R}/scripts/{script}", *map(str, a)], capture_output=True, text=True)
def seq(n, r): return "".join(r.choices("ACGT", k=n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def table(t): return [l.split("\t") for l in t.splitlines() if l and l[0] != "#"]
def put(p, t):
    with open(p, "w") as f: f.write(t)
def get(p):
    with open(p) as f: return f.read()
def fasta(path, S, width=None):
    with open(path, "w") as o, open(path + ".fai", "w") as f:
        for n, s in S.items():
            w = width or len(s); o.write(f">{n}\n"); f.write(f"{n}\t{len(s)}\t{o.tell()}\t{w}\t{w + 1}\n"); o.writelines(s[i:i + w] + "\n" for i in range(0, len(s), w))
def mutate(s, every, r): return "".join(r.choice([x for x in "ACGT" if x != c]) if i % every == every // 2 else c for i, c in enumerate(s))
class T(unittest.TestCase):
    def ok(self, r): self.assertEqual(r.returncode, 0, r.stderr); return r.stdout
    def test_kmerlib(self):
        from kmerlib import Fasta, kmers
        r = random.Random(1); s = seq(300, r); s = s[:100] + "N" + s[101:]; num = {c: i for i, c in enumerate("ACGT")}
        val = lambda t: sum(num[c] * 4 ** i for i, c in enumerate(reversed(t)))
        for K in (31, 16, 5):
            k, fw, ok = kmers(s.encode(), K); self.assertEqual(len(k), 301 - K)
            for i in range(0, 301 - K, 7):
                t = s[i:i + K]; self.assertEqual(ok[i], "N" not in t)
                if ok[i]: self.assertEqual((int(k[i]), bool(fw[i])), (min(val(t), val(rc(t))), val(t) < val(rc(t))))
        self.assertEqual(len(kmers(b"ACGT")[0]), 0)
        with tempfile.TemporaryDirectory() as d:
            for w in (None, 60): fasta(f"{d}/a.fa", {"x": s, "y": s[::-1]}, w); F = Fasta(f"{d}/a.fa"); self.assertEqual([F.get("y", a, b).decode() for a, b in ((0, 300), (59, 61), (60, 120), (290, 400))], [s[::-1][a:b] for a, b in ((0, 300), (59, 61), (60, 120), (290, 400))])
    def build(self, d, S):
        """scaffolds from lists of pieces, a gap where a piece is None"""
        fa = {}; agp = []
        for n, v in S.items():
            p = 0; fa[n] = ""
            for i, x in enumerate(v):
                m = len(x) if x else 100; agp.append(f"{n}\t{p + 1}\t{p + m}\t{i + 1}\t" + (f"W\tu{n}{i}\t1\t{m}\t+\n" if x else "U\t100\tscaffold\tyes\tproximity_ligation\n")); p += m; fa[n] += x or "N" * 100
        fasta(f"{d}/s.fa", fa); put(f"{d}/s.agp", "".join(agp)); return agp
    def test_gap_copies(self):
        # s1: 12 kb end one side of a gap and start the other. s2: the two arms of a bubble, 0.5% apart. s3: a copy turned round, beyond a second gap.
        # s4: a 12 kb copy 60 kb from the gap, and one inside a run: neither is listed. s5: a repeat array on both sides. s6: nothing.
        r = random.Random(2); o, arm, inv, far, unit = seq(12000, r), seq(15000, r), seq(11000, r), seq(12000, r), seq(170, r); u = lambda n: seq(n, r)
        with tempfile.TemporaryDirectory() as d:
            agp = self.build(d, {"s1_h1": [u(30000) + o, None, o + u(30000)], "s2_h1": [u(30000) + arm, None, mutate(arm, 200, r) + u(30000)], "s3_h1": [u(30000) + inv, None, u(30000), None, rc(inv) + u(9000)],
                                 "s4_h1": [far + u(60000), None, u(60000) + far + u(5000) + far], "s5_h1": [u(20000) + unit * 70, None, unit * 70 + u(20000)], "s6_h1": [u(20000), None, u(20000)]})
            t = table(self.ok(run("review/gap_copies.py", f"{d}/s.agp", f"{d}/s.fa"))); got = {x[0]: x for x in t}; self.assertEqual(sorted(got), ["s1_h1", "s2_h1", "s3_h1", "s5_h1"]); self.assertEqual(len(t), 4)
            self.assertEqual(got["s1_h1"][1:8], ["30000", "42000", "42100", "54100", "+", "12000", "same"]); self.assertEqual((got["s2_h1"][7], got["s3_h1"][5], got["s3_h1"][7], got["s5_h1"][7]), ("alike", "-", "same", "array"))
            self.assertEqual(got["s3_h1"][12], "30000"); self.assertGreater(int(got["s2_h1"][6]), 14000)
            # with reads: the two sides of s1 at half a haplotype each
            C = [l.split("\t") for l in agp if "\tW\t" in l]; put(f"{d}/c.agp", "".join(f"c{s[5]}\t1\t{s[7]}\t1\tW\t{s[5]}\t1\t{s[7]}\t+\n" for s in C)); put(f"{d}/w.tsv", "".join(f"c{s[5]}\t0\t{s[7]}\t25\t0\t0\n" for s in C))
            x = [x for x in table(self.ok(run("review/gap_copies.py", f"{d}/s.agp", f"{d}/s.fa", "--chains", f"{d}/c.agp", "--depth", f"{d}/w.tsv", "--hap", 50))) if x[0] == "s1_h1"][0]; self.assertEqual(x[13:17], ["0.50", "0.50", "cus1_h10", "cus1_h12"])
    def test_gap_copies_longer_than_the_window(self):
        # windows of 20, 80 and 320 kb. s1: 60 kb on both sides of a gap, too long for the first. s2: 110 kb turned round, cut short by the first. s3: 90 kb, for the third.
        # s4: 12 kb at a gap that recurs 40 kb inside, so only the first window sees two of it. s5: 12 kb inside a run and 40 kb from the gap: not at a gap at any window
        # s6: 15 kb, 1.7% apart
        r = random.Random(6); u = lambda n: seq(n, r); a, b, c, e, f, g = u(60000), u(110000), u(90000), u(12000), u(12000), u(15000); m = mutate(e, 900, r)
        with tempfile.TemporaryDirectory() as d:
            self.build(d, {"s1_h1": [u(90000) + a, None, a + u(90000)], "s2_h1": [u(200000) + b, None, rc(b) + u(200000)], "s3_h1": [u(90000) + c, None, c + u(90000)],
                           "s4_h1": [u(50000) + e, None, e + u(30000) + m + u(50000)], "s5_h1": [u(50000) + f + u(40000), None, u(40000) + f + u(50000)], "s6_h1": [u(30000) + g, None, mutate(g, 60, r) + u(30000)]})
            t = table(self.ok(run("review/gap_copies.py", f"{d}/s.agp", f"{d}/s.fa", "--window", 20000, "--maxEdge", 2000))); self.assertEqual([x[0] for x in t], ["s2_h1", "s3_h1", "s1_h1", "s6_h1", "s4_h1"]); self.assertEqual(t.pop(3)[7], "alike")
            for x, n in zip(t, (110000, 90000, 60000, 12000)): self.assertAlmostEqual(int(x[6]), n, delta=n / 100); self.assertEqual(x[7], "same"); self.assertLess(max(int(x[10]), int(x[11])), 500)
    def test_gap_copies_report(self):
        from agentssembler.report import gap_copies_report as rep
        row = lambda s, k, a=(1000, 9000, 9100, 17100): "\t".join(map(str, (s, *a, "+", 8000, k, "1.00", "0.00", 0, 0, 0, "0.50", "0.50", "c1", "c2"))) + "\n"
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/g", "#h\n" + row("s1", "same") + row("s2", "alike") + row("s3", "array")); out, al = rep(d, {"ploidy": 2}, "g", "D16", "p")
            self.assertIn("1, 8 kb", out[0]); self.assertIn("2 stretches stand twice", al[0]); self.assertIn("s1:1,000-9,000 and 9,100-17,100 (8 kb, same, reads 0.50 + 0.50; c1 | c2)", al[0]); self.assertNotIn("s3", al[0])
            put(f"{d}/p", "s1\t900\t9000\t9100\t17000\t+\t8000\t0\t1\t1\t1\t1\tgap\tone_copy\tc1\tc2\n"); self.assertIn("1 stretch stands", rep(d, {"ploidy": 1}, "g", "D16", "p")[1][0]); self.assertIn("2 stretches", rep(d, {"ploidy": 2}, "g", "D16", "p")[1][0])
            put(f"{d}/g", "#h\n" + row("s1", "same") * 13); al = rep(d, {"ploidy": 2}, "g", "D16")[1][0]; self.assertIn("13 stretches", al); self.assertIn("; and 3 more in the table", al); self.assertNotIn("Nearly always", al)
            put(f"{d}/g", "#h\n"); self.assertEqual(rep(d, {"ploidy": 2}, "g", "D16"), ([], [])); self.assertEqual(rep(d, {"ploidy": 2}, "none", "D16"), ([], []))
    def test_unlinked_overlaps(self):
        # a+ runs into b- over 20 kb at half a haplotype each: one haplotype's. c+ and d+ (d reversed) share 20 kb that e holds inside: both have it.
        # f+ and g- share 20 kb and have a graph link: not listed. h and i start alike (parallel, as alleles do): not tip to tip.
        r = random.Random(3); u = lambda n: seq(n, r); s, t, v, w = u(20000), u(20000), u(20000), u(20000)
        S = dict(a=u(30000) + s, b=s + u(30000), c=u(30000) + t, d=u(30000) + rc(t), e=u(300000) + t + u(300000), f=u(30000) + v, g=v + u(30000), h=w + u(30000), i=w + u(30000)); depth = dict(a=25, b=25, c=33, d=33, e=34)
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/c.fa", S); put(f"{d}/l", "#h\nf+\tg-\t0\tNA\t20000\na+\tb-\t1\t5\t0\n"); put(f"{d}/w", "#h\n" + "".join(f"{c}\t{x}\t{x + 10000}\t{depth.get(c, 50)}\t0\t0\n" for c in S for x in range(0, len(S[c]), 10000)))
            got = [(x[0], x[1], x[2], x[5], x[8], x[9]) for x in table(self.ok(run("review/unlinked_overlaps.py", f"{d}/c.fa", f"{d}/l", f"{d}/w", "--hap", 50)))]
            self.assertEqual(sorted(got), [("a+", "b-", "20000", "2", "1.00", "one_haplotype"), ("c+", "d+", "20000", "3", "2.00", "both")])
            # with fewer 31-mers held at once (a build with much more chain-end sequence): the same pairs
            few = table(self.ok(run("review/unlinked_overlaps.py", f"{d}/c.fa", f"{d}/l", f"{d}/w", "--hap", 50, "--most", 10000))); self.assertEqual(sorted((x[0], x[1], x[2], x[5], x[8], x[9]) for x in few), sorted(got))
            # stage 09: neighbours in the order are listed as written twice, with the row that joins them; with a chain between them they are not
            put(f"{d}/u", "a+\tb-\t20000\t1.00\t0.00\t2\t.5\t.5\t1\tone_haplotype\t50000\t50000\n"); put(f"{d}/n", "#h\n")
            def wt(o): put(f"{d}/o", "".join(f"g1\t{i + 1}\t{c}\t{z}\t1\n" for i, (c, z) in enumerate(o))); return table(self.ok(run("review/written_twice.py", f"{d}/o", f"{d}/n", f"{d}/n", f"{d}/c.fa.fai", "--unlinked", f"{d}/u", "--proposals", f"{d}/pr")))
            self.assertEqual(wt(["a+", "b+"]), [["g1", "a+", "b+", "20000", "0", "0", "sequence"]]); self.assertEqual(table(get(f"{d}/pr"))[0][:3], ["a+", "b-", "overlap:20000"]); self.assertEqual(wt(["a+", "c+", "b+"]), []); self.assertEqual(wt(["b+", "a+"]), [])
    def test_allele_table_lists_what_it_drops(self):
        # e's unitig loses its last 5 kb to its neighbour, so its alignment inside a is dropped: listed, cut, and used by the check for a chain held twice
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/c.agp", "A\t1\t200000\t1\tW\tua\t1\t200000\t+\nE\t1\t55000\t1\tW\tue\t1\t55000\t+\n")
            with gzip.open(f"{d}/s.gz", "wt") as o: o.write("ua\t200000\t20000\t80000\t+\tue\t60000\t0\t60000\t60000\t60000\t60\tde:f:0.0\tcg:Z:60000M\n")
            self.ok(run("allele_table.py", f"{d}/c.agp", f"{d}/s.gz", f"{d}/al")); self.assertEqual(table(get(f"{d}/al.blocks.tsv")), []); self.assertEqual(table(get(f"{d}/al.pairs.tsv")), [])
            self.assertEqual(table(get(f"{d}/al.clipped.tsv")), [["A", "20000", "75000", "E", "0", "55000", "0.0", "+", "allele"]]); put(f"{d}/g", "A\t200000\tg1\nE\t55000\tg1\n")
            self.assertEqual(table(self.ok(run("review/group_copies.py", f"{d}/g", f"{d}/al.blocks.tsv"))), []); self.assertEqual([x[0] for x in table(self.ok(run("review/group_copies.py", f"{d}/g", f"{d}/al.blocks.tsv", f"{d}/al.clipped.tsv")))], ["E"])
            self.ok(run("allele_table.py", f"{d}/c.agp", f"{d}/s.gz", f"{d}/al", "--clip")); self.assertEqual(table(get(f"{d}/al.clipped.tsv")), []); self.assertEqual(len(table(get(f"{d}/al.blocks.tsv"))), 1)
    def test_group_copies_long_part(self):
        # 400 kb of a 600 kb chain is 67%: a copy all the same. 67% of a short chain is not enough
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/g", "a\t600000\tg1\nb\t900000\tg1\nc\t60000\tg1\n"); put(f"{d}/b", "a\t0\t400000\tb\t0\t400000\t0.0\t+\nc\t0\t40000\tb\t500000\t540000\t0.0\t+\n")
            self.assertEqual([(x[0], x[6]) for x in table(self.ok(run("review/group_copies.py", f"{d}/g", f"{d}/b")))], [("a", "0.67")])
    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "needs minimap2 and samtools")
    def test_tail_far_end(self):
        # gap between x+ and y+. Tail z+ on x's end: its last 8 of 60 kb start y. Tail v+ on the other gap shares nothing.
        r = random.Random(4); u = lambda n: seq(n, r); s = u(8000); C = dict(x=u(40000), y=s + u(40000), z=u(52000) + s, v=u(30000), k=u(20000))
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/c.fa", C); fasta(f"{d}/t.fa", {"chr1_h1": C["x"] + "N" * 100 + C["y"] + "N" * 100 + C["k"]}); put(f"{d}/n", "g1\tchr1_h1\t.\n"); put(f"{d}/cl", "".join(f"{c}\t1\t50\n" for c in C))
            put(f"{d}/j", "#h\nchr1_h1\t40000\tx+\ty+\thic\t.\nchr1_h1\t88100\ty+\tk+\thic\t.\n"); put(f"{d}/tl", "#h\nx+\tg1\tz+\tonly\t1\t60000\ny+\tg1\tv+\tonly\t1\t30000\n")
            self.ok(run("rawreads/tail_checks.py", "--tails", f"{d}/tl", "--chains", f"{d}/c.fa", "--target", f"{d}/t.fa", "--names", f"{d}/n", "--class", f"{d}/cl", "--hapDepth", 50, "--ploidy", 2, "--junctions", f"{d}/j", "--out", f"{d}/o", "--threads", 1))
            self.assertEqual([(x[0], x[8], *x[-3:]) for x in table(get(f"{d}/o"))], [("x+", "0.0", "y-", "8000", "far_end_repeats_next_chain"), ("y+", "0.0", "k-", "0", "pass")])
    def test_every_unplaced_chain_has_a_reason(self):
        # u1 and u5 are placed on two chromosomes. u2 touches chr1 and is 400 kb; u3 touches chr1 and is 100 kb; u4 touches nothing; u6 touches both
        with tempfile.TemporaryDirectory() as d:
            n = dict(c1=900, c2=400, c3=100, c4=500, c5=900, c6=350); pl = dict(c1="chr1_h1", c5="chr2_h1", c7="chr1_h2", c8="chr2_h2"); n.update(c7=900, c8=900)
            put(f"{d}/p", "#h\n" + "".join(f"{c}\t{k * 1000}\t.\t{pl.get(c, '.')}\t{'placed' if c in pl else 'unplaced:no_group'}\n" for c, k in n.items())); put(f"{d}/c.agp", "".join(f"{c}\t1\t{k * 1000}\t1\tW\tu{c[1]}\t1\t{k * 1000}\t+\n" for c, k in n.items()))
            put(f"{d}/g", "".join(f"L\t{x}\t+\t{y}\t+\t0M\n" for x, y in (("u1", "u2"), ("u1", "u3"), ("u1", "u6"), ("u5", "u6")))); put(f"{d}/l", ""); put(f"{d}/a.final.agp", "".join(f"{s}\t1\t900000\t1\tW\tu{c[1]}\t1\t900000\t+\n" for c, s in pl.items()))
            put(f"{d}/un.fa", "".join(f">unplaced_{c}\n{'A' * k}\n" for c, k in n.items() if c not in pl) + ">repeat_c9\nACGT\n"); o = self.ok(run("review/unplaced_components.py", f"{d}/p", f"{d}/c.agp", f"{d}/g", f"{d}/l")); put(f"{d}/co", o)
            self.assertIn("small component, 100 kb; graph contacts: {'chr1_h1': 1}; chains: c3", o); self.assertNotIn("1 chains, 0.10 Mb", o)
            for f in ("rp", "dp", "al"): put(f"{d}/{f}", "#h\n")
            o = self.ok(run("validate/unloc_scaffolds.py", f"{d}/a.final.agp", f"{d}/un.fa", f"{d}/o", "--hap", 50, "--components", f"{d}/co", "--placement", f"{d}/p", "--repeat", f"{d}/rp", "--depth", f"{d}/dp", "--chainsAgp", f"{d}/c.agp", "--alleles", f"{d}/al"))
            self.assertEqual([x[1] for x in table(get(f"{d}/o/a.unloc.tsv"))], ["c2"]); S = {x[0]: (x[2], x[3]) for x in table(get(f"{d}/o/a.unloc.skipped.tsv"))}
            self.assertEqual({c: k for c, (_, k) in S.items()}, {"c3": "small_component", "c4": "no_contact", "c6": "several_chromosomes", "repeat_c9": "set_aside"}); self.assertIn("chr1 only", S["c3"][0]); self.assertIn("left unplaced 4", o)
if __name__ == "__main__": unittest.main()
