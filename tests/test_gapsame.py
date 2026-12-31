#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The same sequence on both sides of a gap, chains that are rings, reads of low MAPQ at a gap, the two copies of a joined overlap, organelle unitigs. Made-up data only. Run: python3 tests/test_gapsame.py"""
import gzip, os, random, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/scripts/review"]
from test_gapfill import MM, SK, Gap, gaplib, mutate, put, raw, rc, run, seq
from test_manual_fills import cons
from agentssembler import report
def fasta(p, S):
    with open(p, "w") as o, open(p + ".fai", "w") as f:
        for n, s in S.items(): o.write(f">{n}\n"); f.write(f"{n}\t{len(s)}\t{o.tell()}\t{len(s)}\t{len(s) + 1}\n"); o.write(s + "\n")
def table(t): return [l.split("\t") for l in t.splitlines() if l and l[0] != "#"]
class T(unittest.TestCase):
    def ok(self, r): self.assertEqual(r.returncode, 0, r.stderr); return r.stdout

class Copies(T):
    def build(self, d, S):
        fa = {}; rows = []
        for n, v in S.items():
            p = 0; fa[n] = ""
            for i, x in enumerate(v): m = len(x) if x else 100; rows.append(f"{n}\t{p + 1}\t{p + m}\t{i + 1}\t" + (f"W\tu{n}{i}\t1\t{m}\t+" if x else "U\t100\tscaffold\tyes\tx")); p += m; fa[n] += x or "N" * 100
        fasta(f"{d}/s.fa", fa); put(f"{d}/s.agp", "\n".join(rows) + "\n"); W = [l.split("\t") for l in rows if "\tW\t" in l]
        put(f"{d}/c.agp", "".join(f"c{s[5]}\t1\t{s[7]}\t1\tW\t{s[5]}\t1\t{s[7]}\t+\n" for s in W)); return W
    def test_in_a_repeat(self):
        # units of 700 bp, over 3% apart: the overlap of 14 kb is all repeat. s1: 0.5% apart, seen at one length. s2: 4% apart: another stretch. s3: units alike to 0.4%: they fit at many lengths.
        # s4: a run whose two ends are the same 12 kb. s5: nothing
        r = random.Random(1); m = seq(r, 700); arr = lambda n, p: "".join(mutate(r, m, p) for _ in range(n)); u = lambda n: seq(r, n); a, b, e = arr(20, 0.017), arr(20, 0.017), u(12000)
        with tempfile.TemporaryDirectory() as d:
            W = self.build(d, {"s1_h1": [u(20000) + arr(20, 0.017) + a, None, mutate(r, a, 0.005) + arr(20, 0.017) + u(20000)], "s2_h1": [u(20000) + b, None, mutate(r, b, 0.04) + u(20000)], "s3_h1": [u(9000) + arr(40, 0.002), None, arr(40, 0.002) + u(9000)],
                               "s4_h1": [u(20000), None, e + u(40000) + e, None, u(20000)], "s5_h1": [u(20000), None, u(20000)]})
            put(f"{d}/w", "".join(f"c{s[5]}\t0\t{s[7]}\t{5 if s[5] in ('us1_h10', 'us1_h12') else 25}\t0\t0\n" for s in W) + "cz\t0\t10000\t50\t0\t0\n"); put(f"{d}/raw", "".join(f"c{s[5]}\t0\t{s[7]}\t30\t0\t0\n" for s in W) + "cz\t0\t10000\t60\t0\t0\n")
            x = (f"{d}/s.agp", f"{d}/s.fa", "--chains", f"{d}/c.agp", "--depth", f"{d}/w", "--hap", 50); go = lambda *y: {v[0]: v for v in table(self.ok(run("review/gap_copies.py", *x, *y)))}; g = go(); h = go("--rawDepth", f"{d}/raw")
        self.assertEqual({k: v[7] for k, v in g.items()}, {"s1_h1": "array", "s3_h1": "array", "s4_h1": "ring"})
        self.assertAlmostEqual(float(g["s1_h1"][24]), 0.5, delta=0.2); self.assertAlmostEqual(int(g["s1_h1"][6]), 14000, delta=50); self.assertEqual(g["s1_h1"][25], "1"); self.assertGreater(int(g["s3_h1"][25]), 5)
        self.assertEqual((g["s4_h1"][1:5], g["s4_h1"][6]), (["20100", "32100", "72100", "84100"], "12000"))
        # corrected reads cannot show one copy in a repeat; raw ones can, on their own scale: 60 where the corrected reads show one copy
        self.assertEqual((g["s1_h1"][13], g["s1_h1"][28], h["s1_h1"][26], h["s1_h1"][28]), ("0.10", "not_told", "0.50", "one_copy"))
    def test_report(self):
        row = lambda s, k, n, says=".", b="c2": "\t".join(map(str, (s, 1000, 9000, 9100, 17100, "+", 8000, k, "1.00", "0.00", 0, 0, 0, "0.50", "0.50", "c1", b, *["."] * 7, 0.4, n, 0.5, 0.6, says))) + "\n"
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/g", "#h\n" + row("s1", "array", 1, "one_copy") + row("s2", "array", 30) + row("s3", "ring", 1, "one_copy", "c1")); out, al = report.gap_copies_report(d, {"ploidy": 2}, "g", "D16")
            self.assertIn("s1:9,000 8 kb, 0.4% apart, raw reads 0.5 + 0.6, one_copy", out[0]); self.assertIn("gap_consensus.py", out[0]); self.assertNotIn("s2", out[0]); self.assertIn("1 gap in arrays", out[1]); self.assertEqual(len(al), 1); self.assertIn("s3:1,000-17,100 (c1)", al[0])

    def test_no_ring(self):
        # an alarm to unplace a chain only where the run is one chain and its ends are not two copies by their reads
        row = lambda s, a, b, says: "\t".join(map(str, (s, 0, 9000, 91000, 100000, "+", 9000, "ring", "1.00", "0.00", 0, 0, 0, "1.00", "1.00", a, b, *["."] * 7, 0.4, 1, ".", ".", says))) + "\n"
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/g", "#h\n" + row("s1", "c1", "c1", "not_told") + row("s2", "c2", "c2", "two_copies") + row("s3", "c3", "c4", "one_copy") + row("s4", ".", ".", ".")); out, al = report.gap_copies_report(d, {"ploidy": 2}, "g", "D16")
            self.assertEqual(len(al), 1); self.assertIn("1 run between gaps or scaffold ends begins", al[0]); self.assertIn("s1:0-100,000 (c1)", al[0]); self.assertNotIn("s2", al[0]); self.assertNotIn("s3", al[0])
            self.assertEqual(len(out), 1); self.assertIn("3 runs", out[0]); self.assertIn("(c3 | c4)", out[0]); self.assertIn("(c2), 9 kb at each end, 0.4% apart, two_copies", out[0]); self.assertIn("(chain not known)", out[0])

class Rings(T):
    def test_ring_chains(self):
        # c1: u1+ u2-, whose end runs into its start. c2: a chain with a link to another. c3: one unitig that closes on itself, left out. c4: closed, in no group
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/a", "".join(f"{c}\t{x}\t{y}\t1\tW\t{u}\t1\t9\t{o}\n" for c, x, y, u, o in (("c1", 1, 60000, "u1", "+"), ("c1", 60001, 90000, "u2", "-"), ("c2", 1, 80000, "u3", "+"), ("c3", 1, 70000, "u4", "+"), ("c4", 1, 65000, "u5", "-"), ("c5", 1, 900, "u6", "+"))))
            put(f"{d}/g", "S\tu1\t*\nL\tu1\t-\tu2\t+\t5000M\nL\tu2\t-\tu3\t+\t700M\nL\tu3\t+\tu9\t+\t10M\nL\tu4\t+\tu4\t+\t800M\nL\tu5\t+\tu5\t+\t900M\nL\tu6\t+\tu6\t+\t9M\n")
            put(f"{d}/o", "#h\ng1\t1\tc2\t+\t80000\t9\t9\t50\t.\ng1\t2\tc1\t-\t90000\t9\t9\t22.7\t.\ng1\t3\tc3\t+\t70000\t1\t1\t3\t.\n"); put(f"{d}/l", "#h\nc3\t70000\n")
            t = {v[0]: v for v in table(self.ok(run("review/ring_chains.py", f"{d}/a", f"{d}/g", f"{d}/o", "--left_out", f"{d}/l")))}
            self.assertEqual(sorted(t), ["c1", "c3", "c4"]); self.assertEqual(t["c1"][1:], ["90000", "5000", "u2-,u1+", "u3", "g1", "2 of 3", "c2+", "c3+", "22.7"]); self.assertEqual((t["c3"][6], t["c4"][6]), ("left_out", "no_group"))
            os.mkdir(f"{d}/12_shared"); put(f"{d}/12_shared/ring_chains.tsv", "#h\n" + "".join("\t".join(v) + "\n" for v in t.values())); out, al = report.ring_lines(d)
            self.assertIn("1 place in the order is held", al[0]); self.assertIn("c1 (0.09 Mb, 5 kb shared) in g1, 2 of 3, between c2+ and c3+, confidence 22.7", al[0]); self.assertIn("c3", out[0]); self.assertNotIn("c1", out[0]); self.assertEqual(report.ring_lines(f"{d}/none"), ([], []))

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class LowMapq(T):
    def gap(self, d, others, own=True, brief=0):
        """a gap of 3 kb between flanks whose last 9 kb stand elsewhere in the build too (d_h1: alike to 0.05%), raw reads across it. others: a second haplotype with the place whole, `far` apart, and its reads. own: this one's reads are there. brief: so many reads that end 1.5 kb after the gap"""
        r = random.Random(7); F1, A, M, B, F2 = seq(r, 12000), seq(r, 9000), seq(r, 3000), seq(r, 9000), seq(r, 12000); T = F1 + A + M + B + F2; H = mutate(r, T, others) if others else ""
        rd = {}
        for t, s in (("o", T if own else ""), ("h", H)): rd.update({f"{t}{i}": raw(r, s[a:a + 16500]) if i % 2 else rc(raw(r, s[a:a + 16500])) for i, a in enumerate(range(13500, 16500, 375)) if s})
        rd.update({f"b{i}": raw(r, T[9000 + 100 * i:25500 + 20 * i]) for i in range(brief)}); g = Gap(d, F1 + A, B + F2, rd); S = {"s_h1": F1 + A + "N" * 100 + B + F2, "d_h1": seq(r, 3000) + mutate(r, A, 0.0005) + seq(r, 100) + mutate(r, B, 0.0005) + seq(r, 3000)}
        fasta(f"{d}/s.fa", S); put(f"{d}/r.paf", subprocess.run([MM, "-x", "lr:hq", "--secondary=no", f"{d}/s.fa", f"{d}/r.fa"], capture_output=True, text=True).stdout)
        if H: fasta(f"{d}/s.fa", S | {"s_h2": H})      # as if the mapping had not found the homolog: the worst it can do
        return g, M
    def test_reads_that_fit_nowhere_else(self):
        # parts of each read fit another chromosome as well, so their MAPQ is low; whole they fit only the closed gap
        with tempfile.TemporaryDirectory() as d:
            g, M = self.gap(d, 0); o, f = cons(g, "raw"); self.assertIn("With reads anchored at MAPQ 20: refused: too_few_reads", o); self.assertIn("8 others that fit it better than any other place", o); self.assertIn("Verdict: fill", o); self.assertLess(gaplib.edit_distance(f, M), 15)
            self.assertIn("under MAPQ 20, which fit the closed gap better", open(f"{d}/c.row.tsv").read())
    def test_reads_that_are_not_counted(self):
        # reads that lie whole on the closed gap but show no length are left out of the agreement: the row says so
        with tempfile.TemporaryDirectory() as d: g, M = self.gap(d, 0, brief=4); o, f = cons(g, "raw"); self.assertIn("Not counted: 3 reads", o); self.assertIn("8 of 11 agree", o); self.assertIn("Verdict: fill", o); self.assertIn("; 3 of those that do not agree lie whole on the closed gap", open(f"{d}/c.row.tsv").read())
    def test_reads_of_the_homolog(self):
        # the fault to fear: all reads across the gap are the homolog's, 0.3% apart, and have their place there, but were mapped here
        with tempfile.TemporaryDirectory() as d: g, M = self.gap(d, 0.003, own=False); o, f = cons(g, "raw")
        self.assertIn("0 reads at the gap", o); self.assertIn("refused", o.split("Verdict:")[1]); self.assertIsNone(f)
    def test_nowhere_else(self):
        # q1 fits the closed gap alone; q2 the homolog as well (4 differences); q3 the homolog better; q4 runs into a gap of the homolog with what it has beside it, and fits as well as far as that place goes; q5 is a bad read
        r = random.Random(9); L, M, Q = seq(r, 9000), seq(r, 2000), seq(r, 9000); T = L + M + Q; far = mutate(r, T, 0.01); near = mutate(r, T[2000:18000], 0.0003); s = lambda x, a, b: x[a:b]
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/b.fa", {"c_h1": L + "N" * 100 + Q, "c_h2": far, "c_h3": seq(r, 5000) + near[:9500] + "N" * 100 + seq(r, 4000)})
            q = {"q1": s(T, 500, 5000) + s(T, 5000, 19500), "q3": s(far, 1000, 18000), "q4": rc(s(T, 3000, 13000)), "q5": mutate(r, s(T, 1000, 19000), 0.12)}
            out = gaplib.nowhere_else(q, [T], ("c_h1", 0, 18100), f"{d}/b.fa", MM, "lr:hq", d); self.assertEqual(sorted(out), ["q1"]); self.assertGreater(out["q1"], 100)
            fasta(f"{d}/b.fa", {"c_h1": L + "N" * 100 + Q, "c_h2": mutate(r, T, 0.0003)}); self.assertEqual(gaplib.nowhere_else({"q2": s(T, 1000, 18000)}, [T], ("c_h1", 0, 18100), f"{d}/b.fa", MM, "lr:hq", d), {})

    def test_homolog_open_at_the_same_place(self):
        # the homolog has a gap there too. minimap2 lays its reads straight over the 100 N, which must not count against it: flanks 0.01% apart tell nothing, whatever the reads have in the gap. Flanks 1% apart do
        r = random.Random(4)
        for n, apart, want in ((3000, 0.0001, []), (14000, 0.0001, []), (3000, 0.01, ["o0", "o1"])):
            L, M, Q = seq(r, 20000), seq(r, n), seq(r, 20000); T = L + M + Q; l, m, q_ = mutate(r, L, apart), mutate(r, M, 0.01), mutate(r, Q, apart); H = l + m + q_
            rd = {f"o{i}": T[a:a + n + 13000] for i, a in enumerate((13000, 14500))} | {f"h{i}": f(H[a:a + n + 13000]) for i, (a, f) in enumerate(((13000, str), (14500, rc)))}
            with tempfile.TemporaryDirectory() as d:
                fasta(f"{d}/b.fa", {"c_h1": L + "N" * 100 + Q, "c_h2": l + "N" * 100 + q_})
                for shut in ([T], [L + m + Q]): self.assertEqual(sorted(gaplib.nowhere_else(rd, shut, ("c_h1", 0, 40100), f"{d}/b.fa", MM, "lr:hq", d)), want, (n, apart))
    def test_homolog_that_lacks_the_place(self):
        # a homolog that is open there, with or without the inner flanks, sends its reads here: what the second round would close stays refused, with the length. Whole on either strand, or whole and built otherwise, it keeps them
        with tempfile.TemporaryDirectory() as d:
            g, M = self.gap(d, 0); r = random.Random(8); s = gaplib.Fasta(f"{d}/s.fa"); S = {n: s.get(n) for n in s.idx}; T = S["s_h1"].replace("N" * 100, M); H = mutate(r, T, 0.02); at = S["s_h1"].index("N")
            for h, want in ((H[:at - 5000] + "N" * 100 + H[at + 8000:], ["s_h2"]), (H[:at - 12000] + "N" * 100 + H[at + 3000 + 12000:], ["s_h2"]), (seq(r, 20000) + "N" * 100 + seq(r, 20000), ["s_h2"]), (H, []), (rc(H), []), (seq(r, 40000), []), (seq(r, 25000) + H[:at] + seq(r, 60000) + rc(H[at:]) + seq(r, 25000), [])):
                fasta(f"{d}/s.fa", S | {"s_h2": h}); self.assertEqual(gaplib.open_homologs(T, at, at + 3000, gaplib.homologs(gaplib.Fasta(f"{d}/s.fa"), "s_h1"), MM, d), want)
            fasta(f"{d}/s.fa", S | {"s_h2": H[:at - 5000] + "N" * 100 + H[at + 8000:]}); o, f = cons(g, "raw"); self.assertRegex(o, r"Verdict: refused: homolog_open\. (29|30)\d\d bp by these reads, but s_h2 is open at this place"); self.assertIsNone(f)
    def test_off_gaps(self):
        # 3 kb of read, 2 bp and 500 bp more where the place has 100 N, on the - strand of nothing: parts, coordinates and the gap's name
        A = gaplib.LAln; r = random.Random(2)
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/b.fa", {"c": seq(r, 2000) + "N" * 100 + seq(r, 3000)}); F = gaplib.Fasta(f"{d}/b.fa"); x = A("q", 0, 4510, "+", "c", 1000, 5100, [(998, "="), (510, "I"), (2, "="), (100, "X"), (7, "D"), (2993, "=")]); v = gaplib.off_gaps(x, x, F)
            self.assertEqual([(z.qs, z.qe, z.ts, z.te, z.cigar, l, g) for z, l, g in v], [(0, 998, 1000, 1998, [(998, "=")], None, ("c", 2000)), (1610, 4603, 2107, 5100, [(2993, "=")], ("c", 2000), None)])
            y = A("q", 0, 900, "+", "c", 1000, 1900, [(900, "=")]); self.assertEqual(gaplib.off_gaps(y, y, F), [(y, None, ("c", 2000))])

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class OverlapCopies(T):
    def test_which_copy(self):
        # x+ and y- hold 12 kb each at the join, 0.2% apart. The reads have y's bases; those of a second case both; a third pair differs nowhere
        import overlap_copies as O
        r = random.Random(3); A = seq(r, 12000); B = mutate(r, A, 0.002); C = seq(r, 11000); S = {"x": seq(r, 9000) + A, "y": seq(r, 9000) + rc(B), "v": C + seq(r, 9000), "w": seq(r, 9000) + C}
        rd = {f"r{i}": (seq(r, 1500) + B if i % 2 else rc(B) + seq(r, 900))[:9000 + 100 * i] for i in range(10)}
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/c.fa", S); put(f"{d}/r.fa", "".join(f">{q}\n{s}\n" for q, s in rd.items())); put(f"{d}/p", subprocess.run([MM, "-x", "lr:hq", "--secondary=no", f"{d}/c.fa", f"{d}/r.fa"], capture_output=True, text=True).stdout)
            go = lambda a, b, n: table(self.ok(run("review/overlap_copies.py", f"{d}/j", f"{d}/c.fa", f"{d}/p", f"{d}/r.fa", "--minimap2", MM, "--seqkit", SK))) if put(f"{d}/j", f"#h\ns\t{a}\t{b}\t{n}\tu\t1\tu\t2\ns\tw+\tv-\t11000\tu\t1\tu\t2\n") is None else 0
            t, same = go("x+", "y+", 12000); self.assertEqual((t[:3], t[5], t[6], t[8]), (["x+", "y+", "12000"], "0", "10", "second")); self.assertGreater(int(t[4]), 10); self.assertEqual((same[3], same[8]), ("0", "same"))
            u = go("y+", "x+", 12000)[0]; self.assertEqual((u[5], u[6], u[8]), ("10", "0", "written"))
            os.mkdir(f"{d}/12_shared"); put(f"{d}/12_shared/overlap_copies.tsv", "#h\n" + "\t".join(t) + "\n" + "\t".join(same) + "\n"); out, al = report.overlap_copy_lines(d); self.assertIn("1 of 2", out[0]); self.assertIn("turn the row round", al[0])
        self.assertEqual([O.call(*x) for x in ((5, 5), (0, 6), (0, 7), (6, 13), (7, 25))], ["written", "unsure", "second", "unsure", "second"])

class Organelles(T):
    def test_table(self):
        # a plastid of 120 kb (38% gc) in 6 pieces and a plant mitochondrion of 250 kb (45%) in 9, one of which is a stretch of plastid; an array; a nuclear stretch of the same gc written once
        r = random.Random(5); g = lambda n, gc: "".join(r.choices("ACGT", [1 - gc, gc, gc, 1 - gc], k=n)); P, M, u = g(120000, 0.38), g(250000, 0.45), g(900, 0.5); S = {}; dep = {}
        ring = lambda s, a, n: (s + s)[a:a + n]
        for i in range(6): S[f"p{i}"] = ring(P, i * 23000, 60000) if i % 2 else rc(ring(P, i * 23000, 60000))
        for i in range(9): S[f"m{i}"] = ring(M, i * 29000, 90000)
        S["m9"] = ring(P, 5000, 9000) + ring(M, 0, 14000); S["s0"], S["s1"] = u * 60, u * 50; S["n0"] = g(130000, 0.38); dep = {c: 40 for c in S}; gone = S.copy(); near = {"unplaced_c1": ring(M, 40000, 30000), "unplaced_c2": g(30000, 0.45), "repeat_p0": S["p0"]}
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/c.fa", S); fasta(f"{d}/u.fa", near); put(f"{d}/r", "".join(f"{c}\t{len(s)}\tu{c}\n" for c, s in S.items())); put(f"{d}/w", "#h\n" + "".join(f"u{c}\t{len(S[c])}\t{x}\n" for c, x in dep.items())); put(f"{d}/g", "L\tup0\t+\tup1\t+\t9M\nL\tum0\t+\tux\t+\t9M\n"); put(f"{d}/o.fa", f">plastid_of_x\n{mutate(r, P, 0.005)}\n")
            x = ("review/organelles.py", f"{d}/r", f"{d}/c.fa", f"{d}/w", f"{d}/g", "--hap", 20, "--ploidy", 2, "--unplaced", f"{d}/u.fa"); t = {v[0]: v for v in table(self.ok(run(*x)))}; f = {v[0]: v for v in table(self.ok(run(*x, "--fasta", f"{d}/o.fa")))}
            look = lambda k: {v[3] for c, v in t.items() if c.startswith(k)}; self.assertEqual([look(k) for k in ("repeat_p", "repeat_m", "repeat_s", "repeat_n", "unplaced_c1")], [{"plastid"}, {"mitochondrion"}, {"."}, {"."}, {"mitochondrion"}]); self.assertNotIn("unplaced_c2", t)
            self.assertAlmostEqual(int(t["repeat_p0"][6]), 120000, delta=6000); self.assertEqual((t["repeat_p0"][10], t["repeat_m0"][10], t["repeat_p0"][11]), ("0", "1", ".")); self.assertEqual({v[11] for c, v in f.items() if c.startswith("repeat_p")}, {"plastid_of_x"}); self.assertEqual(f["repeat_n0"][11], ".")
            os.mkdir(f"{d}/16_validate"); put(f"{d}/16_validate/organelles.tsv", "#h\n" + "".join("\t".join(v) + "\n" for v in t.values())); o = report.organelle_lines(d)[0]; self.assertIn("plastid 6, 0.4 Mb", o); self.assertIn("looks like", o); self.assertEqual(report.organelle_lines(f"{d}/none"), [])
            self.assertIn("linked in the graph to 1 other unitig)", o); self.assertIn("nuclear repeat", o); self.assertIn("made no table", report.organelle_lines(f"{d}/none", True)[0])
            with gzip.open(f"{d}/o.fa.gz", "wt") as z: z.write(open(f"{d}/o.fa").read())
            self.assertEqual({v[0]: v for v in table(self.ok(run(*x, "--fasta", f"{d}/o.fa.gz")))}, f); put(f"{d}/no.fa", "not a fasta\n"); e = run(*x, "--fasta", f"{d}/no.fa"); self.assertNotEqual(e.returncode, 0); self.assertIn("no sequence in", e.stderr)

if __name__ == "__main__": unittest.main()
