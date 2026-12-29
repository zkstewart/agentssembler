#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Unit tests of the gap filling: readfill.py and gaplib.py. Made-up sequences only."""
import os, random, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); S = f"{R}/scripts"; sys.path[:0] = [S, R]
import gaplib, readfill
from gaplib import rc
MM, SK = (os.environ.get(x.upper()) or shutil.which(x) for x in ("minimap2", "seqkit"))
def run(s, *a): return subprocess.run([sys.executable, f"{S}/{s}", *map(str, a)], capture_output=True, text=True)
def put(p, t):
    with open(p, "w") as f: f.write(t)
def seq(r, n): return "".join(r.choice("ACGT") for _ in range(n))
def mutate(r, s, p): return "".join(r.choice([c for c in "ACGT" if c != b]) if r.random() < p else b for b in s)
def sat(r, n, div): m = seq(r, 340); return "".join(mutate(r, m, div) for _ in range(n // 340 + 1))[:n]
def raw(r, s):
    """1% error: substitutions, one-base insertions and deletions"""
    return "".join("" if x < 0.004 else b + r.choice("ACGT") if x < 0.006 else r.choice("ACGT") if x < 0.0115 else b for b in s for x in (r.random(),))
def agp(rows):
    """rows: (scaffold, unitig, start, end, strand) or (scaffold, gap length)"""
    out, x, k, last = [], 1, 1, None
    for r in rows:
        if r[0] != last: x, k, last = 1, 1, r[0]
        n = r[1] if len(r) == 2 else r[3] - r[2] + 1
        out.append(f"{r[0]}\t{x}\t{x + n - 1}\t{k}\t" + (f"U\t{n}\tscaffold\tyes\tproximity_ligation" if len(r) == 2 else f"W\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}")); x += n; k += 1
    return "\n".join(out) + "\n"

class Gap:
    """one scaffold s_h1 = left | 100 N | right, with reads mapped to it, in directory d"""
    def __init__(g, d, left, right, reads):
        g.d = d; s = left + "N" * 100 + right; put(f"{d}/s.fa", f">s_h1\n{s}\n"); put(f"{d}/s.fa.fai", f"s_h1\t{len(s)}\t6\t{len(s)}\t{len(s) + 1}\n")
        put(f"{d}/s.agp", agp([("s_h1", "uL", 1, len(left), "+"), ("s_h1", 100), ("s_h1", "uR", 1, len(right), "+")])); put(f"{d}/r.fa", "".join(f">{n}\n{x}\n" for n, x in reads.items()))
        put(f"{d}/r.paf", subprocess.run([MM, "-x", "lr:hq", "--secondary=no", f"{d}/s.fa", f"{d}/r.fa"], capture_output=True, text=True).stdout)
    def fill(g, *x):
        r = run("readfill.py", "--agp", f"{g.d}/s.agp", "--fasta", f"{g.d}/s.fa", "--paf", f"{g.d}/r.paf", "--reads", f"{g.d}/r.fa", "--out", f"{g.d}/o", "--seqkit", SK, "--minimap2", MM, "--threads", 1, *x)
        if r.returncode: raise AssertionError(r.stderr)
        fa = open(f"{g.d}/o.fills.fasta").read().split("\n"); return [l.rstrip("\n").split("\t") for l in open(f"{g.d}/o.report.tsv")][1], fa[1] if len(fa) > 1 else ""
def reads_over(r, s, at, n=6, L=30000, tag="r", err=None):
    """n reads of L bp that cross position `at`, from both strands, their starts spread out"""
    out = {}
    for i in range(n): a = at - L + 9000 + i * (L - 18000) // max(1, n - 1); x = s[a:a + L]; x = err(r, x) if err else x; out[f"{tag}{i}"] = x if i % 2 else rc(x)
    return out

class Library(unittest.TestCase):
    def test_edit_distance(self):
        def dp(a, b):
            p = list(range(len(b) + 1))
            for i, x in enumerate(a, 1):
                c = [i]
                for j, y in enumerate(b, 1): c.append(min(p[j] + 1, c[-1] + 1, p[j - 1] + (x != y)))
                p = c
            return p[-1]
        r = random.Random(1)
        for _ in range(200):
            a, b = ("".join(r.choice(k) for _ in range(r.randint(0, 30))) for k in ("AC", "ACG")); self.assertEqual(gaplib.edit_distance(a, b), dp(a, b))
    def test_identity_without_parasail(self):
        # minimap2 cannot align 336 bp end to end: two equal fills came out as 0% alike where parasail is not installed (it is not in environment.yml)
        a = seq(random.Random(2), 336); had, readfill.parasail = readfill.parasail, None
        try:
            with tempfile.TemporaryDirectory() as d: self.assertEqual(readfill.identity(a, a, MM or "minimap2", d), 1.0); self.assertGreater(readfill.identity(a, a[:100] + a[101:], MM or "minimap2", d), 0.99)
        finally: readfill.parasail = had
    def test_noisy_read_is_not_shortened(self):
        # a read with 1% error, 20 kb on the left flank and 45 kb on the right, whose last 8 kb look like the right flank's first 8 kb: read as "36,997 bases between
        # the flanks" it has fewer errors, only because less of it is compared
        aln = lambda t, qs, qe, ts: gaplib.LAln("r", qs, qe, "+", t, ts, ts + qe - qs, [(99, "="), (1, "X")] * ((qe - qs) // 100))
        V, e = gaplib.readings(65000, [aln("L", 0, 20000, 40000), aln("R", 20000, 65000, 0), aln("R", 57000, 65000, 3)], 60000, 60000, 2000, 50000, 4500)
        self.assertEqual([v.d for v in V], [0, 36997]); self.assertAlmostEqual(e, 0.01); self.assertLess(V[0].cost, V[1].cost)
        # and where the right flank ends before the read does, at another gap, an overlap and a stretch between the flanks that compare as many bases cost the same
        V, e = gaplib.readings(65000, [aln("L", 0, 20000, 40000), aln("R", 14000, 28000, 0), aln("R", 21000, 35000, 0)], 60000, 14000, 2000, 50000, 4500)
        self.assertEqual(sorted(v.d for v in V), [-6000, 1000]); self.assertAlmostEqual(V[0].cost, V[1].cost)
    def test_parts_of_an_alignment(self):
        # a stretch of the gap that looks like the flank's start, joined to the flank's own alignment over 9 kb of the read: the flank's own part has to be there by itself
        a = gaplib.LAln("r", 100, 17100, "+", "R", 0, 8000, [(1000, "="), (50, "X"), (9000, "I"), (6900, "="), (20, "D"), (30, "=")])
        self.assertEqual([(x.qs, x.qe, x.ts, x.te) for x in gaplib.pieces_of(a)], [(100, 17100, 0, 8000), (100, 1150, 0, 1050), (10150, 17080, 1050, 8000)]); self.assertEqual(gaplib.edits(gaplib.pieces_of(a)[2]), 20)
    def place_of(self, spec):
        """{read: (bases of the left flank that differ, bases of the right)} -> what sort_haplotypes takes, on flanks of 1,000 bp"""
        P, rs = {}, {}
        for q, (dl, dr) in spec.items():
            s = ["A"] * 2000
            for t in dl: s[t] = "C"
            for t in dr: s[1000 + t] = "C"
            rs[q] = "".join(s)
            def aln(t, off):
                cig = []
                for k in range(1000):
                    op = "X" if s[off + k] == "C" else "="
                    if cig and cig[-1][1] == op: cig[-1] = (cig[-1][0] + 1, op)
                    else: cig.append((1, op))
                return gaplib.LAln(q, off, off + 1000, "+", t, 0, 1000, cig)
            P[q] = gaplib.Reading(0, 0, aln("L", 0), aln("R", 1000), 1000, 1000, 0, 0)
        return P, rs
    def test_sort_haplotypes(self):
        D = range(100, 900, 100); none = ((), ())
        P, rs = self.place_of({"a": none, "b": none, "c": ((50,), ()), "x": (D, ()), "y": (D, (7,)), "z": (list(D)[:4], ())}); st = dict(a="+", b="-", c="+", x="+", y="-", z="+")
        x = gaplib.sort_haplotypes(P, rs, st, 1000, 0); self.assertEqual((*x[:4], x.doubt, x.switch, x.oneside), ({"a", "b", "c"}, {"x", "y", "z"}, set(), 8, None, None, None))     # z differs at half of the places: not a read of the flanks
        # nothing is sorted: no differences; one odd read; the groups are the two strands, as errors of the base caller would be; differences only beyond the cut
        for spec, st, cut in (({k: none for k in "abcd"}, "+-+-", 1000), ({"a": none, "b": none, "c": none, "x": (D, ())}, "+-+-", 1000), ({"a": none, "b": none, "x": (D, ()), "y": (D, ())}, "++--", 1000), ({"a": none, "b": none, "x": (D, ()), "y": (D, ())}, "+-+-", 90)):
            P, rs = self.place_of(spec); self.assertEqual(gaplib.sort_haplotypes(P, rs, dict(zip(spec, st)), cut, 0)[:4], (set(spec), set(), set(), 0))
    def test_reads_that_are_not_of_the_flanks(self):
        A, B, C = range(100, 900, 100), range(130, 900, 100), range(160, 900, 100); none = ((), ()); go = lambda spec: (lambda P, rs: gaplib.sort_haplotypes(P, rs, dict(zip(spec, "+-" * 20)), 1000, 0))(*self.place_of(spec))
        # three haplotypes: reads of the second and third differ from the flanks at two thirds of the places each, and nothing used to be sorted
        x = go({**{f"a{i}": none for i in range(4)}, **{f"b{i}": ([*A, *B], ()) for i in range(4)}, **{f"c{i}": ([*A, *C], ()) for i in range(4)}}); self.assertEqual((x.this, len(x.other), x.doubt), ({"a0", "a1", "a2", "a3"}, 8, None))
        # one read of the flanks or none, against six of the other haplotype
        for n in (0, 1): x = go({**{f"a{i}": none for i in range(n)}, **{f"b{i}": (A, B) for i in range(6)}}); self.assertIn("another haplotype", x.doubt); self.assertGreater(x.shared, 0)
        # the left flank from one haplotype, the right one from the other; and reads of the left one only
        x = go({**{f"a{i}": ((), A) for i in range(4)}, **{f"b{i}": (A, ()) for i in range(3)}}); self.assertIn("4 reads have the left", x.switch); self.assertEqual((len(x.this), x.sites, x.doubt), (7, 0, None))
        x = go({f"a{i}": ((), A) for i in range(4)}); self.assertIn("right flank", x.oneside); self.assertEqual((x.doubt, x.switch), (None, None))
    def test_reads_that_leave_together(self):
        self.assertEqual(gaplib.leave_together({"a": ("L", 500), "b": ("L", 560), "c": ("R", 510), "d": None, "e": ("L", 30)}), 2); self.assertEqual(gaplib.leave_together({"a": ("L", 500), "c": ("R", 510)}), 0)

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Fill(unittest.TestCase):
    def test_one_satellite_on_both_sides(self):
        # the near part of a read also matches the far flank: mapped flank by flank, the reads seemed to overlap the flanks by tens of kb (issue 73)
        # at 17 kb reads and 2% between copies, the old way closed this gap by cutting 12,243 bp off the right flank
        r = random.Random(3); T = sat(r, 30260, 0.02); rd = {f"r{i}": T[x:x + 17000] if i % 2 else rc(T[x:x + 17000]) for i, x in enumerate((300, 600, 900))}
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:12000], T[12337:], rd); x, f = g.fill(); self.assertEqual((x[4], x[5], f), ("reads", "yes", T[12000:12337]), x)
    def test_repeat_without_differences(self):
        # every copy the same: the reads fit "337 bp missing" and "nothing missing" equally well, so nothing is closed
        r = random.Random(4); T = seq(r, 9000) + sat(r, 20000, 0) + seq(r, 9000)
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:19000], T[19340:], reads_over(r, T, 19170, 3, 18200)); x, f = g.fill("--minMapq", 0); self.assertEqual((x[4], x[5]), ("ambiguous_repeat", "no"), x)
    def test_read_too_short_for_one_unit_more(self):
        # five near-identical units of 3 kb, one of them and 200 bp missing. Reads of 12 kb fit only the short reading, "200 bp missing", because the true one leaves no room
        # for its anchors: they do not show the length. Reads of 26 kb reach beyond the units on both sides, and do (real raw reads closed such a gap 9,466 bp short)
        r = random.Random(12); u = seq(r, 3000); T = seq(r, 14000) + "".join(mutate(r, u, 0.0003) for _ in range(5)) + seq(r, 14000)
        with tempfile.TemporaryDirectory() as d:
            for L, at, want in ((12000, (13000, 13200, 13400, 14300, 14500), "ambiguous_repeat"), (26000, (8300, 8500, 8700, 8900), "reads")):
                g = Gap(d, T[:20500], T[23700:], {f"r{i}": T[x:x + L] if i % 2 else rc(T[x:x + L]) for i, x in enumerate(at)}); x, f = g.fill("--minMapq", 0); self.assertEqual(x[4], want, x)
            self.assertEqual(f, T[20500:23700])
    def test_lost_units(self):
        # 5 units of 12 kb, one kept on each side: every read over an inner border fits "the flanks meet", and 36 kb are lost. With 0.3% between the units the reads differ from the units written.
        # Two units and nothing lost is the same picture, but there reads reach past both, or have the bases of these two units and of no other
        r = random.Random(13)
        for div, L, n, want in ((0, 20000, 5, "no"), (0.003, 20000, 5, "no"), (0, 34000, 2, "yes"), (0.01, 20000, 2, "yes")):
            u = seq(r, 12000); U = [mutate(r, u, div) for _ in range(n)]; F1, F2 = seq(r, 20000), seq(r, 20000); T = F1 + "".join(U) + F2; at = range(20000, 20000 + 12000 * n - L + 1, 2500) if n > 2 else range(32000 - L + 7000 - (L < 30000) * 500, 32000 - 6000, 1000)
            if L == 34000: at = (14000, 15000, 16000, 17000, 18000)
            with tempfile.TemporaryDirectory() as d:
                x, f = Gap(d, F1 + U[0], U[-1] + F2, {f"r{i}": T[a:a + L] if i % 2 else rc(T[a:a + L]) for i, a in enumerate(at)}).fill("--minMapq", 0); self.assertEqual((x[5], f), (want, ""), (div, n, x))
    def test_reads_of_the_other_haplotype_only(self):
        r = random.Random(14); T = seq(r, 82000); h2 = mutate(r, T[:41000], 0.002) + seq(r, 200) + mutate(r, T[41000:], 0.002)
        with tempfile.TemporaryDirectory() as d: x, _ = Gap(d, T[:40000], T[42000:], {**reads_over(r, h2, 41100, 5, tag="o"), "h": T[26000:56000]}).fill(); self.assertEqual((x[4], x[5]), ("other_haplotype", "no"), x)
    def test_array_stays_open(self):
        # the same reads and flanks: closed at one haplotype's depth, left open where a flank reads as many copies (issue 57)
        r = random.Random(5); T = seq(r, 90000)
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:45000], T[42000:], reads_over(r, T, 43500)); put(f"{d}/c.agp", agp([("cL", "uL", 1, 45000, "+"), ("cR", "uR", 1, 48000, "+")]))
            for dep, want in ((60, ("reads_overlap", "yes")), (150, ("array_depth", "no"))):
                put(f"{d}/w.tsv", "".join(f"{c}\t{k}\t{k + 1000}\t{dep if c == 'cR' else 30}\n" for c, n in (("cL", 45000), ("cR", 48000)) for k in range(0, n, 1000))); x, _ = g.fill("--depth", f"{d}/w.tsv", "--chains", f"{d}/c.agp", "--hap", 30); self.assertEqual((x[4], x[5]), want, x)
            self.assertIn("5.0 times", x[16])
    def test_reads_of_two_haplotypes(self):
        # 4 reads of this haplotype and 3 of the other, whose version is 200 bp longer: 57% agree, so the gap stayed open (issue 55)
        r = random.Random(6); T = seq(r, 82000); h2 = mutate(r, T[:40000], 0.002) + T[40000:41000] + seq(r, 200) + T[41000:42000] + T[42000:]
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:40000], T[42000:], {**reads_over(r, T, 41000, 4), **reads_over(r, h2, 41100, 3, tag="o")}); x, f = g.fill(); self.assertEqual((x[4], x[5], f), ("reads", "yes", T[40000:42000]), x); self.assertIn("4 as the flanks, 3 other, 0 unclear", x[16])
    def test_overlap_that_differs(self):
        # the reads run from one flank into the other, but the stretch written on both is only 95% alike
        r = random.Random(7); T = seq(r, 90000)
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:45000], mutate(r, T[41000:45000], 0.05) + T[45000:], reads_over(r, T, 43000)); x, _ = g.fill(); self.assertEqual((x[4], x[5]), ("overlap_differs", "no"), x)

class Report(unittest.TestCase):
    def test_report_proposes_no_retry_in_an_array(self):
        from agentssembler import report
        with tempfile.TemporaryDirectory() as w:
            os.makedirs(f"{w}/14_readfill/h1"); row = lambda g, m: f"{g}\ta+\tb+\t.\t{m}\tno\t0\t18\t0\t0\t0\t0\t0\t0\t0\t0\t.\n"; put(f"{w}/14_readfill/h1/fill.h1.report.tsv", "#h\n" + row("s_h1:9", "array_depth") + row("s_h1:99", "no_span")); out, al = report.r_fill(w, {"sample": "x"}, {})
            self.assertEqual([x for x in al if "fill_retry" in x], ["Many low-MAPQ spanning reads at ['s_h1:99']: consider edits/fill_retry.tsv (D11)."]); self.assertTrue(any("array_depth" in x and "s_h1:9 (" in x for x in out[1:]))

if __name__ == "__main__": unittest.main()
