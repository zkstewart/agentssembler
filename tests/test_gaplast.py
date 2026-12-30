#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Unit tests of what proves the length of a closed gap: gaplib.py, readfill.py, gap_consensus.py. Made-up sequences only."""
import os, random, tempfile, unittest
from test_gapfill import MM, SK, Gap, gaplib, mutate, put, rc, seq
from test_manual_fills import cons

def tile(T, L=20000, step=2500, tag="r", skip=()):
    """reads of L bp over all of T, from both strands"""
    return {f"{tag}{i}": T[a:a + L] if i % 2 else rc(T[a:a + L]) for i, a in enumerate(range(0, len(T) - L + 1, step)) if i not in skip}

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Proof(unittest.TestCase):
    def both(self, L, R, rd, want, why=None):
        """readfill.py and gap_consensus.py say the same. want: the fill, or None for a gap that stays open"""
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, L, R, rd); x, f = g.fill("--minMapq", 0); o, c = cons(g, "corrected", "--minMapq", 0)
        if want is None: self.assertEqual((x[4], x[5]), ("ambiguous_repeat", "no"), x); self.assertIn("refused: ambiguous_repeat", o); self.assertIn(why, x[16]); self.assertIn(why, o)
        else: self.assertEqual((x[5], f), ("yes", want), x); self.assertNotIn("refused", o); self.assertEqual(c or "", want)
    def test_units_in_turn(self):
        # A-B-A-B: every read over an A|B border has the very bases of the join; only reads that run from a B into an A show that a turn is missing
        r = random.Random(21); u = seq(r, 12000); A, B = mutate(r, u, 0.03), mutate(r, u, 0.03); F1, F2 = seq(r, 25000), seq(r, 25000); T = F1 + A + B + A + B + F2
        self.both(F1 + A, B + F2, tile(T), None, "hold other sequence"); self.both(F1 + A, B + F2, tile(F1 + A + B + F2, 34000, 3000), "")
    def test_a_side_without_a_unit(self):
        r = random.Random(22); A = seq(r, 14000); F1, F2 = seq(r, 25000), seq(r, 25000); rd = tile(F1 + A * 3 + F2)
        self.both(F1, A + F2, rd, None, "hold other sequence"); self.both(F1 + A[:7000], A[7000:] + F2, rd, None, "hold other sequence")
    def test_a_unit_type_that_no_flank_has(self):
        # A-B-C-A-B-C with C and A missing: nothing in the flanks repeats
        r = random.Random(23); A, B, C = (seq(r, 9000) for _ in "ABC"); F1, F2 = seq(r, 25000), seq(r, 25000)
        self.both(F1 + A, B + C + F2, tile(F1 + (A + B + C) * 2 + F2), None, "hold other sequence")

    def test_same_proof_for_both_tools(self):
        # an array of 2 units: 2 raw reads across it were proof enough for the automatic fill, where the tool asked for 5
        r = random.Random(27); u = seq(r, 8000); F1, F2 = seq(r, 20000), seq(r, 20000); T = F1 + u + u + F2
        for n, want in ((4, "no"), (6, "yes")):
            with tempfile.TemporaryDirectory() as d:
                g = Gap(d, F1 + u, u + F2, {f"r{i}": T[a:a + 32000] if i % 2 else rc(T[a:a + 32000]) for i, a in enumerate(range(9000, 9000 + 1000 * n, 1000))}); x, _ = g.fill("--minMapq", 0, "--consensus"); o, _ = cons(g, "raw", "--minMapq", 0, "--minReads", 2)
            self.assertEqual(x[5], want, x); self.assertEqual("Verdict: none" in o, want == "yes", o)
            if n == 4: [self.assertIn("only 4 of 4 reads reach past it or tell its units apart, 5 are needed", t) for t in (x[16], o)]

    def test_only_the_other_haplotype_shows_the_length(self):
        # the reads of the flanks end inside the repeat, those of the other haplotype cross it: the vote was left without a read that knows, and readfill.py stopped with an error
        r = random.Random(28); S = seq(r, 4000) * 6; F1, F2 = seq(r, 20000), seq(r, 20000); T = F1 + S + F2; h2 = mutate(r, F1, 0.003) + S + mutate(r, F2, 0.003)
        rd = {**{f"t{i}": T[6000 + 500 * i:42000 + 500 * i] for i in range(4)}, **{f"o{i}": h2[4000 + 500 * i:58000 + 500 * i] for i in range(4)}}
        with tempfile.TemporaryDirectory() as d: x, _ = Gap(d, T[:32000], T[36000:], rd).fill("--minMapq", 0); self.assertEqual((x[4], x[5]), ("ambiguous_repeat", "no"), x); self.assertIn("none of the 4 reads", x[16])

    def test_reads_of_the_homolog(self):
        # both haplotypes share a stretch, which is masked on the homolog for the mapping: its reads come here and leave together where the stretch ends
        r = random.Random(29); X, A1, A2 = seq(r, 40000), seq(r, 30000), seq(r, 30000); T, H = X + A1, X + A2; here = {f"r{i}": T[a:a + 20000] for i, a in enumerate(range(3000, 45000, 2000))}; hom = {f"h{i}": H[a:a + 20000] if i % 2 else rc(H[a:a + 20000]) for i, a in enumerate(range(23000, 37000, 2000))}
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/all.fa", f">s_h1\n{T}\n>s_h2\n{H}\n"); put(f"{d}/all.fa.fai", f"s_h1\t70000\t6\t70000\t70001\ns_h2\t70000\t70013\t70000\t70001\n"); F = gaplib.Fasta(f"{d}/all.fa"); self.assertEqual(gaplib.homologs(F, "s_h1")[1], ["s_h2"]); self.assertIsNone(gaplib.homologs(F, "t_h1"))
            g = Gap(d, T[:20000], T[20000:], {**here, **hom}); x, _ = g.fill("--minMapq", 0); self.assertEqual((x[4], x[5]), ("ambiguous_repeat", "no"), x); x, f = g.fill("--minMapq", 0, "--assembly", f"{d}/all.fa"); self.assertEqual((x[5], f), ("yes", ""), x)
            for y, v in (((), "refused: ambiguous_repeat"), (("--assembly", f"{d}/all.fa"), "Verdict: none")): self.assertIn(v, cons(g, "corrected", "--minMapq", 0, *y)[0])

class Reads(unittest.TestCase):
    @unittest.skipUnless(MM, "needs minimap2")
    def test_a_unit_that_hangs_over_the_end(self):
        # the flank is one unit and begins at the next gap: reads with two units fit, with one of them over the end
        r = random.Random(26); u = seq(r, 10000); F = seq(r, 30000); T = u + F; two = {f"x{i}": u[-n:] + T[:13000] for i, n in enumerate((8000, 8500, 9000))}; two = {q: u + s for q, s in two.items()}; fit = {f"r{i}": T[a:a + 14000] for i, a in enumerate(range(0, 9000, 1500))}
        with tempfile.TemporaryDirectory() as d: v = gaplib.reads_against(T, 10000, 10000, {**fit, **two}, MM, "lr:hq", d)[0]; w = gaplib.reads_against(T, 10000, 10000, fit, MM, "lr:hq", d)[0]
        self.assertEqual((v[1], abs(v[0] - 10000) < 50, w), (3, True, None))
    @unittest.skipUnless(MM, "needs minimap2")
    def test_reads_against(self):
        r = random.Random(24); T = seq(r, 60000); X = seq(r, 8000); go = lambda near, **k: self.go(T, near, **k); fit = tile(T, 15000, 3000)
        self.assertIsNone(go(fit)[0]); self.assertEqual(len(go(fit)[1]), len(fit))
        out = {f"x{i}": T[30000 - n:30000] + X for i, n in enumerate((6000, 7000, 8000))}; v = go({**fit, **out})[0]; self.assertEqual((v[1], abs(v[0] - 30000) < 20), (3, True))
        self.assertEqual(go({**fit, **{q: rc(s) for q, s in out.items()}})[0], v)
        self.assertIsNone(go({**fit, "x0": out["x0"]})[0])       # one read: two molecules joined
        self.assertIsNone(go({**fit, **out}, away={q: [(len(s) - 8000, len(s))] for q, s in out.items()})[0])        # that sequence has its own place
        bad = {q: "".join(r.choice("ACGT") if r.random() < 0.2 else b for b in s) for q, s in out.items()}; self.assertIsNone(go({**fit, **bad})[0])      # raw reads far worse than the others
        self.assertIsNone(go({**fit, **{f"e{i}": T[60000 - n:] + X for i, n in enumerate((6000, 7000, 8000))}})[0])     # over the end of the scaffold, or at the next gap
    def go(self, T, near, **k):
        with tempfile.TemporaryDirectory() as d: return gaplib.reads_against(T, 30000, 30000, near, MM, "lr:hq", d, **k)
    def test_placed_away(self):
        a = lambda t, ts, qs, mq=60: gaplib.parse_paf(f"r\t30000\t{qs}\t{qs + 5000}\t+\t{t}\t900000\t{ts}\t{ts + 5000}\t5000\t5000\t{mq}\n")
        X = [a("chr1_h1", 100000, 0), a("chr1_h1", 500000, 5000), a("chr1_h2", 100000, 10000), a("unplaced_chain1", 0, 15000), a("chr2_h2", 0, 20000), a("chr2_h1", 0, 25000, 3)]
        self.assertEqual(gaplib.placed_away(X, "chr1_h1", 110000, 110100, 60000), [(5000, 10000), (20000, 25000)])

if __name__ == "__main__": unittest.main()
