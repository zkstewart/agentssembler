#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Unit tests of the fills made by hand: gap_consensus.py, apply_manual_fills.py, stage 14. Made-up sequences only."""
import argparse, hashlib, os, random, shutil, subprocess, tempfile, unittest
from test_gapfill import MM, R, SK, Gap, agp, mutate, put, raw, rc, reads_over, run, sat, seq
ST = os.environ.get("SAMTOOLS") or shutil.which("samtools")

J = lambda l, f, r: hashlib.md5((l[-1000:] + f + r[:1000]).encode()).hexdigest()      # of the join, as the row holds it
def cons(g, kind, *x):
    r = run("gap_consensus.py", "-", "s_h1", "uL", "uR", "--out", f"{g.d}/c", "--reads", kind, "--set", f"{kind}={g.d}/s.agp,{g.d}/s.fa,{g.d}/r.paf,{g.d}/r.fa", "--seqkit", SK, "--minimap2", MM, *x)
    if r.returncode: raise AssertionError(r.stderr)
    f = f"{g.d}/c.fasta"; return r.stdout, open(f).read().split("\n")[1] if os.path.exists(f) else None

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Consensus(unittest.TestCase):
    def test_what_is_refused(self):
        # a repeat without differences; an array by depth; an overlap that differs: the same made-up gaps as in test_gapfill.py
        r = random.Random(4); T = seq(r, 9000) + sat(r, 20000, 0) + seq(r, 9000)
        with tempfile.TemporaryDirectory() as d:
            o, f = cons(Gap(d, T[:19000], T[19340:], reads_over(r, T, 19170, 3, 18200)), "corrected", "--minMapq", 0); self.assertIn("refused: ambiguous_repeat", o); self.assertIsNone(f); self.assertFalse(os.path.exists(f"{d}/c.row.tsv"))
        r = random.Random(5); T = seq(r, 90000)
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:45000], T[42000:], reads_over(r, T, 43500)); put(f"{d}/c.agp", agp([("cL", "uL", 1, 45000, "+"), ("cR", "uR", 1, 48000, "+")]))
            put(f"{d}/w.tsv", "".join(f"{c}\t{k}\t{k + 1000}\t{150 if c == 'cR' else 30}\n" for c, n in (("cL", 45000), ("cR", 48000)) for k in range(0, n, 1000)))
            o, _ = cons(g, "corrected"); self.assertIn("Verdict: none: the flanks overlap by 3000 bp", o); o, _ = cons(g, "corrected", "--depth", f"{d}/w.tsv", "--chains", f"{d}/c.agp", "--hap", 30); self.assertIn("refused: array_depth", o)
            o, _ = cons(Gap(d, T[:45000], mutate(r, T[41000:45000], 0.05) + T[45000:], reads_over(r, T, 43000)), "corrected"); self.assertIn("refused: overlap_differs", o)
    def test_two_haplotypes(self):
        r = random.Random(6); T = seq(r, 82000); h2 = mutate(r, T[:40000], 0.002) + T[40000:41000] + seq(r, 200) + T[41000:]
        with tempfile.TemporaryDirectory() as d: o, f = cons(Gap(d, T[:40000], T[42000:], {**reads_over(r, T, 41000, 4), **reads_over(r, h2, 41100, 3, tag="o")}), "corrected"); self.assertEqual(f, T[40000:42000], o); self.assertIn("3 that differ", o)
    def test_consensus_of_raw_reads(self):
        r = random.Random(8); T = seq(r, 82000)
        with tempfile.TemporaryDirectory() as d:
            g = Gap(d, T[:40000], T[42000:], reads_over(r, T, 41000, 11, err=raw)); o, f = cons(g, "raw"); self.assertEqual(f, T[40000:42000], o); self.assertIn("11 raw reads", o)
            x, m = g.fill(); y, z = g.fill("--consensus"); self.assertEqual((x[4], y[4], y[16]), ("reads", "reads", "consensus of 11 reads")); want = T[40000 - int(y[13]):42000 + int(y[14])]; self.assertNotEqual(m, want); self.assertEqual(z, want)      # one raw read against the consensus
            c = open(f"{d}/c.row.tsv").read().rstrip("\n").split("\t"); self.assertEqual(c[:5], ["s_h1", "uL", "uR", "rf_manual_s_h1_uL_uR", J(T[:40000], f, T[42000:])])
            g = Gap(d, T[:40000], T[42000:], reads_over(r, T, 41000, 4, err=raw)); o, f = cons(g, "raw"); self.assertIn("refused: too_few_reads", o); self.assertIsNone(f); self.assertFalse(os.path.exists(f"{d}/c.row.tsv"))
    def test_consensus_says_that_flanks_meet_or_overlap(self):
        # and stage 14's script takes the row as it stands
        r = random.Random(9); T = seq(r, 82000)
        with tempfile.TemporaryDirectory() as d:
            for M in (0, 1200):
                g = Gap(d, T[:40000], T[40000 - M:], reads_over(r, T, 40000 - M // 2, 8, err=raw)); o, f = cons(g, "raw"); self.assertIn("Verdict: none", o); self.assertIsNone(f)
                put(f"{d}/u.fa", f">uL\n{T[:40000]}\n>uR\n{T[40000 - M:]}\n"); x = run("apply_manual_fills.py", f"{d}/s.agp", f"{d}/c.row.tsv", f"{d}/none", f"{d}/u.fa", f"{d}/f.agp"); self.assertEqual(x.returncode, 0, x.stderr)
                run("agp_to_fasta.py", f"{d}/f.agp", f"{d}/u.fa", f"{d}/f.fa"); self.assertEqual("".join(open(f"{d}/f.fa").read().split("\n")[1:]), T)

class ManualFills(unittest.TestCase):
    def setUp(self):
        r = random.Random(10); self.d = tempfile.mkdtemp(); self.addCleanup(shutil.rmtree, self.d); self.U = {k: seq(r, 3000) for k in "abcd"}; self.F = {"rf_manual_1": seq(r, 500), "rf_manual_2": seq(r, 70)}
        self.U["d"] = self.U["c"][-2500:] + self.U["d"]     # d overlaps c by 2,500
        put(f"{self.d}/u.fa", "".join(f">{k}\n{v}\n" for k, v in self.U.items())); put(f"{self.d}/m.fa", "".join(f">{k}\n{v}\n" for k, v in self.F.items()))
    def go(self, A, rows):
        d = self.d; put(f"{d}/i.agp", agp(A)); put(f"{d}/m.tsv", "#h\n" + "".join("\t".join(x) + "\n" for x in rows)); r = run("apply_manual_fills.py", f"{d}/i.agp", f"{d}/m.tsv", f"{d}/m.fa", f"{d}/u.fa", f"{d}/o.agp", "--report", f"{d}/rep.tsv")
        if r.returncode: self.assertFalse(os.path.exists(f"{d}/o.agp")); return r.stderr
        x = run("agp_to_fasta.py", f"{d}/o.agp", f"{d}/u.fa,{d}/m.fa", f"{d}/o.fa"); self.assertEqual(x.returncode, 0, x.stderr); out = {}; os.remove(f"{d}/o.agp")
        for l in open(f"{d}/o.fa"):
            if l[0] == ">": n = l[1:].strip(); out[n] = ""
            else: out[n] += l.strip()
        return out
    def test_fills(self):
        U, F = self.U, self.F; N = "N" * 100; W = lambda u, o="+", s="s_h1": (s, u, 1, len(U[u]), o)
        A = [W("a"), ("s_h1", 100), W("b", "-"), ("s_h1", 100), W("c"), W("a", s="s_h2"), ("s_h2", 100), W("b", "-", "s_h2")]; r1, r2 = ("s_h1", "a", "b", "rf_manual_1", J(U["a"], F["rf_manual_1"], rc(U["b"])), "why"), ("s_h1", "b", "c", "rf_manual_2", J(rc(U["b"]), F["rf_manual_2"], U["c"]), "why")
        want = U["a"] + F["rf_manual_1"] + rc(U["b"]) + F["rf_manual_2"] + U["c"]; o = self.go(A, [r1, r2]); self.assertEqual(o, {"s_h1": want, "s_h2": U["a"] + N + rc(U["b"])})     # two on one scaffold; the other copy of a|b is left alone
        rep = [l.rstrip("\n").split("\t") for l in open(f"{self.d}/rep.tsv")][1:]; self.assertEqual([o["s_h1"][int(x[1]) - 1:int(x[2])] for x in rep], [F["rf_manual_1"], F["rf_manual_2"]])
        flip = [W("c", "-"), ("s_h1", 100), W("b"), ("s_h1", 100), W("a", "-")]; self.assertEqual(self.go(flip, [r1, r2])["s_h1"], rc(want))      # turned round by edits/flip.txt
    def test_trims_and_no_sequence(self):
        U, F, j = self.U, self.F, J; W = lambda u, o="+": ("s_h1", u, 1, len(U[u]), o); A = [W("c"), ("s_h1", 100), W("d")]; B = [W("d", "-"), ("s_h1", 100), W("c", "-")]
        row = ("s_h1", "c", "d", "none trimRight=2500", j(U["c"], "", U["d"][2500:]), "27 of 29 raw reads"); want = U["c"] + U["d"][2500:]; self.assertEqual(self.go(A, [row])["s_h1"], want); self.assertEqual(self.go(B, [row])["s_h1"], rc(want))
        row = ("s_h1", "c", "d", "none trimLeft=2500", j(U["c"][:-2500], "", U["d"]), "x"); self.assertEqual(self.go(A, [row])["s_h1"], want); self.assertEqual(self.go(B, [row])["s_h1"], rc(want))
        f = F["rf_manual_2"]; row = ("s_h1", "a", "b", "rf_manual_2 trimLeft=30 trimRight=8", j(U["a"][:-30], f, U["b"][8:]), "x"); A = [W("a"), ("s_h1", 100), W("b")]; self.assertEqual(self.go(A, [row])["s_h1"], U["a"][:-30] + f + U["b"][8:])
        self.assertIn("no copy", self.go(A, [("s_h1", "a", "b", "none trimRight=400", j(U["a"], "", U["b"][400:]), "x")])); self.assertIn("over 2000 bp", self.go(A, [("s_h1", "a", "b", "rf_manual_2 trimLeft=2100", "0", "x")]))
    def test_refusals(self):
        U, F = self.U, self.F; m = J(U["a"], F["rf_manual_1"], U["b"]); W = lambda u: ("s_h1", u, 1, len(U[u]), "+"); G = ("s_h1", 100); A = [W("a"), G, W("b"), W("c")]; ok = ["s_h1", "a", "b", "rf_manual_1", m, "why"]; self.assertIn("s_h1", self.go(A, [ok]))
        for k, v, why in ((0, "s_h2", "no such scaffold"), (1, "c", "joined already"), (2, "a", "both sides"), (3, "rf_manual_9", "no rf_manual_9"), (3, "rf_1", "begin with rf_manual_"), (3, "rf_manual_1 trim=5", "unknown option"), (3, "none", "md5 differs"), (4, "0" * 32, "md5 differs"), (5, " ", "no reason")):
            self.assertIn(why, self.go(A, [ok[:k] + [v] + ok[k + 1:]]), why)
        self.assertIn("2 gaps", self.go([W("a"), G, W("b"), G, W("a")], [ok])); self.assertIn("5 columns", self.go(A, [ok[:5]])); self.assertIn("same gap as", self.go(A, [ok, ok]))
        # a stage has closed the gap since, or the unitigs are not neighbours
        self.assertIn("rf_s_h1_3 stands between them already", self.go([W("a"), ("s_h1", "rf_s_h1_3", 1, 50, "+"), W("b")], [ok])); self.assertIn("not neighbours", self.go([W("a"), G, W("c"), G, W("b")], [ok])); self.assertIn("b not on this scaffold", self.go([W("a"), G, W("c")], [ok]))
        os.remove(f"{self.d}/m.fa"); e = self.go(A, [ok]); self.assertIn("no file", e); self.assertIn("rf_manual_1", e); self.assertNotIn("Traceback", e)
    def test_changed_flanks(self):
        # the fill is the same, but a flank was cut or turned round since the row was made
        U, F = self.U, self.F; f = F["rf_manual_1"]; G = ("s_h1", 100); a, b = ("s_h1", "a", 1, 3000, "+"), ("s_h1", "b", 1, 3000, "+"); row = ["s_h1", "a", "b", "rf_manual_1", J(U["a"], f, U["b"]), "why"]; self.assertEqual(self.go([a, G, b], [row])["s_h1"], U["a"] + f + U["b"])
        for x, y in ((("s_h1", "a", 1, 2300, "+"), b), ((*a[:4], "-"), b), (a, (*b[:4], "-")), (a, ("s_h1", "b", 2, 3000, "+"))): self.assertIn("md5 differs", self.go([x, G, y], [row]))
        self.assertIn("fill alone", self.go([a, G, b], [row[:4] + [hashlib.md5(f.encode()).hexdigest(), "why"]]))
    def test_two_rows_on_a_short_unitig(self):
        # each row holds bases of the unitig that the other one trims
        U, F = self.U, self.F; b = U["b"][:600]; f, g = F["rf_manual_1"], F["rf_manual_2"]; G = ("s_h1", 100); A = [("s_h1", "a", 1, 3000, "+"), G, ("s_h1", "b", 1, 600, "+"), G, ("s_h1", "c", 1, 3000, "+")]
        rows = [("s_h1", "a", "b", "rf_manual_1 trimRight=5", J(U["a"], f, b[5:]), "x"), ("s_h1", "b", "c", "rf_manual_2 trimLeft=7", J(b[:-7], g, U["c"]), "x")]
        for r in (rows, rows[::-1]): self.assertEqual(self.go(A, r)["s_h1"], U["a"] + f + b[5:-7] + g + U["c"])
        self.assertIn("whole unitig", self.go(A, [("s_h1", "a", "b", "rf_manual_1 trimRight=300", J(U["a"], f, b[300:]), "x"), ("s_h1", "b", "c", "rf_manual_2 trimLeft=300", J(b[:-300], g, U["c"]), "x")]))

class Stage14(unittest.TestCase):
    @unittest.skipUnless(ST, "needs samtools")
    def test_with_and_without_raw_reads(self):
        r = random.Random(11); U = {k: seq(r, 2000) for k in "abc"}; F = seq(r, 300); A = agp([("s_h1", "a", 1, 2000, "+"), ("s_h1", 100), ("s_h1", "b", 1, 2000, "+"), ("s_h1", "c", 101, 2000, "+")]); P = agp([("s_h1", "a", 1, 2000, "+"), ("s_h1", 100), ("s_h1", "b", 1, 2000, "+"), ("s_h1", 100), ("s_h1", "c", 1, 2000, "+")])
        for israw in (False, True):
            with tempfile.TemporaryDirectory() as w:
                for x in ("00_inputs", "13_scaffold", "14_readfill", "15_final", "17_raw_reads/fill", "edits"): os.makedirs(f"{w}/{x}")
                put(f"{w}/00_inputs/unitigs.fasta", "".join(f">{k}\n{v}\n" for k, v in U.items())); put(f"{w}/13_scaffold/x.graph.agp", P); put(f"{w}/14_readfill/fills.fasta", ""); put(f"{w}/17_raw_reads/fill/fills.fasta", ""); put(f"{w}/15_final/x.final.unplaced.fasta", ""); put(f"{w}/15_final/x.final.unplaced.fasta.fai", "")
                put(f"{w}/{'17_raw_reads/fill/candidate.agp' if israw else '15_final/x.final.agp'}", A)
                env = {**os.environ, "AS_WORK": w, "AS_REPO": R, "AS_SAMPLE": "x", "AS_RAW_READS": "r.fq" if israw else "", "AS_MINIMAP2": "minimap2", "AS_SAMTOOLS": ST, "AS_SEQKIT": "seqkit", "AS_COMPLEASM": "", "AS_LINEAGE": ""}
                def go(): x = subprocess.run(["bash", f"{R}/stages/14_apply_joins.sh"], env=env, capture_output=True, text=True); self.assertEqual(x.returncode, 0, x.stderr + x.stdout); return "".join(open(f"{w}/15_final_raw/x.final.fasta").read().split("\n")[1:]) if os.path.exists(f"{w}/15_final_raw/x.final.fasta") else None
                self.assertEqual(go(), U["a"] + "N" * 100 + U["b"] + U["c"][100:] if israw else None)      # no edits: as before
                md5 = J(U["a"], F, U["b"])      # outside the f-string: Python 3.11 and older do not take its quotes there
                put(f"{w}/edits/join_decisions.tsv", "#h\ns_h1\tb\tc\ta repeat\n"); put(f"{w}/edits/manual_fills.tsv", f"#h\ns_h1\ta\tb\trf_manual_x\t{md5}\t31 reads\n"); put(f"{w}/edits/manual_fills.fasta", f">rf_manual_x\n{F}\n")
                self.assertTrue(israw is False or open(f"{w}/15_final_raw/stats.txt").read().startswith("15_final_raw/x.final.agp"))
                want = U["a"] + F + U["b"] + "N" * 100 + U["c"]; self.assertEqual(go(), want); self.assertEqual(go(), want)      # a plain rerun keeps the fill
                # a refused row leaves the files as they were, and nothing where there was nothing (later stages take 15_final_raw/ for the assembly)
                keep = open(f"{w}/edits/manual_fills.tsv").read(); put(f"{w}/edits/manual_fills.tsv", keep.replace("rf_manual_x", "rf_manual_y")); O = f"{w}/15_final_raw"; had = {f: open(f"{O}/{f}").read() for f in os.listdir(O)}
                bad = lambda: subprocess.run(["bash", f"{R}/stages/14_apply_joins.sh"], env=env, capture_output=True, text=True); x = bad(); self.assertNotEqual(x.returncode, 0); self.assertIn("no rf_manual_y", x.stderr); self.assertEqual({f: open(f"{O}/{f}").read() for f in os.listdir(O)}, had)
                os.rename(O, f"{w}/kept"); self.assertNotEqual(bad().returncode, 0); self.assertFalse([f for f in os.listdir(w) if f.startswith("15_final_raw")]); os.rename(f"{w}/kept", O); put(f"{w}/edits/manual_fills.tsv", keep)
                if not israw:       # all rows taken out again: what they made may not stay as the assembly
                    j = open(f"{w}/edits/join_decisions.tsv").read(); put(f"{w}/edits/manual_fills.tsv", "#h\n"); put(f"{w}/edits/join_decisions.tsv", "#h\n"); x = bad(); self.assertIn("reset WORK 14_apply_joins", x.stderr); put(f"{w}/edits/manual_fills.tsv", keep); put(f"{w}/edits/join_decisions.tsv", j)
                from agentssembler import report
                for t in (report.r_apply(w, {"sample": "x"}, {})[0], report.r_validate(w, {"sample": "x"}, {})[0]): self.assertIn("s_h1:2001-2300 a|b, 300 bp put in: 31 reads", " ".join(t))
    def test_when_the_stage_runs(self):
        from agentssembler import cli
        with tempfile.TemporaryDirectory() as w:
            os.makedirs(f"{w}/edits"); os.makedirs(f"{w}/state"); had = cli.cfg; cli.cfg = lambda w: {"inputs": {}}
            try:
                self.assertFalse(cli.active(w, "joins")); put(f"{w}/edits/manual_fills.tsv", "#h\n"); self.assertFalse(cli.active(w, "joins")); put(f"{w}/edits/manual_fills.tsv", "#h\ns\ta\tb\tf\tm\twhy\n"); self.assertTrue(cli.active(w, "joins"))
                put(f"{w}/config.yaml", ""); put(f"{w}/edits/manual_fills.tsv", "#h\n"); os.makedirs(f"{w}/15_final_raw"); [put(f"{w}/state/{s.id}.done", "{}") for s in cli.STAGES if s.id < "14"]
                with self.assertRaises(SystemExit) as e: cli.cmd_run(argparse.Namespace(work=w, to=None, only=None))
                self.assertIn("reset", str(e.exception))
            finally: cli.cfg = had

if __name__ == "__main__": unittest.main()
