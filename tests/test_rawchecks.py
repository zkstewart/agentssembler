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
    def test_common_unitig_inside_unequal_arms(self):
        """The arms (120 and 200 kb) differ in length on both sides of a unitig M that both hold; the only other one, F, is 60 kb off on c_h1 and 200 kb off on c_h2."""
        with tempfile.TemporaryDirectory() as d:
            arm = lambda h, m, n: [("F", 1, 50000, "+"), (f"A{h}", 1, 60000 if h == "1" else 200000, "+"), (f"a{h}", 1, m, "+"), ("M", 1, 20000, "+"), (f"b{h}", 1, n, "+"), (f"B{h}", 1, 400000, "+")]
            put(f"{d}/s.agp", agp(("c_h1", arm("1", 50000, 50000)), ("c_h2", arm("2", 90000, 90000))))   # arms at 110-230 kb and at 250-450 kb
            U = ("A1", "A2", "F", "a1", "a2", "b1", "b2", "M", "B1", "B2"); G = dict(A1="g1", B1="g1", A2="g2", B2="g2", F="shared", M="shared")
            put(f"{d}/ch.agp", agp(*[(f"chain{u}", [(u, 1, 20000, "+")]) for u in U])); put(f"{d}/g.tsv", "".join(f"chain{u}\t1\t{G.get(u, 'unassigned')}\n" for u in U))
            put(f"{d}/j.tsv", "c_h1\t110000\tchainA1+\tchainB1+\tbridge\t.\t.\tchaina1+,chainM+,chainb1+\t1\t1\tarbitrary:chaina2+\n")
            for side, one, two in (("right", ("c_h1", 630000, 210000, 230000), ("c_h2", 850000, 450000, 470000)), ("left", ("c_h1", 630000, 110000, 130000), ("c_h2", 850000, 230000, 250000))):
                with self.subTest(side):
                    q = ((0, 20000), (20000, 40000)) if side == "right" else ((20000, 40000), (0, 20000))
                    put(f"{d}/r.paf.gz", paf(*[x for i in range(3) for x in ((f"s{i}", 40000, *q[0], "+", *one), (f"s{i}", 40000, *q[1], "+", *two))]))
                    run(f"{S}/review/phase_reads.py", f"{d}/s.agp", f"{d}/ch.agp", f"{d}/j.tsv", f"{d}/g.tsv", f"{d}/o.tsv", "--paf", f"{d}/r.paf.gz", "--suffix", "_h1"); r = table(f"{d}/o.tsv")[0]
                    self.assertEqual((r["trans"], r["trans_unfit"], r["class"]), ("3", "0", "conflict"))
    def test_scattered_reads_with_no_common_unitig(self):
        r = self.call([x for i in range(4) for x in ((f"x{i}", 40000, 0, 20000, "+", "c_h1", 600000, 180000, 200000), (f"x{i}", 40000, 20000, 40000, "+", "c_h2", 600000, 220000 + 50000 * i, 240000 + 50000 * i))], flank=False)
        self.assertEqual((r["trans"], r["trans_unfit"], r["class"]), ("1", "3", "thin"))

    def test_report_names_arms_with_many_unfit_reads(self):
        for n, says in ((15, False), (20, True)):
            with self.subTest(n), tempfile.TemporaryDirectory() as d:
                put(f"{d}/17_raw_reads/phase_reads.tsv", "scaffold\n" + "\t".join(map(str, ("c_h1", 150000, 150000, 200000, 50000, 0, 0, 900, 0, 0, 0, 0, n, "c_h2:1-2", "no_reads"))) + "\n")
                out, al = report.r_raw(d, {"sample": "s"}, {}); self.assertEqual((any("c_h1:150000 20 unfit, 0 trans (no_reads)" in x for x in out), al), (says, []))
                self.assertEqual(report.unfit_arms([["c_h1", "1", *"0123456789", "conflict"]]), [])   # a table of 0.3.42, without the column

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

class Audit(unittest.TestCase):
    """c_h1: L then R, with 7 kb trimmed off R's near end; c_h2 holds R whole. Reads: 4 clean everywhere, 3 with a 300 bp deletion 10 kb left of the join, 1 with it 1 kb left."""
    def audit(self, d, whole=True):
        put(f"{d}/s.agp", agp(("c_h1", [("L", 1, 50000, "+"), ("R", 1, 43000, "-")]), ("c_h2", [("R", 1, 50000 if whole else 43000, "-")])))
        put(f"{d}/rep.tsv", "#gap_id\tleft\tright\tmethod\tfilled\ttrim_left\ttrim_right\tfill_bp\nc_h1:50001\tL+\tR-\treads_overlap\tyes\t0\t7000\t0\n")
        cut = lambda x: f"{x - 30000}=300D{70000 - x - 300}="
        put(f"{d}/a.paf.gz", paf(*[(f"r{i}", 40000, 0, 40000, "+", "c_h1", 93000, 30000, 70000, 60, cg) for i, cg in enumerate(["40000="] * 4 + [cut(40000)] * 3 + [cut(49000)])]))
        run(f"{S}/rawreads/audit_joins.py", "--agp", f"{d}/s.agp", "--paf", f"{d}/a.paf.gz", "--report", f"corrected={d}/rep.tsv", "--hapDepth", 30, "--out", f"{d}/w/17_raw_reads/audit.tsv"); return table(f"{d}/w/17_raw_reads/audit.tsv")[0]
    def test_far_differences_and_kept_trim(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/w/17_raw_reads"); r = self.audit(d)
            self.assertEqual((r["through_q20_clean"], r["clean_far_left"], r["clean_far_right"], r["trim_kept_on"], r["suggest"]), ("7", "3", "0", "right:c_h2", "pass"))
            self.assertTrue(any("c_h1:50001 3, 0 of 7" in x for x in report.r_raw(f"{d}/w", {"sample": "s"}, {})[0]))
            self.assertEqual(self.audit(d, whole=False)["trim_kept_on"], "right:.")
    def test_report_names_the_homolog_and_keeps_the_flag(self):
        row = lambda kept: "\t".join(["c_h1:50001", "corrected", "reads_overlap", "c_h1", "50000", "0", "0", "7000", "9", "9", "9", "0", "1", "1", "1", "30", "1.0", "0.86", "0", "0", kept, "trim_has_no_copy_in_kept_flank"]) + "\n"
        for kept, says in (("right:c_h2", True), ("right:.", False), ("right:d_h2", False), ("left:.;right:c_h1", False)):
            with self.subTest(kept), tempfile.TemporaryDirectory() as d:
                put(f"{d}/17_raw_reads/audit.tsv", "#h\n" + row(kept)); al = report.r_raw(d, {"sample": "s"}, {})[1]
                self.assertEqual(len(al), 1); self.assertIn("trim_has_no_copy_in_kept_flank", al[0]); self.assertEqual("c_h2 holds the trimmed bases whole" in al[0], says)
    def test_old_table(self):
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/17_raw_reads/audit.tsv", "#h\n" + "\t".join(["c_h1:5", "raw", "reads", "c_h1", *"123456789012345"[:14], "array_depth"]) + "\n"); self.assertEqual(report.r_raw(d, {"sample": "s"}, {})[1], ["c_h1:5 (raw, reads): array_depth"])

class EndJoins(unittest.TestCase):
    """c_h1 (100 kb, chain K) ends 1 kb short of unplaced chain U (50 kb), and U's other end overlaps the end of V by 2 kb"""
    E = "#end_a\tend_b\treads\tagree_1kb\tmapq20\tspacing\trival_a\trival_b\tchain_a\tchain_b\tcall\n"
    def call(self, reads, gap=False):
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/s.agp", agp(("c_h1", [("k1", 1, 60000, "+"), *([100, ("k2", 1, 39900, "-")] if gap else [("k2", 1, 40000, "-")])]))); put(f"{d}/ch.agp", agp(("chainK", [("k1", 1, 60000, "+"), ("k2", 1, 40000, "-")])))
            put(f"{d}/n.tsv", "g1\tc_h1\t.\n"); put(f"{d}/r.paf.gz", paf(*reads)); run(f"{S}/rawreads/end_joins.py", f"{d}/s.agp", f"{d}/o.tsv", f"{d}/r.paf.gz", f"{d}/r.paf.gz", "--chains", f"{d}/ch.agp", "--names", f"{d}/n.tsv")
            return {(r["end_a"], r["end_b"]): r for r in table(f"{d}/o.tsv")}
    def reads(self, n, gaps, to="unplaced_chainU", q=7, tag="r"):
        """n reads over the end of c_h1 into the START of `to`, alternating strands; gaps: read between the two, per read"""
        out = []
        for i in range(n):
            g = gaps[i % len(gaps)]; L = 20000 + g; a, b = ((0, 10000, "+"), (10000 + g, L, "+")) if i % 2 else ((10000 + g, L, "-"), (0, 10000, "-"))
            out += [(f"{tag}{i}", L, *a, "c_h1", 100000, 90000, 100000, q), (f"{tag}{i}", L, *b, to, 50000, 0, 10000, q)]
        return out
    def test_join(self):
        r = self.call(self.reads(4, [1000, 1200]))["c_h1:END", "unplaced_chainU:START"]   # the same PAF twice: a read counts once
        self.assertEqual((r["reads"], r["agree_1kb"], r["mapq20"], r["chain_a"], r["chain_b"], r["call"]), ("4", "4", "0", "chainK+", "chainU-", "join")); self.assertAlmostEqual(int(r["spacing"]), 1100, delta=101)
    def test_array_and_rival_are_no_join(self):
        self.assertEqual(self.call(self.reads(6, [0, 5000, 11000, 17000, 23000, 29000]))["c_h1:END", "unplaced_chainU:START"]["call"], "spacing")
        r = self.call(self.reads(6, [500]) + self.reads(3, [500], "unplaced_chainW", tag="w")); self.assertEqual({k[1]: v["call"] for k, v in r.items()}, {"unplaced_chainU:START": "rival", "unplaced_chainW:START": "rival"})
        self.assertEqual(self.call(self.reads(6, [500], q=3)), {})
    def test_one_gap_is_left_out(self):
        self.assertEqual(self.call([x for i in range(4) for x in ((f"g{i}", 20000, 0, 10000, "+", "c_h1", 100000, 50000, 60000), (f"g{i}", 20000, 10000, 20000, "+", "c_h1", 100000, 60100, 70100))], gap=True), {})
    def test_report_follows_the_run(self):
        row = lambda a, b, ca, cb, call="join": f"{a}\t{b}\t9\t8\t2\t-300\t0\t0\t{ca}\t{cb}\t{call}\n"; U, V = "unplaced_chainU", "unplaced_chainV"
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/13_scaffold/s.graph.placement.tsv", "#c\nchainU\t50000\nchainV\t70000\n"); put(f"{d}/16_validate/telomeres.chains.tsv", "#s\nchainV\t70000\t0\t900\t-T\n"); p = f"{d}/17_raw_reads/end_joins.tsv"
            self.assertEqual(report.end_join_lines(d), ([], []))
            put(p, self.E + row("c_h1:END", f"{U}:START", "chainK+", "chainU-") + row(f"{U}:END", f"{V}:START", "chainU+", "chainV-") + row("repeat_chainX:END", "repeat_chainY:END", "chainX+", "chainY+")); out, al = report.end_join_lines(d)
            self.assertEqual(len(al), 1); self.assertIn("1 scaffold end or gap edge into unplaced chains, 2 of them, 0.1 Mb", al[0]); self.assertIn("c_h1:END (chainK+) > chainU- 8 of 9 reads, -300 bp > chainV- 8 of 9 reads, -300 bp, ends in a telomere", al[0])
            put(p, self.E + row("c_h1:gap5:left", f"{U}:START", "chainK+", "chainU-") + row("c_h1:gap5:right", f"{U}:END", "chainL-", "chainU+")); self.assertIn("both edges of one gap, so the run may fill it: chainU", report.end_join_lines(d)[1][0])
            put(p, self.E + row("c_h1:END", f"{U}:START", "chainK+", "chainU-") + row("d_h1:END", f"{U}:END", "chainL-", "chainU+")); self.assertIn("two places, of which at most one is right unless the chain is in both haplotypes: chainU", report.end_join_lines(d)[1][0])
            put(p, self.E + row("c_h1:END", "d_h1:START", "chainK+", "chainL-")); al = report.end_join_lines(d)[1]; self.assertEqual(len(al), 1); self.assertIn("two placed ends", al[0])
            put(p, self.E + row("c_h1:END", f"{U}:START", "chainK+", "chainU-", "rival")); self.assertEqual(report.end_join_lines(d)[1], [])
    def test_ungrouped_links(self):
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/10_groups/groups.tsv", "".join(f"{c}\t50000\t{g}\n" for c, g in (("K", "g1"), ("L", "g2"), ("U", "unassigned"), ("V", "unassigned"), ("W", "unassigned"), ("C", "unassigned"), ("S", "shared")))); put(f"{d}/12_broken/connector_chains.tsv", "C\t1\n")
            put(f"{d}/10_groups/end_links.tsv", "#h\nK+\tU+\t6\t500\t-1\nK+\tL-\t1\t5\t-1\nK-\tV+\t9\t5\t12000\nL+\tW-\t3\t5\t-1\nL+\tK-\t2\t5\t-1\nC+\tK+\t0\tNA\t900\nC-\tL-\t7\t1\t-1\nS+\tU-\t8\t1\t-1\n"); out, al = report.ungrouped_link_lines(d)
            self.assertIn("ungrouped one (10_groups/end_links.tsv), 3: K- (g1) to V+ (50 kb), 9 reads, graph overlap 12,000; K+ (g1) to U+ (50 kb), 6 reads; L+ (g2) to W- (50 kb), 3 reads.", out[0]); self.assertEqual(len(al), 1); self.assertIn("no graph overlap: K+ (g1) to U+ (50 kb), 6 reads. ", al[0])
    def test_stage(self):
        with open(f"{R}/stages/13_rawreads.sh") as f: st = f.read()
        self.assertIn("rawreads/end_joins.py", st); self.assertLess(st.index("$A/raw.$h.paf.gz"), st.index("end_joins.py")); from agentssembler.stages import BY_ID; self.assertIn("17_raw_reads/end_joins.tsv", BY_ID["13_rawreads"].outputs)

class WeakJoins(unittest.TestCase):
    """r_validate names each merged join that join_reads.tsv flags weak, and raises an alarm where even 2 kb anchors find under 3 reads"""
    H = "#scaffold\tpos\tleft\tright\treads_2000\tq20_2000\treads_10000\tq20_10000\tdepth_left\tdepth_right\tflag\n"
    row = staticmethod(lambda pos, l, r, n2, n10, flag="weak": f"c_h1\t{pos}\t{l}\t{r}\t{n2}\t{n2}\t{n10}\t{n10}\t50\t50\t{flag}\n")
    def test_named(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(report.weak_join_lines(d), ([], [])); ok = "".join(self.row(i * 1000, "x+", "y+", 60, 40, "ok") for i in range(40))
            put(f"{d}/12_shared/chains.agp", agp(("chain7.g3", [("u1", 1, 5000, "+"), ("u2", 1, 5000, "-")]), ("chain8", [("u3", 1, 5000, "+")])))
            put(f"{d}/17_raw_reads/audit.tsv", "#h\n" + "\t".join(["c_h1:9", "raw", "reads", "c_h1", "90000", "800", "0", "0", "12", "11", "10", "0", "1", "1", "1", "30", ".", ".", "pass"]) + "\n")
            put(f"{d}/16_validate/join_reads.tsv", self.H + ok + self.row(50000, "u2+", "u1-", 0, 0) + self.row(60000, "u3+", "u4+", 14, 2) + self.row(90000, "u5+", "rf_1+", 1, 0) + self.row(90801, "rf_1+", "u6+", 1, 0) + self.row(95000, "u7+", "u8+", 50, 40, "no_q20"))
            out, al = report.r_validate(d, {"sample": "s", "chromosomes": 1, "ploidy": 2}, {}); al = [x for x in al if "join_reads" in x]; out = [x for x in out if "join_reads" in x]
            self.assertEqual((len(out), len(al)), (1, 1)); self.assertIn("1 of 45 merged joins", al[0]); self.assertIn("c_h1:50000 u2+|u1- inside chain7 0, 0.", al[0])
            self.assertIn("c_h1:60000 u3+|u4+ 14, 2", out[0]); self.assertIn("c_h1:90000 u5+|rf_1+ 1, 0 (raw reads: 10 clean, pass); c_h1:90801 rf_1+|u6+ 1, 0 (raw reads: 10 clean, pass)", out[0]); self.assertNotIn("u7+", out[0])
    def test_short_reads(self):
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/16_validate/join_reads.tsv", self.H + "".join(self.row(i * 1000, "x+", "y+", 60, 1) for i in range(40))); out, al = report.weak_join_lines(d)
            self.assertEqual(al, []); self.assertIn("40 of 40. So many mean that the reads are too short", out[0])

class SameReads(unittest.TestCase):
    """stage 04: two reads_switch rows of one chain that rest on the same reads"""
    def test_positions(self):
        sys.path.insert(0, S); import join_phase as jp
        J = [("c1", 100, "a+", "b+", 9), ("c1", 900, "b+", "d+", 9), ("c1", 5000, "d+", "e+", 9), ("c2", 100, "x+", "y+", 9)]; votes = {0: (1, None, {"r1", "r2", "r3", "r4"}), 1: (1, None, {"r1", "r2", "r3", "r4"}), 2: (1, None, {"r4", "r5", "r6"}), 3: (1, None, {"r1", "r2", "r3", "r4"})}
        self.assertEqual(jp.same_reads(J, votes, [0, 1, 2, 3]), {0: [900], 1: [100], 2: [], 3: []}); self.assertEqual(jp.same_reads(J, votes, [0, 2]), {0: [], 2: []})
    def test_report(self):
        with tempfile.TemporaryDirectory() as d:
            row = lambda pos, also: f"c1\t{pos}\ta+\tb+\t9000\treads_switch\t0\t0\t1.00\tu\t2\t30000\t4\t0\t4{also}\n"
            put(f"{d}/07_chains2/joins.phase.tsv", "#h\n" + row(100, "\t900") + row(900, "\t100") + row(5000, "\t.") + row(6000, "")); L = report.join_phase_lines(d)
            self.assertTrue(L[2].endswith("overlap 9,000; mostly the same reads as at 900, so one finding, not two")); self.assertTrue(L[4].endswith("overlap 9,000")); self.assertTrue(L[5].endswith("overlap 9,000"))

if __name__ == "__main__": unittest.main()
