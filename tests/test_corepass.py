#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Short hubs placed as shared chains after grouping (place_cores.py), on made-up tables. Run: python3 tests/test_corepass.py"""
import os, sys, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from agentssembler import report
from test_hubs import Base as Tables
class Place(Tables):
    def build(self, cores, links=(), ends=(), repeat=(), shared=(("s", 500000, "c1", 90, "g03,g04", 5.0), ("t", 400000, "unassigned", 3, ".", 1.1)), extra=(), cut=()):
        """chromosomes c0 (a in g01, b in g02) and c1 (d in g03, e in g04), shared chain s on c1, shared chain t on none, chain u in no group"""
        L = dict(a=("g01", 9000000), b=("g02", 9000000), d=("g03", 9000000), e=("g04", 9000000), u=("unassigned", 60000), **{c: ("unassigned", 200000) for c in cores}); L.update(extra)
        self.p = f"{self.w}/10_groups/groups"; self.put("10_groups/groups.tsv", "#chain\tlength\tgroup", *((c, n, g) for c, (g, n) in L.items()), *((r[0], r[1], "shared") for r in shared))
        self.put("10_groups/groups.chroms.tsv", ("g01", "c0"), ("g02", "c0"), ("g03", "c1"), ("g04", "c1"))
        if shared: self.put("10_groups/groups.shared.tsv", "#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio", *shared)
        A = [self.p, self.put("links", *((c, ".", 1000) for c in "abde"), *links), self.put("ends", "#", *ends), self.put("10_groups/shared.core.tsv", "#", *((c, 200000, "80.0", 40, "160.0", 4, 0) for c in cores)), self.put("rep", *repeat)]
        if cut: A += ["--cutLinks", self.put("cut", "#", *cut)]
        self.before = {f: open(f"{self.p}.{f}").read() for f in ("tsv", "shared.tsv") if os.path.exists(f"{self.p}.{f}")}; self.args = A
        self.log = self.script("place_cores.py", *A); return {r[0]: r[6:9] for r in self.table(self.p + ".cores.tsv")}
    def test_calls(self):
        """each rule on a chain of its own; the calls made before stay, line for line"""
        T = self.build(["gr", "hi", "both", "far", "two", "few", "tie", "con", "sat", "one", "s"], extra=dict(one=("g02", 200000)),
            links=[("a", "hi", 30), ("b", "hi", 20), ("d", "hi", 9), ("e", "both", 40), ("a", "few", 9), ("a", "tie", 40), ("d", "tie", 30), ("a", "con", 50), ("a", "sat", 80), ("a", "gr", 20), ("d", "gr", 15)],
            ends=[("gr+", "s-", 9, 0, 30000), ("both+", "u-", 9, 0, 30000), ("u+", "d-", 9, 0, 30000), ("far+", "v1-", 9, 0, 30000), ("v1+", "v2-", 9, 0, 30000), ("v2+", "v3-", 9, 0, 30000), ("v3+", "a-", 9, 0, 30000),
                  ("two+", "a-", 9, 0, 30000), ("two-", "d-", 9, 0, 30000), ("con+", "d-", 9, 0, 30000), ("few+", "a-", 9, 0, 4000)], repeat=[("sat", 200000, 0.8)])
        self.assertEqual(T, dict(gr=["placed", "c1", "graph"], hi=["placed", "c0", "hic"], both=["placed", "c1", "graph+hic"], far=["none", ".", "."], two=["none", ".", "."], few=["none", ".", "."], tie=["none", ".", "."],
                                 con=["conflict", "c1,c0", "graph+hic"], sat=["satellite", ".", "hic"], one=["one", "g02", "."], s=["shared", "c1", "."]))
        new = {"gr", "hi", "both"}; G = open(self.p + ".tsv").read().splitlines(); old = self.before["tsv"].splitlines()
        self.assertEqual([l for l in G if l.split("\t")[0] not in new], [l for l in old if l.split("\t")[0] not in new]); self.assertEqual({l.split("\t")[2] for l in G if l.split("\t")[0] in new}, {"shared"})
        S = open(self.p + ".shared.tsv").read(); self.assertTrue(S.startswith(self.before["shared.tsv"])); self.assertEqual({r[0]: r[2:5] for r in self.table(self.p + ".shared.tsv")[2:]}, dict(gr=["c1", "15", "g03,g04"], hi=["c0", "50", "g01,g02"], both=["c1", "40", "g03,g04"]))
        self.assertEqual({r[0]: r[11] for r in self.table(self.p + ".cores.tsv") if r[0] in ("gr", "few")}, dict(gr="c0", few="."))   # gr goes with its neighbours, though its Hi-C leans to c0
        self.assertIn("placed as shared after grouping: 3 of 11, 0.6 Mb; none 4; conflict 1; satellite 1; one 1; shared 1", self.log)
    def test_not_by_each_other(self):
        """x links to y and y to a: x is judged against the finished groups only, two hops off, and gets there past y; z reaches only x's side. Neither the order nor a repeat of the step matters"""
        E = [("x+", "y-", 9, 0, 30000), ("y+", "a-", 9, 0, 30000)]; X = [("x", "y", 500)]
        T = self.build(["x", "y"], X, E); self.assertEqual(T, dict(x=["placed", "c0", "graph"], y=["placed", "c0", "graph"])); S = sorted(self.table(self.p + ".shared.tsv"))
        self.assertEqual(self.build(["y", "x"], X, E), T); self.assertEqual(sorted(self.table(self.p + ".shared.tsv")), S)
        self.assertEqual(self.build(["y", "x"], X, E[:1]), dict(x=["none", ".", "."], y=["none", ".", "."]))   # links between short hubs name nothing
        self.assertEqual(open(self.p + ".tsv").read(), self.before["tsv"])
    def test_nothing_shared_before(self):
        """no shared table from grouping: one is made; a unitig cut is a graph link without an overlap"""
        T = self.build(["x"], ends=[("x+", "a-", 9, 0, 0)], shared=(), cut=[("x+", "a-", "p|q")]); self.assertEqual(T["x"][:2], ["placed", "c0"]); self.assertEqual([r[0] for r in self.table(self.p + ".shared.tsv")], ["x"])
    def test_one_haplotype(self):
        """a hub on one haplotype stays; it is proposed unless Hi-C is clear for its own group"""
        T = self.build(["p", "q"], [("b", "p", 30), ("a", "p", 25), ("b", "q", 60), ("a", "q", 10)], extra=dict(p=("g02", 200000), q=("g02", 200000))); self.assertEqual(T, dict(p=["one", "g02", "hic"], q=["one", "g02", "hic"]))
        self.assertEqual(open(self.p + ".tsv").read(), self.before["tsv"]); self.assertEqual({r[0]: r[12] for r in self.table(self.p + ".cores.tsv")}, dict(p="1.20", q="6.00"))
        E = self.table(self.p + ".cores.edits.tsv"); self.assertEqual([r[:3] for r in E], [["p", "shared", "with:b"]]); self.assertIn("(1 of them have a ready row", report.core_class_lines(self.w, {}, True)[0])
        e = self.put("edits", *E); self.script("apply_group_edits.py", self.p, e, f"{self.w}/final"); self.assertEqual({r[0]: r[2] for r in self.table(f"{self.w}/final.shared.tsv")}["p"], "c0")   # the row can be used as it is
    def test_three_groups(self):
        """a chromosome in three groups has two haplotypes: a hub goes to the two that a graph link, the alleles or Hi-C name, or to a guess that the table calls arbitrary"""
        C = ["gr", "al", "hi", "ar"]; self.build(C, [(x, c, 40) for c in C for x in "de"] + [("f", c, n) for c, n in zip(C, (40, 40, 5, 40))], [("gr+", "d-", 9, 0, 30000), ("gr-", "f+", 9, 0, 30000)], extra=dict(f=("g05", 9000000)))
        self.script("place_cores.py", *self.args); self.put("10_groups/groups.tsv", self.before["tsv"].rstrip("\n")); self.put("10_groups/groups.shared.tsv", self.before["shared.tsv"].rstrip("\n")); os.remove(self.p + ".cores.tsv")
        with open(self.p + ".chroms.tsv", "a") as o: o.write("g05\tc1\n")
        with open(self.args[1], "a") as o: o.write("f\t.\t1000\n")
        self.script("place_cores.py", *self.args, "--alleles", self.put("al", ("al", "d", 60000, 60000, 0.01), ("al", "e", 40000, 40000, 0.01)))
        T = {r[0]: r[3:] for r in self.table(self.p + ".dosage.tsv")}; self.assertEqual({c: (r[2], r[3], r[5]) for c, r in T.items()}, dict(gr=("g03,g05", "g04", "graph"), al=("g04,g05", "g03", "alleles"), hi=("g03,g04", "g05", "hic"), ar=("g03,g04", "g05", "arbitrary")))
        self.assertEqual(T["gr"][:2], ["160.0", "2"]); self.assertEqual({r[0]: r[4] for r in self.table(self.p + ".shared.tsv")}["gr"], "g03,g05")
    def test_three_groups_dosed_neighbour(self):
        """a linked shared chain that PREFIX.dosage.tsv puts in two of the three groups names those two, whatever Hi-C says; one placed in this step names none"""
        self.build(["x", "y"], [("d", "x", 40), ("f", "x", 40), ("e", "x", 5), ("d", "y", 40), ("e", "y", 39), ("f", "y", 38)], [("x+", "s-", 9, 0, 30000), ("y+", "x-", 9, 0, 30000)], extra=dict(f=("g05", 9000000)))
        self.put("10_groups/groups.tsv", self.before["tsv"].rstrip("\n")); self.put("10_groups/groups.shared.tsv", self.before["shared.tsv"].rstrip("\n"))
        with open(self.p + ".chroms.tsv", "a") as o: o.write("g05\tc1\n")
        with open(self.args[1], "a") as o: o.write("f\t.\t1000\n")
        self.put("10_groups/groups.dosage.tsv", "#chain", ("s", 500000, "c1", "160.0", 2, "g04,g05", "g03", "1.10", "alleles")); self.script("place_cores.py", *self.args)
        self.assertEqual({r[0]: (r[5], r[8]) for r in self.table(self.p + ".dosage.tsv")}, dict(s=("g04,g05", "alleles"), x=("g04,g05", "graph"), y=("g03,g04", "arbitrary")))
    def test_three_groups_edit_rows(self):
        """a hub on one haplotype of a chromosome with three groups is offered to its own group and one more, not to all three"""
        self.build(["p", "q"], [("d", "p", 40), ("e", "p", 10), ("f", "p", 35), ("d", "q", 20), ("e", "q", 20), ("f", "q", 20)], [("q+", "e-", 9, 0, 30000)], extra=dict(p=("g03", 200000), q=("g03", 200000), f=("g05", 9000000)))
        with open(self.p + ".chroms.tsv", "a") as o: o.write("g05\tc1\n")
        with open(self.args[1], "a") as o: o.write("f\t.\t1000\n")
        self.script("place_cores.py", *self.args); E = self.table(self.p + ".cores.edits.tsv"); self.assertEqual([r[:3] for r in E], [["p", "shared_in", "with:d,with:f"], ["q", "shared_in", "with:d,with:e"]])
        self.assertIn("g05 was chosen over g04 by: hic", E[0][3]); self.assertIn("g04 was chosen over g05 by: graph", E[1][3])
        self.script("apply_group_edits.py", self.p, self.put("edits", *E), f"{self.w}/final"); self.assertEqual({r[0]: r[4:6] for r in self.table(f"{self.w}/final.dosage.tsv")}, dict(p=["2", "g03,g05"], q=["2", "g03,g04"]))
        self.assertFalse(os.path.exists(self.p + ".dosage.tsv"))   # a proposal changes no table
    def test_propose(self):
        """--propose makes the same calls and changes no group; its rows, applied at stage 08, share the same chains in the same groups"""
        C = ["gr", "hi", "no", "ar"]; X = [("a", "hi", 30), ("b", "hi", 20), ("a", "gr", 20), ("d", "gr", 20), *((x, "ar", 40) for x in "def")]; E = [("gr+", "s-", 9, 0, 30000), ("ar+", "d-", 9, 0, 30000), ("ar-", "f+", 9, 0, 30000)]; got = {}
        for v in ((), ("--propose",)):
            self.build(C, X, E, extra=dict(f=("g05", 9000000)))
            self.put("10_groups/groups.tsv", self.before["tsv"].rstrip("\n")); self.put("10_groups/groups.shared.tsv", self.before["shared.tsv"].rstrip("\n"))
            with open(self.p + ".chroms.tsv", "a") as o: o.write("g05\tc1\n")
            with open(self.args[1], "a") as o: o.write("f\t.\t1000\n")
            if os.path.exists(self.p + ".dosage.tsv"): os.remove(self.p + ".dosage.tsv")
            log = self.script("place_cores.py", *self.args, *v); R = {r[0]: r for r in self.table(self.p + ".cores.edits.tsv")}
            self.script("apply_group_edits.py", self.p, self.put("edits", "#", *R.values()), f"{self.w}/final"); got[v] = [{r[0]: r[2] for r in self.table(f"{self.w}/final.shared.tsv")}, {r[0]: r[5] for r in self.table(f"{self.w}/final.dosage.tsv")}]
        self.assertEqual(open(self.p + ".tsv").read(), self.before["tsv"]); self.assertEqual(open(self.p + ".shared.tsv").read(), self.before["shared.tsv"]); self.assertFalse(os.path.exists(self.p + ".dosage.tsv")); self.assertIn("proposed 3", log)
        self.assertEqual(got[()][0], got[("--propose",)][0]); self.assertEqual(got[("--propose",)][1]["ar"], got[()][1]["ar"]); self.assertEqual(R["ar"][1:3], ["shared_in", "with:d,with:f"]); self.assertIn("though Hi-C leans to c0", R["gr"][3])
        self.assertIn("missing from both haplotypes (3 of them have a ready row", report.core_class_lines(self.w, {}, True)[0])
    def test_copies(self):
        """stage 08: shared chain t, on no chromosome, links to the placed hub gr alone, and stays on none; linked to a group's chain it gets one"""
        self.build(["gr"], ends=[("gr+", "d-", 9, 0, 30000), ("t+", "gr-", 9, 0, 30000)]); N = {r[0]: r[1] for r in self.table(self.p + ".tsv")}; agp = self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in N.items())); fai = self.put("fai", *N.items())
        def run(ends, *x): self.script("make_shared_copies.py", self.p, agp, fai, self.put("p.gz", ("a", 1, "b", 1)), ends, self.put("st"), self.put("tel"), f"{self.w}/o", *x); return {r[0]: r[2] for r in self.table(f"{self.w}/o/groups.tsv")}
        new = run(self.args[2], "--cores", self.p + ".cores.tsv"); self.assertEqual((new["gr.g03"], new["gr.g04"], new["t"]), ("g03", "g04", "unassigned")); self.assertIn("t.g03", run(self.args[2]))
        self.assertIn("t.g03", run(self.put("ends2", ("t+", "d-", 9, 0, 30000)), "--cores", self.p + ".cores.tsv"))
    def test_copies_hand_edit(self):
        """a placed hub that the user grouped or shared by hand, under either name, votes for t like any other chain; a pair row, which leaves the hub as it was, does not count"""
        self.build(["gr"], ends=[("gr+", "d-", 9, 0, 30000), ("t+", "gr-", 9, 0, 30000)]); N = {r[0]: r[1] for r in self.table(self.p + ".tsv")}; agp = self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in N.items())); fai = self.put("fai", *N.items())
        for row, on in ((("gr", "group", "g03"), True), (("utg:ugr", "shared", "c1"), True), (("d", "group", "g03"), False), (("gr", "pair", "c1"), False)):
            e = self.put("edits", (*row, "by hand"))
            if row[1] != "pair": self.script("apply_group_edits.py", self.p, e, f"{self.w}/final", agp)
            self.script("make_shared_copies.py", f"{self.w}/final", agp, fai, self.put("p.gz", ("a", 1, "b", 1)), self.args[2], self.put("st"), self.put("tel"), f"{self.w}/o", "--cores", self.p + ".cores.tsv", "--edits", e)
            self.assertEqual("t.g03" in {r[0] for r in self.table(f"{self.w}/o/groups.tsv")}, on, row)
    def test_default(self):
        from agentssembler import cli
        self.assertEqual(cli.DEFAULTS["place_cores"], "forks"); os.makedirs(f"{self.w}/00_inputs"); inp = {k: self.put(k, ">x", "A") for k in ("unitigs_fasta", "unitigs_gfa", "corrected_reads", "hic_r1", "hic_r2")}
        def env(s): self.put("config.yaml", "sample: s", "chromosomes: 2", "ploidy: 2", "inputs:", *(f"  {k}: {v}" for k, v in inp.items()), "settings: {hap_depth: 80" + s + "}"); return cli.stage_env(self.w)["AS_PLACE_CORES"]
        self.assertEqual([env(x and f", place_cores: {x}") for x in ("", "forks", "false", "off", "true", "all")], ["forks", "forks", "off", "off", "all", "all"])
        with self.assertRaises(SystemExit) as e: env(", place_cores: some")
        self.assertIn("must be off, forks or all", str(e.exception))
    def test_report(self):
        self.build(["gr", "hi", "no"], links=[("a", "hi", 30), ("a", "gr", 20), ("d", "gr", 15)], ends=[("gr+", "s-", 9, 0, 30000)]); self.put("10_groups/hub_cores.tsv", ("hi", *"." * 13, "check"))
        a, b = report.core_class_lines(self.w, {}, True)
        self.assertIn("Made shared after grouping, on both haplotypes now (10_groups/groups.cores.tsv): 2, 0.4 Mb: gr", a); self.assertIn("leans to another chromosome: gr to c1.", a); self.assertIn("on both haplotypes too now: hi.", a); self.assertIn("In no group, so missing from both haplotypes: 1, 0.2 Mb: no", b)
        os.remove(self.p + ".cores.tsv"); self.assertFalse(any("Made shared" in l for l in report.core_class_lines(self.w, {}, True)))
    def test_report_other_ploidy(self):
        """above ploidy 2 the pass does not run, and the 06 report does not promise it"""
        self.build(["gr"]); s = dict(collapsed="true", place_cores="true"); self.assertIn("(place_cores)", report.core_class_lines(self.w, s, ploidy=2)[0]); self.assertNotIn("place_cores", report.core_class_lines(self.w, s, ploidy=4)[0])
    def test_report_single_group(self):
        """a chromosome with one group: the placed hub has one copy, and the report says so"""
        self.build(["hi"], [("a", "hi", 30)]); self.put("10_groups/groups.chroms.tsv", ("g01", "c0"), ("g02", "c2"), ("g03", "c1"), ("g04", "c1")); l, = report.core_class_lines(self.w, {}, True)
        self.assertNotIn("on both haplotypes now", l); self.assertIn("Still one copy, since the chromosome has a single group (D05): hi to c0.", l)
    def test_report_unassigned_alarm(self):
        """the joint log's alarm on long unassigned chains is written before the pass: it goes when every such chain was placed, and names those placed when some were"""
        self.build(["gr"], ends=[("gr+", "s-", 9, 0, 30000)], extra=dict(gr=("unassigned", 600000))); self.put("10_groups/shared.core.tsv", "#", ("gr", 600000, "80.0", 40, "160.0", 4, 0)); self.put("10_groups/groups.tsv", self.before["tsv"].rstrip("\n")); self.script("place_cores.py", *self.args[:3], f"{self.w}/10_groups/shared.core.tsv", self.args[4])
        def al(n): self.put("10_groups/hic_group.log", f"# WARNING (D05): {n} chains of 500 kb or more unassigned, 0.6 Mb; 1 of them have a set but no clear haplotype (OUT.margins.tsv, leans_to): gr 0.6 Mb"); return [x for x in report.grouping_log_alarms(self.w, 4) if "500 kb or more" in x]
        self.assertEqual(al(1), []); self.assertIn("1 of them made shared since: gr (10_groups/hic_group.log, D05)", al(2)[0]); os.remove(self.p + ".cores.tsv"); self.assertEqual(len(al(1)), 1)
    def test_genes(self):
        """genes_placed.py counts a placed hub on both haplotypes, whatever the groups before the rescue say"""
        self.build(["hi"], links=[("a", "hi", 30)]); self.put("10_groups/groups.hic.tsv", self.before["tsv"].rstrip("\n")); g = self.put("genes", *((f"G{i}", "Duplicated" if i else "Single", "u" + c, x, x + 1000, "+", 1, 1) for i, (c, x) in enumerate((("hi", 5000), ("a", 5000), ("b", 5000)))))
        agp = self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("hi", 200000), ("a", 9000000), ("b", 9000000)))); A = ["--genes", g, "--agp", agp, "--groups", self.p + ".hic.tsv", "--ploidy", 2, "--out", f"{self.w}/o"]
        self.assertIn("short of 2 copies in the groups: 3;", self.script("review/genes_placed.py", *A)); self.assertIn("short of 2 copies in the groups: 2;", self.script("review/genes_placed.py", *A, "--cores", self.p + ".cores.tsv"))
del Tables
if __name__ == "__main__": unittest.main()
