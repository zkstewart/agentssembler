#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Unplaced components on two-copy chains, and what the reports say of copies, on made-up tables. Run: python3 tests/test_shared.py"""
import os, subprocess, sys, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from agentssembler import report
import test_hubs
from test_hubs import Base as Tables
G2 = ("#chain\tlength\tgroup", ("a", 9000000, "g01"), ("b", 8000000, "g02"), ("d", 9000000, "g03"), ("e", 8000000, "g04"))
CH = (("g01", "c0"), ("g02", "c0"), ("g03", "c1"), ("g04", "c1"))
ov = lambda x, y, n=30000: (x, y, 0, "NA", n)

class Hubs(Tables):
    """chromosomes c0 (a, b) and c1 (d, e); hub h (shared, no chromosome) and hub k (a two-copy core in no group) with arms x, y between them and connector z"""
    def build(self, links, ends, arm=600000, repeat=(), genes=(), ploidy=2, extra=(), chroms=()):
        self.put("10_groups/groups.tsv", *G2, ("h", 300000, "shared"), ("k", 200000, "unassigned"), ("x", arm, "unassigned"), ("y", arm, "unassigned"), ("z", 90000, "unassigned"), ("lone", 900000, "unassigned"), *extra)
        self.put("10_groups/groups.chroms.tsv", *CH, *chroms); self.put("10_groups/groups.shared.tsv", "#", ("h", 300000, "unassigned", 9, ".", 1.2))
        A = [self.p, self.put("ends", "#", *ends), self.put("links", *((c, ".", 1000) for c in "abde"), *links), self.put("core", "#", ("k", 200000, 80, 60, 160, 6, 0)), self.put("rep", *repeat), "--ploidy", ploidy, "--connectors", self.put("con", ("z", 1))]
        if genes:
            L = dict(a=9000000, h=300000, x=arm, y=arm, z=90000); self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in L.items()))
            A += ["--genes", self.put("genes", *((g, "Duplicated", "u" + c, 1000, 2000) for g, c in genes)), "--agp", f"{self.w}/agp"]
        self.script("review/unplaced_hubs.py", *A); return self.table(self.p + ".unplaced_hubs.tsv"), {r[0]: r[1:] for r in self.table(self.p + ".unplaced_hubs.edits.tsv")}
    @property
    def p(self): return f"{self.w}/10_groups/groups"
    E = [ov("h+", "x-"), ov("h+", "y-"), ov("x+", "k-"), ov("y+", "k-"), ov("k+", "z-"), ov("z+", "a-")]   # out to c0 through the connector only
    def test_component_named(self):
        T, E = self.build([("h", "a", 40), ("k", "b", 40), ("h", "d", 60)], self.E, genes=[("g1", "x"), ("g1", "y"), ("g2", "h"), ("g3", "a"), ("g3", "x"), ("g3", "y"), ("g4", "a")])
        self.assertEqual(len(T), 1); t = T[0]; self.assertEqual((t[0], t[1], t[4], t[6], t[9], t[10], t[11]), ("4", "1700000", "h,k", "c0", "c0:1", "both", "x,y"))
        self.assertEqual(t[2:4], ["5", "6"])   # g1 2, g2 2 (a hub holds both), g3 1 of the 1 missing; g4 lacks one that nothing here holds
        self.assertEqual({c: v[:2] for c, v in E.items()}, dict(h=["shared", "with:a"], k=["shared", "with:a"])); self.assertIn("5 gene copies the groups lack", E["h"][2])
        e = self.put("edits/group_edits.tsv", *((c, *v) for c, v in E.items())); self.script("apply_group_edits.py", self.p, e, f"{self.w}/final"); self.assertEqual({r[0]: r[2] for r in self.table(f"{self.w}/final.shared.tsv")}, dict(h="c0", k="c0"))
        out, al = report.unplaced_hub_lines(self.w); self.assertEqual(al, []); self.assertIn("all have a row in edits/group_edits.tsv", out[0]); os.remove(e)
        out, al = report.unplaced_hub_lines(self.w); self.assertEqual(out, []); self.assertIn("4 chains, 1.7 Mb, 5 of the 6 gene copies", al[0]); self.assertIn("ready rows for 2 of 2 hubs", al[0])
    def test_same_table_whatever_the_hash_seed(self):
        """three chromosomes with one graph link each: written by name"""
        out = set()
        for seed in "0123":
            os.environ["PYTHONHASHSEED"] = seed
            try: out.add(self.build([("h", "a", 60)], self.E + [ov("x+", "d-"), ov("y+", "f-")], extra=[("f", 9000000, "g05")], chroms=[("g05", "c2")])[0][0][9])
            finally: del os.environ["PYTHONHASHSEED"]
        self.assertEqual(out, {"c0:1,c1:1,c2:1"})
    def test_rows_of_an_unclear_component(self):
        """k has a row of its own in groups.cores.edits.tsv, while its component is unclear: the report says whose row it is and what it names"""
        self.put("10_groups/groups.cores.edits.tsv", ("k", "shared", "with:a", "r")); T, E = self.build([("h", "d", 60), ("h", "a", 9)], self.E); self.assertEqual((T[0][10], E), ("disagree", {}))
        t = report.unplaced_hub_lines(self.w)[0][0]; self.assertNotIn("ready rows", t); self.assertIn("no row from this table; groups.cores.edits.tsv puts k on c0, by that hub alone", t)
        self.put("10_groups/groups.cores.edits.tsv", ("k", "shared_in", "with:a,with:b", "r")); self.assertIn("puts k on c0,", report.unplaced_hub_lines(self.w)[0][0])
    def test_no_missing_copies_is_no_alarm(self):
        self.build([("h", "a", 60)], self.E); r = self.table(self.p + ".unplaced_hubs.tsv")[0]
        for cp, short, n in ((0, 0, 0), (0, 5, 0), (1, 5, 1)): r[2:4] = map(str, (cp, short)); self.put("10_groups/groups.unplaced_hubs.tsv", r); self.assertEqual(len(report.unplaced_hub_lines(self.w)[1]), n)
        r[2:4] = "0", "0"; self.put("10_groups/groups.unplaced_hubs.tsv", r); self.assertNotIn("0 of the 0", report.unplaced_hub_lines(self.w)[0][0])
    def test_no_row_where_the_two_disagree(self):
        T, E = self.build([("h", "d", 60), ("h", "a", 9)], self.E); self.assertEqual((T[0][6], T[0][10], E), ("c1", "disagree", {}))
        T, E = self.build([("h", "d", 9)], self.E); self.assertEqual((T[0][6], T[0][10], E), (".", "graph_only", {}))
        T, E = self.build([("h", "d", 60)], self.E[:4]); self.assertEqual((T[0][10], E), ("hic_only", {}))
    def test_thin(self):
        T, E = self.build([("h", "a", 40), ("h", "d", 35)], self.E); self.assertEqual((T[0][6], T[0][10], list(E)), ("c0", "thin", ["h", "k"])); self.assertIn("within counting error: check", E["h"][2]); self.assertIn("within counting error, by Hi-C", report.unplaced_hub_lines(self.w)[0][0])
        self.assertEqual(self.build([("h", "a", 80), ("h", "d", 35)], self.E)[0][0][10], "both")
    def test_what_is_left_out(self):
        self.assertEqual(self.build([("h", "a", 60)], self.E, arm=100000), ([], {}))                                   # small, and no genes to say otherwise
        T, E = self.build([("h", "a", 60), ("k", "d", 90)], self.E, repeat=[("k", 200000, 0.8)]); self.assertEqual((T[0][6], list(E)), ("c0", ["h"]))   # a satellite's pairs say nothing
        self.put("10_groups/groups.cores.edits.tsv", ("k", "shared", "with:a", "r")); self.assertEqual(list(self.build([("h", "a", 60)], self.E)[1]), ["h"])   # has a row already
        self.put("10_groups/groups.cores.edits.tsv", ("k", "shared", "with:d", "r")); self.assertIn("puts it on c1: take one of the two", self.build([("h", "a", 60)], self.E)[1]["k"][2])   # its own row says another chromosome
        os.remove(f"{self.p}.cores.edits.tsv"); T, E = self.build([("h", "a", 60)], self.E, ploidy=3); self.assertEqual((T[0][10], E), ("both", {}))
    def test_genes_of_a_shared_chain_with_no_chromosome(self):
        """it is on no scaffold, so its genes are missing, though its group column says shared"""
        self.build([], self.E); self.put("agp", ("h", 1, 300000, 1, "W", "uh", 1, 300000, "+")); g = self.put("genes", ("g1", "Single", "uh", 100, 200)); A = ["review/genes_placed.py", "--genes", g, "--agp", f"{self.w}/agp", "--groups", self.p + ".tsv", "--ploidy", 2, "--out", f"{self.w}/o"]
        self.assertIn("short of 2 copies in the groups: 1; of these, with a copy on an unassigned chain: 1", self.script(*A, "--shared", self.p + ".shared.tsv")); self.assertEqual(self.table(f"{self.w}/o"), [["h", "300000", "1", "."]])

class Twin(Tables):
    """chain x, linked by Hi-C to chromosome A only, with nothing to choose a haplotype: balance takes g01, where t may hold the same sequence"""
    def rescue(self, depth=(80, 80), held="t", clip=True, x=100000, more=("--moveCopies",)):
        L = [("t", 400000, "g01"), ("p", 9000000, "g02"), ("q", 9000000, "g03"), ("r", 9000000, "g04"), ("x", x, "unassigned")]
        self.put("g/groups.tsv", "#", *L); self.put("g/groups.chroms.tsv", ("g01", "A"), ("g02", "A"), ("g03", "B"), ("g04", "B"))
        self.put("r.gz", *[("x", 1, "p", 1, "ua")] * 50); self.put("u.gz"); f = [self.put("al", "#"), self.put("rep", *((c, n, 0) for c, n, _ in L))]
        A = [f"{self.w}/g/groups", f"{self.w}/r.gz", f"{self.w}/u.gz", *f, "--blocks", self.put("bl", "#", ("x", 0, 30000, held, 100000, 130000, .0004, "+")), "--depthWindows", self.windows("w", x=[(0, 100, depth[0], 0)], t=[(0, 400, depth[1], 0)], p=[(0, 400, 80, 0)]), "--hap", 80]
        if clip: A += ["--clipped", self.put("cl", "#", (held, 130000, 195000, "x", 30000, 95000, .0004, "+", "allele"))]
        self.script("rescue/rescue_groups.py", *A, *more); return {r[0]: r[3:5] for r in self.table(f"{self.w}/g/groups.rescued.tsv")}["x"]
    def test_goes_to_the_other_haplotype(self): self.assertEqual(self.rescue(), ["g02", "allele"]); self.assertEqual(self.table(f"{self.w}/g/groups.near_copies.edits.tsv"), [])
    def test_ready_row_by_default(self):
        """the call stands, and the row for edits/group_edits.tsv names a chain of the other haplotype; the alarm says where it is"""
        self.assertEqual(self.rescue(more=()), ["g01", "arbitrary"]); N = self.table(f"{self.w}/g/groups.near_copies.edits.tsv"); self.assertEqual([r[:3] for r in N], [["x", "group", "with:p"]])
        self.put("10_groups/groups.near_copies.edits.tsv", *N); c = "10_groups/group_copies.tsv"; self.put(c, ("x", 100000, "g01", "t", "g01", "0.95")); self.assertIn("Ready rows that move x to", report.copies_alarm(self.w, c, "D06")[0])
        self.put(c, ("y", 100000, "g01", "t2", "g01", "0.95")); self.assertNotIn("Ready rows", report.copies_alarm(self.w, c, "D06")[0])
    def test_balance_stands(self):
        self.assertEqual(self.rescue(clip=False), ["g01", "arbitrary"])       # the blocks alone cover 30 of 100 kb
        self.assertEqual(self.rescue(depth=(40, 40)), ["g01", "arbitrary"])   # one copy between the two: listed by group_copies.py, not moved
        self.assertEqual(self.rescue(held="p"), ["g01", "arbitrary"])         # the copy is on the other haplotype already
    def test_graph_through_a_connector(self):
        """graph_to looks one connector further when no link leads to a chromosome; the report says it"""
        self.rescue(); A = [f"{self.w}/g/groups"] + [f"{self.w}/{f}" for f in ("r.gz", "u.gz", "al", "rep")] + ["--endLinks", self.put("el", "#", ov("x+", "c-"), ov("c+", "q-"), ov("x-", "n-"), ov("n+", "r-")), "--connectors", self.put("con", ("c", 1))]
        self.put("g/groups.tsv", *(l.rstrip("\n") for l in open(f"{self.w}/g/groups.hic.tsv")), ("c", 9000, "unassigned"), ("n", 9000, "unassigned")); self.script("rescue/rescue_groups.py", *A); r = {r[0]: r for r in self.table(f"{self.w}/g/groups.rescued.tsv")}["x"]
        self.assertEqual((r[2], r[10]), ("A", "?,?>B")); r[8] = "allele_follows"; self.put("10_groups/groups.rescued.tsv", r); self.assertIn("the graph leads to B through a connector", report.rescue_alarms(self.w)[0])

class Edits(Tables):
    def test_depth_of_both_copies(self):
        g = f"{self.w}/10_groups/"; self.put("10_groups/groups.tsv", *G2, ("m", 900000, "unassigned")); self.put("10_groups/groups.chroms.tsv", *CH)
        self.script("apply_group_edits.py", g + "groups", self.put("e", ("m", "group", "with:a", "why")), g + "final", "--alleles", self.put("al", ("a", "m", 400000, 410000, .01)), "--depth", self.put("bl", "#", ("a", 100000, 500000, "m", 0, 410000, .01, "+")), self.windows("w", a=[(0, 100, 200, 0), (100, 500, 83, 0), (500, 900, 200, 0)], m=[(0, 400, 79, 0), (420, 900, 10, 0)]))
        self.assertEqual(self.table(g + "final.edit_conflicts.tsv"), [["m", "g01", "a", "410000", "400000", "0.01", "79", "83"]]); al = " ".join(report.r_bridges(self.w, dict(ploidy=2), dict(hap_depth=81))[1]); self.assertIn("depth there 79x and 83x", al); self.assertIn("haplotype's depth (81x)", al)
    def test_arm_row_is_named(self):
        """wider targets change the first path: the alarm says how to set the arm, where stage 10 would read it"""
        self.put("13_scaffold/bridges/outer/anchors.tsv", ("a+", "b-", "t+", 1, 0, "known", 9000, 9000, 1, 3, 3, 0, 0, "p"), ("a+", "b-", "c+", 0, 1, "known", 9000, 9000, 1, 3, 3, 2, 2, "q"))
        for col, there in ((True, True), (False, False)): self.assertEqual("write the copy" in next(x for x in report.r_bridges(self.w, dict(ploidy=2), dict(collapsed=col))[1] if "Extended targets" in x), there)
    def test_arm_row_without_the_copy_name(self):
        """y is shared, so the order has y.g1: a row copied from the stage 08 table, which writes y, still fits; where two copies do, it is refused with their names"""
        t = test_hubs.Arms("test_edit"); t.w = self.w; t.choose(40); A = t.args; e = lambda *r: ["--edits", self.put("ed", r)]; rp = lambda: sorted(r[1:5] for r in self.table(f"{self.w}/rp"))
        self.put("o", ("g1", "n", "x", "+", 0), ("g1", "n", "y.g1", "+", 1)); self.put("br", ("x+", "y.g1-", "yes", "a+"), ("x+", "y.g1-", "yes", "b+"))
        for r in (("x+", "y-", "b+"), ("y-", "x+", "b-"), ("x+", "y.g1-", "b+"), ("x+", "utg:uy-", "b+")): self.script("assign_arms2.py", *A, *e(*r)); self.assertEqual(rp(), [["x+", "y.g1-", "edit", "b+"]])
        self.assertIn("not neighbours", self.script("assign_arms2.py", *A, *e("x+", "y.g2-", "b+"), fails=True))
        self.put("o", *((g, "n", f"{c}.{g}", "+", k) for g in ("g1", "g2") for k, c in enumerate("xy"))); self.put("br", *((f"x.{g}+", f"y.{g}-", "yes", p) for g in ("g1", "g2") for p in ("a+", "b+")))
        r = self.script("assign_arms2.py", *A, *e("x+", "y-", "b+"), fails=True); self.assertIn("x.g1+ y.g1-", r); self.assertIn("x.g2+ y.g2-", r)
        self.script("assign_arms2.py", *A, *e("x.g2+", "y-", "b+")); self.assertIn(["x.g2+", "y.g2-", "edit", "b+"], rp())
    def test_drop(self):
        """drop is unassigned, and named for stage 08, which takes the chain's links out; a later row for the same chain replaces it"""
        g = f"{self.w}/groups"; self.put("groups.tsv", *G2); self.put("groups.chroms.tsv", *CH); out = lambda *e: (self.script("apply_group_edits.py", g, self.put("e", *e), f"{self.w}/final"), {r[0]: r[2] for r in self.table(f"{self.w}/final.tsv")}["a"], open(f"{self.w}/final.dropped.txt").read())[1:]
        self.assertEqual(out(("a", "drop", ".", "why")), ("unassigned", "a\n")); self.assertEqual(out(("a", "drop", ".", "why"), ("a", "group", "g02", "why")), ("g02", "")); self.assertEqual(out(("a", "unassigned", ".", "why")), ("unassigned", ""))
        awk = next(l.strip() for l in open(f"{R}/stages/08_bridges.sh") if "substr($1,1" in l).split(" > $D/end_links.tsv.part")[0].replace("10_groups/final.dropped.txt", self.put("d", ("a",))).replace("$D/end_links.tsv", self.put("l", "#h", ov("a+", "b-"), ov("b+", "a.g01-"), ov("aa+", "b-"))); L = subprocess.run(["bash", "-c", awk], capture_output=True, text=True).stdout.splitlines()
        self.assertEqual([l.split("\t")[0] for l in L], ["#h", "b+", "aa+"])
    def test_a_join_through_an_unassigned_chain(self):
        self.put("10_groups/groups.tsv", *G2, ("t", 9000, "g01"), ("c", 9000, "unassigned")); self.put("10_groups/final.tsv", *G2, ("t", 9000, "unassigned"), ("c", 9000, "unassigned")); self.put("12_shared/order.tsv", ("g01", 1, "a", "+"), ("g01", 2, "b", "+"), ("g01", 3, "d", "-"), ("g01", 4, "e", "+"))
        self.put("12_shared/order_links.tsv", ("a+", "b-", "bridge"), ("b+", "d+", "bridge"), ("d-", "e-", "bridge")); self.put("12_shared/graph.bridges.tsv", ("a+", "b-", "yes", "t+", 1, 1), ("d+", "b+", "yes", "c+,t-", 1, 1), ("b+", "d+", "yes", "c+", 1, 1), ("d-", "e-", "yes", "c+", 1, 1))
        out, al = report.unassigned_paths(self.w); self.assertIn("1 pair of neighbours is joined only through a chain that the group edits left unassigned: g01 a+ to b- through t.", al[0]); self.assertIn("g01 b+ to d+ through t (1 of 2 paths)", out[0]); self.assertNotIn("e-", out[0] + al[0])

class Final(Tables):
    def test_two_x_windows(self):
        """chain c at 2x over its last 100 kb, the end of shared chain s; m over 100 kb of satellite; n over 100 kb of neither. Scaffold k_h1 writes c reversed; s is on k_h2 too"""
        W = [("k_h1", 0, "c"), ("k_h1", 50000, "c"), ("k_h1", 100000, "c"), ("m1", 0, "m"), ("m1", 50000, "m"), ("n1", 0, "n"), ("n1", 50000, "n")]
        t = self.put("16_validate/depth.2x_chains.tsv", "#", *((s, a, 160, 2, c) for s, a, c in W)); A = [t, self.put("agp", *(("k_h" + h, 400001, 500000, 2, "W", "us", 1, 100000, "+") for h in "12"), ("k_h1", 1, 400000, 1, "W", "uc", 1, 400000, "-"), ("m1", 1, 300000, 1, "W", "um", 1, 300000, "+"), ("n1", 1, 300000, 1, "W", "un", 1, 300000, "+")),
             self.put("cagp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("c", 400000), ("s", 100000), ("m", 300000), ("n", 300000)))), self.put("el", "#", ov("s-", "c+", 100000), ov("n-", "c-", 90000)), self.put("sh", "#", ("s", 1, "c0")), self.put("rw", "#", ("m", 0, 100000, .9), ("n", 0, 100000, .1))]
        self.script("validate/two_x_notes.py", *A); self.script("validate/two_x_notes.py", *A); self.assertEqual([r[5] for r in self.table(t)], ["overlap:s"] * 2 + ["."] + ["satellite"] * 2 + ["."] * 2)
        out, al = report.r_validate(self.w, dict(ploidy=2, sample="S"), {}); al = next(x for x in al if "about 2x" in x); self.assertTrue(al.startswith("2 chains")); self.assertIn("m on m1 (100 kb, satellite)", al); self.assertIn("n on n1 (100 kb)", al); self.assertIn("c with s (100 kb)", " ".join(out)); self.assertIn("Single windows (1)", al)
    def test_two_x_where_the_shared_chain_is_on_one_haplotype(self):
        """the shared chain is written beside c only: the other haplotype has no copy, so c's 2x end is a collapse. A translocated tip may have its other copy under another chromosome's name"""
        A = [f"{self.w}/16_validate/depth.2x_chains.tsv"] + [self.put("cagp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in (("c", 300000), ("s", 100000)))) if x == "cagp" else self.put("el", "#", ov("s-", "c+", 100000)) if x == "el" else self.put("sh", "#", ("s", 1, "unassigned")) if x == "sh" else f"{self.w}/agp" for x in ("agp", "cagp", "el", "sh")]
        s = lambda sc: (sc, 300001, 400000, 2, "W", "us", 1, 100000, "+")
        for more, note in (([], "."), ([s("k05_h2")], "overlap:s"), ([s("k07_h2")], "overlap:s")):
            self.put("16_validate/depth.2x_chains.tsv", "#", ("k05_h1", 200000, 160, 2, "c")); self.put("agp", ("k05_h1", 1, 300000, 1, "W", "uc", 1, 300000, "+"), s("k05_h1"), *more)
            self.script("validate/two_x_notes.py", *A); self.assertEqual(self.table(A[0])[0][5], note)
    def test_lengths_answered_at_D11(self):
        fai = lambda d, h2: self.put(f"{d}/S.final.fasta.fai", ("c1_h1", 40000000), ("c1_h2", 30000000), ("c2_h1", 40000000), ("c2_h2", h2)); fai("15_final", 39900000); fai("15_final_raw", 35000000); self.put("15_final_raw/S.final.agp")
        out, al = report.r_validate(self.w, dict(ploidy=2, sample="S"), {}); al = [x for x in al if "shorter than" in x]; self.assertEqual(len(al), 1); self.assertTrue(al[0].startswith("c2_h2 is 5.0 Mb")); self.assertIn("answered at D11, 1: c1_h2 by 10.0 Mb", " ".join(out))

if __name__ == "__main__": unittest.main()
