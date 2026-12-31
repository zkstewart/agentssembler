#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A group in which nothing can be ordered (order_count.py and the stages after it), and collapsed chains shared at a fork of the graph (place_cores.py). Run: python3 tests/test_shared_forks.py"""
import os, subprocess, sys, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from agentssembler import report
from test_ordering import CC, Base as Orders
from test_corepass import Place
from test_hubs import Base as Tables


@CC
class EmptyGroup(Orders):
    LAY = [[("a", "+", 9, 0), ("b", "-", 3, 50_000), ("c", "+", 8, 50_000)]]
    def work(self):
        """group g00 can be ordered; m and n, in g01, have no link, no telomere and no pair"""
        self.genome(self.LAY, .05, .12, 2)
        for f, x in (("groups", ("g01",)), ("fai", ())):
            with open(f"{self.w}/{f}", "a") as o: o.writelines("\t".join((c, "50000", *x)) + "\n" for c in "mn")
    def test_count(self):
        """its chains are listed as not ordered, with or without homologs and threads; the other group's order is what it was"""
        self.genome(self.LAY, .05, .12, 2); self.count(); was = self.rows("o"); self.work(); self.put("al", "#", ("a", 0, 900000, "m", 0, 50000, 0.01, "+"))
        for more in (("--threads", 2), ("--threads", 1), ("--alleleBlocks", f"{self.w}/al", "--proposalsOut", f"{self.w}/p")):
            self.count(*more); o = self.rows("o"); self.assertEqual([r for r in o if r[0] == "g00"], was); self.assertEqual([(r[1], r[2], r[-1]) for r in o if r[0] == "g01"], [(".", "m", "unplaced_in_group"), (".", "n", "unplaced_in_group")])
            self.assertEqual([r[1:5] for r in self.rows("d") if r[0] == "g01"], [["m", ".", "unplaced", "unplaced_in_group"], ["n", ".", "unplaced", "unplaced_in_group"]]); self.assertFalse([r for f in "rjf" for r in self.rows(f) if "g01" in r])
    def test_search(self):
        """the other ordering method lists them the same way"""
        self.work(); self.script("hic_order.py", *(f"{self.w}/{x}" for x in ("groups", "p.gz", "fai", "s")), "--minWithin", 1); self.assertEqual([(r[1], r[2], r[-1]) for r in self.rows("s") if r[0] == "g01"], [(".", "m", "unplaced_in_group"), (".", "n", "unplaced_in_group")])
    def test_later(self):
        """stages 09 to 11: an alarm names the group; the builder writes the other scaffold and lists the group's chains as unplaced"""
        self.work(); self.count(); L = [x[:2] for x in self.rows("groups")]; self.put("12_shared/order.tsv", *("\t".join(x) for x in self.rows("o")))
        a, = [x for x in report.r_order(self.w, dict(sample="s", ploidy=2), {})[1] if "no scaffold" in x]; self.assertIn("1 group has no chain that can be ordered", a); self.assertIn("g01 (2 chains, 0.1 Mb)", a)
        self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in L)); self.put("chroms", ("g00", "c0"), ("g01", "c0")); self.put("u.fa", *(x for c, n in L for x in (">u" + c, "ACGT" * (int(n) // 4)))); self.put("none", "#"); self.put("st", *((c, n, 9e5, 9e5) for c, n in L))
        self.script("auto_names.py", "--groups", f"{self.w}/groups", "--chroms", f"{self.w}/chroms", "--out", f"{self.w}/names", "--order", f"{self.w}/o")
        self.script("build_scaffolds.py", "--order", f"{self.w}/o", "--agp", f"{self.w}/agp", "--links", f"{self.w}/none", "--choices", f"{self.w}/none", "--stats", f"{self.w}/st", "--names", f"{self.w}/names", "--unitigs", f"{self.w}/u.fa", "--minConf", 20, "--minWithin", 0, "--out", f"{self.w}/b")
        with open(f"{self.w}/b.fasta") as f: self.assertEqual(len([l for l in f if l[0] == ">"]), 1)
        with open(f"{self.w}/b.unplaced.fasta") as f: self.assertEqual({l[1:].split()[0].split("_")[-1] for l in f if l[0] == ">"} & {"m", "n"}, {"m", "n"})


class Forks(Tables):
    """place_cores.py --forks: chromosomes c0 (a in g01, b in g02) and c1 (d in g03, e in g04); s is shared on c1"""
    build = Place.build
    def go(self, ends, *more, cores=("x",), at=None, links=(("a", "x", 12), ("b", "x", 12)), **kw):
        """{hub: (call, chromosome or group, by, fork, was)} of cores, each in the group that `at` gives it or in none"""
        self.build(list(cores), links, self.ends(ends), extra={c: (g, 200000) for c, g in (at or {}).items()}, **kw)
        for f, t in self.before.items(): self.put(f"10_groups/groups.{f}", t.rstrip("\n"))
        self.again(*more); return self.calls()
    def ends(self, E): return [(*e, *(0, 0, 9000)[len(e) - 2:]) if len(e) < 5 else e for e in E]
    def again(self, *more): self.log = self.script("place_cores.py", *self.args, "--propose", "--forks", *more)
    def calls(self): return {r[0]: (*r[6:9], *r[13:15]) for r in self.table(self.p + ".cores.tsv")}
    def ready(self): return {r[0]: r[1:] for r in self.table(self.p + ".cores.edits.tsv")}
    FORK = [("x+", "a-", 0, 0, 5000), ("x+", "b-", 0, 0, 9000)]
    def test_one_haplotype(self):
        """on one haplotype, one end meets both: shared, whatever its other end and Hi-C say; no ready row is left, and the tables say what it was"""
        for links in ((), [("a", "x", 12), ("b", "x", 12)], [("d", "x", 40), ("e", "x", 40)]):
            self.assertEqual(self.go(self.FORK, at=dict(x="g01"), links=links), dict(x=("placed", "c0", "fork", "+:a,b", "g01"))); self.assertEqual(self.ready(), {})
            self.assertEqual({r[0]: r[2] for r in self.table(self.p + ".tsv")}["x"], "shared"); self.assertEqual({r[0]: (r[2], r[4]) for r in self.table(self.p + ".shared.tsv")}["x"], ("c0", "g01,g02"))
        self.assertIn("1 of 1, 0.2 Mb, 1 of them at a fork", self.log); G = {r[0]: r[2] for r in self.table(self.p + ".tsv")}; self.assertEqual((G["a"], G["b"], G["u"], G["s"]), ("g01", "g02", "unassigned", "shared"))
    def test_each_condition(self):
        """what stops a chain on one haplotype: overlaps short of 5 kb, however many reads; both haplotypes but at two ends; an overlap, a link of 3 reads or a unitig cut to a chain of another chromosome at either end; shared chains and chains in no group, which do not vote"""
        at = dict(x="g01"); no = lambda E, **k: self.go(E, at=at, **k)["x"][0::3]
        self.assertEqual(no([self.FORK[0], ("x+", "b-", 50, 0, 4999)]), ("one", "no_fork")); self.assertEqual(no([("x+", "a-"), ("x-", "b-")]), ("one", "no_fork"))
        for e in ("x+", "x-"): self.assertEqual(no([*self.FORK, (e, "d-")]), ("one", "other_chrom"))
        for e in ("x+", "x-"):      # against it a link counts by its reads as well, and so does a unitig cut; on its own chromosome neither matters
            self.assertEqual(no([*self.FORK, (e, "d-", 3, 0, 0)]), ("one", "other_chrom")); self.assertEqual(no([*self.FORK, (e, "d-", 2, 0, 4999)]), ("placed", "+:a,b")); self.assertEqual(no([*self.FORK, (e, "a+", 50, 0, 0), (e, "s-", 50, 0, 0)]), ("placed", "+:a,b"))
            self.assertEqual(no(self.FORK, cut=[(e, "d-", "p|q")]), ("one", "other_chrom")); self.assertEqual(no(self.FORK, cut=[(e, "a+", "p|q")]), ("placed", "+:a,b"))
        self.assertEqual(no([("x+", "a-")], cut=[("x+", "b-", "p|q")]), ("one", "no_fork"))      # for it only overlaps do
        self.assertEqual(no([("x+", "a-"), ("x+", "s-")]), ("one", "no_fork")); self.assertEqual(no([("x+", "a-"), ("x+", "u-")]), ("one", "no_fork")); self.assertEqual(no([*self.FORK, ("x-", "s-"), ("x-", "t-"), ("x-", "u-")]), ("placed", "+:a,b"))
        self.assertEqual(self.ready(), {}); self.go([("x+", "a-")], at=at); self.assertIn("not shared by itself: at neither end", self.ready()["x"][2])
    def test_guards(self):
        """a chain that was in no group also needs Hi-C that leans to the chromosome, with 10 links or more, and a link at its other end: 5 kb, or 3 reads"""
        far = [("x-", "s2-", 3, 0, 0)]; L = [("a", "x", 6), ("b", "x", 6)]
        for E, links, got in ((self.FORK + far, L, ("placed", "+:a,b")), (self.FORK + [("x-", "s2-", 0, 0, 5000)], L, ("placed", "+:a,b")), (self.FORK + [("x-", "s2-", 2, 0, 4000)], L, ("proposed", "open_end")), (self.FORK, L, ("proposed", "open_end")),
                              (self.FORK + far, [("a", "x", 5), ("b", "x", 4)], ("proposed", "lean")), (self.FORK + far, L + [("d", "x", 7), ("e", "x", 7)], ("proposed", "lean")), (self.FORK + [("x-", "x-", 9)], L, ("proposed", "open_end"))):
            self.assertEqual(self.go(E, links=links)["x"][0::3], got, (E, links))
    def test_itself(self):
        """a chain linked to itself: no vote, and no other end"""
        self.assertEqual(self.go([("x+", "x-"), ("x+", "a-")], at=dict(x="g02"))["x"][0::3], ("one", "no_fork")); self.assertEqual(self.go([("x+", "x-"), *self.FORK], at=dict(x="g02"))["x"][0::3], ("placed", "+:a,b"))
    def test_each_other(self):
        """two candidates that are each other's neighbours are judged by the groups as they stood, in any order; in no group, neither helps the other"""
        E = [("x+", "y-"), ("x+", "a-"), ("y-", "b+")]; at = dict(x="g01", y="g02")
        for cores in (("x", "y"), ("y", "x")): self.assertEqual({c: v[0::3] for c, v in self.go(E, cores=cores, at=at).items()}, dict(x=("placed", "+:a,y"), y=("placed", "-:b,x")))
        self.assertEqual({c: v[3] for c, v in self.go([("x+", "y-"), ("x+", "a-")], cores=("x", "y")).items()}, dict(x="no_fork", y="no_fork"))
    def test_ready_rows_name_no_placed(self):
        """a ready row does not name a chain that this step took out of its group, though it is the longest there"""
        self.build(["x", "y"], [], self.ends(self.FORK), extra=dict(x=("g01", 20000000), y=("g01", 200000))); self.again(); self.assertEqual(self.calls()["x"][0], "placed"); self.assertEqual(self.ready()["y"][:2], ["shared", "with:a"])
    def test_edits(self):
        """a chain that a row of the user's is about, or names, is left to it, and stage 08 does what the row says; an edit made afterwards wins as well"""
        agp = self.put("agp", *((c, 1, 9, 1, "W", "u" + c, 1, 9, "+") for c in "abdesux")); at = dict(x="g01")
        for row, out in ((("x", "group", "g02"), "g02"), (("utg:ux", "unassigned", "."), "unassigned"), (("x", "drop", "."), "unassigned"), (("x", "shared", "c1"), "shared"), (("x", "shared_in", "g01"), "shared"), (("u", "group", "with:x"), "g01")):
            e = self.put("edits", "#c", (*row, "mine")); self.assertEqual(self.go(self.FORK, "--edits", e, "--agp", agp, at=at)["x"][0::3], ("one", "edit"), row); held = {r[0]: r[2] for r in self.table(self.p + ".tsv")}["x"]; self.assertEqual(held, "g01")
            self.script("apply_group_edits.py", self.p, e, f"{self.w}/final", agp); self.assertEqual({r[0]: r[2] for r in self.table(f"{self.w}/final.tsv")}["u" if row[0] == "u" else "x"], out)
            if row[0] == "u": continue
            self.go(self.FORK, at=at); self.assertEqual(self.calls()["x"][0], "placed"); self.script("apply_group_edits.py", self.p, e, f"{self.w}/final", agp); self.assertEqual({r[0]: r[2] for r in self.table(f"{self.w}/final.tsv")}["x"], out)
            S = {r[0]: r[2] for r in self.table(f"{self.w}/final.shared.tsv")}; self.assertEqual(S.get("x"), {"c1": "c1", "g01": "c0"}.get(row[2]))
    def test_order_edits(self):
        """a chain that an order, link or tail row names without the suffix of a copy was placed there as it stood, and so was every chain of a group whose `order` row names no copy of it: neither is shared.
        A row that names a copy was written with the chain shared, and then it is shared again. Reasons are not read"""
        agp = self.put("agp", *((c, 1, 9, 1, "W", "u" + c, 1, 9, "+") for c in "abdesux")); at = dict(x="g01"); O = lambda g, w: ("--orderEdits", (".", "order", g, w, ".", "x+"))
        for o, row, got in ((*O("g01", "a+,x-"), "edit"), (*O("g02", "b+"), "edit"), (*O("g02", "b+,x.g02-"), "+:a,b"), (*O("g01", "x.g01+,a-"), "+:a,b"), (*O("g03", "d+"), "+:a,b"), ("--orderEdits", ("x", "unplace", ".", ".", ".", "why"), "edit"),
                            ("--orderEdits", ("a", "unplace", ".", ".", ".", "x"), "+:a,b"), ("--orderLinks", ("u-", "x+", "telomere_tip", "why"), "edit"), ("--orderLinks", ("utg:ux-", "a+", "curated", "why"), "edit"), ("--orderLinks", ("x.g01-", "a+", "curated", "x-"), "+:a,b"),
                            ("--tails", ("a+", "g01", "u-,x+", "only", 4, 9), "edit"), ("--tails", ("x.g01+", "g01", "u-", "only", 4, 9), "+:a,b")):
            self.assertEqual(self.go(self.FORK, o, self.put("rows", "#c", row), "--agp", agp, at=at)["x"][3], got, (o, row))
    def test_order_row_still_fits(self):
        """the row for a group's whole order, written before stage 07 ran again, can still be applied"""
        e = self.put("oe", "#c", (".", "order", "g01", "x+,a+", ".", "mine")); self.go(self.FORK, "--orderEdits", e, at=dict(x="g01")); G = [r for r in self.table(self.p + ".tsv") if r[2] == "g01"]; self.assertEqual({r[0] for r in G}, {"a", "x"})
        self.script("apply_order_edits.py", e, self.put("od", "#", *(("g01", i, r[0], "+", r[1], 9, 9, 9, ".") for i, r in enumerate(G, 1))), self.put("gr", *G), f"{self.w}/oo", f"{self.w}/go"); self.assertEqual([r[2] for r in self.table(f"{self.w}/oo")], ["x", "a"])
    def test_repeat(self):
        """a chain that is mostly repeat is not shared by itself, as in no group: corrected reads cannot count it (D14)"""
        self.assertEqual(self.go(self.FORK, at=dict(x="g01"), repeat=[("x", 200000, .51)])["x"][0::3], ("one", "repeat")); self.assertIn("mostly repeat", self.ready()["x"][2]); self.assertEqual(self.go(self.FORK, at=dict(x="g01"), repeat=[("x", 200000, .5)])["x"][0::3], ("placed", "+:a,b"))
    def test_groups(self):
        """a chromosome of one group or of three is left alone"""
        self.build(["x"], [], self.ends(self.FORK), extra=dict(x=("g01", 200000))); self.put("10_groups/groups.chroms.tsv", ("g01", "c0"), ("g02", "c0"), ("g03", "c0"), ("g04", "c1")); self.again(); self.assertEqual(self.calls()["x"][0::3], ("one", "groups"))
    def test_off(self):
        """without --forks the calls are the old ones; the table says what the rule would have done"""
        self.go(self.FORK, at=dict(x="g01")); self.put("10_groups/groups.tsv", self.before["tsv"].rstrip("\n")); self.script("place_cores.py", *self.args, "--propose"); self.assertEqual(self.calls()["x"][0::3], ("one", "+:a,b")); self.assertIn("x", self.ready()); self.assertEqual(open(self.p + ".tsv").read(), self.before["tsv"])
        self.assertIn("place_cores is off: x", report.core_class_lines(self.w, {}, True)[-1])
    def test_report(self):
        """the 07 report: what was shared and by which chains, which rows remain and why, and the review cases that this answers"""
        self.go([*self.FORK, ("y+", "b-")], cores=("x", "y"), at=dict(x="g01", y="g02")); L = report.core_class_lines(self.w, {}, True)
        self.assertIn("At a fork of the graph, where one end overlaps chains of both haplotypes: x to c0 (+:a,b; was in g01 alone)", L[0]); self.assertIn("no end overlaps chains of both haplotypes: y", L[-1])
        self.put("10_groups/groups.decisions.tsv", ("x", 200000, "c0", "g01", "review", "R1", "direct_phase")); self.put("10_groups/groups.review.tsv", ("R1", "direct_phase", "b=c0:g02 x=c0:g01", "x+ to b-, overlap 9000 bp, reads 0", "."))
        o, a = report.group_cases(self.w); self.assertTrue(any("R1 x" in l and "no conflict any more" in l for l in o)); self.assertTrue(any("No conflict any more: x" in l for l in a))
        self.put("10_groups/groups.cores.tsv", *("\t".join([*r[:8], "graph", *r[9:13]]) for r in self.table(self.p + ".cores.tsv"))); report.core_class_lines(self.w, {}, True); report.group_cases(self.w)      # a table from before the columns fork and was
    def test_votes_at_stage_08(self):
        """a shared chain t with no chromosome, linked to x alone: x placed at a fork names it, as x did in its group"""
        self.go([*self.FORK, ("t+", "x-")], at=dict(x="g01")); N = {r[0]: r[1] for r in self.table(self.p + ".tsv")}; agp = self.put("agp", *((c, 1, n, 1, "W", "u" + c, 1, n, "+") for c, n in N.items()))
        self.script("make_shared_copies.py", self.p, agp, self.put("fai", *N.items()), self.put("p.gz", ("a", 1, "b", 1)), self.args[2], self.put("st"), self.put("tel"), f"{self.w}/o", "--cores", self.p + ".cores.tsv")
        self.assertLessEqual({"x.g01", "x.g02", "t.g01", "t.g02"}, {r[0] for r in self.table(f"{self.w}/o/groups.tsv")})
    def stage(self, keep=False, **e):
        """the step of stage 07 alone; the calls, or None where it did not run"""
        for f in ("cores.tsv", "cores.edits.tsv") if not keep else ():
            if os.path.exists(f"{self.p}.{f}"): os.remove(f"{self.p}.{f}")
        for f, t in self.before.items() if not keep else (): self.put(f"10_groups/groups.{f}", t.rstrip("\n"))
        with open(f"{R}/stages/07_group.sh") as f: t = f.read()
        i = t.index('if collapsed && [ "$AS_PLOIDY" = 2 ] && [ -s 10_groups/shared.core.tsv ]'); step = t[i:t.index("\nfi\n", i) + 4]
        r = subprocess.run(["bash", "-c", f"source {R}/stages/lib.sh; CL=\n{step}"], capture_output=True, text=True, env=dict(os.environ, AS_WORK=self.w, AS_REPO=R, AS_MINIMAP2="x", AS_SAMTOOLS="x", AS_SEQKIT="x", **{"AS_COLLAPSED": "true", "AS_PLOIDY": "2", **e}))
        self.assertEqual(r.returncode, 0, r.stderr); return self.calls() if os.path.exists(self.p + ".cores.tsv") else None
    def test_stage(self):
        """ploidy 1 and 3, collapsed false and no table of hubs: nothing; other tables may be absent; off, forks and all; a table of an earlier run stays; the user's edits are passed on"""
        self.go([*self.FORK, ("y+", "a-")], cores=("x", "y"), at=dict(x="g01"))
        os.rename(self.args[1], f"{self.w}/12_broken.links") ; os.makedirs(f"{self.w}/12_broken"); os.rename(f"{self.w}/12_broken.links", f"{self.w}/12_broken/links.tsv")
        for a, b in ((2, "end_links.tsv"), (4, "chain_repeat.tsv")): os.rename(self.args[a], f"{self.w}/10_groups/{b}")
        self.put("10_groups/alleles.pairs.tsv", "#"); self.put("12_broken/chains.agp", "#")
        for e in (dict(AS_PLOIDY="1"), dict(AS_PLOIDY="3"), dict(AS_COLLAPSED="false")): self.assertIsNone(self.stage(**e)); self.assertEqual(open(self.p + ".tsv").read(), self.before["tsv"])
        for v, x in (("off", ("one", "proposed")), ("forks", ("placed", "proposed")), ("all", ("placed", "placed"))): c = self.stage(AS_PLACE_CORES=v); self.assertEqual((c["x"][0], c["y"][0]), x, v)
        self.put("edits/group_edits.tsv", ("x", "group", "g01", "mine")); self.assertEqual(self.stage(AS_PLACE_CORES="forks")["x"][3], "edit"); self.assertEqual(self.stage(AS_PLACE_CORES="forks")["y"][0], "proposed"); os.remove(f"{self.w}/edits/group_edits.tsv")
        for f, r in (("order_edits", (".", "order", "g02", "b+", ".", "mine")), ("order_links", ("a+", "x-", "curated", "mine")), ("accepted_tails", ("a+", "g01", "x-", "only", 4, 9))):
            self.put(f"edits/{f}.tsv", r); self.assertEqual(self.stage(AS_PLACE_CORES="forks")["x"][3], "edit", f); os.remove(f"{self.w}/edits/{f}.tsv")
        self.stage(AS_PLACE_CORES="off"); was = [open(f"{self.p}.{f}").read() for f in ("tsv", "cores.tsv")]; self.stage(keep=True); self.assertEqual([open(f"{self.p}.{f}").read() for f in ("tsv", "cores.tsv")], was)      # a step that ran before the rule is not run again
        for f, x in (("alleles.pairs.tsv", "placed"), ("chain_repeat.tsv", "placed"), ("end_links.tsv", "one")): os.remove(f"{self.w}/10_groups/{f}"); self.assertEqual(self.stage(AS_PLACE_CORES="forks")["x"][0], x, f)
        os.remove(f"{self.w}/10_groups/shared.core.tsv"); self.assertIsNone(self.stage())


del Orders, Place, Tables
if __name__ == "__main__": unittest.main()
