#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Joins that leave their haplotype or their chromosome (stages 04 and 05), on made-up tables. Run: python3 tests/test_chains.py"""
import gzip, os, random, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
from chainlib import graph_ends, join_ends
G18 = "GTAGTCATATGCTTGTCTC"
class Base(unittest.TestCase):
    def setUp(self): self.t = tempfile.TemporaryDirectory(); self.w = self.t.name
    def tearDown(self): self.t.cleanup()
    def put(self, name, *rows):
        p = f"{self.w}/{name}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open(p, "wt") if p.endswith(".gz") else open(p, "w")) as o: o.writelines((r if isinstance(r, str) else "\t".join(map(str, r))) + "\n" for r in rows)
        return p
    def script(self, name, *a):
        r = subprocess.run([sys.executable, f"{R}/scripts/{name}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr[-600:]); return r.stdout
    def table(self, p): return [l.rstrip("\n").split("\t") for l in open(p) if l[0] != "#"]
class Links(Base):
    def test_graph_link(self):
        """a link counts whichever way round either file writes it, and stage 04's own dovetails at the end of links.gfa do not"""
        own = ("L", "u3", "-", "u2", "+", "9M"); d = self.put("d.gfa", own); g = self.put("l.gfa", ("L", "u2", "-", "u1", "-", "9M"), own)
        G = graph_ends(g, d); self.assertIn(join_ends("u1+", "u2+"), G); self.assertIn(join_ends("u2-", "u1-"), G); self.assertNotIn(join_ends("u3-", "u2+"), G)
        j = self.put("j", "#h", ("c", 5000, "u1+", "u2+", 9), ("c", 9000, "u3-", "u2+", 9)); p = self.put("p.gz", ("r", 9, 0, 9, "+", "c", 20000, 1000, 8000, 9, 9, 60, "tp:A:P"))
        self.script("verify_joins.py", p, j, f"{self.w}/o", "--links", g, "--inferred", d); self.assertEqual([(r[5], r[-1]) for r in self.table(f"{self.w}/o")], [("1", "yes"), ("0", "no")])
        self.script("verify_joins.py", p, j, f"{self.w}/o"); self.assertEqual({len(r) for r in self.table(f"{self.w}/o")}, {9})
class Chimera(Base):
    def test_partner_excess(self):
        """x: a piece of chromosome 1 and one of chromosome 2; y: one chromosome. A busy chain that all meet alike hides the change from partner_cos"""
        random.seed(1); P = []; W = dict(busy=20, a=2, b=2, **{f"e{k}": 2 for k in range(40)}); at = lambda c, half: random.randrange(1, 1000000) + 1000000 * half; ends = [*W, "x0", "x1", "y0", "y1"]
        for i, c in enumerate(ends):                                                                   # chance pairs, by size; then those of one chromosome: x0 y0 y1 a, and x1 b
            for d in ends[i + 1:]:
                n = 5 * W.get(c, 2) * W.get(d, 2) + 40 * ({c, d} <= {"x0", "y0", "y1", "a"} or {c, d} == {"x1", "b"})
                if (c[0], d[0]) not in (("x", "x"), ("y", "y")): P.extend((c[0] if c[0] in "xy" else c, at(c, c == c[0] + "1"), d[0] if d[0] in "xy" else d, at(d, d == d[0] + "1")) for _ in range(n))
        for k in range(3000): p = random.randrange(1, 1900000); q = p + random.randrange(1, 90000); P += [("y", p, "y", q)] + ([("x", p, "x", q)] if (p <= 1000000) == (q <= 1000000) else [])
        agp = self.put("agp", *(r for c in "xy" for r in ((c, 1, 1000000, 1, "W", c + "1", 1, 1000000, "+"), (c, 1000001, 2000000, 2, "W", c + "2", 1, 1000000, "+"))), *((c, 1, 1000000, 1, "W", c, 1, 1000000, "+") for c in W))
        self.script("chain_breaks.py", self.put("p.gz", *P), agp, f"{self.w}/o"); T = {r[1]: r for r in self.table(f"{self.w}/o")}
        self.assertEqual(T["x"][5], "0"); self.assertGreater(float(T["x"][7]), .9); self.assertLess(float(T["x"][10]), .2); self.assertGreater(float(T["y"][10]), .6)
    def test_no_partner(self):
        """a chain with no pair to any other chain"""
        agp = self.put("agp", ("x", 1, 200000, 1, "W", "u", 1, 200000, "+"), ("x", 200001, 400000, 2, "W", "v", 1, 200000, "+"))
        self.script("chain_breaks.py", self.put("p.gz", ("x", 5, "x", 9)), agp, f"{self.w}/o"); self.assertEqual([r[7:] for r in self.table(f"{self.w}/o")], [["0.000", "0", "0", "0.000"]])
    def report_(self, **k):
        v = dict(dict(cross=0, med=24, lt=2106, rt=3100, q20=0, link="no", row=True, broken=False), **k); f = f"{self.w}/10_groups/chain_breaks.tsv"
        self.put("07_chains2/joins.verify.tsv", "#h", ("c", 9, "u-", "v+", 24273, 17, v["q20"], 47.7, 12.7, *([v["link"]] if v["link"] else [])), ("c", 99, "v+", "w+", 9, 50, 40, 1, 1, *(["yes"] if v["link"] else [])))
        self.put("08_final_chains/chains.joins.tsv", "#h", *([] if v["broken"] else [("c", 9, "u-", "v+", 24273)]), ("c", 99, "v+", "w+", 9))
        self.put("10_groups/chain_breaks.tsv", "#h", *([(0, "c", 9, "u-", "v+", v["cross"], v["med"], 0.953, v["lt"], v["rt"], -0.033)] if v["row"] else [])); return report.r_hic(self.w, {"ploidy": 2}, {})
    def test_report(self):
        """raised on the three signs together, each needed; a tenth of under 10 pairs is less than one, so there Hi-C says nothing"""
        o, (a,) = self.report_(); self.assertIn("1 join that only stage 04 made", a); self.assertIn("c at 9 (partner_excess -0.033)", a); self.assertEqual(len(self.report_(cross=2)[1]), 1); self.assertEqual(len(self.report_(med=10)[1]), 1)
        self.assertIn("weak Hi-C", a); self.assertNotIn("unless something else holds it", a)
        for k in (dict(cross=3), dict(med=9), dict(lt=199), dict(q20=3), dict(link="yes"), dict(link="")): self.assertEqual(self.report_(**k)[1], [], k)
    def test_untested_named(self):
        """a join with neither graph nor unique reads behind it is named with the reason when Hi-C could not test it, and counted when it did"""
        said = lambda **k: "\n".join(self.report_(**k)[0])
        for k, why in ((dict(med=9), "9 pairs usual"), (dict(lt=199), "199 and 3100"), (dict(row=False), "too short")):
            s = said(**k); self.assertIn("1 of 2 joins", s, k); self.assertIn("not tested 1", s, k); self.assertRegex(s, r"- c at 9: u- to v\+.*" + why)
        self.assertIn("crossed 1", said(cross=3)); self.assertIn("not tested 0", said()); self.assertNotIn("not tested 1", said(row=False, broken=True)); self.assertIn("0 of 2 joins", said(q20=3))
    def test_old_table(self):
        """a stage 04 table of before graph_link: not tested, never 0"""
        s = "\n".join(self.report_(link="")[0]); self.assertIn("no graph_link column", s); self.assertNotIn("crossed", s)
class RdnaJoins(Base):
    def test_joins(self):
        n = "ACCTTGAC" * 100; arr = (G18 + "ACGTAC" * 5) * 4; s = n + arr + arr + n + n; k = len(n + arr); self.put("c.fa", ">c", s); self.put("c.fa.fai", ("c", len(s), 3, len(s), len(s) + 1))
        j = self.put("j", "#chain\tpos\tleft\tright\toverlap\tspan_any\tspan_q20\tdepth_left\tdepth_right\tgraph_link", ("c", k, "u+", "v+", 9, 17, 0, 1, 1, "no"), ("c", len(s) - 700, "v+", "x-", 9, 17, 0, 1, 1, "no"), ("c", k, "u+", "w+", 9, 17, 5, 1, 1, "yes"))
        o = self.script("review/rdna_edges.py", j, f"{self.w}/c.fa", "--window", 400).splitlines()
        self.assertEqual([l.split("\t") for l in o[1:]], [["c", str(k), "u+", a, s, "4/0", "0/4", "one", "17", q] for a, s, q in (("v+", "own", "0"), ("w+", "graph", "5"))])
    def test_report(self):
        self.assertEqual(report.join_rdna_lines(self.w), ([], [])); r = lambda state, q: ("c", 1000, "u-", "v+", state, "8/0", "0/10", "one", 17, q)
        self.put("07_chains2/joins.rdna.tsv", "#h", r("graph", 0), r("own", 9)); L, a = report.join_rdna_lines(self.w); self.assertEqual(a, []); self.assertIn("2, 1 of them not in the graph", L[0]); self.assertIn("c at 1,000", L[0])
        self.put("07_chains2/joins.rdna.tsv", "#h", r("own", 0)); L, (a,) = report.join_rdna_lines(self.w); self.assertIn("c at 1,000 (u- to v+, gene copies 8/0 and 0/10", a)
class Routes(Base):
    def run_(self, links, pairs=(), extra=()):
        """chain c = u + v, joined by 5 kb; chain d = w + z; x and y dropped"""
        self.put("agp", ("c", 1, 600000, 1, "W", "u", 1, 600000, "+"), ("c", 600001, 900000, 2, "W", "v", 5001, 305000, "+"), ("d", 1, 400000, 1, "W", "w", 1, 400000, "-"), ("d", 400001, 700000, 2, "W", "z", 1, 300000, "+"))
        self.put("j", "#h", ("c", 600000, "u+", "v+", 5000)); self.put("g", ("L", "u", "+", "v", "+", "5000M"), *links); self.put("p.gz", *pairs)
        self.script("join_routes.py", *(f"{self.w}/{x}" for x in ("agp", "j", "g", "p.gz", "o")), *extra); return self.table(f"{self.w}/o")
    def test_found(self):
        X = ("L", "u", "+", "x", "-", "60000M"); self.assertEqual(self.run_([X, ("L", "x", "-", "w", "+", "9000M")]), [])       # w is met at its inner end: it lies on its other strand in d
        end = [X, ("L", "x", "-", "z", "-", "9000M")]; self.assertEqual([r[5:12] for r in self.run_(end)], [["left", "x", "60000", "x", "d", "+", "300000"]])
        via = [X, ("L", "x", "-", "y", "+", "8000M"), ("L", "y", "+", "w", "-", "9000M")]; self.assertEqual([r[8:11] for r in self.run_(via)], [["x,y", "d", "-"]]); self.assertEqual(self.run_(via, extra=("--hops", 1)), [])
        self.assertEqual(self.run_([("L", "u", "+", "x", "-", "14999M"), end[1]]), []); self.assertEqual(self.run_([("L", "u", "+", "x", "-", "15000M"), end[1]])[0][7], "15000")
        rep = self.put("rep", ("r", 9, "x+")); self.assertEqual(self.run_(end, extra=("--repeat", rep)), [])
        con = self.put("con", "#h", ("d", "x", 60000, 70000)); self.assertEqual(self.run_(end, extra=("--contained", con)), [])     # x is in chain d, only not in its AGP
        self.assertEqual(self.run_([("L", "v", "-", "x", "-", "60000M"), end[1]])[0][5], "right")
    def test_hic(self):
        end = [("L", "u", "+", "x", "-", "60000M"), ("L", "x", "-", "z", "-", "9000M")]; other = [("d", 690000, "c", 590000)] * 12; own = [("c", 700000, "c", 590000)] * 12
        for p, want in ((other, ["0", "12", "leaves"]), (own, ["12", "0", "stays"]), (other + own, ["12", "12", "even"]), (other[:9], ["0", "9", "few"]), ([("d", 100, "c", 590000)] * 12, ["0", "0", "few"])): self.assertEqual(self.run_(end, p)[0][12:], want)
    def test_report(self):
        self.assertEqual(report.route_lines(self.w), ([], [])); r = lambda c, o, call: (c, 600000, "u+", "v+", o, "left", "x", 60000, "x,y", "d", "+", 300000, 1, 40, call)
        self.put("10_groups/join_routes.d04.tsv", "#h", r("c1", 5000, "few"), r("c2", 300, "few"), r("c3", 9, "stays")); L, a = report.route_lines(self.w); self.assertEqual(a, []); self.assertEqual([l.split()[1] for l in L[1:]], ["c2", "c1"])
        self.put("10_groups/join_routes.d04.tsv", "#h", r("c1", 300, "few"), r("c2", 5000, "leaves")); L, (a,) = report.route_lines(self.w); self.assertIn("c2 at 600,000", a); self.assertNotIn("c1", a); self.assertEqual(L[1].split()[1], "c2")
class Dropped(Base):
    def test_dropped_allele(self):
        """u and v meet where x, of the other haplotype and dropped, differs at 5 sites, or at none: named beside no_allele, which stays"""
        random.seed(2); flip = dict(zip("ACGT", "CATG")); A = "".join(random.choice("ACGT") for _ in range(40000))
        for sites, want in ((range(16000, 24000, 1600), ["phased", "5", "x"]), ((), ["unphased", "0", "x"])):
            S = {"u": A[:25000], "v": A[15000:], "x": "".join(flip[c] if i in sites else c for i, c in enumerate(A))}; at = 0; F = []
            for n, s in S.items(): F.append((n, len(s), at + 3, len(s), len(s) + 1)); at += len(s) + 4
            self.put("u.fa", *(z for n, s in S.items() for z in (">" + n, s))); self.put("u.fa.fai", *F); tail = (60, "tp:A:P")
            self.put("s.gz", ("u", 25000, 0, 25000, "+", "x", 40000, 0, 25000, 25000, 25000, *tail, "cg:Z:25000M"), ("v", 25000, 0, 25000, "+", "x", 40000, 15000, 40000, 25000, 25000, *tail, "cg:Z:25000M"))
            self.put("j", ("c", 25000, "u+", "v+", 10000)); self.put("k", "u", "v"); a = [f"{self.w}/{x}" for x in ("j", "u.fa", "s.gz", "o")]
            self.script("join_phase.py", *a, "--keep", f"{self.w}/k"); r, = self.table(f"{self.w}/o"); self.assertEqual((r[5], r[9], r[16:19], len(r)), ("no_allele", ".", want, 21))
            self.script("join_phase.py", *a); r, = self.table(f"{self.w}/o"); self.assertEqual((r[5], r[16:]), (want[0], ["."] * 5))
            os.makedirs(f"{self.w}/07_chains2", exist_ok=True); self.script("join_phase.py", *a[:3], f"{self.w}/07_chains2/joins.phase.tsv", "--keep", f"{self.w}/k"); self.assertIn(f"1 {want[0]} against it", report.dropped_allele_line(self.w)[0])
class RestoredArms(Base):
    def test_paths(self):
        """n is collapsed. Its arm x comes back beside one kept path, not beside two; a link far shorter than the arm's own is no path"""
        def back(*more, depth=100):
            self.put("cn", *((u, 100000, d) for u, d in (("n", depth), ("m", 50), ("a", 40), ("b", 40), ("x", 10)))); self.put("k", *"nmab"); self.put("rep")
            self.put("g", *(("L", "n", "+", u, "+", "40000M") for u in "ax"), *(("L", u, "+", "m", "+", "30000M") for u in "ax"), *more)
            self.script("restore_arms.py", *(f"{self.w}/{f}" for f in ("cn", "k", "rep", "g", "o")), "--lo", 77, "--hi", 184, "--hap", 50); return [r[0] for r in self.table(f"{self.w}/o")]
        b = lambda n: ("L", "n", "+", "b", "+", f"{n}M"); self.assertEqual(back(), ["x"]); self.assertEqual(back(b(20000)), []); self.assertEqual(back(b(19999)), ["x"]); self.assertEqual(back(b(20000), depth=150), ["x"]); self.assertEqual(back(depth=50), [])
class Stages(Base):
    def test_wired(self):
        a, b = (open(f"{R}/stages/{x}").read() for x in ("04_chains.sh", "05_hic_chains.sh")); self.assertLess(a.index("> 07_chains2/links.gfa"), a.index("--inferred 07_chains2/dovetails.gfa")); self.assertIn('--hap "$AS_HAP"; fi', a); self.assertRegex(b, r'"\$AS_PLOIDY" -ge 2 \]; then\n *step 10_groups/join_routes'); self.assertIn("--contained 08_final_chains/chains.contained.tsv", b)
        for f in ("04_chains.sh", "05_hic_chains.sh"): self.assertEqual(subprocess.run(["bash", "-n", f"{R}/stages/{f}"]).returncode, 0)
if __name__ == "__main__": unittest.main()
