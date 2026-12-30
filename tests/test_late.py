#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Overlaps that are not in the sequence, the wrong allele beside a gap, twins left out, and gene copies on one scaffold. Run: python3 tests/test_late.py"""
import gzip, os, random, shutil, subprocess, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts"]
from agentssembler import report
def seq(n, r): return "".join(r.choices("ACGT", k=n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def mutate(s, every, r): return "".join(r.choice([x for x in "ACGT" if x != c]) if i % every == every // 2 else c for i, c in enumerate(s))
MM = os.environ.get("MINIMAP2") or shutil.which("minimap2")
class T(unittest.TestCase):
    def setUp(self): self.w = tempfile.mkdtemp(); self.addCleanup(shutil.rmtree, self.w)
    def put(self, p, *L):
        p = f"{self.w}/{p}"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with (gzip.open if p.endswith(".gz") else open)(p, "wt") as f: f.writelines((l if isinstance(l, str) else "\t".join(map(str, l))) + "\n" for l in L)
        return p
    def fasta(self, p, S, w=80):
        with open(f"{self.w}/{p}", "w") as o, open(f"{self.w}/{p}.fai", "w") as f:
            for n, s in S.items(): o.write(f">{n}\n"); f.write(f"{n}\t{len(s)}\t{o.tell()}\t{w}\t{w + 1}\n"); o.writelines(s[i:i + w] + "\n" for i in range(0, len(s), w))
        return f"{self.w}/{p}"
    def run_(self, s, *a):
        r = subprocess.run([sys.executable, f"{R}/scripts/{s}", *map(str, a)], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr); return r.stdout
    def table(self, p): return [l.rstrip("\n").split("\t") for l in open(f"{self.w}/{p}") if l[0] != "#"]
    def links(self):
        """a+ meets b+ exactly, c with 1 difference in 300, d turned round, and e, another array of the same satellite; f is short"""
        r = random.Random(3); unit = seq(171, r); array = lambda: "".join(mutate(unit, r.randrange(12, 40), r) for _ in range(40)); body = lambda: seq(3000, r); ov = array(); n = len(ov)
        U = dict(a=body() + ov, b=ov + body(), c=mutate(ov, 300, r) + body(), d=rc(ov + body()), e=array() + body()); U["f"] = seq(500, r) + body()
        self.fasta("u.fa", U); L = [("L", "a", "+", x, "-" if x == "d" else "+", f"{500 if x == 'f' else n}M") for x in "bcdef"] + [("L", "b", "+", "c", "-", "0M"), ("L", "e", "-", "a", "-", f"{n}M")]
        self.put("u.gfa", *(("S", k, "*", f"LN:i:{len(s)}") for k, s in U.items()), *L)
        return self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/00_inputs/links.check.tsv", "--out", f"{self.w}/ok.gfa", "--minimap2", MM)
    @unittest.skipUnless(MM, "needs minimap2")
    def test_link_check(self):
        os.makedirs(f"{self.w}/00_inputs"); o = self.links(); C = {(r[0], r[2]): r[8] for r in self.table("00_inputs/links.check.tsv")}
        self.assertEqual(C, {("a", "b"): "exact", ("a", "c"): "same", ("a", "d"): "exact", ("a", "e"): "failed", ("a", "f"): "unjudged", ("b", "c"): "none"}); self.assertIn("graph links 6: ", o)
        a, b = ([l for l in open(f"{self.w}/{x}.gfa")] for x in ("u", "ok")); self.assertEqual([l.split("\t")[1:4:2] for l in a if l not in b], [["a", "e"], ["e", "a"]])   # both sides of the link go, all else stays
        out, al = report.link_check_lines(self.w); self.assertIn("too short or too repetitive to judge for 1", out[0]); self.assertIn("may not belong together", al[0])   # 1 of 4 is no stray link
    def test_link_check_alarm(self):
        self.put("00_inputs/links.check.tsv", "#", *((f"u{i}", "+", "v", "-", 9, 9, "NA", 1, "exact") for i in range(99)), ("x", "+", "y", "-", 92304, 92304, 3354, "0.000", "failed", "0.940", "0.0208"))
        out, al = report.link_check_lines(self.w); self.assertEqual(len(al), 1); self.assertIn("x+ to y-, 92,304 bp, 0% of the single-copy 31-mers in place, 94% of it aligns, 2.1% different", al[0]); self.put("00_inputs/links.check.tsv", "#"); self.assertEqual(report.link_check_lines(self.w), ([], []))
    def test_link_overlap_longer_than_a_unitig(self):
        r = random.Random(5); s = seq(9000, r); self.fasta("u.fa", dict(a=s[:8000], b=s[2000:6000], c=s[1000:])); self.put("u.gfa", ("L", "a", "+", "b", "+", "6000M"), ("L", "b", "+", "c", "+", "5000M"))
        self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/t.tsv", "--out", f"{self.w}/ok.gfa"); self.assertEqual([(r[5], r[8]) for r in self.table("t.tsv")], [("4000", "exact")] * 2); self.assertFalse(os.path.exists(f"{self.w}/ok.gfa"))
    @unittest.skipUnless(MM, "needs minimap2")
    def test_link_overlap_out_of_place(self):
        """the 31-mers are there, but turned round, in another order, on one half only, or 40 kb from where the link says; h is joined to itself turned round"""
        r = random.Random(9); f = lambda n: seq(n, r); o = f(20000); a = f(12000) + o; B = dict(turned=(rc(o), 20000), swapped=(o[10000:] + o[:10000], 20000), half=(o[:11000] + f(9000), 20000), long=(o, 32000), good=(mutate(o, 200, r), 20000), indel=(o[:9000] + o[9300:], 19700))
        self.fasta("u.fa", {"a": a, **{k: s + f(15000) for k, (s, _) in B.items()}}); self.put("u.gfa", *(("L", "a", "+", k, "+", f"{n}M") for k, (_, n) in B.items()), ("L", "a", "+", "a", "-", "20000M"))
        self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/t.tsv", "--minimap2", MM); self.assertEqual({r[2]: r[8] for r in self.table("t.tsv")}, dict(turned="failed", swapped="failed", half="failed", long="failed", good="same", indel="same", a="failed"))
    @unittest.skipUnless(MM, "needs minimap2")
    def test_link_true_overlap_in_a_uniform_array(self):
        """errors on both ends make the only 31-mers that occur once, and none of them is on the other end: the alignment decides"""
        r = random.Random(4); ar = seq(500, r) * 40; self.fasta("u.fa", dict(a=seq(5000, r) + mutate(ar, 401, r), b=mutate(ar, 367, r) + seq(5000, r))); self.put("u.gfa", ("L", "a", "+", "b", "+", "20000M"))
        self.run_("link_check.py", f"{self.w}/u.gfa", f"{self.w}/u.fa", f"{self.w}/t.tsv", "--minimap2", MM, "--minKmers", 1000); x, = self.table("t.tsv"); self.assertLess(float(x[7]), 0.5); self.assertEqual(x[8], "same"); self.assertAlmostEqual(float(x[10]), 0.005, delta=0.002)
    def test_a_directory_without_the_check_says_so(self):
        self.put("00_inputs/unitigs.gfa", "S"); self.assertIn("never compared with the sequence", report.unchecked_links(self.w)[0]); self.put("00_inputs/links.check.tsv", "#"); self.assertEqual(report.unchecked_links(self.w), [])
        s = open(f"{R}/agentssembler/report.py").read(); self.assertEqual(len([f for f in s.split("\ndef ") if "unchecked_links(w)" in f and f.startswith(("r_chains(", "r_order("))]), 2)
    @unittest.skipUnless(MM, "needs minimap2")
    def test_stage_01_replaces_the_link_not_the_input(self):
        """00_inputs/unitigs.gfa is a symlink: a filtered graph takes its place, and the input stays as it was"""
        os.makedirs(f"{self.w}/00_inputs"); self.links(); before = open(f"{self.w}/u.gfa").read(); os.symlink("../u.gfa", f"{self.w}/00_inputs/unitigs.gfa"); os.symlink("../u.fa", f"{self.w}/00_inputs/unitigs.fasta"); os.symlink("../u.fa.fai", f"{self.w}/00_inputs/unitigs.fasta.fai")
        L = [l for l in open(f"{R}/stages/01_inputs.sh") if "unitigs.checked.gfa" in l]; self.assertEqual(len(L), 2)
        subprocess.run(["bash", "-ec", "".join(L)], cwd=self.w, env=dict(os.environ, S=f"{R}/scripts", AS_MINIMAP2=MM), check=True, capture_output=True)
        self.assertFalse(os.path.islink(f"{self.w}/00_inputs/unitigs.gfa")); self.assertEqual(open(f"{self.w}/u.gfa").read(), before); self.assertEqual(before.count("\n") - open(f"{self.w}/00_inputs/unitigs.gfa").read().count("\n"), 2)
    def alleles(self):
        r = random.Random(7); own = seq(20000, r); return own, mutate(own, 170, r), lambda n: seq(n, r)
    def rows_of(self, h1, h2, depth, *more):
        """gap_copies.py on c1_h1 of the chains h1 (name, sequence, + or -; None for a gap) and c1_h2 of the one chain h2"""
        P = {"c1_h1": h1, "c1_h2": [h2]}; A = []; F = {}; n = {}
        for c, ps in P.items():
            t = ""
            for i, x in enumerate(ps, 1):
                m = 100 if x is None else len(x[1]); A.append((c, len(t) + 1, len(t) + m, i, *(("U", 100, "contig", "no", "na") if x is None else ("W", "u" + x[0], 1, m, x[2])))); t += "N" * 100 if x is None else x[1] if x[2] == "+" else rc(x[1])
                if x: n[x[0]] = m
            F[c] = t
        self.fasta("s.fa", F); self.put("s.agp", *A)
        if not more: self.put("c.agp", *((k, 1, v, 1, "W", "u" + k, 1, v, "+") for k, v in n.items()))
        self.put("d.tsv", *((k, i, i + 10000, depth[k]) for k, v in n.items() for i in range(0, v, 10000)))
        return [l.split("\t") for l in self.run_("review/gap_copies.py", f"{self.w}/s.agp", f"{self.w}/s.fa", "--chains", f"{self.w}/c.agp", "--depth", f"{self.w}/d.tsv", "--hap", 60, *more).splitlines()[1:]]
    def gap(self, homolog, depth):
        """x ends in this haplotype's allele; y, across the gap, starts with the other one, which z holds on the homolog"""
        own, other, f = self.alleles(); return self.rows_of([("x", f(60000) + own, "+"), None, ("y", other + f(60000), "+")], ("z", f(40000) + (other if homolog else f(20000)) + f(40000), "+"), depth)
    def say(self, g, ploidy=2): self.put("12_shared/gap_copies.tsv", "#", g); return report.gap_copies_report(self.w, {"ploidy": ploidy}, "12_shared/gap_copies.tsv", "D16")[1][0]
    def near(self, cut, chain, x, y): c, v = cut.split(":"); u, w = map(int, v.split("-")); self.assertEqual(c, chain); self.assertLess(abs(u - x) + abs(w - y), 300)
    def test_wrong_allele_at_a_gap(self):
        g, = self.gap(True, dict(x=60, y=30, z=30)); self.assertEqual(g[7], "alike"); self.assertEqual([g[17], g[18], g[21], g[23]], ["3", "2.00", "b", "."]); self.near(g[22], "y", 0, 20000)
        a = self.say(g); self.assertIn("written 3 times with the homologs, where the reads make 2.00: the second is the homolog's allele", a); self.assertIn("leave out y from about 0 to 1", a); self.assertNotIn("Weak", a)
        self.assertNotIn("homologs, where", self.say(g[:17]))             # a table made before this
        self.assertIn("Weak: 0% of it is repeat", self.say([*g[:18], "2.40", *g[19:]])); self.assertIn("Weak: 23% of it is repeat", self.say([*g[:9], "0.23", *g[10:]]))
    def test_what_goes_with_the_wrong_allele(self):
        own, other, f = self.alleles(); d = dict(x=60, y=30, y1=30, y2=30, v=60, z=30); x = ("x", f(60000) + own, "+"); z = ("z", f(40000) + other + f(40000), "+"); b = f(60000)
        g, = self.rows_of([x, None, ("y", rc(other + b), "-")], z, d); self.near(g[22], "y", 60000, 80000)                      # turned round
        g, = self.rows_of([x, None, ("y", b + other, "+")], z, d); self.near(g[22], "y", 60000, 80000)                          # at the scaffold's end, no gap there
        g, = self.rows_of([x, None, ("y", other, "+"), None, ("v", b, "+")], z, d); self.assertEqual(g[22], "y:whole"); self.assertIn("leave out all of y (D16)", self.say(g))
        g, = self.rows_of([x, None, ("y1", other[:12000], "+"), ("y2", other[12000:] + b, "+")], z, d); c = g[22].split(","); self.assertEqual(c[0], "y1:whole"); self.near(c[1], "y2", 0, 8000)
    def test_cut_as_d04_counts(self):
        """y is the second piece of chain q, broken at 30,000, and the start of its unitig uq, cut there; the third unitig is not in q"""
        own, other, f = self.alleles(); self.put("old.agp", ("q", 1, 5000, 1, "W", "ua", 1, 5000, "+"), ("q", 5001, 115000, 2, "W", "uq", 1, 110000, "+")); self.put("cuts.tsv", ("uq", "ux0", 0, 30000), ("uq", "uy", 30000, 110000))
        self.put("c.agp", ("x", 1, 80000, 1, "W", "ux", 1, 80000, "+"), ("qb", 1, 80000, 1, "W", "uy", 1, 80000, "+"), ("z", 1, 100000, 1, "W", "uz", 1, 100000, "+"))
        a = ([("x", f(60000) + own, "+"), None, ("y", other + f(60000), "+")], ("z", f(40000) + other + f(40000), "+"), dict(x=60, y=30, z=30)); w = self.w; self.put("d.tsv"); D = a[2]; D["qb"] = 30
        with open(f"{w}/dq.tsv", "w") as o: o.writelines(f"{c}\t{i}\t{i + 10000}\t{D[c]}\n" for c in ("x", "qb", "z") for i in range(0, 100000, 10000))
        g, = self.rows_of(*a, "--depth", f"{w}/dq.tsv", "--d04", f"{w}/old.agp", "--cuts", f"{w}/cuts.tsv"); self.near(g[22], "qb", 0, 20000); c, v = g[23].split(":"); self.assertEqual(c, "q"); self.assertLess(abs(int(v) - 55000), 300)
        self.assertIn("Break at, on the chains of stage 08: q 5", self.say(g)); self.assertIn("a break inside one is for ploidy 2", self.say(g, 3)); self.put("old.agp", ("q", 1, 5000, 1, "W", "ua", 1, 5000, "+"))
        g, = self.rows_of(*a, "--depth", f"{w}/dq.tsv", "--d04", f"{w}/old.agp", "--cuts", f"{w}/cuts.tsv"); self.assertEqual(g[23], "?"); self.assertIn("not on the chains of stage 08", self.say(g))
    def test_no_verdict_without_the_homolog_or_with_enough_reads(self):
        g, = self.gap(True, dict(x=60, y=60, z=60)); self.assertEqual([g[17], g[21], g[22]], ["3", ".", "."])     # three copies read, three written
        g, = self.gap(False, dict(x=60, y=30, z=60)); self.assertEqual([g[17], g[21]], ["2", "."])
    def twins(self, cls=(60, 60), link=True):
        self.put("o.tsv", *((g, i, c, s, 9, 9, 9, 9, l) for g, i, c, s, l in [("g1", 1, "p.g1", "+", "."), ("g1", 2, "q", "+", "yes"), ("g2", 1, "p.g2", "+", "."), ("g2", 2, "r", "+", "no"), ("g2", 3, "s", "+", "no"), ("g3", 1, "t", "+", "."), ("g3", 2, "v", "+", "no")]))
        self.put("ch.tsv", ("p+", "q-", "yes", "m+,k+", 9, 9), ("s+", "zz-", "no", "e+", 9, 9)); self.put("al.tsv", ("k", "e", 200000, 200000, "0.0001", 1), ("m", "f", 50000, 50000, "0.0", 1), ("k", "h", 200000, 200000, "0.0100", 1))
        self.put("cl.tsv", *((c, 200000, d, 0, 1, 0, "specific") for c, d in (("k", cls[0]), ("m", 60), ("e", cls[1]), ("f", 60), ("h", 60), ("conn", 60)))); self.put("gc.tsv", ("g1", "c1"), ("g2", "c1"), ("g3", "c2"))
        self.put("el.tsv", *([("p.g2+", "f-", 0, "NA", 9000), ("p.g1+", "f-", 0, "NA", 9000), ("f+", "e-", 0, "NA", 9000)] if link else []))      # as in 12_shared: one row per copy of p
        self.put("12_shared/left_out_twins.tsv", self.run_("review/left_out_twins.py", *(f"{self.w}/{x}.tsv" for x in ("o", "ch", "al", "cl", "gc")), "--hap", 60, "--endLinks", f"{self.w}/el.tsv").rstrip("\n")); return self.table("12_shared/left_out_twins.tsv")
    def test_twin_left_out(self):
        """k is on g1's bridge from p to q; its twin e is out, and g2 has no link after its copy of p. f covers too little of itself, h differs too much"""
        self.assertEqual(self.twins(), [["e", "200000", "60.0", "k", "g1", "p.g1", "q", "0.0001", "g2", "p.g2", "r", "left"]]); out, al = report.left_out_twin_lines(self.w); self.assertEqual(out, []); self.assertIn("g2, between p.g2 and r: e (200 kb, twin of k in g1)", al[0])
        self.assertEqual(self.twins(link=False)[0][11], "none"); out, al = report.left_out_twin_lines(self.w); self.assertEqual(al, []); self.assertIn("perhaps the gap in g2 between p.g2 and r", out[0])
        self.assertEqual(self.twins(cls=(30, 30)), [])                  # one copy's reads over the two: the twin is the same copy
    def test_stage_09_runs_the_twins_check(self):
        """the block of stage 09 as it stands, on a work directory with the files it names"""
        self.twins(); w = self.w; t = open(f"{R}/stages/09_order.sh").read(); i = t.index('if [ "$AS_PLOIDY" -ge 2 ] && [ -n "${AS_HAP:-}" ] && [ -s 13_scaffold/bridges/choices.tsv ]'); block = t[i:t.index("\nfi\n", i) + 4]; os.remove(f"{w}/12_shared/left_out_twins.tsv")
        for a, b in (("o", "12_shared/order"), ("ch", "13_scaffold/bridges/choices"), ("al", "10_groups/alleles.pairs"), ("cl", "11_ont_chains/chain_class"), ("gc", "10_groups/final.chroms"), ("el", "12_shared/end_links")): os.makedirs(os.path.dirname(f"{w}/{b}"), exist_ok=True); shutil.copy(f"{w}/{a}.tsv", f"{w}/{b}.tsv")
        subprocess.run(["bash", "-ec", block], cwd=w, env=dict(os.environ, S=f"{R}/scripts", D="12_shared", AS_PLOIDY="2", AS_HAP="60"), check=True, capture_output=True); self.assertEqual([r[0::11] for r in self.table("12_shared/left_out_twins.tsv")], [["e", "left"]])
    def test_gene_copies_on_one_scaffold(self):
        """g1 is on both; g2 twice on h1; g3 once; g4 nowhere"""
        h1 = self.put("h1.tsv", "# Busco", ("g1", "Complete", "c1_h1", 1, 9), ("g2", "Duplicated", "c1_h1", 1, 9), ("g2", "Duplicated", "c1_h1", 20, 29), ("g3", "Complete", "c1_h1", 40, 49), ("g4", "Missing")); h2 = self.put("h2.tsv", ("g1", "Complete", "c1_h2", 1, 9), ("g2", "Missing"), ("g3", "Missing"), ("g4", "Missing"))
        o = self.run_("validate/complement_genes.py", 2, h1, h2, "--starts", 1); self.assertIn("Gene copies short of 2 per gene, on any scaffold: 4 of 8", o); self.assertIn("fewer than 2 times in all: 3 copies, in 2 genes", o); self.assertIn("more than once on one scaffold: 1 copies (genes held twice or more, by scaffold: c1_h1 1)", o)
    def test_group_profile_by_expected_pairs(self):
        """big's own group holds little else, with few pairs in all: per Mb it looks empty beside g2, which meets every chain often. Against the pairs expected, big is at home"""
        G = [("big", 20000000, "g1"), ("sat", 10000000, "g1"), ("b1", 9000000, "g2"), ("b2", 9000000, "g2"), ("c1", 9000000, "g3"), ("c2", 9000000, "g3")]
        P = [("big", "sat", 60), ("big", "b1", 200), ("big", "b2", 200), ("big", "c1", 180), ("big", "c2", 180), ("sat", "b1", 5), ("sat", "c1", 5), ("b1", "b2", 900), ("c1", "c2", 900), ("b1", "c1", 200), ("b2", "c2", 200)]
        g = self.put("g.tsv", *G); c = self.put("c.tsv", ("g1", "c1"), ("g2", "c2"), ("g3", "c3")); p = self.put("p.tsv.gz", *((x, 1, y, 1) for x, y, n in P for _ in range(n)))
        o = self.run_("review/group_profile.py", g, p, c, f"{self.w}/out.tsv"); r = {x[0]: x for x in self.table("out.tsv")}; self.assertLess(float(r["big"][4]), float(r["big"][8])); self.assertEqual(r["big"][10], "own"); self.assertIn("contrast: ", o); self.assertGreater(float(r["big"][13]), float(r["big"][15]))
    def test_group_profile_leaves_out_pairs_with_alleles(self):
        """x sits right, but meets its allele y on the homolog more than its neighbours; m sits on the homolog of its true group: no allele there, its allele n beside it"""
        G = [(c, 5000000, g) for c, g in (("x", "g1"), ("x2", "g1"), ("n", "g1"), ("m", "g1"), ("y", "g2"), ("y2", "g2"), ("z1", "g3"), ("z2", "g3"), ("w1", "g4"), ("w2", "g4"))]
        P = {("x", "x2"): 300, ("x", "n"): 300, ("x2", "n"): 300, ("y", "y2"): 300, ("x", "y"): 1500, ("m", "y"): 300, ("m", "y2"): 300, ("m", "n"): 60, ("m", "x"): 60, ("m", "x2"): 60, ("z1", "z2"): 300, ("w1", "w2"): 300}; N = [c for c, _, _ in G]; g_ = {c: g for c, _, g in G}
        for i, p in enumerate(N):
            for q in N[i + 1:]:
                if g_[p] != g_[q] and (p, q) not in P: P[p, q] = 60
        g = self.put("g.tsv", *G); c = self.put("c.tsv", ("g1", "c1"), ("g2", "c1"), ("g3", "c2"), ("g4", "c3")); al = self.put("al.tsv", ("x", "y", 4000000, 4000000, 0.01), ("m", "n", 4000000, 4000000, 0.01)); p = self.put("p.tsv.gz", *((q, 1, r, 1) for (q, r), n in P.items() for _ in range(n)))
        run = lambda *k: (self.run_("review/group_profile.py", g, p, c, f"{self.w}/out.tsv", *k), {r[0]: r for r in self.table("out.tsv")})
        o, r = run(); self.assertEqual([r[k][10] for k in "xm"], ["homolog", "homolog"]); self.assertEqual(r["x"][16:], [".", "."])
        o, r = run("--alleles", al); self.assertEqual([r[k][10] for k in "xm"], ["allele", "homolog"]); self.assertEqual([r[k][16:] for k in "xm"], [["0", "4000000"], ["4000000", "0"]])
    def test_flat_library_says_what_a_second_reason_is(self):
        N = [f"{k}{i}" for i in range(1, 5) for k in "ab"]; g = self.put("g.tsv", *((c, 5000000, "g" + c[1]) for c in N)); c = self.put("c.tsv", *((f"g{i}", f"c{i}") for i in range(1, 5)))
        p = self.put("p.tsv.gz", *((x, 1, y, 1) for i, x in enumerate(N) for y in N[i + 1:] for _ in range(60 if x[1] == y[1] else 40))); o = self.run_("review/group_profile.py", g, p, c, f"{self.w}/out.tsv")
        self.assertIn("a flat library", o); self.assertIn("an allele in the chain's own group, or graph links to chains of the group it prefers. An allele in that group is none", o)
if __name__ == "__main__": unittest.main()
