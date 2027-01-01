#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Fast checks with no data: every script parses and states its purpose, no hard-coded paths or samples, and the edit-applying scripts behave. Run: python3 tests/test_units.py"""
import numpy as np
import ast, glob, gzip, json, os, re, shutil, subprocess, sys, tempfile, textwrap, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = glob.glob(f"{R}/scripts/*.py") + glob.glob(f"{R}/scripts/*/*.py")
def run(script, *a): return subprocess.run([sys.executable, f"{R}/scripts/{script}", *a], capture_output=True, text=True)
class T(unittest.TestCase):
    def test_parse_and_doc(self):
        for f in SCRIPTS:
            t = ast.parse(open(f).read())
            if not f.endswith("chainlib.py"): self.assertTrue(ast.get_docstring(t), f)
    def test_scripts_doc_current(self):
        # docs/SCRIPTS.md is generated: a hand edit, or a script folder the generator does not read, is lost at the next run
        o = subprocess.run([sys.executable, f"{R}/tools/gen_scripts_doc.py", "--check"], capture_output=True, text=True)
        self.assertEqual(o.returncode, 0, o.stderr)
    def test_no_hard_coding(self):
        pat = re.compile(r"/home/|research/genomes|13Q010|WatsonsChoice|00_inputs|16_validate/|\bBusk\b")
        for f in SCRIPTS + glob.glob(f"{R}/stages/*.sh"):
            if f.endswith("lib.sh") or "/scripts/cleanup/" in f: continue   # these know the work directory layout, as the stages do
            for i, l in enumerate(open(f), 1):
                if f.endswith(".sh"): continue
                self.assertIsNone(pat.search(l), f"{f}:{i}: {l.strip()[:80]}")
    def test_minimap2_one_index(self):
        """a target of any size is one index: every mapping against a whole genome gives -I, and map_paf passes it on"""
        for f in glob.glob(f"{R}/stages/*.sh"):
            for l in open(f).read().splitlines():
                if re.search(r'"\$(AS_MINIMAP2|MM)" .*-x', l) and "map_paf" not in l: self.assertIn("ONE_INDEX", l, f)
        for f, n in (("choose_bridges.py", 1), ("readfill.py", 1), ("rawreads/tail_checks.py", 1), ("review/gap_tails.py", 1)):      # those whose target can be a whole genome
            with open(f"{R}/scripts/{f}") as fh: self.assertEqual(fh.read().count('"-I", "1000G"'), n, f)
        with tempfile.TemporaryDirectory() as d:
            mm = f"{d}/mm"; open(mm, "w").write('#!/bin/bash\necho "$@"\n'); os.chmod(mm, 0o755); open(f"{d}/t.fa", "w").write(">a\nAC\n"); open(f"{d}/q.fa", "w").write(">a\nAC\n")
            e = dict(os.environ, AS_WORK=d, AS_REPO=R, AS_MINIMAP2=mm, AS_SAMTOOLS="samtools", AS_SEQKIT="seqkit", AS_GUARD_PATH=d, AS_MIN_FREE_GB="0", AS_THREADS="1", AS_READ_PRESET="lr:hq", AS_COLLAPSED="false")
            o = subprocess.run(["bash", "-c", f'source "{R}/stages/lib.sh"; map_paf o.paf.gz -x asm5 -t 1 t.fa q.fa'], env=e, capture_output=True, text=True); self.assertEqual(o.returncode, 0, o.stderr)
            with gzip.open(f"{d}/o.paf.gz", "rt") as fh: self.assertEqual(fh.read().split(), ["-I", "1000G", "-x", "asm5", "-t", "1", "t.fa", "q.fa"])
            self.assertTrue(os.path.exists(f"{d}/o.paf.gz.target"))                                            # the target is still told from the last arguments
    def test_sample_settings_required(self):
        for s, flags in (("copy_number.py", ["--hap", "--repeat", "--fai"]), ("round2.py", ["--hap", "--repeat"]), ("make_tails.py", ["--twoX", "--maxDepth", "--hap", "--ploidy"]), ("assign_arms2.py", ["--twoX", "--minAllele", "--maxPair", "--hap", "--ploidy"]), ("restore_arms.py", ["--lo", "--hi"]), ("dosage.py", ["--ploidy"])):
            r = run(s); self.assertNotEqual(r.returncode, 0, s)
            for x in flags: self.assertIn(x, r.stderr, f"{s}: {x} should be required")
    def test_overlap_longer_than_unitig(self):
        # Chain A = G[0:100], chain B = G[70:85] + G[80:200]. A's overlap with B is 30, longer than B's first unitig. Either walk direction must give G[0:200].
        import random; random.seed(1); G = "".join(random.choice("ACGT") for _ in range(200))
        rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
        U = {"u1": G[0:100], "u2": G[70:85], "u3": G[80:200]}
        for keep in (["u1", "u2", "u3"], ["u3", "u2", "u1"]):
            with tempfile.TemporaryDirectory() as d:
                open(f"{d}/k", "w").write("\n".join(keep) + "\n")
                open(f"{d}/f", "w").write("".join(f"{u}\t{len(x)}\n" for u, x in U.items()))
                open(f"{d}/g", "w").write("L\tu1\t+\tu2\t+\t30M\nL\tu2\t+\tu3\t+\t5M\n")
                r = run("build_chains.py", "--keep", f"{d}/k", "--gfa", f"{d}/g", "--fai", f"{d}/f", "--out", f"{d}/c"); self.assertEqual(r.returncode, 0, r.stderr)
                seq = ""
                for l in open(f"{d}/c.agp"):
                    if l[0] == "#": continue
                    x = l.split(); part = U[x[5]][int(x[6]) - 1:int(x[7])]; seq += part if x[8] == "+" else rc(part)
                self.assertIn(seq, (G, rc(G)), keep)
    def test_connectors(self):
        # a and b end at d1, a dropped unitig. c also touches d2, which leads nowhere; r is repeat class and must not count.
        with tempfile.TemporaryDirectory() as t:
            open(f"{t}/agp", "w").write("".join(f"{c}\t1\t10\t1\tW\t{u}\t1\t10\t+\n" for c, u in [("ca", "a"), ("cb", "b"), ("cc", "c")]))
            open(f"{t}/gfa", "w").write("L\ta\t+\td1\t+\t5M\nL\td1\t+\tb\t+\t5M\nL\tc\t+\td2\t+\t5M\nL\tc\t-\tr\t+\t5M\nL\tr\t+\tb\t-\t5M\n".replace("L\tc\t-\tr\t+", "L\tc\t-\tr\t+"))
            open(f"{t}/cn", "w").write("".join(f"{u}\t10\t30\t0\t0\t{k}\t1\t1\tnormal\tredundant\n" for u, k in [("d1", 60), ("d2", 60), ("r", 900)]))
            open(f"{t}/rep", "w").write("")
            r = run("restore_connectors.py", f"{t}/agp", f"{t}/gfa", f"{t}/cn", f"{t}/rep", f"{t}/out", "--repeat", "270"); self.assertEqual(r.returncode, 0, r.stderr)
            got = {l.split("\t")[0] for l in open(f"{t}/out") if l[0] != "#"}
            self.assertEqual(got, {"d1"})
    def test_mask_shared_any_ploidy(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/a.agp", "w").write("".join(f"{s}\t{x}\t{y}\t{i}\tW\t{u}\t1\t{y-x+1}\t+\n" for s, x, y, i, u in [("c_h1",1,4,1,"u1"),("c_h1",5,8,2,"u2"),("c_h2",1,4,1,"u1"),("c_h2",5,8,2,"u3"),("c_h3",1,4,1,"u4"),("c_h3",5,8,2,"u2")]))
            open(f"{d}/t.fa", "w").write(">c_h1\nAAAACCCC\n>c_h2\nAAAAGGGG\n>c_h3\nTTTTCCCC\n>unplaced_x\nACGT\n")
            r = run("mask_shared.py", f"{d}/a.agp", f"{d}/t.fa", f"{d}/m"); self.assertEqual(r.returncode, 0, r.stderr)
            # keeping h1: h2's shared u1 and h3's shared u2 are masked; h1 whole
            self.assertEqual(open(f"{d}/m.h1.fasta").read(), ">c_h1\nAAAACCCC\n>c_h2\nNNNNGGGG\n>c_h3\nTTTTNNNN\n>unplaced_x\nACGT\n")
            self.assertEqual(open(f"{d}/m.h3.fasta").read(), ">c_h1\nAAAANNNN\n>c_h2\nAAAAGGGG\n>c_h3\nTTTTCCCC\n>unplaced_x\nACGT\n")
    def test_break_chain_multiple(self):
        # chain c = u1 (1-10) + u2 (11-20, 4 bp overlap trimmed) + u3 reversed (21-30, 4 bp trimmed); two breaks give c, cb, cc, each later part regaining its overlap.
        import random; random.seed(2); U = {u: "".join(random.choice("ACGT") for _ in range(14)) for u in ("u1", "u2", "u3")}
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/u.fa", "w").write("".join(f">{u}\n{s}\n" for u, s in U.items()))
            open(f"{d}/in.agp", "w").write("c\t1\t10\t1\tW\tu1\t1\t10\t+\nc\t11\t20\t2\tW\tu2\t5\t14\t+\nc\t21\t30\t3\tW\tu3\t1\t10\t-\nd\t1\t14\t1\tW\tu1\t1\t14\t+\n")
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write("c\t5\tc\t15\nc\t25\td\t3\n")
            for brk, names in (("c 10\n", ["c", "cb"]), ("c 20\nc 10\n", ["c", "cb", "cc"])):
                open(f"{d}/b", "w").write(brk)
                r = run("break_chain.py", f"{d}/b", f"{d}/in.agp", f"{d}/p.gz", f"{d}/o", f"{d}/u.fa"); self.assertEqual(r.returncode, 0, r.stderr)
                rows = [l.split("\t") for l in open(f"{d}/o/chains.agp") if l[0] != "#"]
                self.assertEqual(sorted({x[0] for x in rows if x[0] != "d"}), names)
                pairs = [l.rstrip("\n").split("\t") for l in gzip.open(f"{d}/o/pairs.tsv.gz", "rt")]
            # two breaks: cb is all of u2, cc is u3 with its trimmed 4 bp back; c:15 lands on cb:9, c:25 on cc:9
            self.assertEqual([(x[0], x[5], x[6], x[7]) for x in rows if x[0] != "d"], [("c", "u1", "1", "10"), ("cb", "u2", "1", "14"), ("cc", "u3", "1", "14")])
            self.assertEqual(pairs, [["c", "5", "cb", "9"], ["cc", "9", "d", "3"]])
            # --pairsOnly lifts the same pairs from the unitig lengths alone, writing no AGP or FASTA
            open(f"{d}/u.fa.fai", "w").write("".join(f"{u}\t14\n" for u in U))
            r = run("break_chain.py", f"{d}/b", f"{d}/in.agp", f"{d}/p.gz", f"{d}/o3", f"{d}/u.fa", "--pairsOnly"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual([l.rstrip("\n").split("\t") for l in gzip.open(f"{d}/o3/pairs.tsv.gz", "rt")], pairs)
            self.assertEqual(sorted(os.listdir(f"{d}/o3")), ["pairs.tsv.gz"])
            r = run("break_chain.py", f"{d}/b", f"{d}/in.agp", f"{d}/p.gz", f"{d}/layout", f"{d}/u.fa", "--layoutOnly")
            self.assertEqual(r.returncode, 0, r.stderr)
            for name in ("chains.agp", "links.tsv"):
                self.assertEqual(open(f"{d}/layout/{name}").read(), open(f"{d}/o/{name}").read())
            self.assertFalse(os.path.exists(f"{d}/layout/chains.fasta"))
            self.assertEqual(open(f"{d}/layout/chains.lengths.tsv").read(), "c\t10\ncb\t14\ncc\t14\nd\t14\n")
            open(f"{d}/b", "w").write("cb 10\n")
            self.assertNotEqual(run("break_chain.py", f"{d}/b", f"{d}/in.agp", f"{d}/p.gz", f"{d}/bad", f"{d}/u.fa").returncode, 0)
            open(f"{d}/b", "w").write("c 15\n")
            self.assertNotEqual(run("break_chain.py", f"{d}/b", f"{d}/in.agp", f"{d}/p.gz", f"{d}/o2", f"{d}/u.fa").returncode, 0)
    def test_weak_placed_copy_names(self):
        # collapsed order names a shared chain's copy x.g1; groups, links and pairs name the chain x. y is linked to x's copy, z is not.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/o", "w").write("#group\trank\tchain\torientation\ng1\t1\tx.g1\t+\ng1\t2\ty\t+\ng1\t3\tz\t-\n")
            open(f"{d}/e", "w").write("#end_a\tend_b\treads\nx+\ty-\t3\n"); open(f"{d}/c", "w").write("#end_a\tend_b\tchosen\n")
            open(f"{d}/g", "w").write("".join(f"{c}\t2000000\tg1\n" for c in "xyz"))
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write("z\t1\tx\t1\nz\t1\ty\t1\n")
            r = run("review/weak_placed.py", f"{d}/o", f"{d}/e", f"{d}/c", f"{d}/g", f"{d}/p.gz"); self.assertEqual(r.returncode, 0, r.stderr)
            rows = [l.split("\t") for l in r.stdout.splitlines() if l[0] != "#"]
            self.assertEqual([(x[0], x[4]) for x in rows], [("z", "2")])
            # the edited groups file names the copies too (x.g1, x.g2)
            open(f"{d}/g", "w").write("x.g1\t2000000\tg1\nx.g2\t2000000\tg2\ny\t2000000\tg1\nz\t2000000\tg1\n")
            r = run("review/weak_placed.py", f"{d}/o", f"{d}/e", f"{d}/c", f"{d}/g", f"{d}/p.gz"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual([l.split("\t")[0] for l in r.stdout.splitlines() if l[0] != "#"], ["z"])
    def test_agp_to_fasta(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/u.fa", "w").write(">a\nAACC\n>b\nGGTT\n")
            open(f"{d}/a.agp", "w").write("s\t1\t4\t1\tW\ta\t1\t4\t+\ns\t5\t7\t2\tU\t3\tscaffold\tyes\tx\ns\t8\t11\t3\tW\tb\t1\t4\t-\n")
            r = run("agp_to_fasta.py", f"{d}/a.agp", f"{d}/u.fa", f"{d}/o.fa"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/o.fa").read(), ">s\nAACCNNNAACC\n")
            # a fill name defined twice with different sequence (one pass's fill overwriting another's) must stop the build
            open(f"{d}/f1.fa", "w").write(">rf_s_1\nAAAA\n"); open(f"{d}/f2.fa", "w").write(">rf_s_1\nCCCC\n")
            r = run("agp_to_fasta.py", f"{d}/a.agp", f"{d}/u.fa,{d}/f1.fa,{d}/f2.fa", f"{d}/o.fa"); self.assertNotEqual(r.returncode, 0)
            r = run("agp_to_fasta.py", f"{d}/a.agp", f"{d}/u.fa,{d}/f1.fa,{d}/f1.fa", f"{d}/o.fa"); self.assertEqual(r.returncode, 0, r.stderr)
    def test_group_edits_need_reason(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\nc1\t10\tg01\nc2\t10\tg02\nc3\t10\tshared\n")
            open(f"{d}/g.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\nc3\t10\tc0\t5\tg01,g02\t3\n")
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc0\ng02\tc0\n")
            open(f"{d}/e.tsv", "w").write("c1\tunassigned\t.\n")
            self.assertNotEqual(run("apply_group_edits.py", f"{d}/g", f"{d}/e.tsv", f"{d}/o").returncode, 0)
            open(f"{d}/e.tsv", "w").write("c1\tshared\tc0\tdepth 2x\nc3\tgroup\tg02\tgraph link\n")
            r = run("apply_group_edits.py", f"{d}/g", f"{d}/e.tsv", f"{d}/o"); self.assertEqual(r.returncode, 0, r.stderr)
            g = dict(l.split("\t")[0::2] for l in open(f"{d}/o.tsv").read().splitlines() if l[0] != "#")
            self.assertEqual(g, {"c1": "shared", "c2": "g02", "c3": "g02"})
            self.assertIn("c1\t10\tc0", open(f"{d}/o.shared.tsv").read()); self.assertNotIn("c3", open(f"{d}/o.shared.tsv").read())
    def test_group_edit_with_chain(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na\t5\tg01\nb\t5\tg02\nx\t5\tunassigned\ny\t5\tunassigned\n")
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc1\ng02\tc0\n")
            open(f"{d}/e", "w").write("x\tgroup\twith:b\tr\ny\tshared\twith:a\tr\n")
            r = run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/o"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("x\t5\tg02", open(f"{d}/o.tsv").read()); self.assertIn("y\t5\tc1", open(f"{d}/o.shared.tsv").read())
            open(f"{d}/e", "w").write("x\tgroup\twith:y\tr\n")
            self.assertNotEqual(run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/o").returncode, 0)
    def test_shared_in_across_translocation(self):
        # g01/g02 are chromosome c0, g03/g04 c1. Hub s is shared by g01 (c0) and g03 (c1), as across a reciprocal translocation.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na\t9\tg01\nb\t9\tg02\nc\t9\tg03\ns\t9\tunassigned\n")
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc0\ng02\tc0\ng03\tc1\ng04\tc1\n")
            open(f"{d}/e", "w").write("s\tshared_in\twith:a,with:c\thub on both partners\n")
            r = run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/f"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("s\t9\tc0+c1", open(f"{d}/f.shared.tsv").read()); self.assertIn("g01,g03", open(f"{d}/f.dosage.tsv").read())
            open(f"{d}/agp", "w").write("".join(f"{x}\t1\t9\t1\tW\tu{x}\t1\t9\t+\n" for x in "abcs"))
            open(f"{d}/fai", "w").write("".join(f"{x}\t9\n" for x in "abcs"))
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write("s\t1\ta\t1\ns\t2\tc\t2\ns\t3\tb\t3\n")
            open(f"{d}/l", "w").write("#h\ns+\ta-\t3\tNA\t9000\ns-\tc+\t3\tNA\t9000\n")
            for x in ("st", "te"): open(f"{d}/{x}", "w").write("")
            r = run("make_shared_copies.py", f"{d}/f", f"{d}/agp", f"{d}/fai", f"{d}/p.gz", f"{d}/l", f"{d}/st", f"{d}/te", f"{d}/o"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("s.g01\t9\tg01\ns.g03\t9\tg03", open(f"{d}/o/groups.tsv").read())
            self.assertEqual(sorted(gzip.open(f"{d}/o/pairs.tsv.gz", "rt").read().splitlines()), ["s.g01\t1\ta\t1", "s.g03\t2\tc\t2"])   # b's group g02 has no copy
            self.assertEqual(open(f"{d}/o/end_links.tsv").read().splitlines()[1:], ["s.g01+\ta-\t3\tNA\t9000", "s.g03-\tc+\t3\tNA\t9000"])
    def test_hap_first_any_ploidy(self):
        # Two chromosomes of three haplotypes. a1 and b1 align over more bp than any true allele pair, but at 9% divergence:
        # identity weighting keeps them apart, and plain bp (--deWeight 0) does not.
        with tempfile.TemporaryDirectory() as d:
            N = [f"{c}{i}" for c in "ab" for i in (1, 2, 3)]
            open(f"{d}/fai", "w").write("".join(f"{n}\t{2000000 + 1000 * i}\t0\t0\t0\n" for i, n in enumerate(N)))
            open(f"{d}/links", "w").write("".join(f"{n}\t.\t1000\n" for n in N))
            al = [(x, y, 1500000, 0.01) for c in "ab" for x, y in ((f"{c}1", f"{c}2"), (f"{c}1", f"{c}3"), (f"{c}2", f"{c}3"))] + [("a1", "b1", 1900000, 0.09)]
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{n}\t{n}\t{de}\t3\n" for x, y, n, de in al))
            def chroms(*extra):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "3", "--hapFirst", *extra); self.assertEqual(r.returncode, 0, r.stderr)
                g = {l.split("\t")[0]: l.rstrip().split("\t")[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}; ch = dict(l.split() for l in open(f"{d}/o.chroms.tsv"))
                return sorted(sorted(n for n in N if ch[g[n]] == c) for c in set(ch.values())), r.stdout
            got, log = chroms(); self.assertEqual(got, [["a1", "a2", "a3"], ["b1", "b2", "b3"]], log); self.assertNotIn("WARNING", log)
            self.assertNotEqual(chroms("--deWeight", "0")[0], got)
    def test_hemizygous_seeds(self):
        # Two autosome pairs, X in two halves, and Y, at ploidy 2 (target 6 groups). X keeps nearly all its Hi-C (no homolog to tie
        # with at MAPQ 0), so its within-chain depth is 25 x the autosomes'. Scored on that depth, the X halves link more weakly than
        # two autosomes do, and the one merge joins two chromosomes (HG002, 0.3.11). Scored by length, the X halves merge.
        with tempfile.TemporaryDirectory() as d:
            N = ["a1", "a2", "b1", "b2", "x1", "x2", "y"]; dep = dict(a1=1000, a2=1000, b1=1000, b2=1000, x1=25000, x2=25000, y=2000)
            open(f"{d}/fai", "w").write("".join(f"{n}\t2000000\t0\t0\t0\n" for n in N))
            lk = [(n, ".", dep[n]) for n in N] + [("a1", "a2", 50), ("b1", "b2", 50), ("x1", "x2", 400)]
            lk += [(x, y, 2) for i, x in enumerate(N) for y in N[i + 1:] if (x[0] != y[0])]
            open(f"{d}/links", "w").write("".join(f"{x}\t{y}\t{n}\n" for x, y, n in lk))
            open(f"{d}/al", "w").write("a1\ta2\t1500000\t1500000\t0.01\t3\nb1\tb2\t1500000\t1500000\t0.01\t3\n")
            def grp(*extra):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", *extra); self.assertEqual(r.returncode, 0, r.stderr)
                return {l.split("\t")[0]: l.rstrip().split("\t")[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}, r.stdout
            g, log = grp(); self.assertEqual(g["x1"], g["x2"], log)
            self.assertEqual(len({g[n] for n in ("a1", "a2", "b1", "b2")}), 4, log)
            H = {l.split("\t")[0]: l.rstrip().split("\t")[6] for l in open(f"{d}/o.hemizygous.tsv") if l[0] != "#"}
            self.assertEqual(sorted(k for k, v in H.items() if v == "yes"), ["x1", "x2"])     # y is dense (2 x) but not past the cut
            # collapsed sequence (one copy for both haplotypes, 2x depth) passes the Hi-C and allele tests too, and is not called
            open(f"{d}/cls", "w").write("#chain\tlength\tmedian_depth\n" + "".join(f"{n}\t2000000\t{60 if n == 'x2' else 30}\n" for n in N))
            grp("--classDepth", f"{d}/cls", "--hap", "30")
            H = {l.split("\t")[0]: l.rstrip().split("\t")[6] for l in open(f"{d}/o.hemizygous.tsv") if l[0] != "#"}
            self.assertEqual((H["x1"], H["x2"]), ("yes", "collapsed"))
            # a satellite chain aligned to x1 is not an allele (as for conflicts): with --repeat x1 is still called, without it not
            open(f"{d}/fai", "a").write("s\t500000\t0\t0\t0\n"); open(f"{d}/rep", "w").write("#chain\tlength\trepeat\ns\t500000\t0.9\n")
            open(f"{d}/al", "a").write("x1\ts\t300000\t300000\t0.01\t3\n")
            hz = lambda: {l.split("\t")[0]: l.rstrip().split("\t")[6] for l in open(f"{d}/o.hemizygous.tsv") if l[0] != "#"}
            grp("--repeat", f"{d}/rep"); self.assertEqual(hz()["x1"], "yes")
            grp(); self.assertEqual(hz()["x1"], "no")
            # a dense chain with its alleles is not called
            open(f"{d}/al", "a").write("x2\ta1\t400000\t400000\t0.01\t3\n"); grp("--repeat", f"{d}/rep"); self.assertEqual(hz()["x2"], "no")
            # ploidy 1: no chain has alleles, so the rule is off
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "7", "--ploidy", "1"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(set(hz().values()), {"off"})
            g, log = grp("--hemiDensity", "0"); self.assertNotEqual(g["x1"], g["x2"], log)
            self.assertEqual(set(l.rstrip().split("\t")[6] for l in open(f"{d}/o.hemizygous.tsv") if l[0] != "#"), {"off"})
    def test_order_empty_chromosome(self):
        # a group edit can empty a chromosome set; its by_chrom files are then header-only, and grep -v '^#' exits 1 under set -e
        # (IrPhSD_4153, D05: c9 emptied, stage 09 stopped). Every per-chromosome header strip in stage 09 must tolerate that.
        import re
        L = [l for l in open(f"{R}/stages/09_order.sh") if re.search(r"grep -v '\^#' \$D/by_chrom/", l)]
        self.assertGreaterEqual(len(L), 3)
        for l in L: self.assertIn("|| true; done", l, l)
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/by_chrom"); open(f"{d}/ch", "w").write("g1\tc0\ng2\tc0\ng3\tc9\n")
            open(f"{d}/by_chrom/c0.order.tsv", "w").write("#group\trank\ng1\t1\ng2\t1\n"); open(f"{d}/by_chrom/c9.order.tsv", "w").write("#group\trank\n")
            cmd = next(l for l in L if "order.raw.tsv" in l).strip()
            r = subprocess.run(["bash", "-c", f"set -euo pipefail; D={d}; CH={d}/ch; {cmd}"], cwd=d, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(open(f"{d}/order.raw.tsv").read(), "#group\trank\ng1\t1\ng2\t1\n")
    def test_found_set(self):
        # Two chromosomes with seeds, and one collapsed: two shared chains and a short allele pair, joined in the graph, no seed.
        # Without a founded set the 6 groups split a seeded chromosome; with one, the pair holds the third set, its shared chains follow
        # it by component, and the move step leaves the pair alone (IrPhSD_4153, 0.3.29).
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            A = ["a1", "a2", "a3", "a4"]; B = ["b1", "b2", "b3", "b4"]; C = ["s1", "s2", "p1", "p2"]
            ln = dict({x: 3000000 for x in A + B}, s1=3000000, s2=3000000, p1=600000, p2=600000)
            open(f"{d}/fai", "w").write("".join(f"{n}\t{v}\t0\t0\t0\n" for n, v in ln.items()))
            hap = {"a1": "A0", "a3": "A0", "a2": "A1", "a4": "A1", "b1": "B0", "b3": "B0", "b2": "B1", "b4": "B1"}
            N = list(ln); lk = [(n, ".", 1000) for n in N]
            for i, x in enumerate(N):
                for y in N[i + 1:]:
                    if x in hap and y in hap: n = 200 if hap[x] == hap[y] else 50 if hap[x][0] == hap[y][0] else 2
                    elif x in C and y in C: n = 100
                    else: n = 2
                    lk.append((x, y, n))
            open(f"{d}/links", "w").write("".join(f"{x}\t{y}\t{n}\n" for x, y, n in lk))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{m}\t{m}\t0.01\t3\n" for x, y, m in (("a1", "a2", 2000000), ("a3", "a4", 2000000), ("b1", "b2", 2000000), ("b3", "b4", 2000000), ("p1", "p2", 500000))))
            open(f"{d}/sh", "w").write("s1\ns2\n")
            open(f"{d}/el", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\n" + "".join(f"{x}\t{y}\t0\tNA\t20000\n" for x, y in (("s1+", "p1-"), ("p1+", "s2-"), ("s2+", "p2-"))))
            def grp(*extra):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--seedLen", "1000000",
                        "--shared", f"{d}/sh", "--endLinks", f"{d}/el", *extra); self.assertEqual(r.returncode, 0, r.stderr)
                g = {l.split("\t")[0]: l.rstrip().split("\t")[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
                ch = dict(l.split() for l in open(f"{d}/o.chroms.tsv"))
                sh = {l.split("\t")[0]: l.split("\t")[2] for l in open(f"{d}/o.shared.tsv") if l[0] != "#"}
                return g, ch, sh, r.stdout
            g, ch, sh, log = grp()
            self.assertIn("# WARNING (component): unseeded component of 7.2 Mb", log); self.assertIn("found_sets is off", log)
            self.assertNotIn("founded set", log)
            open(f"{d}/w.log", "w").write(log); os.makedirs(f"{d}/w/10_groups"); shutil.copy(f"{d}/w.log", f"{d}/w/10_groups/hic_group.log")
            self.assertTrue(any("1 unseeded graph component" in x for x in report.grouping_log_alarms(f"{d}/w", 6)))
            g, ch, sh, log = grp("--foundSets")
            self.assertIn("founded set c", log); self.assertIn("flatness index", log)
            self.assertNotEqual(g["p1"], g["p2"]); self.assertEqual(ch[g["p1"]], ch[g["p2"]])        # the pair: two groups of one set
            self.assertEqual(len(set(ch.values())), 3, log)
            for x in A: self.assertEqual(ch[g[x]], ch[g["a1"]])                                   # chromosome A is whole again
            for x in B: self.assertEqual(ch[g[x]], ch[g["b1"]])
            self.assertEqual((sh["s1"], sh["s2"]), (ch[g["p1"]], ch[g["p1"]]), log)                 # shared chains follow the component

    def test_shared_graph_walk(self):
        # a flat Hi-C library gives a shared chain no chromosome by Hi-C (IrPhSD_4153: none of 68); the unitig graph, through a short
        # chain in no group, reaches one chromosome's chains, and the shared chain takes it. Graph paths to two chromosomes: no call.
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            N = [f"c{i}" for i in range(8)]
            open(f"{d}/fai", "w").write("".join(f"{n}\t3000000\t0\t0\t0\n" for n in N) + "s\t2000000\t0\t0\t0\nu\t300000\t0\t0\t0\nt\t2000000\t0\t0\t0\n")
            lk = [(n, ".", 1000) for n in N] + [("s", ".", 700), ("u", ".", 100), ("t", ".", 700)]
            lk += [(x, y, 200 if int(x[1]) // 4 == int(y[1]) // 4 else 2) for i, x in enumerate(N) for y in N[i + 1:]]
            lk += [("s", n, 5) for n in N] + [("t", n, 5) for n in N]          # flat: the same few links to both chromosomes
            open(f"{d}/links", "w").write("".join(f"{x}\t{y}\t{n}\n" for x, y, n in lk))
            open(f"{d}/al", "w").write("c0\tc1\t2000000\t2000000\t0.01\t3\nc2\tc3\t2000000\t2000000\t0.01\t3\nc4\tc5\t2000000\t2000000\t0.01\t3\nc6\tc7\t2000000\t2000000\t0.01\t3\n")
            open(f"{d}/sh", "w").write("s\nt\n")
            el = [("s+", "u-"), ("u+", "c1-"), ("t+", "c2-"), ("t-", "c5+")]   # s: 2 hops to c1 only; t: 1 hop to both chromosomes
            open(f"{d}/el", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\n" + "".join(f"{x}\t{y}\t0\tNA\t20000\n" for x, y in el))
            def grp(*extra):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "2", "--hapFirst", "--seedLen", "1000000",
                        "--shared", f"{d}/sh", "--endLinks", f"{d}/el", *extra); self.assertEqual(r.returncode, 0, r.stderr)
                g = {l.split("\t")[0]: l.rstrip().split("\t")[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
                ch = dict(l.split() for l in open(f"{d}/o.chroms.tsv"))
                return {l.split("\t")[0]: l.split("\t")[2] for l in open(f"{d}/o.shared.tsv") if l[0] != "#"}, ch[g["c1"]], r.stdout
            S, c1, log = grp("--graphHops", "0"); self.assertEqual((S["s"], S["t"]), ("unassigned", "unassigned"), log)
            S, c1, log = grp(); self.assertEqual(S["s"], c1, log); self.assertEqual(S["t"], "unassigned", log)
            self.assertIn("by graph only 1, 2.0 Mb", log)
            S, c1, log = grp("--graphHops", "1"); self.assertEqual(S["s"], "unassigned", log)    # u is in no group: 1 hop reaches nothing
            # the 07 report: alarm when over 5 Mb and over 20% of shared bp has no chromosome
            os.makedirs(f"{d}/w/10_groups")
            def tab(rows): open(f"{d}/w/10_groups/groups.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n" + "".join(f"{c}\t{n}\t{k}\t0\t.\t1.0\n" for c, n, k in rows))
            tab([("a", 6000000, "unassigned"), ("b", 9000000, "c0")]); o, al = report.shared_unassigned(f"{d}/w")
            self.assertEqual(len(al), 1); self.assertIn("1 of 2, 6.0 Mb of 15.0 Mb", al[0]); self.assertIn("a 6.0 Mb", al[0])
            tab([("a", 4000000, "unassigned"), ("b", 9000000, "c0")]); o, al = report.shared_unassigned(f"{d}/w"); self.assertEqual(al, []); self.assertIn("4.0 Mb", o[0])
    def test_inbred_warnings(self):
        # an inbred diploid entered as ploidy 2 (soy123): alarms at stage 04 (collapsed share), 06 (shared seeds) and 07 (grouping log)
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            for x in ("00_inputs", "04_copynumber", "10_groups", "state", "edits"): os.makedirs(f"{d}/{x}")
            open(f"{d}/00_inputs/unitigs.fasta.fai", "w").write("".join(f"u{i}\t2000000\t0\t0\t0\n" for i in range(10)))
            def depth(dep): open(f"{d}/04_copynumber/class_depth.tsv", "w").write("#h\n" + "".join(f"u{i}\t{k * 10000}\t{x}\t0\t0\t1\t{x}\t\n" for i, x in enumerate(dep) for k in range(200)))
            c = dict(chromosomes=2, ploidy=2)
            depth([66] * 9 + [33]); o, al = report.homozygosity_alarms(d, c, dict(hap_depth=33))
            self.assertEqual(len(al), 1); self.assertIn("90% of long-unitig sequence", al[0]); self.assertIn("enter ploidy 1", al[0])
            self.assertEqual(report.homozygosity_alarms(d, dict(c, ploidy=1), dict(hap_depth=66)), ([], []))          # ploidy 1: nothing to say
            al = report.homozygosity_alarms(d, c, dict(hap_depth=33, group_method="joint"))[1]; self.assertIn("can still find the chromosomes", al[0]); self.assertNotIn("cannot form", al[0])
            self.assertEqual(report.homozygosity_alarms(d, c, {}), ([], []))                                         # before D01
            al = report.homozygosity_alarms(d, c, dict(hap_depth=66))[1]; self.assertEqual(al, [])                  # the peak as 1x: fine
            depth([66] * 3 + [33] * 7); al = report.homozygosity_alarms(d, c, dict(hap_depth=33))[1]
            self.assertEqual(len(al), 1); self.assertIn("partly inbred", al[0])                                    # 30%: caution
            depth([66] + [33] * 9); o, al = report.homozygosity_alarms(d, c, dict(hap_depth=33)); self.assertEqual(al, []); self.assertIn("10%", o[0])
            # stage 06: 8 seeds, 7 shared: 1 haplotype-specific for 4 groups
            open(f"{d}/10_groups/chain_stats.tsv", "w").write("#chain\tlength\twithin_per_mb\n" + "".join(f"c{i}\t3000000\t5000\n" for i in range(8)) + "lo\t3000000\t10\n")
            open(f"{d}/10_groups/shared.candidates.txt", "w").write("".join(f"c{i}\n" for i in range(7)))
            al = report.shared_seed_alarms(d, c, 700)[1]; self.assertEqual(len(al), 1); self.assertIn("haplotype-specific 1, for 4 haplotype groups", al[0])
            al = report.shared_seed_alarms(d, c, 700, dict(group_method="joint"))[1]; self.assertIn("the chromosomes can still be found", al[0]); self.assertNotIn("cannot form", al[0])
            open(f"{d}/10_groups/shared.candidates.txt", "w").write("c0\n"); o, al = report.shared_seed_alarms(d, c, 700)
            self.assertEqual(al, []); self.assertIn("shared candidates 1 (12% of seed bp); haplotype-specific 7", o[0])   # lo is below min_within: not a seed
            # stage 07: hic_group.py warns, and the report raises it
            open(f"{d}/fai", "w").write("".join(f"c{i}\t3000000\t0\t0\t0\n" for i in range(8)))
            open(f"{d}/links", "w").write("".join(f"c{i}\t.\t1000\n" for i in range(8)) + "".join(f"c{i}\tc{j}\t{200 if i // 4 == j // 4 else 2}\n" for i in range(8) for j in range(i + 1, 8)))
            open(f"{d}/al", "w").write(""); open(f"{d}/sh", "w").write("".join(f"c{i}\n" for i in range(6)))   # 2 haplotype-specific seeds, both on the second chromosome
            for extra in (["--hapFirst"], []):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "2", "--shared", f"{d}/sh", *extra)
                self.assertEqual(r.returncode, 0, r.stderr); self.assertIn("# WARNING (seeds): ", r.stdout, extra)
                open(f"{d}/10_groups/hic_group.log", "w").write(r.stdout)
                self.assertTrue(any("too few haplotype-specific seeds" in x for x in report.grouping_log_alarms(d, 4)), extra)
    def test_grouping_log_alarms(self):
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/10_groups")
            bad = ("# merge scores (clusters before merge, score): 50:71.4 49:70.4 48:69.1 47:21.8 46:21.2 45:19.5\n"
                   "# pair c15: 83.8 + 130.1 Mb, allelic 82.5 Mb; next best for either 43.9 Mb\n# pair c16: 80.8 + 78.9 Mb, allelic 76.4 Mb; next best for either 1.1 Mb\n"
                   "# pair c21: 84.1 + 68.7 Mb, allelic 0.0 Mb; next best for either 0.1 Mb\n# WARNING: unpaired group of 62.4 Mb\n")
            open(f"{d}/10_groups/hic_group.log", "w").write(bad); al = report.grouping_log_alarms(d, 46)
            self.assertEqual(len(al), 4, al)
            self.assertTrue(any("fall at 47 groups" in x for x in al) and any("c15" in x for x in al) and any("c21" in x for x in al), al)
            # Busk: a soft drop above the target, and clean pairs, raise nothing (D05)
            open(f"{d}/10_groups/hic_group.log", "w").write("# merge scores (clusters before merge, score): 22:17.1 21:16.9 20:16.6 19:9.3 18:6.6 17:6.5\n"
                                                           "# pair c0: 36.8 + 35.0 Mb, allelic 30.3 Mb; next best for either 0.3 Mb\n")
            self.assertEqual(report.grouping_log_alarms(d, 18), [])
            # a steeper drop after the target must not hide the forced merge before it
            open(f"{d}/10_groups/hic_group.log", "w").write("# merge scores (clusters before merge, score): 48:69.1 47:21.8 46:21.2 45:19.5 44:18.0 43:5.0\n")
            al = report.grouping_log_alarms(d, 46); self.assertTrue(len(al) == 1 and "fall at 47 groups" in al[0] and "last merge was forced" in al[0], al)
            # a cliff right at the target is the healthy case
            open(f"{d}/10_groups/hic_group.log", "w").write("# merge scores (clusters before merge, score): 48:70.4 47:69.1 46:21.8 45:21.2\n")
            self.assertEqual(report.grouping_log_alarms(d, 46), [])
            # above ploidy 2: sets short of haplotypes
            open(f"{d}/10_groups/hic_group.log", "w").write("# set c0: 30.0 + 29.0 Mb, allelic 20.0 Mb in its weakest pair; next best for any member 0.5 Mb; WARNING: 2 of 3 haplotypes\n")
            al = report.grouping_log_alarms(d, 27); self.assertTrue(len(al) == 1 and "c0 (2 of 3)" in al[0], al)
    def test_run_orientation_alarms(self):
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            for x in ("12_shared", "10_groups", "edits"): os.makedirs(f"{d}/{x}")
            def w(p, L): open(f"{d}/{p}", "w").write("#header\n" + "".join("\t".join(map(str, r)) + "\n" for r in L))
            def order(p, G): w(p, [(g, i + 1, c[:-1], c[-1], 1000000) for g, cs in G for i, c in enumerate(cs)] + [("g1", ".", "z", ".", 5)])
            G = [("g1", ["a+", "b+", "c-", "d+", "e+"]), ("g2", ["f+", "h+"]), ("g3", ["p+", "q-"]), ("g4", ["s+", "t+", "u+"])]
            order("12_shared/order.raw.tsv", G)
            def run(g, k, a, b, bp, llr): return (g, k, a, b, 1, bp, llr, 0, "yes", "no")
            w("12_shared/order_runs.tsv", [
                run("g1", 1, "a+", "a+", 2000000, -5000.0),   # first run, telomere at its outer (left) end: skipped
                run("g1", 2, "b+", "c-", 3000000, -9000.0),   # inner, rejected: alarm
                run("g1", 3, "d+", "d+", 500000, -9000.0),    # under 1 Mb
                run("g1", 4, "e+", "e+", 2000000, 500.0),     # positive
                run("g2", 1, "f+", "f+", 2000000, 100.0), run("g2", 2, "h+", "h+", 2000000, -3000.0),   # flipped by an order edit: line
                run("g3", 1, "p+", "p+", 2000000, -3000.0),   # first run, telomere facing inward: alarm
                run("g3", 2, "q-", "q-", 2000000, -3000.0),   # last run, "-": its outer (right) end is the chain's start: skipped
                run("g4", 1, "s+", "s+", 2000000, 100.0), run("g4", 2, "t+", "t+", 2000000, -3000.0), run("g4", 3, "u+", "u+", 2000000, 100.0)])
            w("12_shared/telomeres.tsv", [("a", 0, 0, 0, "T-"), ("p", 0, 0, 0, "-T"), ("q", 0, 0, 0, "T-")])
            w("10_groups/groups.rescued.tsv", [("b", 1, "c0", "g1", "hic"), ("c", 1, "c0", "g9", "allele"), ("d", 1, "c0", "g1", "allele")])
            w("12_shared/chain_stats.tsv", [("b", 1, 12.0)])
            # b+|c+ holds the run together; a+ -> c+ is held by b+ inside the run; e- -> c- ends at the Hi-C gap c-|d-; z is unplaced
            w("12_shared/order_links.tsv", [("b+", "c+"), ("a+", "c+"), ("e-", "c-"), ("c-", "z+")])
            w("edits/order_edits.tsv", [(".", "order", "g2", "h-,f+", ".", "x"), (".", "order", "g4", "u+,t+,s+", ".", "y")])
            order("12_shared/order.tsv", [("g1", G[0][1]), ("g2", ["h-", "f+"]), ("g3", G[2][1]), ("g4", ["u+", "t+", "s+"])])
            out, al = report.run_orientation_alarms(d)
            self.assertEqual(sorted(x.split(" (")[0] for x in al), ["Run orientation: g1 run 2", "Run orientation: g3 run 1", "Run orientation: g4 run 2"], al)
            a1 = al[[i for i, x in enumerate(al) if "g1 run 2" in x][0]]
            self.assertIn("(b+..c-, 3.0 Mb)", a1); self.assertIn("by 9,000", a1); self.assertIn("rescued chains in it: b (hic).", a1.replace(";", "."))
            self.assertIn("a+ -> c+ not honoured, c+ faces b+ (b: rescue call hic, 12.0 unique pairs/Mb)", a1)
            self.assertIn("e- -> c- not honoured, c- at a Hi-C-only gap", a1)
            self.assertNotIn("d:", a1); self.assertNotIn("z+", a1); self.assertNotIn("c (allele)", a1)   # a call for another group is not this one
            self.assertEqual([x.split(" (")[0] for x in out], ["Run orientation, g2 run 2"], out); self.assertIn("flips it against", out[0])
            # g4's edit reverses the whole group, which leaves run 2 as it was against the rest: still an alarm (checked above)
            # without order.tsv an edited group's run is a line; with no telomeres the terminal runs fire; without the runs table, nothing
            # the alarm's -2000 is raised with Hi-C depth above 14Q044's H (4831), never lowered
            os.makedirs(f"{d}/state"); hd = lambda H: json.dump({"hic_density": H}, open(f"{d}/state/hic_density.json", "w"))
            hd(2812); self.assertEqual(len(report.run_orientation_alarms(d)[1]), 3)
            hd(4831 * 4); self.assertEqual([x.split(" (")[0] for x in report.run_orientation_alarms(d)[1]], ["Run orientation: g1 run 2"])   # -8000
            hd(4831 * 5); self.assertEqual(report.run_orientation_alarms(d)[1], [])                                                            # -10000
            os.remove(f"{d}/state/hic_density.json")
            os.remove(f"{d}/12_shared/order.tsv"); out, al = report.run_orientation_alarms(d)
            self.assertEqual(len(out), 2, out); self.assertTrue(all("check that it addresses" in x for x in out))
            os.remove(f"{d}/12_shared/telomeres.tsv"); self.assertEqual(len(report.run_orientation_alarms(d)[1]), 4)
            os.remove(f"{d}/12_shared/order_runs.tsv"); self.assertEqual(report.run_orientation_alarms(d), ([], []))
    def test_run_contrib_matches_runs_table(self):
        # scripts/review/run_contrib.py re-implements hic_order.py's run scoring: its total must equal order_runs.tsv, with subsampling
        # (over 3,000 pairs for one chain pair) and a projected pairs file
        with tempfile.TemporaryDirectory() as d:
            S = f"{d}/12_shared"; os.makedirs(f"{S}/by_chrom")
            L = {"a1": 1_000_000, "a2": 1_200_000, "a3": 900_000, "a4": 1_100_000}
            open(f"{S}/chains.fasta.fai", "w").writelines(f"{c}\t{n}\n" for c, n in L.items())
            open(f"{S}/by_chrom/c1.groups.tsv", "w").writelines(f"{c}\t{n}\tgA\n" for c, n in L.items())
            open(f"{S}/order.raw.tsv", "w").write("#group\trank\tchain\torientation\ngA\t1\ta1\t+\ngA\t2\ta2\t+\ngA\t3\ta3\t+\ngA\t4\ta4\t+\n")
            open(f"{S}/links", "w").write("a1+\ta2-\t1\na3+\ta4-\t1\n")
            open(f"{S}/chain_stats.tsv", "w").write("#chain\tlength\twithin_per_mb\n" + "".join(f"{c}\t{n}\t{50 if c == 'a3' else 1000}\n" for c, n in L.items()))
            g = np.random.default_rng(7)
            with gzip.open(f"{S}/pairs.tsv.gz", "wt") as fh:
                for c, n in L.items():
                    for _ in range(1500): u = int(g.integers(0, n)); fh.write(f"{c}\t{u}\t{c}\t{min(n - 1, u + int(g.exponential(50000)))}\n")
                for _ in range(3500): fh.write(f"a2\t{int(g.integers(900_000, 1_200_000))}\ta3\t{int(g.integers(0, 300_000))}\n")
                for _ in range(300): fh.write(f"a4\t{int(g.integers(0, 200_000))}\ta1\t{int(g.integers(800_000, 1_000_000))}\n")
            with gzip.open(f"{S}/pairs.rescue_order.tsv.gz", "wt") as fh:
                for _ in range(500): fh.write(f"a2\t{int(g.integers(1_000_000, 1_200_000))}\ta4\t{int(g.integers(0, 200_000))}\n")
            P = f"{S}/pairs.tsv.gz,{S}/pairs.rescue_order.tsv.gz"
            r = run("hic_order.py", f"{S}/by_chrom/c1.groups.tsv", P, f"{S}/chains.fasta.fai", "-", "--decayOut", f"{S}/by_chrom/decay.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            r = run("hic_order.py", f"{S}/by_chrom/c1.groups.tsv", P, f"{S}/chains.fasta.fai", f"{d}/o", "--decayIn", f"{S}/by_chrom/decay.tsv", "--orderIn", f"{S}/order.raw.tsv",
                    "--endLinks", f"{S}/links", "--linkBonus", "20000", "--runsOut", f"{S}/order_runs.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            want = {l.split("\t")[1]: float(l.split("\t")[6]) for l in open(f"{S}/order_runs.tsv") if l[0] != "#"}
            self.assertEqual(sorted(want), ["1", "2"])
            r = run("review/run_contrib.py", d, "300", "gA:1", "gA:2"); self.assertEqual(r.returncode, 0, r.stderr)
            got = {m.group(1): float(m.group(2)) for m in re.finditer(r"## gA run (\d+):.*; recomputed (-?[\d.]+)", r.stdout)}
            self.assertEqual(sorted(got), ["1", "2"], r.stdout)
            for k in want: self.assertAlmostEqual(got[k], want[k], delta=0.06, msg=r.stdout)
            self.assertTrue(any(abs(v) > 1 for v in want.values()), want)
            self.assertIn("projected/", r.stdout); self.assertIn("/low", r.stdout)
            self.assertNotEqual(run("review/run_contrib.py", d, "300", "gA:9").returncode, 0)
    def test_shared_dosage(self):
        # Two chromosomes of four haplotypes. s is at 2x with Hi-C to a1 and a3; t is at 2x with graph links to a2 and a4; u is at 4x.
        with tempfile.TemporaryDirectory() as d:
            N = [f"{c}{i}" for c in "ab" for i in (1, 2, 3, 4)]; L = {n: 2800000 - 100000 * i for i, n in enumerate(N)}; L.update(s=400000, t=300000, u=200000)
            g = {n: f"g{i + 1:02d}" for i, n in enumerate(N)}                          # groups are numbered by size
            open(f"{d}/fai", "w").write("".join(f"{n}\t{x}\t0\t0\t0\n" for n, x in L.items()))
            lk = [(n, ".", 1000) for n in L] + [(x, y, 50 if x[0] == y[0] else 1) for i, x in enumerate(N) for y in N[i + 1:]]
            lk += [("s", n, 200 if n in ("a1", "a3") else 10 if n[0] == "a" else 1) for n in N] + [(c, n, 50 if n[0] == "a" else 1) for c in "tu" for n in N]
            open(f"{d}/links", "w").write("".join(f"{x}\t{y}\t{n}\n" for x, y, n in lk))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t1500000\t1500000\t0.01\t3\n" for i, x in enumerate(N) for y in N[i + 1:] if x[0] == y[0]))
            open(f"{d}/sh", "w").write("s\nt\nu\n")
            open(f"{d}/cls", "w").write("#chain\tlength\tmedian_depth\n" + "".join(f"{n}\t{L[n]}\t{30}\n" for n in N) + "s\t400000\t61\nt\t300000\t59\nu\t200000\t118\n")
            open(f"{d}/el", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\nt+\ta2-\t5\t0\t6000\nt-\ta4+\t5\t0\t6000\n")
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/g", "--chroms", "2", "--ploidy", "4", "--shared", f"{d}/sh", "--classDepth", f"{d}/cls", "--hap", "30", "--endLinks", f"{d}/el")
            self.assertEqual(r.returncode, 0, r.stderr)
            D = {l.split("\t")[0]: l.rstrip().split("\t") for l in open(f"{d}/g.dosage.tsv") if l[0] != "#"}
            self.assertEqual({k: (v[4], v[5], v[8]) for k, v in D.items()}, {"s": ("2", "g01,g03", "hic"), "t": ("2", "g02,g04", "graph")})
            # without depth, as at ploidy 2, every shared chain is in every haplotype and no dosage file is written
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/n", "--chroms", "2", "--ploidy", "4", "--shared", f"{d}/sh"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertFalse(os.path.exists(f"{d}/n.dosage.tsv"))
            # a hand edit names the haplotypes; hic_group's call for t is carried over; a plain shared edit means every haplotype
            open(f"{d}/e", "w").write("s\tshared_in\twith:a1,g02\tgraph position\n")
            r = run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/f"); self.assertEqual(r.returncode, 0, r.stderr)
            F = {l.split("\t")[0]: l.rstrip().split("\t") for l in open(f"{d}/f.dosage.tsv") if l[0] != "#"}
            self.assertEqual((F["s"][5], F["s"][8], F["t"][5]), ("g01,g02", "edit", "g02,g04"))
            open(f"{d}/e2", "w").write("s\tshared_in\tg01,g01\trepeated group\n"); self.assertNotEqual(run("apply_group_edits.py", f"{d}/g", f"{d}/e2", f"{d}/x").returncode, 0)
            open(f"{d}/e2", "w").write("s\tshared_in\tg01,g99\tunknown group\n"); self.assertNotEqual(run("apply_group_edits.py", f"{d}/g", f"{d}/e2", f"{d}/x").returncode, 0)
            open(f"{d}/e3", "w").write("t\tshared\twith:a1\tall four\n"); r = run("apply_group_edits.py", f"{d}/g", f"{d}/e3", f"{d}/y"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertNotIn("\nt\t", open(f"{d}/y.dosage.tsv").read())
            # copies: only in the named haplotypes; a pair to a haplotype without a copy is dropped
            open(f"{d}/agp", "w").write("".join(f"{n}\t1\t{x}\t1\tW\tu_{n}\t1\t{x}\t+\n" for n, x in L.items()))
            with gzip.open(f"{d}/pairs.gz", "wt") as o: o.write("s\t5\ta1\t9\ns\t5\ta3\t9\ns\t5\ts\t90\nu\t5\ta4\t9\ns\t7\tt\t8\n")
            for x in ("st", "tel"): open(f"{d}/{x}", "w").write("".join(f"{n}\t0\n" for n in L))
            os.mkdir(f"{d}/out"); r = run("make_shared_copies.py", f"{d}/f", f"{d}/agp", f"{d}/fai", f"{d}/pairs.gz", f"{d}/el", f"{d}/st", f"{d}/tel", f"{d}/out"); self.assertEqual(r.returncode, 0, r.stderr)
            cp = sorted(l.split("\t")[0] for l in open(f"{d}/out/groups.tsv") if "." in l.split("\t")[0])
            self.assertEqual(cp, ["s.g01", "s.g02", "t.g02", "t.g04", "u.g01", "u.g02", "u.g03", "u.g04"])
            self.assertEqual(gzip.open(f"{d}/out/pairs.tsv.gz", "rt").read(), "s.g01\t5\ta1\t9\ns.g01\t5\ts.g01\t90\ns.g02\t5\ts.g02\t90\nu.g04\t5\ta4\t9\ns.g02\t7\tt.g02\t8\n")
            self.assertEqual(sorted(l.split("\t")[0] for l in open(f"{d}/out/chains.agp")).count("s.g03"), 0)
            self.assertIn("t.g02+\ta2-", open(f"{d}/out/end_links.tsv").read())
    def test_reset_drops_stale_scaffold_mappings(self):
        """Read mappings to the scaffolds (stages 12, 13) are kept by a reset of their own stage, and archived by a reset of 11_build or earlier, which rebuilds their target."""
        sys.path.insert(0, R); from agentssembler import cli
        import argparse
        files = ["14_readfill/ont_vs_target.h1.paf.gz", "14_readfill/target.h1.fasta", "14_readfill/target.masked.tsv", "17_raw_reads/raw_vs_target.h1.paf.gz", "17_raw_reads/raw.h1.paf.gz", "06_chains/ont_vs_chains.paf.gz"]
        for stage, remap, gone in (("12_fill", False, {"14_readfill/target.h1.fasta", "14_readfill/target.masked.tsv"}),
                                   ("09_order", False, set(files[:5])), ("12_fill", True, set(files[:5]))):
            with tempfile.TemporaryDirectory() as w:
                for d in ("state", "decisions", "reports"): os.makedirs(f"{w}/{d}")
                open(f"{w}/config.yaml", "w").write("sample: s\n")
                for f in files: os.makedirs(os.path.dirname(f"{w}/{f}"), exist_ok=True); open(f"{w}/{f}", "w").close()
                cli.cmd_reset(argparse.Namespace(work=w, stage=stage, remap=remap, keepDecision=False))
                self.assertEqual({f for f in files if not os.path.exists(f"{w}/{f}")}, gone, (stage, remap))
    def test_reset_covers_redirected_outputs(self):
        """A file a stage writes by redirect into a work folder must match some stage's outputs or keep, or a reset leaves it for the
        next run's report to read as new. 10_groups/group_copies.tsv was missed by `groups*`: on soybean soy123 (2026-12) the stage 07
        report quoted 14 copies from a ploidy-2 run after the rebuild at ploidy 1, which never writes the table."""
        sys.path.insert(0, R); from agentssembler.stages import STAGES
        import fnmatch
        pats = [p for st in STAGES for p in st.outputs + st.keep]
        for f in sorted(glob.glob(f"{R}/stages/[0-9]*.sh")):
            s = open(f).read(); D = re.search(r"^D=(\S+?);", s, re.M)
            for m in re.finditer(r"(?<![2&])>>?\s*\"?([\w$./-]+)", s):
                t = m.group(1).replace("$D", D.group(1)) if D else m.group(1)
                if not re.match(r"\d\d_\w+/[^$]+$", t) or t.endswith((".tmp", ".part")): continue
                self.assertTrue(any(fnmatch.fnmatch(t, p) or fnmatch.fnmatch(t, p + "/*") for p in pats), f"{os.path.basename(f)}: {t}")
    def test_group_copies_not_stale(self):
        """reset 07_group archives 10_groups/group_copies.tsv, and the reports quote the copies tables only at ploidy 2 or more,
        where stages 07 and 08 write them."""
        sys.path.insert(0, R); from agentssembler import cli, report as r
        import argparse
        tab = "#chain\tlength\trescue_call\tcopy_of\tcopy_length\tgroups\tcover\nchain0002\t120000\t.\tchain0001\t900000\tg01\t0.95\n"
        with tempfile.TemporaryDirectory() as w:
            for d in ("state", "decisions", "reports", "10_groups", "12_shared"): os.makedirs(f"{w}/{d}")
            open(f"{w}/config.yaml", "w").write("sample: s\n")
            for f in ("10_groups/group_copies.tsv", "12_shared/group_copies.tsv"): open(f"{w}/{f}", "w").write(tab)
            for p, n in ((2, 1), (1, 0)):
                self.assertEqual(sum("near-identical" in a for a in r.r_group(w, {"ploidy": p, "chromosomes": 1}, {})[1]), n, p)
                self.assertEqual(sum("near-identical" in a for a in r.r_bridges(w, {"ploidy": p}, {})[1]), n, p)
            cli.cmd_reset(argparse.Namespace(work=w, stage="07_group", remap=False, keepDecision=False))
            self.assertFalse(os.path.exists(f"{w}/10_groups/group_copies.tsv"))
    def test_reset_keeps_reports_and_state(self):
        """reset moves the reports and state files of the stages it undoes into archive/, and leaves those of earlier stages."""
        sys.path.insert(0, R); from agentssembler import cli
        import argparse
        files = {"reports/06_evidence.md": 1, "reports/07_group.md": 1, "state/06_evidence.done": 1, "state/07_group.done": 1, "state/hic_density.json": 1, "state/order_bonus.json": 1,
                 "reports/05_hic_chains.md": 0, "state/05_hic_chains.done": 0, "state/length_scale.json": 0}
        with tempfile.TemporaryDirectory() as w:
            for d in ("state", "decisions", "reports"): os.makedirs(f"{w}/{d}")
            open(f"{w}/config.yaml", "w").write("sample: s\n")
            for f in files: open(f"{w}/{f}", "w").write(f)
            cli.cmd_reset(argparse.Namespace(work=w, stage="06_evidence", remap=False, keepDecision=False))
            arch, = glob.glob(f"{w}/archive/*")
            for f, gone in files.items():
                self.assertEqual((os.path.exists(f"{w}/{f}"), os.path.exists(f"{arch}/{f}")), (not gone, bool(gone)), f)
                self.assertEqual(open(f"{arch if gone else w}/{f}").read(), f)
    def test_provenance_recorded(self):
        """The code version is found from git, else from a stamp file in a copy without .git (HPC upload), else 'unknown';
        reset and init append to state/versions.tsv, and status shows each finished stage's commit."""
        sys.path.insert(0, R); from agentssembler import cli
        import argparse, io, contextlib, json
        p = cli.provenance()
        if os.path.exists(f"{R}/.git"): self.assertEqual((p["source"], len(p["commit"])), ("git", 40))
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual((cli.provenance(d)["commit"], cli.provenance(d)["source"]), ("unknown", "none"))
            open(f"{d}/{cli.STAMP}", "w").write("abc123def456789 yes\n")
            q = cli.provenance(d); self.assertEqual((q["commit"], q["dirty"], q["source"]), ("abc123def456789", "yes", "stamp"))
            self.assertEqual(cli.prov_text(q), f"{cli.__version__}, commit abc123def456 (uncommitted changes)")
        with tempfile.TemporaryDirectory() as w:
            for x in ("state", "decisions", "reports"): os.makedirs(f"{w}/{x}")
            open(f"{w}/config.yaml", "w").write("sample: s\nploidy: 2\ninputs: {}\n")
            cli.cmd_reset(argparse.Namespace(work=w, stage="12_fill", remap=False, keepDecision=False))
            rows = [l.split("\t") for l in open(f"{w}/state/versions.tsv")]
            self.assertEqual((rows[0][0], len(rows), rows[1][1]), ("#time", 2, "reset 12_fill"))
            a = dict(version="0.3.1", commit="a" * 40, dirty="no", source="git"); b = dict(a, commit="b" * 40)
            for sid, pv in (("01_inputs", a), ("02_map_unitigs", b)): json.dump(dict(finished="t", agentssembler=pv, settings={}), open(f"{w}/state/{sid}.done", "w"))
            self.assertIsNone(cli.stage_provenance(w, "03_depth"))
            out = io.StringIO()
            with contextlib.redirect_stdout(out): cli.cmd_status(argparse.Namespace(work=w))
            self.assertIn("0.3.1, commit aaaaaaaaaaaa", out.getvalue()); self.assertIn("2 different versions", out.getvalue())
    def test_read_formats(self):
        """init accepts FASTA or FASTQ reads, gzipped or not, and raw BAM/CRAM/SAM; raw_bams is read as well as raw_reads."""
        sys.path.insert(0, R); from agentssembler import cli
        d = tempfile.mkdtemp()
        try:
            fa, fq = ">r1\nACGT\n", "@r1\nACGT\n+\nIIII\n"
            for n, t in (("a.fa", fa), ("a.fq", fq), ("a.txt", "not reads\n")): open(f"{d}/{n}", "w").write(t)
            for n, t in (("a.fa.gz", fa), ("a.fq.gz", fq)):
                with gzip.open(f"{d}/{n}", "wt") as o: o.write(t)
            want = {"a.fa": "fasta", "a.fa.gz": "fasta", "a.fq": "fastq", "a.fq.gz": "fastq", "a.txt": None, "x.bam": "bam", "x.cram": "bam"}
            for n, k in want.items(): self.assertEqual(cli.read_format(f"{d}/{n}"), k, n)
            self.assertEqual(cli.raw_reads({"inputs": {"raw_reads": ["a"], "raw_bams": ["b"]}}), ["a", "b"])
            self.assertEqual(cli.raw_reads({"inputs": {}}), [])
            # 00_inputs links take the extension of what they hold; unknown or missing files, and builds linked under the old names, keep the old names
            w = f"{d}/work"; os.makedirs(f"{w}/00_inputs")
            C = lambda p: cli.input_link(w, p, "ont_corrected_reads", dict(fasta=".fasta", fastq=".fastq"), "ont_corrected_reads.fasta")
            Hc = lambda p: cli.input_link(w, p, "hic_R1", dict(fasta=".fa", fastq=".fq"), "hic_R1.fq.gz")
            want = {"a.fa": ".fasta", "a.fa.gz": ".fasta.gz", "a.fq": ".fastq", "a.fq.gz": ".fastq.gz", "a.txt": ".fasta", "gone.fq": ".fasta"}
            for n, x in want.items(): self.assertEqual(C(f"{d}/{n}"), "00_inputs/ont_corrected_reads" + x, n)
            for n, x in {"a.fq.gz": ".fq.gz", "a.fq": ".fq", "a.fa": ".fa"}.items(): self.assertEqual(Hc(f"{d}/{n}"), "00_inputs/hic_R1" + x, n)
            os.symlink(f"{d}/a.fq.gz", f"{w}/00_inputs/ont_corrected_reads.fasta"); self.assertEqual(C(f"{d}/a.fq.gz"), "00_inputs/ont_corrected_reads.fasta")
            os.symlink(f"{d}/a.fq.gz", f"{w}/00_inputs/ont_corrected_reads.fastq.gz"); self.assertEqual(C(f"{d}/a.fq.gz"), "00_inputs/ont_corrected_reads.fastq.gz")
        finally: shutil.rmtree(d)
    def test_length_scale(self):
        # Chromosome-scale windows follow mean chromosome length (chain bp over chromosomes x ploidy), anchored at 36 Mb = 1.
        sys.path.insert(0, R); from agentssembler import cli
        def env(chroms, ploidy, chains, extra=""):
            d = tempfile.mkdtemp(); os.makedirs(f"{d}/state"); os.makedirs(f"{d}/08_final_chains"); os.makedirs(f"{d}/decisions")
            with open(f"{d}/config.yaml", "w") as o: o.write(f"sample: x\nchromosomes: {chroms}\nploidy: {ploidy}\ninputs: {{unitigs_fasta: a, unitigs_gfa: b, corrected_reads: c, hic_r1: d, hic_r2: e}}\n{extra}")
            with open(f"{d}/08_final_chains/chains.fasta.fai", "w") as o: o.write("".join(f"c{i}\t{n}\t0\t0\t0\n" for i, n in enumerate(chains)))
            return d
        d = env(9, 2, [9000000] * 72); self.assertNotIn("AS_SEED_LEN", cli.stage_env(d))              # stage 04 not finished: nothing to measure yet
        open(f"{d}/state/04_chains.done", "w").close(); e = cli.stage_env(d)
        self.assertEqual([e[k] for k in ("AS_SCALE", "AS_SEED_LEN", "AS_BREAK_DIST", "AS_BREAK_FLANK", "AS_BREAK_MIN_SIDE", "AS_MAP_BIN", "AS_DOSAGE_BIN")], ["1.0", "1000000", "500000", "1000000", "100000", "250000", "500000"])
        with open(f"{d}/08_final_chains/chains.fasta.fai", "a") as o: o.write("more\t500000000\t0\t0\t0\n")
        self.assertEqual(cli.stage_env(d)["AS_SEED_LEN"], "1000000")                                        # kept for the whole build
        for chroms, ploidy, chains, extra, seed, why in ((16, 1, [500000] * 16, "", "20000", "floor"), (23, 2, [30000000] * 207, "", "3750000", "mean chromosome length"),
                                                        (21, 1, [2000000] * 7000, "", "2000000", "chain N50"), (16, 1, [750000] * 16, "settings: {length_scale: 1}\n", "1000000", None)):
            d = env(chroms, ploidy, chains, extra); open(f"{d}/state/04_chains.done", "w").close()
            self.assertEqual(cli.stage_env(d)["AS_SEED_LEN"], seed)
            if why: self.assertEqual(cli.length_scale(d)["limited_by"], why)
    def test_hic_density(self):
        # min_within is 0.13 x H, H the length-weighted median within-chain density of chains at least the seed length long.
        sys.path.insert(0, R); from agentssembler import cli
        def env(stats, extra="", done=("04_chains", "06_evidence")):
            d = tempfile.mkdtemp(); [os.makedirs(f"{d}/{x}") for x in ("state", "08_final_chains", "10_groups", "decisions")]
            with open(f"{d}/config.yaml", "w") as o: o.write(f"sample: x\nchromosomes: 1\nploidy: 2\ninputs: {{unitigs_fasta: a, unitigs_gfa: b, corrected_reads: c, hic_r1: d, hic_r2: e}}\n{extra}")
            with open(f"{d}/08_final_chains/chains.fasta.fai", "w") as o: o.write("".join(f"c{i}\t{n}\t0\t0\t0\n" for i, (n, _) in enumerate(stats)))
            with open(f"{d}/10_groups/chain_stats.tsv", "w") as o: o.write("#chain\tlength\twithin_per_mb\n" + "".join(f"c{i}\t{n}\t{x}\n" for i, (n, x) in enumerate(stats)))
            for s in done: open(f"{d}/state/{s}.done", "w").close()
            return d
        # 72 Mb of chains over 2 haplotypes: scale 1, seeds of 1 Mb. Short dense chains and a long sparse one must not move H off 5000.
        S = [(10000000, 5000)] * 3 + [(20000000, 6000)] + [(12000000, 4000)] + [(5000000, 100)] + [(500000, 90000)] * 6
        e = cli.stage_env(env(S)); self.assertEqual(e["AS_MIN_WITHIN"], "650")
        self.assertNotIn("AS_MIN_WITHIN", cli.stage_env(env(S, done=("04_chains",))))                    # stage 06 not finished: nothing to measure yet
        self.assertEqual(cli.stage_env(env(S, "settings: {min_within: 700}\n"))["AS_MIN_WITHIN"], "700")  # a number pins it
        d = env(S); cli.stage_env(d)
        with open(f"{d}/10_groups/chain_stats.tsv", "a") as o: o.write("big\t900000000\t99999\n")
        self.assertEqual(cli.stage_env(d)["AS_MIN_WITHIN"], "650")                                         # kept for the whole build
        self.assertEqual(cli.stage_env(env(S, done=("04_chains", "05_hic_chains", "06_evidence", "07_group")))["AS_MIN_WITHIN"], "700")   # a build that grouped with 700 keeps it
    def test_order_bonus(self):
        # stage 09's link and telomere bonuses: max(20000, 12 x H), kept for the build; a number pins either; tel_bonus follows link_bonus
        sys.path.insert(0, R); from agentssembler import cli, report
        def env(H, extra="", done=("04_chains", "06_evidence")):
            d = tempfile.mkdtemp(); [os.makedirs(f"{d}/{x}") for x in ("state", "08_final_chains", "10_groups", "decisions")]
            with open(f"{d}/config.yaml", "w") as o: o.write(f"sample: x\nchromosomes: 1\nploidy: 1\ninputs: {{unitigs_fasta: a, unitigs_gfa: b, corrected_reads: c, hic_r1: d, hic_r2: e}}\n{extra}")
            S = [(36000000, H)] * 2
            with open(f"{d}/08_final_chains/chains.fasta.fai", "w") as o: o.write("".join(f"c{i}\t{n}\t0\t0\t0\n" for i, (n, _) in enumerate(S)))
            with open(f"{d}/10_groups/chain_stats.tsv", "w") as o: o.write("#chain\tlength\twithin_per_mb\n" + "".join(f"c{i}\t{n}\t{x}\n" for i, (n, x) in enumerate(S)))
            for x in done: open(f"{d}/state/{x}.done", "w").close()
            return d
        b = lambda e: (e["AS_LINK_BONUS"], e["AS_TEL_BONUS"])
        self.assertEqual(b(cli.stage_env(env(5000))), ("60000", "60000"))
        self.assertEqual([cli.stage_env(env(H))["AS_BLIND_LLR"] for H in (925, 4831, 134726)], ["20.0", "20.0", "557.8"])   # --blindLLR: 20, raised with H
        self.assertEqual(b(cli.stage_env(env(925))), ("20000", "20000"))                       # never below the citrus value (HG002's H)
        d = env(134726); self.assertEqual(b(cli.stage_env(d)), ("1616712", "1616712"))          # soy123; written whole, not as 1.61671e+06
        self.assertIn("Order bonuses: link 1,616,712, telomere 1,616,712 (max(20000, 12 x H), H = 134,726", report.order_bonus_line(d, cli.settings(d)))
        with open(f"{d}/10_groups/chain_stats.tsv", "a") as o: o.write("big\t900000000\t9\n")
        self.assertEqual(b(cli.stage_env(d)), ("1616712", "1616712"))                           # kept for the whole build
        self.assertEqual(b(cli.stage_env(env(5000, done=("04_chains",)))), ("20000", "20000"))  # stage 06 not finished
        self.assertEqual(b(cli.stage_env(env(5000, done=("04_chains", "06_evidence", "07_group", "08_bridges", "09_order")))), ("20000", "20000"))  # ordered before this
        d = env(5000, "settings: {link_bonus: 480000}\n"); self.assertEqual(b(cli.stage_env(d)), ("480000", "480000"))
        self.assertIn("link_bonus set in config.yaml", report.order_bonus_line(d, cli.settings(d)))
        os.makedirs(f"{d}/12_shared", exist_ok=True); said = lambda: any("Order bonuses" in x for x in report.r_order(d, {}, cli.settings(d))[0]); self.assertTrue(said())
        with open(f"{d}/12_shared/order_flags.tsv", "w") as o: o.write("#group\tflag\twhat\n")
        self.assertFalse(said())    # an order made by order_count.py has no bonuses to report
        self.assertEqual(b(cli.stage_env(env(5000, "settings: {tel_bonus: 20000}\n"))), ("60000", "20000"))
        self.assertEqual(b(cli.stage_env(env(5000, "settings: {min_within: 700}\n"))), ("60000", "60000"))   # H measured even with min_within pinned
    def test_validate_one_haplotype(self):
        # stage 15's homolog-against-homolog block at ploidy 1: nothing to align, an empty merged.tsv, and no attempt to run the aligner
        sh = open(f"{R}/stages/15_validate.sh").read()
        blk = sh[sh.index("# homologs against each other"):sh.index("if [ -s $V/sv/inv/merged.tsv ]")]
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/V/sv/inv"); open(f"{d}/a.fasta.fai", "w").write("chr1_h1\t100\t0\t0\t0\nchr2_h1\t100\t0\t0\t0\n")
            env = dict(os.environ, V=f"{d}/V", FA=f"{d}/a.fasta", S=f"{R}/scripts", AS_MINIMAP2="false", AS_SAMTOOLS="false", AS_THREADS="1")
            r = subprocess.run(["bash", "-c", "set -euo pipefail\n" + blk], env=env, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(open(f"{d}/V/sv/inv/merged.tsv").read(), "")
            open(f"{d}/a.fasta.fai", "a").write("chr1_h2\t100\t0\t0\t0\n")   # two haplotypes: the block runs (and stops here at the stand-in samtools)
            self.assertNotEqual(subprocess.run(["bash", "-c", "set -euo pipefail\n" + blk], env=env, capture_output=True, text=True).returncode, 0)
    def test_join_reversal(self):
        with tempfile.TemporaryDirectory() as d:
            # pre: a(1-100) gap b(1-100,-) gap c(1-100). cand closes both gaps with trims. reverse the first only: a and b's facing ends return; b's other trim stays
            pre = [("s",1,100,1,"W","a",1,100,"+"),("s",101,110,2,"U",10,"scaffold","yes","p"),("s",111,210,3,"W","b",1,100,"-"),("s",211,220,4,"U",10,"scaffold","yes","p"),("s",221,320,5,"W","c",1,100,"+")]
            cand = [("s",1,95,1,"W","a",1,95,"+"),("s",96,175,2,"W","b",11,90,"-"),("s",176,275,3,"W","c",1,100,"+")]
            w = lambda p, R: open(p, "w").write("".join("\t".join(map(str, r)) + "\n" for r in R))
            w(f"{d}/pre.agp", pre); w(f"{d}/cand.agp", cand); open(f"{d}/dec.tsv", "w").write("s\ta\tb\treopen, array\n")
            r = run("apply_join_decisions.py", f"{d}/cand.agp", f"{d}/pre.agp", f"{d}/dec.tsv", f"{d}/o.agp"); self.assertEqual(r.returncode, 0, r.stderr)
            o = [l.split("\t") for l in open(f"{d}/o.agp").read().splitlines() if l[0] != "#"]
            self.assertEqual([x[5] for x in o], ["a", "10", "b", "c"])
            self.assertEqual(o[0][6:8], ["1", "100"]); self.assertEqual(o[2][6:8], ["11", "100"]); self.assertEqual(o[3][6:8], ["1", "100"])
            self.assertEqual(o[-1][2], str(100 + 10 + 90 + 100))
            # the same scaffold written the other way round (edits/flip.txt) after pre.agp: the join is still found and the same unitig ends restored
            w(f"{d}/cand.agp", [("s",1,100,1,"W","c",1,100,"-"),("s",101,180,2,"W","b",11,90,"+"),("s",181,275,3,"W","a",1,95,"-")])
            r = run("apply_join_decisions.py", f"{d}/cand.agp", f"{d}/pre.agp", f"{d}/dec.tsv", f"{d}/o.agp"); self.assertEqual(r.returncode, 0, r.stderr)
            o = [l.split("\t") for l in open(f"{d}/o.agp").read().splitlines() if l[0] != "#"]
            self.assertEqual([x[5] for x in o], ["c", "b", "10", "a"])
            self.assertEqual(o[1][6:8], ["11", "100"]); self.assertEqual(o[3][6:8], ["1", "100"])
    def test_join_reversal_whole_components(self):
        # b and c went with the trim of a join (a and d now meet, with or without a fill between them), and an excision took b to c, gaps included:
        # every row between comes back, and the ends of a and d that face it. e's trim at the other end of d stays. A second a elsewhere does not mislead.
        w = lambda p, R: open(p, "w").write("".join("\t".join(map(str, r)) + "\n" for r in R)); W = lambda u, x, y, o="+": ("s", 0, 0, 0, "W", u, x, y, o); G = ("s", 0, 0, 0, "U", 10, "scaffold", "yes", "p")
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/dec.tsv", "w").write("s\ta\td\ta repeat, not one overlap\n")
            def go(pre, cand):
                w(f"{d}/pre.agp", pre); w(f"{d}/cand.agp", cand); r = run("apply_join_decisions.py", f"{d}/cand.agp", f"{d}/pre.agp", f"{d}/dec.tsv", f"{d}/o.agp")
                return r, [tuple(l.split("\t")[5:8]) for l in open(f"{d}/o.agp").read().splitlines() if l[0] != "#"] if r.returncode == 0 else None
            pre = [W("a", 1, 50), W("x", 1, 90), W("a", 1, 100), W("b", 1, 30), G, W("c", 1, 20, "-"), W("d", 1, 100, "-"), G, W("e", 1, 80)]
            back = [("a", "1", "50"), ("x", "1", "90"), ("a", "1", "100"), ("b", "1", "30"), ("10", "scaffold", "yes"), ("c", "1", "20"), ("d", "11", "100"), ("e", "1", "80")]
            for mid in ([], [W("rf_raw_s_1", 1, 7)]):
                r, o = go(pre, [W("a", 1, 50), W("x", 1, 90), W("a", 1, 95)] + mid + [W("d", 11, 88, "-"), W("e", 1, 80)]); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(o, back)
            pre = [W("a", 1, 100), G, W("b", 1, 30), W("c", 1, 20), G, W("d", 1, 100)]; r, o = go(pre, [W("a", 1, 100), G, W("d", 5, 100)]); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual([x[0] for x in o], ["a", "10", "b", "c", "10", "d"]); self.assertEqual(o[-1][1:], ("1", "100"))
            r, o = go(pre, pre); self.assertEqual(r.returncode, 0, r.stderr); self.assertIn("open already", r.stderr); self.assertEqual([x[0] for x in o], ["a", "10", "b", "c", "10", "d"])      # nothing was removed there: the join is not made any more
            r, _ = go(pre, [W("a", 1, 100), G, W("b", 1, 30), W("c", 1, 20), W("d", 1, 100)]); self.assertNotEqual(r.returncode, 0); self.assertIn("meet at 0 places", r.stderr)      # one of its gaps is closed: not the same thing
            r, _ = go([W("a", 1, 100), W("d", 1, 100)], [W("a", 1, 100), W("d", 1, 100)]); self.assertIn("no gap between", r.stderr)
    @unittest.skipUnless((os.environ.get("MINIMAP2") or shutil.which("minimap2")) and (os.environ.get("SEQKIT") or shutil.which("seqkit")), "needs minimap2 and seqkit")
    def test_readfill_whole_components(self):
        # one 15 kb overlap written on both sides of a gap, longer than the unitig at either edge (u2 10 kb, u3 8 kb). With one copy's reads on the
        # two sides the overlap is taken out with the whole unitig; with two copies' reads, or no depth, the gap stays. The report names the unitigs now at the join.
        mm, sk = os.environ.get("MINIMAP2") or shutil.which("minimap2"), os.environ.get("SEQKIT") or shutil.which("seqkit")
        import random; rnd = random.Random(4); T = "".join(rnd.choice("ACGT") for _ in range(160000))   # the truth: left flank 0-80000, right flank 65000-160000
        with tempfile.TemporaryDirectory() as d:
            S = T[:80000] + "N" * 100 + T[65000:]; open(f"{d}/s.fa", "w").write(f">s\n{S}\n"); open(f"{d}/s.fa.fai", "w").write(f"s\t{len(S)}\t3\t{len(S)}\t{len(S) + 1}\n")
            rows = [("u1", 70000), ("u2", 10000), (None, 100), ("u3", 8000), ("u4", 87000)]; p = 0; A = []; C = []
            for i, (u, n) in enumerate(rows, 1): A.append(f"s\t{p + 1}\t{p + n}\t{i}\t" + (f"W\t{u}\t1\t{n}\t+" if u else "U\t100\tscaffold\tyes\tproximity_ligation")); p += n; C += [f"c{u}\t1\t{n}\t1\tW\t{u}\t1\t{n}\t+"] if u else []
            open(f"{d}/s.agp", "w").write("\n".join(A) + "\n"); open(f"{d}/c.agp", "w").write("\n".join(C) + "\n")
            open(f"{d}/r.fa", "w").write("".join(f">r{i}\n{T[x:x + 45000]}\n" for i, x in enumerate(range(42000, 62000, 2500))))
            open(f"{d}/r.paf", "w").write(subprocess.run([mm, "-x", "lr:hq", "--secondary=no", f"{d}/s.fa", f"{d}/r.fa"], capture_output=True, text=True).stdout); subprocess.run(["gzip", "-f", f"{d}/r.paf"])
            def go(dep):
                x = ()
                if dep: open(f"{d}/w.tsv", "w").write("".join(f"c{u}\t{k}\t{k + 1000}\t{dep}\t0\t0\n" for u, n in rows if u for k in range(0, n, 1000))); x = ("--depth", f"{d}/w.tsv", "--chains", f"{d}/c.agp", "--hap", "30")
                r = run("readfill.py", "--agp", f"{d}/s.agp", "--fasta", f"{d}/s.fa", "--paf", f"{d}/r.paf.gz", "--reads", f"{d}/r.fa", "--out", f"{d}/o", "--seqkit", sk, "--minimap2", mm, "--threads", "2", *x); self.assertEqual(r.returncode, 0, r.stderr)
                return [l.split("\t") for l in open(f"{d}/o.report.tsv") if l[0] != "#"][0], [l.rstrip("\n").split("\t") for l in open(f"{d}/o.agp") if l[0] != "#"]
            r, o = go(15); self.assertEqual((r[4], r[5]), ("reads_overlap", "yes"), r); self.assertEqual(int(r[13]) + int(r[14]), 15000); self.assertIn("whole component", r[16]); self.assertIn("reads of 1.0 copies", r[16])
            self.assertEqual(sum(int(x[7]) - int(x[6]) + 1 for x in o), 160000); self.assertNotIn("U", [x[4] for x in o]); self.assertEqual([r[1][:-1], r[2][:-1]] in [[a[5], b[5]] for a, b in zip(o, o[1:])], True)
            for dep, why in ((30, "those of 2.0 copies"), (None, "trim would remove a whole component")): r, o = go(dep); self.assertEqual((r[4], r[5]), ("trim_too_long", "no")); self.assertIn(why, r[16]); self.assertEqual(len(o), 5)
    def test_homolog_and_tail_alarms(self):
        sys.path.insert(0, R)
        from agentssembler import report as r
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/f.fai", "w").write("c1_h1\t30000000\t0\t60\t61\nc1_h2\t25000000\t0\t60\t61\nc2_h1\t30000000\t0\t60\t61\nc2_h2\t29500000\t0\t60\t61\n")
            open(f"{d}/a.agp", "w").write("c1_h2\t1\t100\t1\tW\tu\t1\t100\t+\nc1_h2\t101\t200\t2\tN\t100\tscaffold\tyes\tna\n")
            A = r.homolog_lengths(f"{d}/f.fai", f"{d}/a.agp")
            self.assertEqual(len(A), 1); self.assertIn("c1_h2", A[0]); self.assertIn("1 gap:", A[0])
            open(f"{d}/t.tsv", "w").write("#h\nc1_h2\t9\tright\t14\tunplaced_a\t14\t1\t1\t2\t+\t60\nc1_h2\t9\tleft\t10\tunplaced_b\t2\t1\t1\t2\t+\t60\nc1_h2\t9\tleft\t4\tc1_h2\t4\t1\t1\t2\t+\t60\nc1_h2\t7\tleft\t4\tc1_h1\t4\t1\t1\t2\t+\t60\nc2_h1\t5\tleft\t3\t.\t0\t0\t.\t.\t.\t.\n"
                                       "c2_h2\t8\tright\t4\tunplaced_c\t4\t1\t1\t2\t+\t0\t4\n")
            T = r.tail_alarms(f"{d}/t.tsv")
            self.assertEqual(len(T), 3); self.assertIn("14 of 14", T[0]); self.assertIn("duplicates placed", T[1]); self.assertIn("c2_h2:8 right -> c", T[1]); self.assertIn("1 gap edges", T[2])
    def test_rescue_diploid_only(self):
        # the Hi-C allele rescue is refused above ploidy 2 (13Q010 trial), and the stage 05 report does not suggest it there
        sys.path.insert(0, R)
        from agentssembler import cli, report as r
        self.assertIsNone(cli.rescue_refused(2, True)); self.assertIsNone(cli.rescue_refused(3, False)); self.assertIsNone(cli.rescue_refused(4, "false"))
        self.assertIn("diploids only", cli.rescue_refused(3, True)); self.assertIn("diploids only", cli.rescue_refused(4, "true"))
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/09_hic_map")
            open(f"{d}/09_hic_map/rescue_signal.txt", "w").write("Hi-C-blind: 41 chains\nALARM: 8.4 Mb of allele-paired chains have almost no unique Hi-C.\n")
            o, a = r.r_hic(d, {"ploidy": 2}, {}); self.assertEqual(len(a), 1)
            o, a = r.r_hic(d, {"ploidy": 3}, {}); self.assertEqual(a, []); self.assertTrue(any("diploids only" in x for x in o))
    def test_cleanup_rules(self):
        # clean_work.py finds exactly the rebuildable files (archive-only ones only in archive/), never a regression seed or compared file
        sys.path.insert(0, f"{R}/scripts/cleanup"); import clean_work as cw, yaml
        L = "lin_odb12"; env = {"AS_SAMPLE": "S", "AS_LINEAGE": L, "AS_COMPLEASM": sys.executable, "AS_HIC_R1": __file__, "AS_HIC_R2": __file__}
        go = ["09_hic_map/HiC.bam", "09_hic_map/targets.fasta"] + [f"09_hic_map/targets.fasta.{x}" for x in ("amb", "ann", "bwt", "pac", "sa")] + \
             [f"{d}/{L}/{f}" for d in ("01_genes", "16_validate/compleasm/h1", "16_validate/compleasm/h1_unloc", "16_validate/compleasm/unplaced") for f in cw.LINEAGE_FILES] + \
             ["12_shared/pre/target.fasta", "17_raw_reads/fill/in.fasta", "17_raw_reads/fill/h1/in.fasta", "17_raw_reads/fill/candidate.fasta", "13_scaffold/bridges/reads.fasta"]
        archOnly = ["13_scaffold/target.fasta", "14_readfill/h1/in.fasta", "14_readfill/target.h1.fasta"]
        keep = ["09_hic_map/pairs.tsv.gz", "09_hic_map/pairs.rescued.tsv.gz", "09_hic_map/decoys.txt", "09_hic_map/chains.fasta", "09_hic_map/alleles08.pairs.tsv",
                "00_inputs/unitigs.fasta", "12_shared/pre/S.fasta", "12_shared/pre/S.unplaced.fasta", "13_scaffold/S.graph.fasta", "13_scaffold/S.graph.unplaced.fasta", "13_scaffold/S.graph.agp",
                "15_final/S.final.fasta", "15_final/S.final.unplaced.fasta", "15_final_raw/S.final.agp", "15_final_raw/S.final.fasta", "15_final_raw/S.final.unplaced.fasta", "16_validate/unloc/S.unloc.fasta", "17_raw_reads/fill/candidate.agp", "17_raw_reads/fill/fills.fasta",
                "14_readfill/fills.fasta", "17_raw_reads/fill/h1/names.txt", "14_readfill/h1/names.txt", "13_scaffold/bridges/ids.txt", "16_validate/compleasm/tmp/hap1.fasta",
                "16_validate/compleasm/odd/" + L + "/miniprot_output.gff", "16_validate/compleasm/odd/" + L + "/full_table_busco_format.tsv"] + \
               [f"{d}/{L}/full_table_busco_format.tsv" for d in ("01_genes", "16_validate/compleasm/h1", "16_validate/compleasm/h1_unloc", "16_validate/compleasm/unplaced")]
        for sp in glob.glob(f"{R}/tests/specs/*.yaml"):
            with open(sp) as fh: y = yaml.safe_load(fh)
            keep += list((y.get("seed") or {})) + [r[0] for r in y.get("compare", [])]
        keep = [k.replace("13Q010", "S").replace("WatsonsChoice", "S") for k in keep]
        with tempfile.TemporaryDirectory() as w:
            arch = f"{w}/archive/20260101_000000"
            for b in (w, arch):
                for f in set(go + archOnly + keep):
                    os.makedirs(os.path.dirname(f"{b}/{f}"), exist_ok=True)
                    with open(f"{b}/{f}", "w") as fh: fh.write(">x\nA\n")
            env["AS_READS"] = f"{w}/00_inputs/unitigs.fasta"
            found, kept = cw.candidates(w, env, cw.RULES, False)
            got = sorted(os.path.relpath(c.p(f), w) for c, r, f, n in found)
            want = sorted(go + [f"archive/20260101_000000/{f}" for f in go + archOnly])
            self.maxDiff = None; self.assertEqual(sorted(set(want) - set(got)), []); self.assertEqual(sorted(set(got) - set(want)), [])
            for k in keep: self.assertNotIn(k, got)
            os.remove(f"{w}/09_hic_map/decoys.txt")   # a missing source keeps what it would remake
            found, kept = cw.candidates(w, env, cw.RULES, True)
            self.assertNotIn("09_hic_map/HiC.bam", [f for c, r, f, n in found]); self.assertIn("09_hic_map/HiC.bam", [p for p, why in kept])
    def test_hic_report_hub_alarm(self):
        # stage 05 report with one breakable and one inside hub core, and no other stage 05 files
        sys.path.insert(0, R)
        from agentssembler import report as r
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/10_groups")
            open(f"{d}/10_groups/hub_cores.d04.tsv", "w").write("#chain\n"
                "cA\t500000\tspecific\t\t100000\t300000\t200\t150\t150\t0.2\t120000\t310000\tunitig/unitig\t0.90\tyes\n"
                "cB\t500000\tspecific\t\t100000\t300000\t200\t150\t150\t0.2\t.\t.\tinside/inside\t1.00\tno\n")
            o, a = r.r_hic(d, None, {})
            self.assertEqual(len(a), 1); self.assertIn("cA at 120000/310000", a[0]); self.assertTrue(any("not breakable here: 1" in x for x in o))
    def test_group_edit_allele_conflict(self):
        # 17Q015 chr7: moving c13 into the group of its allele c30 must be listed; moving it to c31's group must not
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\nc30\t5000000\tg01\nc31\t4000000\tg02\nc13\t9000000\tg03\nsat\t1000000\tg01\n")
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc1\ng02\tc1\ng03\tc2\n")
            open(f"{d}/al.tsv", "w").write("#a\tb\tbp_a\tbp_b\tde\tblocks\nc13\tc30\t700000\t660000\t0.0069\t3\nc13\tsat\t900000\t900000\t0.01\t9\n")
            open(f"{d}/rep.tsv", "w").write("#chain\tlength\tfrac\nsat\t1000000\t0.95\n")
            for to, n in (("with:c30", 1), ("with:c31", 0)):
                open(f"{d}/e.tsv", "w").write(f"c13\tgroup\t{to}\ttest\n")
                r = run("apply_group_edits.py", f"{d}/g", f"{d}/e.tsv", f"{d}/o", "--alleles", f"{d}/al.tsv", "--repeat", f"{d}/rep.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
                rows = [l for l in open(f"{d}/o.edit_conflicts.tsv") if l[0] != "#"]
                self.assertEqual(len(rows), n, rows)   # the satellite's alignment is ignored
                if n: self.assertTrue(rows[0].startswith("c13\tg01\tc30\t700000"))
    def test_cross_links_via_connector(self):
        # a: g01 [a1 a2], b: g02 [b1 b2]; a1+ reaches b2+ only through ungrouped k (a bubble arm): it must be listed, with ALT where Hi-C says so
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/o.tsv", "w").write("#h\ng01\t1\ta1\t+\ng01\t2\ta2\t+\ng02\t1\tb1\t+\ng02\t2\tb2\t-\n")
            open(f"{d}/j.tsv", "w").write("")
            open(f"{d}/el.tsv", "w").write("#h\na1+\tk+\t0\tNA\t5000\nb2+\tk-\t0\tNA\t6000\n")
            open(f"{d}/ch.tsv", "w").write("g01\tc1\ng02\tc1\n")
            open(f"{d}/l.tsv", "w").write("a1\ta2\t100\na1\tb2\t300\n")
            r = run("review/cross_links.py", f"{d}/o.tsv", f"{d}/j.tsv", f"{d}/el.tsv", f"{d}/ch.tsv", f"{d}/l.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("via k", r.stdout); self.assertIn("(ALT): 2", r.stdout)
    def test_auto_names_flip_by_bases(self):
        # one long chain running backwards against the reference, then four short chains stepping forwards: flip, by bases
        with tempfile.TemporaryDirectory() as d:
            ch = [("big", 10_000_000)] + [(f"s{i}", 100_000) for i in range(4)]
            open(f"{d}/g.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\tg01\n" for c, n in ch))
            open(f"{d}/c.tsv", "w").write("g01\tc1\n")
            open(f"{d}/o.tsv", "w").write("#h\n" + "".join(f"g01\t{i + 1}\t{c}\t+\t{n}\n" for i, (c, n) in enumerate(ch)))
            agp = []; paf = []
            for c, n in ch:
                for k in range(5):
                    u = f"{c}_u{k}"; s = k * n // 5; agp.append(f"{c}\t{s + 1}\t{s + n // 5}\t{k + 1}\tW\t{u}\t1\t{n // 5}\t+\n")
                    rp = 20_000_000 - s if c == "big" else 30_000_000 + int(c[1]) * 1_000_000 + s
                    paf.append(f"{u}\t{n // 5}\t0\t{n // 5}\t+\tref1\t40000000\t{rp}\t{rp + n // 5}\t{n // 5}\t{n // 5}\t60\ttp:A:P\n")
            open(f"{d}/a.agp", "w").write("".join(agp))
            with gzip.open(f"{d}/p.paf.gz", "wt") as f: f.write("".join(paf))
            r = run("auto_names.py", "--groups", f"{d}/g.tsv", "--chroms", f"{d}/c.tsv", "--out", f"{d}/n.tsv", "--order", f"{d}/o.tsv", "--agp", f"{d}/a.agp", "--paf", f"{d}/p.paf.gz")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/n.tsv").read().split("\n")[1].split("\t")[2], "flip")
    def test_unplaced_components(self):
        # u1 placed on s1; u2 - u3 unplaced, joined to each other and to u1 in the graph; u4 unplaced, alone
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/p.tsv", "w").write("#h\nc1\t1000000\t.\ts1\tplaced\nc2\t400000\t.\t.\tunplaced\nc3\t400000\t.\t.\tunplaced\nc4\t500000\t.\t.\tunplaced\n")
            open(f"{d}/c.agp", "w").write("".join(f"c{i}\t1\t10\t1\tW\tu{i}\t1\t10\t+\n" for i in range(1, 5)))
            open(f"{d}/g.gfa", "w").write("L\tu1\t+\tu2\t+\t0M\nL\tu2\t+\tu3\t+\t0M\n")
            open(f"{d}/l.tsv", "w").write("")
            o = run("review/unplaced_components.py", f"{d}/p.tsv", f"{d}/c.agp", f"{d}/g.gfa", f"{d}/l.tsv")
            self.assertEqual(o.returncode, 0, o.stderr)
            self.assertRegex(o.stdout, r"2 chains, 0\.80 Mb; graph contacts: \{'s1': 1\}")
            self.assertRegex(o.stdout, r"1 chains, 0\.50 Mb; graph contacts: none")
    @unittest.skipUnless(os.environ.get("MINIMAP2") or shutil.which("minimap2"), "needs minimap2")
    def test_gap_tails(self):
        # A read aligned to the right flank's start, whose unaligned part lies in an unplaced sequence: its tail must be traced there.
        import random; random.seed(2); seq = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        L, Rt, U = seq(20000), seq(20000), seq(20000); read = U[5000:12000] + Rt[:6000]
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/a.agp", "w").write("s\t1\t20000\t1\tW\tu1\t1\t20000\t+\ns\t20001\t20100\t2\tN\t100\tscaffold\tyes\tna\ns\t20101\t40100\t3\tW\tu2\t1\t20000\t+\n")
            open(f"{d}/all.fa", "w").write(f">s\n{L}{'N' * 100}{Rt}\n>un\n{U}\n")
            # the reads as FASTA and FASTQ, gzipped or not; a quality line starting with '>' once passed for a FASTA header
            reads = {"r.fa": f">r1\n{read}\n", "r.fq": f"@r1\n{read}\n+\n{'>' * len(read)}\n"}
            for n, t in reads.items():
                open(f"{d}/{n}", "w").write(t)
                with gzip.open(f"{d}/{n}.gz", "wt") as o: o.write(t)
            with gzip.open(f"{d}/m.paf.gz", "wt") as o: o.write("r1\t13000\t7000\t13000\t+\ts\t40100\t20100\t26100\t6000\t6000\t60\n")
            mm, sk = os.environ.get("MINIMAP2") or shutil.which("minimap2"), os.environ.get("SEQKIT") or shutil.which("seqkit")
            if not (mm and sk): self.skipTest("needs minimap2 and seqkit: on PATH, or MINIMAP2= and SEQKIT=")
            for n in ("r.fa", "r.fa.gz", "r.fq", "r.fq.gz"):
                x = run("review/gap_tails.py", f"{d}/a.agp", f"{d}/{n}", f"{d}/all.fa", f"{d}/o.tsv", "--paf", f"{d}/m.paf.gz", "--minimap2", mm, "--seqkit", sk, "--threads", "2")
                self.assertEqual(x.returncode, 0, x.stderr)
                F = [l.split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"]
                self.assertEqual(len(F), 1, n); self.assertEqual(F[0][:6], ["s", "20000", "right", "1", "un", "1"], n)
    def test_d01_genes_on_collapse_candidates(self):
        # D01 report: compleasm statuses beside each 2x candidate; Single genes mark collapsed genic sequence, none a possible repeat
        sys.path.insert(0, R); from agentssembler import report as r
        with tempfile.TemporaryDirectory() as w:
            for d in ("00_inputs", "04_copynumber", "01_genes/lin"): os.makedirs(f"{w}/{d}")
            U = {f"u{i}": (2000000, 30) for i in range(1, 6)}; U["gen2x"] = (500000, 60); U["rep2x"] = (400000, 60)
            with open(f"{w}/00_inputs/unitigs.fasta.fai", "w") as o:
                for u, (n, _) in U.items(): o.write(f"{u}\t{n}\t0\t60\t61\n")
            with open(f"{w}/04_copynumber/class_depth.tsv", "w") as o:
                for u, (n, dp) in U.items():
                    for k in range(n // 10000): o.write(f"{u}\t{k * 10000}\t{dp}\t0\t0\t0\t{dp}\n")
            with open(f"{w}/01_genes/lin/full_table.tsv", "w") as o:
                o.write("Gene\tStatus\tSequence\n")
                for g, st, u in (("a", "Single", "gen2x"), ("b", "Single", "gen2x"), ("c", "Duplicated", "gen2x"), ("d", "Duplicated", "u1"), ("d", "Duplicated", "u2")):
                    o.write(f"{g}\t{st}\t{u}\n")
            out = "\n".join(r.r_depth(w, {"ploidy": 2}, None)[0])
            self.assertIn("gen2x 0.5 Mb at 60x, degree 0,0, genes Single 2, Duplicated 1", out)
            self.assertIn("rep2x 0.4 Mb at 60x, degree 0,0, genes Single 0, Duplicated 0", out)
            self.assertIn("Single 2, Duplicated 1; unitigs with a Single gene 1, 0.5 Mb", out)
            shutil.rmtree(f"{w}/01_genes")   # without compleasm the list is as before
            out = "\n".join(r.r_depth(w, {"ploidy": 2}, None)[0])
            self.assertIn("gen2x 0.5 Mb at 60x, degree 0,0\n", out + "\n"); self.assertNotIn("genes Single", out)
    def test_group_profile_shared_and_alone(self):
        # shared is never a target; a group that is one chain is "alone"; a flag needs a group above the others' background
        G = [("a1", 20000000, "g1"), ("a2", 5000000, "g1"), ("x", 2000000, "g1"), ("b1", 20000000, "g2"), ("c1", 20000000, "g3"),
             ("c1copy", 20000000, "g3"), ("s1", 500000, "shared")]
        P = [("a1", "a2", 500), ("a1", "b1", 100), ("a1", "c1", 100), ("a1", "s1", 100), ("x", "c1", 400), ("x", "a1", 20), ("x", "b1", 20),
             ("b1", "a1", 0), ("b1", "c1", 100), ("b1", "s1", 50)]
        with tempfile.TemporaryDirectory() as d:
            with open(f"{d}/g.tsv", "w") as o:
                for c, n, g in G: o.write(f"{c}\t{n}\t{g}\n")
            with open(f"{d}/c.tsv", "w") as o: o.write("g1\tc1\ng2\tc2\ng3\tc3\n")
            with gzip.open(f"{d}/p.tsv.gz", "wt") as o:
                for x, y, n in P:
                    for _ in range(n): o.write(f"{x}\t1\t{y}\t1\n")
            x = run("review/group_profile.py", f"{d}/g.tsv", f"{d}/p.tsv.gz", f"{d}/c.tsv", f"{d}/out.tsv")
            self.assertEqual(x.returncode, 0, x.stderr)
            rel = {r[0]: r for r in (l.rstrip("\n").split("\t") for l in open(f"{d}/out.tsv") if l[0] != "#")}
            self.assertEqual(rel["a1"][10], "own"); self.assertEqual(rel["a1"][12], "100")       # 200 pairs/Mb to shared, not compared
            self.assertEqual(rel["x"][10], "OTHER_CHROM"); self.assertEqual(rel["x"][5], "g3")
            self.assertEqual(rel["x"][6], "20.0")      # c1copy has no pairs, so g3 is 20 Mb, not 40
            self.assertEqual(rel["b1"][10], "alone"); self.assertEqual(rel["b1"][4], "-")
            self.assertNotIn("s1", rel)
    def test_sv_candidates_ref_repeat(self):
        # rows from several chromosomes on one short reference window are marked and listed last; a rearrangement shared by the
        # haplotypes of one chromosome is not a hotspot
        agp = [("chrA_h1", "uA1", 3000000), ("chrB_h1", "uB1", 3000000), ("chrC_h1", "uC1", 3000000), ("chrD_h1", "uD1", 3000000), ("chrD_h2", "uD2", 3000000)]
        paf = [("uA1", 0, 1000000, "chrA"), ("uA1", 1000000, 3000000, "chrS"), ("uB1", 0, 1000000, "chrB"), ("uB1", 1000000, 3000000, "chrS"),
               ("uC1", 0, 1000000, "chrC"), ("uC1", 1000000, 3000000, "chrS"), ("uD1", 0, 1000000, "chrD"), ("uD1", 1000000, 3000000, "chrE"),
               ("uD2", 0, 1000000, "chrD"), ("uD2", 1000000, 3000000, "chrE")]
        with tempfile.TemporaryDirectory() as d:
            with open(f"{d}/a.agp", "w") as o:
                for sc, u, n in agp: o.write(f"{sc}\t1\t{n}\t1\tW\t{u}\t1\t{n}\t+\n")
            with gzip.open(f"{d}/p.paf.gz", "wt") as o:
                for u, q0, q1, t in paf:
                    t0, t1 = (100000, 300000) if t == "chrS" else (q0, q1)    # 2 Mb of query on a 200 kb reference window
                    o.write(f"{u}\t3000000\t{q0}\t{q1}\t+\t{t}\t5000000\t{t0}\t{t1}\t{q1 - q0}\t{q1 - q0}\t60\ttp:A:P\n")
            x = run("sv_candidates.py", f"{d}/a.agp", f"{d}/p.paf.gz", f"{d}/sv.tsv")
            self.assertEqual(x.returncode, 0, x.stderr)
            R = [l.rstrip("\n").split("\t") for l in open(f"{d}/sv.tsv") if l[0] != "#"]
            self.assertEqual([r[0] for r in R[:2]], ["chrD_h1", "chrD_h2"])
            self.assertTrue(all(r[11] == "." and r[10] == "1" for r in R[:2]))
            self.assertEqual({r[11] for r in R[2:]}, {"ref_repeat,ref_hotspot"}); self.assertEqual({r[10] for r in R[2:]}, {"3"})
    def test_complement_genes(self):
        # c1_h1 lacks gene b, carried by c2_h2: numbering decides whether a set is complete. Genes a and d have all copies; gene e has one copy short.
        rows = {"h1": [("a", "c1_h1"), ("d", "c2_h1"), ("e", "c1_h1")], "h2": [("a", "c1_h2"), ("b", "c1_h2"), ("b", "c2_h2"), ("d", "c2_h2")]}
        with tempfile.TemporaryDirectory() as d:
            for h, v in rows.items():
                with open(f"{d}/{h}.tsv", "w") as o:
                    for g, s in v: o.write(f"{g}\tComplete\t{s}\t1\t2\t+\t1\t1\n")
            x = run("validate/complement_genes.py", "2", f"{d}/h1.tsv", f"{d}/h2.tsv")
            self.assertEqual(x.returncode, 0, x.stderr)
            self.assertIn("not complete in all sets 2.", x.stdout.splitlines()[0])
            self.assertIn("not complete in all sets 1.", x.stdout.splitlines()[1])
            self.assertIn("Gene copies short of 2 per gene, on any scaffold: 1 of 8", x.stdout)
    def test_chain_forks_lost_route(self):
        # Chain X = a, h; h is a 2x hub whose left side also links to dropped d, which reaches the end of chain Y. Both chains are in no group:
        # that must not read as the same group. With placement (X placed, Y unplaced at 1x) the row is LOST, with the break just before h.
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, s: open(f"{d}/{n}", "w").write(textwrap.dedent(s).lstrip())
            p("c.agp", "X\t1\t1000\t1\tW\ta\t1\t1000\t+\nX\t1001\t2000\t2\tW\th\t1\t1000\t+\nY\t1\t100000\t1\tW\tt\t1\t100000\t+\n")
            p("g.gfa", "L\ta\t+\th\t+\t0M\nL\td\t+\th\t+\t0M\nL\tt\t+\td\t+\t0M\n")
            p("cn.tsv", "#u\tlen\tprim\tuq\tsec\tclass\nh\t1000\t30\t0\t0\t60\na\t1000\t30\t0\t0\t30\nd\t1000\t30\t0\t0\t30\nt\t100000\t30\t0\t0\t30\n")
            p("gr.tsv", "#chain\tlength\tgroup\nX\t2000\tunassigned\nY\t100000\tunassigned\n")
            p("ch.tsv", "g01\tc1\n")
            p("pl.tsv", "#chain\tlength\tgroup\tname\tstatus\nX\t2000\tunassigned\t.\tplaced:bridge\nY\t100000\tunassigned\t.\tunplaced:no_group\n")
            p("cls.tsv", "#chain\tlength\tmedian_depth\nX\t2000\t45\nY\t100000\t30\n")
            base = [f"{d}/c.agp", f"{d}/g.gfa", f"{d}/cn.tsv", f"{d}/gr.tsv", f"{d}/ch.tsv", "--hap", "30"]
            r = run("review/chain_forks.py", *base); self.assertEqual(r.returncode, 0, r.stderr)
            row = r.stdout.splitlines()[1].split("\t")
            self.assertEqual((row[0], row[1], row[9], row[11], row[12]), (".", "X", "Y", "ungrouped", "1000"))
            r = run("review/chain_forks.py", *base, "--placement", f"{d}/pl.tsv", "--chainClass", f"{d}/cls.tsv", "--oneLo", "19", "--oneHi", "46")
            self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(r.stdout.splitlines()[1].split("\t")[0], "LOST")
            p("tails.tsv", "#end\tgroup\tpath\tlabel\tpairs\tbp\nZ+\tg01\tY-\tonly\t1\t100000\n")
            r = run("review/chain_forks.py", *base, "--placement", f"{d}/pl.tsv", "--chainClass", f"{d}/cls.tsv", "--oneLo", "19", "--oneHi", "46", "--tails", f"{d}/tails.tsv")
            self.assertEqual(r.stdout.splitlines()[1].split("\t")[0], ".", "a chain on a tail is in use, not lost")
            # with the chain's own depth over the hub: under 2x (1.54 x 30) is an allele bubble, BUBBLE; 2x keeps LOST
            for depth, flag in (("31", "BUBBLE"), ("60", "LOST")):
                p("w.tsv", f"#unitig\tstart\tend\ttotal\tunique\tsecondary\nX\t1000\t2000\t{depth}\t{depth}\t0\n")
                r = run("review/chain_forks.py", *base, "--placement", f"{d}/pl.tsv", "--chainClass", f"{d}/cls.tsv", "--oneLo", "19", "--oneHi", "46", "--windows", f"{d}/w.tsv")
                self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(r.stdout.splitlines()[1].split("\t")[0], flag, depth)
    def test_gene_evidence(self):
        # genes lifted from unitigs to chains: a short gene with a copy on an unassigned chain, made whole by a rescued chain; tail genes
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, x: open(f"{d}/{n}", "w").write(x)
            p("agp", "cA\t1\t1000\t1\tW\tu1\t1\t1000\t+\ncB\t1\t1000\t1\tW\tu2\t1\t1000\t-\ncC\t1\t500\t1\tW\tu3\t1\t500\t+\n")
            p("genes", "# Busco id\tStatus\tSequence\tGene Start\tGene End\n"
                       "G1\tDuplicated\tu1\t100\t200\nG1\tDuplicated\tu3\t100\t200\nG2\tDuplicated\tu1\t300\t400\nG2\tDuplicated\tu2\t300\t400\n"
                       "G3\tFragmented\tu3\t1\t50\nG4\tMissing\t\t\t\n")
            p("groups", "#chain\tlength\tgroup\ncA\t1000\tg01\ncB\t1000\tg02\ncC\t500\tunassigned\n")
            p("resc", "#chain\tlength\tchrom\tgroup\tcall\trescued_links\tratio_to_next\tround\ncC\t500\tc1\tg02\tallele\t12\t3.00\t1\n")
            r = run("review/genes_placed.py", "--genes", f"{d}/genes", "--agp", f"{d}/agp", "--groups", f"{d}/groups", "--ploidy", "2", "--out", f"{d}/out", "--rescued", f"{d}/resc")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("short of 2 copies in the groups: 1; of these, with a copy on an unassigned chain: 1", r.stdout)
            self.assertIn("short genes made whole: 1 of 1", r.stdout)
            p("pl", "#chain\tlength\tgroup\tname\tstatus\ncA\t1000\tg01\tchr1_h1\tplaced\ncB\t1000\tg02\tchr1_h2\tplaced\ncC\t500\t.\t.\tunplaced:no_group\n")
            p("tails", "#end\tgroup\tpath\tlabel\tpairs\tbp\ncA+\tg01\tcC+\tonly\t3\t500\n")
            r = run("review/tail_genes.py", "--genes", f"{d}/genes", "--agp", f"{d}/agp", "--placement", f"{d}/pl", "--tails", f"{d}/tails", "--ploidy", "2", "--out", f"{d}/tg")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/tg").read().splitlines()[1].split("\t")[4:], ["1", "1"], "tail cC carries G1, short of a placed copy")
            # unplaced chains off every tail: cC with no tail is listed, with the LOST fork that leads to it; on a tail it is not
            p("forks", "#flag\tchain\tgroup\tstart\tend\tunitig\tprimary\tclass\tvia\tto_chain\nLOST\tcA\tg01\t1\t10\tu1\t1\t2\tx\tcC\n")
            r = run("review/tail_genes.py", "--genes", f"{d}/genes", "--agp", f"{d}/agp", "--placement", f"{d}/pl", "--ploidy", "2", "--unplacedOut", f"{d}/ug", "--forks", f"{d}/forks")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/ug").read().splitlines()[1:], ["cC\t500\tunplaced:no_group\t1\t1\tcA"])
            r = run("review/tail_genes.py", "--genes", f"{d}/genes", "--agp", f"{d}/agp", "--placement", f"{d}/pl", "--ploidy", "2", "--unplacedOut", f"{d}/ug", "--tails", f"{d}/tails")
            self.assertEqual(open(f"{d}/ug").read().splitlines()[1:], [])
    def test_apply_order_edits_unplace(self):
        # an unplaced chain leaves the order and becomes unassigned in the groups; blank lines are skipped
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, x: open(f"{d}/{n}", "w").write(x)
            p("e", "#chain\taction\tgroup\tx\torientation\treason\n\ny\tunplace\t.\t.\t.\tsatellite, no unique pairs\n")
            p("o", "#group\trank\tchain\to\tlen\tlinks\tollr\tpllr\tend_link\ng1\t1\tx\t+\t10\t5\t1\t1\t.\ng1\t2\ty\t+\t10\t5\t1\t1\t.\ng1\t3\tz\t+\t10\t5\t1\t1\t.\n")
            p("g", "#chain\tlength\tgroup\nx\t10\tg1\ny\t10\tg1\nz\t10\tg1\n")
            r = run("apply_order_edits.py", f"{d}/e", f"{d}/o", f"{d}/g", f"{d}/oo", f"{d}/go"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual([l.split("\t")[2] for l in open(f"{d}/oo") if l[0] != "#"], ["x", "z"])
            self.assertIn("y\t10\tunassigned", open(f"{d}/go").read())
    def test_apply_order_edits_order(self):
        # an `order` row replaces a group's order (stage 3 proposal accepted at D09): ranks renumbered, LLRs reset for the moved chain only
        # (x and y stay in place and keep theirs, so the build still places what Hi-C placed), unplaced_in_group rows
        # kept last with rank '.', and the adjacencies it creates written for the build; a row that drops or repeats a chain is refused
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, x: open(f"{d}/{n}", "w").write(x)
            p("o", "#group\trank\tchain\to\tlen\tlinks\tollr\tpllr\tend_link\ng1\t1\tx\t+\t10\t5\t9\t9\t.\ng1\t2\ty\t+\t10\t5\t9\t9\tno\n"
                   "g1\t3\tz\t+\t10\t5\t9\t9\tno\ng1\t.\tu\t.\t10\t1\t.\t.\tunplaced_in_group\n")
            p("g", "#chain\tlength\tgroup\nx\t10\tg1\ny\t10\tg1\nz\t10\tg1\nu\t10\tg1\n")
            p("e", "#chain\taction\tgroup\twhere\torientation\treason\n.\torder\tg1\tx+,z-,y+\t.\tD09: stage 3 proposal\n")
            r = run("apply_order_edits.py", f"{d}/e", f"{d}/o", f"{d}/g", f"{d}/oo", f"{d}/go", f"{d}/j"); self.assertEqual(r.returncode, 0, r.stderr)
            R = [l.rstrip("\n").split("\t") for l in open(f"{d}/oo") if l[0] != "#"]
            self.assertEqual([(r[1], r[2], r[3]) for r in R], [("1", "x", "+"), ("2", "z", "-"), ("3", "y", "+"), (".", "u", ".")])
            self.assertEqual([r[6:9] for r in R[:3]], [["9", "9", "."], ["0", "0", "edit"], ["9", "9", "edit"]])
            J = [l.rstrip("\n").split("\t")[1:3] for l in open(f"{d}/j") if l[0] != "#"]
            self.assertEqual(J, [["x+", "z+"], ["z-", "y-"]])
            p("e", "#chain\taction\tgroup\twhere\torientation\treason\n.\torder\tg1\tx+,z-,z+\t.\tD09\n")
            r = run("apply_order_edits.py", f"{d}/e", f"{d}/o", f"{d}/g", f"{d}/oo", f"{d}/go"); self.assertNotEqual(r.returncode, 0)
    def test_choose_bridges_none(self):
        # no bridges: no read extraction or mapping (the tools do not exist here), a header-only choices table, no blank id line
        with tempfile.TemporaryDirectory() as d:
            for n in ("b", "e"): open(f"{d}/{n}", "w").write("#header\n")
            open(f"{d}/c.fa", "w").write(">c1\nACGT\n")
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write("")
            r = run("choose_bridges.py", f"{d}/b", f"{d}/e", f"{d}/c.fa", f"{d}/p.gz", f"{d}/missing.fa", f"{d}/o", "--minimap2", "/nonexistent", "--seqkit", "/nonexistent")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/o/choices.tsv").read().count("\n"), 1); self.assertEqual(open(f"{d}/o/ids.txt").read(), "")
    def test_phase_scan_calibrated(self):
        # 20 bins on each of two homologs: a background of own far pairs and a little homolog crosstalk; bin 5 of a_h1 sends many pairs to
        # a_h2 (a phase switch). Bin 15 has lost its own far pairs but has no more homolog pairs than the rest: not flagged (the share test).
        import random; random.seed(4); B = 100000; rows = []
        for h, o in (("a_h1", "a_h2"), ("a_h2", "a_h1")):
            for b in range(20):
                if not (h == "a_h1" and b == 15):
                    rows += [f"{h}\t{b * B + 10}\t{h}\t{((b + 10) % 20) * B + 10}\n"] * 100   # own pairs 1 Mb apart
                rows += [f"{h}\t{b * B + 20}\t{h}\t{b * B + 30}\n"] * 200
                rows += [f"{h}\t{b * B + 40}\t{o}\t{b * B + 40}\n"] * (300 if (h == "a_h1" and b == 5) else 5)
        with tempfile.TemporaryDirectory() as d:
            with gzip.open(f"{d}/p.gz", "wt") as fh: fh.writelines(rows)
            open(f"{d}/agp", "w").write("a_h1\t1\t2000000\t1\tW\tu1\t1\t2000000\t+\na_h2\t1\t2000000\t1\tW\tu2\t1\t2000000\t+\n")
            r = run("validate/phase_scan.py", f"{d}/p.gz", f"{d}/agp", "--far", "500000"); self.assertEqual(r.returncode, 0, r.stderr)
            runs = [l.split() for l in r.stdout.splitlines()[2:]]
            self.assertIn(["a_h1", "0.5", "0.6"], [x[:3] for x in runs]); self.assertNotIn("1.5", [x[1] for x in runs if x[0] == "a_h1"])
    def test_rescue_signal(self):
        # chain X: allele of Y, no unique pairs, many ambiguous ends: Hi-C-blind; Y has unique pairs
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, x: open(f"{d}/{n}", "w").write(x)
            p("fai", "X\t100000\nY\t300000\nZ\t2000000\n"); p("al", "#a\tb\nX\tY\t50000\t50000\n")
            with gzip.open(f"{d}/u.gz", "wt") as o: o.write("".join(f"Y\t{i}\tZ\t{i}\n" for i in range(50)))
            with gzip.open(f"{d}/r.gz", "wt") as o: o.write("".join(f"X\t{i}\tZ\t{i}\tau\n" for i in range(30)))
            r = run("rescue/rescue_signal.py", f"{d}/u.gz", f"{d}/r.gz", f"{d}/fai", f"{d}/al", f"{d}/out")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("Hi-C-blind", r.stdout); self.assertIn("ALARM", r.stdout)
            self.assertEqual([l.split("\t")[0] for l in open(f"{d}/out") if l.endswith("yes\n")], ["X"])
    def test_order_patience(self):
        # four chains in a line, Hi-C decaying with distance: restarts (--starts, off by default since 0.3.18) stop after --patience failures, the order is found,
        # and a second run gives the same file
        import random; random.seed(3)
        with tempfile.TemporaryDirectory() as d:
            L = 200000; names = ["cA", "cB", "cC", "cD"]
            open(f"{d}/fai", "w").write("".join(f"{c}\t{L}\n" for c in names))
            open(f"{d}/groups", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{L}\tg01\n" for c in names))
            with gzip.open(f"{d}/pairs.gz", "wt") as o:
                for _ in range(20000):
                    x = random.randrange(4 * L); dist = int(random.expovariate(1 / 60000)); y = x + dist
                    if y >= 4 * L: continue
                    o.write(f"{names[x // L]}\t{x % L}\t{names[y // L]}\t{y % L}\n")
            args = [f"{d}/groups", f"{d}/pairs.gz", f"{d}/fai"]
            r = run("hic_order.py", *args, f"{d}/o1", "--minPairs", "1", "--starts", "40"); self.assertEqual(r.returncode, 0, r.stderr)
            m = re.search(r"g01: restarts (\d+) of at most 40 \(patience 3\), improved (\d+)", r.stderr); self.assertTrue(m, r.stderr)
            if m.group(2) == "0": self.assertEqual(m.group(1), "3", "no restart improved, so three failures stop the search")
            got = [l.split("\t")[2] for l in open(f"{d}/o1") if l[0] != "#"]
            self.assertIn(got, (names, names[::-1]))
            run("hic_order.py", *args, f"{d}/o2", "--minPairs", "1", "--starts", "40")
            self.assertEqual(open(f"{d}/o1").read(), open(f"{d}/o2").read())
    def test_order_escapes(self):
        # a planted trap (0.3.18): four chains, no Hi-C between them, links only. a+b+c+d+ honours one link (b+c+); a+b-c-d+
        # honours three, but every single block move ties at one, so the climb stops. The double in-place reversal finds it,
        # the same in C and in Python; with --noEscapes the seeded order stays.
        import random; random.seed(4)
        with tempfile.TemporaryDirectory() as d:
            L = 100000; names = ["a", "b", "c", "d"]; fl = {"+": "-", "-": "+"}
            open(f"{d}/fai", "w").write("".join(f"{c}\t{L}\n" for c in names))
            open(f"{d}/groups", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{L}\tg01\n" for c in names))
            with gzip.open(f"{d}/pairs.gz", "wt") as o:
                for c in names:
                    for _ in range(300): x = random.randrange(L - 50000); o.write(f"{c}\t{x}\t{c}\t{x + random.randrange(1, 50000)}\n")
            # adjacency i(oi) then j(oj) is the end pair i+oi, j+flip(oj)
            open(f"{d}/links", "w").write("".join(f"{i}{oi}\t{j}{fl[oj]}\n" for i, oi, j, oj in
                                                  (("a", "+", "b", "-"), ("b", "-", "c", "-"), ("c", "-", "d", "+"), ("b", "+", "c", "+"))))
            open(f"{d}/seed", "w").write("".join(f"g01\t{k}\t{c}\t+\n" for k, c in enumerate(names, 1)))
            args = [f"{d}/groups", f"{d}/pairs.gz", f"{d}/fai"]
            opt = ["--endLinks", f"{d}/links", "--linkBonus", "20000", "--minPairs", "0", "--seedOrder", f"{d}/seed"]
            order = lambda f: ",".join(l.split("\t")[2] + l.split("\t")[3] for l in open(f) if l[0] != "#" and l.split("\t")[1] != ".")
            r = run("hic_order.py", *args, f"{d}/plain", *opt, "--noEscapes", "--noKernel"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn(order(f"{d}/plain"), ("a+,b+,c+,d+", "d-,c-,b-,a-")); self.assertIn("links honoured 1 of 4", r.stderr)
            out = {}
            for k in ("--noKernel", "--kernelDir"):
                r = run("hic_order.py", *args, f"{d}/e{k}", *opt, *([k] if k == "--noKernel" else [k, f"{d}/k"])); self.assertEqual(r.returncode, 0, r.stderr)
                out[k] = (order(f"{d}/e{k}"), r.stderr)
            self.assertIn(out["--noKernel"][0], ("a+,b-,c-,d+", "d-,c+,b+,a-"))
            self.assertIn("double reversal 1", out["--noKernel"][1]); self.assertIn("links honoured 3 of 4", out["--noKernel"][1])
            self.assertEqual(out["--noKernel"], out["--kernelDir"])
            # --seedFrom (stage 09 passes the half-weight cross-check's order): with escapes off, the climb from the three-link order wins
            open(f"{d}/better", "w").write("".join(f"g01\t{k}\t{c}\t{o}\n" for k, (c, o) in enumerate(zip(names, "+--+"), 1)))
            r = run("hic_order.py", *args, f"{d}/sf", *opt, "--noEscapes", "--seedFrom", f"{d}/better"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn(order(f"{d}/sf"), ("a+,b-,c-,d+", "d-,c+,b+,a-")); self.assertIn("climb from --seedFrom: +40000.0", r.stderr)
            r = run("hic_order.py", *args, f"{d}/sf2", *opt, "--seedFrom", f"{d}/better"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("climb from --seedFrom: the same order", r.stderr)
    def test_kept_mappings_keep_target(self):
        # a kept .paf.gz must take its .target with it, or a reset --remap leaves a stale checksum that stops the next copied-in mapping
        sys.path.insert(0, R); from agentssembler.stages import STAGES
        for st in STAGES:
            for k in st.keep:
                if ".paf.gz" in k: self.assertTrue(k.endswith("*"), f"{st.id}: {k}")
    def test_check_target(self):
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/t.fa", "w").write(">a\nACGT\n"); open(f"{d}/m.paf.gz", "w").write("x")
            sh = lambda: subprocess.run(["bash", "-c", f'source {R}/stages/lib.sh; check_target m.paf.gz t.fa; echo ok'], capture_output=True, text=True,
                                    env=dict(os.environ, AS_WORK=d, AS_REPO=R, AS_MINIMAP2="/bin/true", AS_SAMTOOLS="/bin/true", AS_SEQKIT="/bin/true"))
            self.assertEqual(sh().stdout.strip(), "ok")                               # no .target: a mapping made before checksums
            subprocess.run(["bash", "-c", f"md5sum < {d}/t.fa | cut -d' ' -f1 > {d}/m.paf.gz.target"])
            self.assertEqual(sh().stdout.strip(), "ok")
            open(f"{d}/t.fa", "w").write(">a\nACGTA\n")
            r = sh(); self.assertEqual(r.returncode, 4); self.assertIn("--remap", r.stderr)
    def test_tail_joins_filled_gap(self):
        # flank | tail | gap | other flank, the gap since filled: sequence on both sides of the tail, so the join is found by the flank's unitigs
        W = lambda c, k, x0, x1, u: f"{c}\t{x0 + 1}\t{x1}\t{k}\tW\t{u}\t1\t{x1 - x0}\t+\n"
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/c.agp", "w").write(W("cF", 1, 0, 10000, "uF") + W("cT", 1, 0, 5000, "uT") + W("cB", 1, 0, 10000, "uB"))
            open(f"{d}/n.tsv", "w").write("#g\tname\ng1\ts_h1\n")
            open(f"{d}/t.tsv", "w").write("#end\tgroup\tpath\tlabel\tpairs\tbp\ncF+\tg1\tcT+\tonly\t5\t5000\n")
            for agp, j in ((W("s_h1", 1, 0, 10000, "uF") + W("s_h1", 2, 10000, 15000, "uT") + W("s_h1", 3, 15000, 15500, "fill1") + W("s_h1", 4, 15500, 25500, "uB"), 10000),
                           (W("s_h1", 1, 0, 10000, "uB") + W("s_h1", 2, 10000, 10500, "fill1") + W("s_h1", 3, 10500, 15500, "uT") + W("s_h1", 4, 15500, 25500, "uF"), 15500)):
                open(f"{d}/s.agp", "w").write(agp)
                with gzip.open(f"{d}/r.paf.gz", "wt") as o: o.write(f"r1\t9000\t0\t9000\t+\ts_h1\t25500\t{j - 4000}\t{j + 4000}\t8000\t8000\t60\n")
                o = run("rawreads/tail_joins.py", "--tails", f"{d}/t.tsv", "--chainsAgp", f"{d}/c.agp", "--agp", f"{d}/s.agp", "--names", f"{d}/n.tsv", "--paf", f"{d}/r.paf.gz", "--out", f"{d}/o.tsv")
                self.assertEqual(o.returncode, 0, o.stderr)
                self.assertEqual([l.rstrip("\n").split("\t")[4:] for l in open(f"{d}/o.tsv") if l[0] != "#"], [[str(j), "1", "1"]])
    def test_gfa_overlap(self):
        sys.path.insert(0, f"{R}/scripts"); from chainlib import gfa_overlap
        self.assertEqual([gfa_overlap(x) for x in ("12345M", "10M1I5M", "10M2D5M", "*", "0M\n")], [12345, 16, 15, 0, 0])
    def test_chain_names_past_8000(self):
        # chain8* and chain9* mark connectors and restored arms: past 7999 chains the main chains take six digits
        with tempfile.TemporaryDirectory() as d:
            for n, want in ((12, "chain0012"), (8000, "chain008000")):
                open(f"{d}/fai", "w").write("".join(f"u{i}\t{100000 - i}\n" for i in range(n))); open(f"{d}/keep", "w").write("".join(f"u{i}\n" for i in range(n)))
                open(f"{d}/gfa", "w").write("")
                r = run("build_chains.py", "--keep", f"{d}/keep", "--gfa", f"{d}/gfa", "--fai", f"{d}/fai", "--out", f"{d}/c"); self.assertEqual(r.returncode, 0, r.stderr)
                names = {l.split("\t")[0] for l in open(f"{d}/c.agp") if l[0] != "#"}
                self.assertIn(want, names); self.assertFalse(any(x.startswith(("chain8", "chain9")) for x in names))
    def test_utg_names(self):
        # an edit names a chain by a unitig it holds: the name survives renumbering, and an end follows the unitig's own strand
        sys.path.insert(0, f"{R}/scripts"); from chainlib import utg_resolver
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/c.agp", "w").write("chain0001\t1\t10\t1\tW\tuA\t1\t10\t+\nchain8003\t1\t10\t1\tW\tuB\t1\t10\t-\nchain0002\t1\t10\t1\tW\tuC\t1\t10\t+\nchain0002\t11\t20\t2\tW\tuA\t1\t10\t+\n")
            res = utg_resolver(f"{d}/c.agp")
            self.assertEqual([res(x) for x in ("utg:uB", "utg:uB+", "utg:uB.g03-", "utg:uC+", "chain0001+")], ["chain8003", "chain8003-", "chain8003.g03+", "chain0002+", "chain0001+"])
            for bad in ("utg:uA", "utg:uZ"): self.assertRaises(SystemExit, res, bad)                # in two chains; in none
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\nchain0001\t10\tg01\nchain8003\t10\tunassigned\nchain0002\t20\tg02\n")
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc0\ng02\tc0\n")
            open(f"{d}/e", "w").write("utg:uB\tgroup\twith:utg:uC\tconnector between chain0002's arms\n")
            r = run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/f", f"{d}/c.agp"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("chain8003\t10\tg02", open(f"{d}/f.tsv").read())
            open(f"{d}/l", "w").write("#a\tb\tkind\treason\nutg:uB+\tchain0002-\thand\tread evidence\n")
            r = run("resolve_utg.py", f"{d}/c.agp", f"{d}/l", "--keep", "3"); self.assertEqual(r.stdout, "chain8003-\tchain0002-\thand\n")
    def test_decay_norm(self):
        sys.path.insert(0, f"{R}/scripts"); import hic_order as ho
        # one chain ending just inside the lower half of a populated bin (the review's case): the old midpoint opportunity there was 0,
        # clamped to 1, and the extrapolated slope turned positive. Contact must not rise with distance past the data.
        edges = np.logspace(2, 9, 141); k = int(np.searchsorted(edges, 2e6)); L = edges[k] * 1.02
        d = []                                                       # contact ~ 1/x times the positions x apart, (L - x): its counts per bin
        for a, b in zip(edges[:-1], edges[1:]):
            if a >= L: break
            b = min(b, L); n = round(0.15 * (L * np.log(b / a) - (b - a)))
            d += list(np.linspace(a, b, n, endpoint=False))
        self.assertGreaterEqual(sum(x >= edges[k] for x in d), 50)
        lp = ho.decay_model(d, lengths=[L])
        self.assertLessEqual(lp(np.array([1e8]))[0], lp(np.array([1e6]))[0])
        self.assertTrue(np.all(np.isfinite(ho.decay_model([500, 600, 700])(np.array([1e3, 1e6])))))   # sparse: no bin with 50 pairs
        self.assertEqual(ho.decay_model([])(np.array([1e3]))[0], 0.0)
        x = np.array([1e3, 1e5, 1e7]); self.assertTrue(np.array_equal(ho.decay_model(d)(x), ho.decay_model([], hist=ho.decay_hist(d))(x)))
    def test_hic_order_decay_file(self):
        # the decay model written once (--decayOut) and read per chromosome (--decayIn) gives the same order as building it in the job
        import random; random.seed(3)
        with tempfile.TemporaryDirectory() as d:
            L = {"a": 400000, "b": 300000, "c": 200000}
            open(f"{d}/fai", "w").write("".join(f"{c}\t{n}\n" for c, n in L.items()))
            open(f"{d}/g", "w").write("".join(f"{c}\t{n}\tg1\n" for c, n in L.items()))
            off = {"a": 0, "b": 400000, "c": 700000}; rows = []
            for _ in range(20000):
                p = random.randrange(900000); q = min(899999, max(0, p + int(random.expovariate(1 / 30000)) * random.choice((-1, 1))))
                cx = max(c for c in L if off[c] <= p); cy = max(c for c in L if off[c] <= q)
                rows.append(f"{cx}\t{p - off[cx] + 1}\t{cy}\t{q - off[cy] + 1}\n")
            with gzip.open(f"{d}/p.gz", "wt") as o: o.writelines(rows)
            r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/fai", "-", "--decayOut", f"{d}/decay"); self.assertEqual(r.returncode, 0, r.stderr)
            for args, out in (([], "o1"), (["--decayIn", f"{d}/decay"], "o2")):
                r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/fai", f"{d}/{out}", "--minLen", "1000", *args); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/o1").read(), open(f"{d}/o2").read())
            self.assertEqual([l.split("\t")[2] for l in open(f"{d}/o1") if l[0] != "#"], ["a", "b", "c"])
    def test_unhonoured_filter(self):
        # a same-group link below make_order_links.py's bar (< 5 kb overlap, < 3 reads) is not counted as unhonoured
        with tempfile.TemporaryDirectory() as d:
            p = lambda n, x: open(f"{d}/{n}", "w").write(x)
            p("o", "#g\trank\tchain\to\tlen\ng1\t1\tx\t+\t10\ng1\t2\ty\t+\t10\ng1\t3\tz\t+\t10\n")
            p("b", "#a\tb\tsame_group\tpath\n"); p("t", ""); p("ch", "g1\tc1\n")
            for ov, n in (("1000", "count 0"), ("6000", "count 2")):
                p("e", f"#a\tb\treads\tq\tov\nx+\tz-\t0\tNA\t{ov}\n")
                r = run("review/unhonoured.py", f"{d}/o", f"{d}/e", f"{d}/b", f"{d}/t", f"{d}/ch"); self.assertEqual(r.returncode, 0, r.stderr)
                self.assertIn(n, r.stdout)
    def test_first_undecided(self):
        sys.path.insert(0, f"{R}/scripts"); from chainlib import first_undecided
        dec = lambda o0, o1: o0 >= 10 + o1 and o0 >= 2 * max(o1, 1)
        # the review's case: equal reads (200), Hi-C 5 against 30. Reads + Hi-C (205 against 230) would not decide and keep the first.
        self.assertEqual(first_undecided([((200, 5), "p1"), ((200, 30), "p2")], dec), "p2")
        self.assertEqual(first_undecided([((200, 5), "p1"), ((200, 9), "p2")], dec), "p1")          # undecided: the first
        self.assertEqual(first_undecided([((100, 5), "p1"), ((180, 20), "p2")], dec), "p1")         # reads differ: 200 does not decide 105
        self.assertEqual(first_undecided([((10, 5), "p1"), ((180, 30), "p2")], dec), "p2")
    def test_hub_cores(self):
        # Each chain: 300 kb, 1x arms (unique 20x) around a 2x core of unique reads at 100-200 kb, except C (an allele bubble: 1x, MAPQ 0)
        # and D (classed shared). The core's unitigs are those at least half inside the run; breaks go at their outer boundaries.
        #   A: unitigs 0-150, 150-300 kb: neither is half inside the core, so it lies inside unitigs: inside breaks at the run's edges
        #   E: unitigs 0-100, 100-200, 200-300 kb: the middle one is the core; breakable at 100000 and 200000
        #   F: unitigs 0-60, 60-200, 200-300 kb: the core unitig carries 40 kb of 1x arm (core_2x_frac 0.71 at its boundary), so its
        #      left edge is cut inside the unitig at the run's edge instead
        with tempfile.TemporaryDirectory() as d:
            U = {"A": [150, 300], "C": [300], "D": [300], "E": [100, 200, 300], "F": [60, 200, 300]}
            with open(f"{d}/w.tsv", "w") as o:
                o.write("#unitig\tstart\tend\ttotal\tunique\tsecondary\n")
                for c in U:
                    for i in range(30):
                        core = c != "C" and 10 <= i < 20
                        o.write(f"{c}\t{i * 10000}\t{(i + 1) * 10000}\t{160 if core or c == 'D' else 80}\t{160 if core else 40 if c == 'C' else 70 if c in 'AF' else 20}\t0\n")
            with open(f"{d}/c.agp", "w") as o:
                for c, ends in U.items():
                    x = 0
                    for k, e in enumerate(ends):
                        o.write(f"{c}\t{x + 1}\t{e * 1000}\t{k + 1}\tW\t{c}u{k}\t1\t{e * 1000 - x}\t+\n"); x = e * 1000
            open(f"{d}/k.tsv", "w").write("#h\n" + "".join(f"{c}\t300000\t{160 if c == 'D' else 80}\t0.3\t0.7\t0.00\t{'shared' if c == 'D' else 'specific'}\n" for c in U))
            o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", f"{d}/k.tsv", f"{d}/o.tsv", "--sharedLo", "129")
            self.assertEqual(o.returncode, 0, o.stderr)
            F = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"}
            self.assertEqual(sorted(F), ["A", "E", "F"])
            self.assertEqual(F["A"][4:7] + F["A"][10:], ["100000", "200000", "100", "100000", "200000", "inside/inside", "1.00", "yes"])
            self.assertEqual(F["E"][10:], ["100000", "200000", "unitig/unitig", "1.00", "yes"])
            self.assertEqual(F["F"][10:], ["100000", "200000", "inside/unitig", "1.00", "yes"])
            # --sharedHi, the shared class's upper bound: at 2.68x of haploid 80 the 2x cores stand; a bound under their depth (a high-copy
            # collapse, as WatsonsChoice's 10x runs) makes each run no hub
            for hi, want in (("214", "yes"), ("150", "no")):
                o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", f"{d}/k.tsv", f"{d}/o.tsv", "--sharedLo", "129", "--sharedHi", hi)
                self.assertEqual(o.returncode, 0, o.stderr)
                self.assertEqual({l.rstrip("\n").split("\t")[-1] for l in open(f"{d}/o.tsv") if l[0] != "#"}, {want})
            # before D04: class from the windows ("-"), positions lifted onto chains that D03 split (E broken at 50 kb into E and Eb)
            open(f"{d}/l.agp", "w").write("E\t1\t50000\t1\tW\tEu0\t1\t50000\t+\nEb\t1\t50000\t1\tW\tEu0\t50001\t100000\t+\n"
                                       "Eb\t50001\t150000\t2\tW\tEu1\t1\t100000\t+\nEb\t150001\t250000\t3\tW\tEu2\t1\t100000\t+\n")
            o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", "-", f"{d}/o.tsv", "--sharedLo", "129", "--liftAgp", f"{d}/l.agp")
            self.assertEqual(o.returncode, 0, o.stderr)
            F = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"}
            self.assertEqual(F["Eb"][4:6] + F["Eb"][10:], ["50000", "150000", "50000", "150000", "unitig/unitig", "1.00", "yes"])
            self.assertEqual(F["Eb"][2:4], ["specific", "80.0"])      # median depth from the windows, in its own column
            # E lifted onto chains stored the other way round (R: a 50 kb unitig, then E reversed), split right of the core, and split on both sides
            W = lambda c, k, x0, x1, u, st: f"{c}\t{x0 + 1}\t{x1}\t{k}\tW\t{u}\t1\t{x1 - x0}\t{st}\n"
            for agp, want in (
                    (W("R", 1, 0, 50000, "X", "+") + W("R", 2, 50000, 150000, "Eu2", "-") + W("R", 3, 150000, 250000, "Eu1", "-") + W("R", 4, 250000, 350000, "Eu0", "-"),
                     ("R", ["150000", "250000", "150000", "250000", "unitig/unitig", "1.00", "yes"])),
                    (W("E1", 1, 0, 100000, "Eu0", "+") + W("E1", 2, 100000, 200000, "Eu1", "+") + W("E2", 1, 0, 100000, "Eu2", "+"),
                     ("E1", ["100000", "200000", "100000", ".", "unitig/end", "1.00", "yes"])),
                    (W("E1", 1, 0, 100000, "Eu0", "+") + W("E2", 1, 0, 100000, "Eu1", "+") + W("E3", 1, 0, 100000, "Eu2", "+"),
                     ("E2", ["0", "100000", ".", ".", "end/end", "1.00", "no"]))):
                open(f"{d}/l.agp", "w").write(agp)
                o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", "-", f"{d}/o.tsv", "--sharedLo", "129", "--liftAgp", f"{d}/l.agp")
                self.assertEqual(o.returncode, 0, o.stderr)
                F = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"}
                self.assertEqual(F[want[0]][4:6] + F[want[0]][10:], want[1])
    def test_core_runs_dips(self):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
        from chainlib import core_runs
        W = lambda v: [(i * 10000, (i + 1) * 10000, x, x) for i, x in enumerate(v)]
        go = lambda v: [r[:2] for r in core_runs(W(v), 129, 50000)]
        self.assertEqual(go([80, 150, 150, 115, 120, 150, 150, 120, 80]), [(10000, 70000)])     # two dipped windows are bridged; a dip at the end is not part of the run
        self.assertEqual(go([150, 150, 115, 115, 115, 150, 150]), [])                          # three are not
        self.assertEqual(go([150] * 5 + [90] + [150] * 5), [(0, 50000), (60000, 110000)])      # 90x is 1x sequence, not a dip
        self.assertEqual([r[:2] for r in core_runs(W([150, 150, 150])[:2] + [(40000, 70000, 150, 150)], 129, 50000)], [])  # windows not adjacent
    def test_hub_cores_overlap_arms(self):
        # One-unitig hubs, 300 kb, 2x unique core at 100-200 kb; the left arm reads 60x total, 5x unique, the right arm as given.
        #   S: two unitigs overlap each end up to the core: the whole chain is the hub, nothing to cut; shared
        #   H: left as S, right arm 75x unique: one cut, inside, at the core's right edge. Stored reversed on the lifted chains.
        #   K: only one unitig overlaps the left end: unclear
        #   M: two overlap the left end, but stop well short of the core: unclear
        with tempfile.TemporaryDirectory() as d:
            R = {"S": 5, "H": 75, "K": 75, "M": 75}
            open(f"{d}/w.tsv", "w").write("#h\n" + "".join(f"{c}\t{i * 10000}\t{(i + 1) * 10000}\t{160 if 10 <= i < 20 else 60 if i < 10 else max(60, r)}\t{160 if 10 <= i < 20 else 5 if i < 10 else r}\t0\n"
                                                 for c, r in R.items() for i in range(30)))
            open(f"{d}/c.agp", "w").write("".join(f"{c}\t1\t300000\t1\tW\tu{c}\t1\t300000\t+\n" for c in R))
            open(f"{d}/l.agp", "w").write("".join(f"{c}\t1\t300000\t1\tW\tu{c}\t1\t300000\t{'-' if c == 'H' else '+'}\n" for c in R))
            G = [("a", "+", "uS", "+", 102000), ("uS", "-", "b", "-", 70000), ("uS", "+", "e", "+", 95000), ("f", "-", "uS", "-", 90000),
                 ("a", "+", "uH", "+", 106000), ("b", "+", "uH", "+", 91000), ("a", "+", "uK", "+", 106000), ("a", "+", "uM", "+", 40000), ("b", "+", "uM", "+", 30000)]
            open(f"{d}/u.gfa", "w").write("".join(f"L\t{u}\t{x}\t{v}\t{y}\t{m}M\n" for u, x, v, y, m in G))
            def go(*x):
                o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", "-", f"{d}/o.tsv", "--sharedLo", "129", *x); self.assertEqual(o.returncode, 0, o.stderr)
                return {l.split("\t")[0]: l.rstrip("\n").split("\t")[10:] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            F = go("--gfa", f"{d}/u.gfa")
            self.assertEqual(F["S"], [".", ".", "end/end", "1.00", "share"]); self.assertEqual(F["H"], [".", "200000", "end/inside", "1.00", "yes"])
            self.assertEqual((F["K"][2], F["K"][4]), ("unclear/inside", "check")); self.assertEqual((F["M"][2], F["M"][4]), ("unclear/inside", "check"))
            F = go("--gfa", f"{d}/u.gfa", "--liftAgp", f"{d}/l.agp")
            self.assertEqual(F["S"][4], "share"); self.assertEqual(F["H"], ["100000", ".", "inside/end", "1.00", "yes"])
    def test_hub_cores_graph_rules(self):
        # Cases from 292 and 17Q015 (review of 2026-12-12). 2x unique core 160x; arms 80x total; sharedLo 129; 10 kb windows.
        #   P1 (292 chain0115): the right arm, 30 kb, reads 0.79 unique, but two unitigs overlap that end by 40 and 46 kb: overlap, it stays
        #       with the core; the break is the unitig boundary, not inside it (the 30 kb piece would have dropped both links)
        #   P2 (292 chain0090): the run ends 20 kb into a 60 kb unitig that two others overlap by 57 and 48 kb: the whole unitig goes with the core
        #   P3: a mid-chain left arm of 40 kb, trimmed 30 kb against its neighbour; the overlaps of 30 and 50 kb at that end reach only 20 kb
        #       into the chain, so the arm (0.6 unique) is 1x: cut inside
        #   P4 (292 chain0251): one droopy 11 kb window at the chain's end is no arm: the whole chain is the hub (share)
        #   P5 (17Q015 chain0004): an inside cut at the left edge would leave a 40 kb core piece of unitig a inside the 100 kb overlap at
        #       a's other end: refused, and a, mostly outside the run, is broken off whole; the right edge cuts inside b
        with tempfile.TemporaryDirectory() as d:
            C = {"P1": (400000, [(20000, 150000)], [(150000, 180000, 140, 110)]), "P2": (700000, [(80000, 420000)], []),
                 "P3": (480000, [(240000, 470000)], [(200000, 240000, 80, 48)]), "P4": (131000, [(0, 120000)], [(120000, 131000, 103, 92)]),
                 "P5": (800000, [(460000, 560000)], [])}
            with open(f"{d}/w.tsv", "w") as o:
                o.write("#h\n")
                for c, (L, runs, spec) in C.items():
                    for x in range(0, L, 10000):
                        y = min(x + 10000, L); t, q = 80, 60
                        if any(a <= x and y <= b for a, b in runs): t, q = 160, 160
                        for a, b, tt, qq in spec:
                            if a <= x and y <= b: t, q = tt, qq
                        o.write(f"{c}\t{x}\t{y}\t{t}\t{q}\t0\n")
            R = lambda c, x0, x1, u, u0, u1, st="+": f"{c}\t{x0 + 1}\t{x1}\t1\tW\t{u}\t{u0 + 1}\t{u1}\t{st}\n"
            open(f"{d}/c.agp", "w").write(R("P1", 0, 180000, "p1a", 0, 180000) + R("P1", 180000, 400000, "p1b", 40000, 260000)
                + R("P2", 0, 80000, "p2a", 0, 80000) + R("P2", 80000, 400000, "p2b", 0, 320000) + R("P2", 400000, 460000, "p2c", 0, 60000) + R("P2", 460000, 700000, "p2d", 57000, 297000)
                + R("P3", 0, 200000, "p3a", 0, 200000) + R("P3", 200000, 480000, "p3b", 30000, 310000)
                + R("P4", 0, 131000, "p4a", 0, 131000)
                + R("P5", 0, 500000, "p5a", 0, 500000) + R("P5", 500000, 800000, "p5b", 100000, 400000))
            S = {"p1a": 180000, "p1b": 260000, "p2a": 80000, "p2b": 320000, "p2c": 60000, "p2d": 297000, "p3a": 200000, "p3b": 310000, "p4a": 131000, "p5a": 500000, "p5b": 400000}
            G = [("p1a", "+", "p1b", "+", 40000), ("p1a", "+", "x1", "+", 46000), ("p2c", "+", "p2d", "+", 57000), ("p2c", "+", "x2", "+", 48000),
                 ("p3a", "+", "p3b", "+", 30000), ("y3", "+", "p3b", "+", 50000), ("p5a", "+", "p5b", "+", 100000), ("p5a", "+", "z5", "+", 60000)]
            open(f"{d}/u.gfa", "w").write("".join(f"S\t{u}\t*\tLN:i:{n}\n" for u, n in S.items()) + "".join(f"L\t{u}\t{x}\t{v}\t{y}\t{m}M\n" for u, x, v, y, m in G))
            open(f"{d}/k.tsv", "w").write("#h\n" + "".join(f"{c}\t{L}\t80\t0.3\t0.7\t0.00\tspecific\n" for c, (L, _, _) in C.items()))
            o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", f"{d}/k.tsv", f"{d}/o.tsv", "--sharedLo", "129", "--gfa", f"{d}/u.gfa")
            self.assertEqual(o.returncode, 0, o.stderr)
            with open(f"{d}/o.tsv") as f: F = {l.split("\t")[0]: l.rstrip("\n").split("\t")[10:] for l in f if l[0] != "#"}
            self.assertEqual(F["P1"], [".", "180000", "end/unitig", "0.87", "yes"])   # the 20 kb left arm, too short to cut, stays: 2 of 15 windows 1x
            self.assertEqual(F["P2"], ["80000", "460000", "unitig/unitig", "1.00", "yes"])
            self.assertEqual(F["P3"], ["240000", ".", "inside/end", "0.96", "yes"])   # its last 10 kb, too short to cut, stays with the core
            self.assertEqual(F["P4"], [".", ".", "end/end", "0.86", "share"])   # as 292 chain0251
            self.assertEqual(F["P5"], ["500000", "560000", "unitig/inside", "1.00", "yes"])
            # above ploidy 2 (--noInside) no cut is proposed inside a unitig: those edges are unclear
            o = run("review/hub_cores.py", f"{d}/w.tsv", f"{d}/c.agp", f"{d}/k.tsv", f"{d}/o.tsv", "--sharedLo", "129", "--gfa", f"{d}/u.gfa", "--noInside")
            self.assertEqual(o.returncode, 0, o.stderr)
            with open(f"{d}/o.tsv") as f: F = {l.split("\t")[0]: l.rstrip("\n").split("\t")[10:] for l in f if l[0] != "#"}
            self.assertEqual((F["P3"][2], F["P3"][4]), ("unclear/end", "check")); self.assertEqual((F["P5"][2], F["P5"][4]), ("unitig/unclear", "check"))
            self.assertEqual(F["P1"][4], "yes")
    def test_cut_links_seen(self):
        # a core (k, shared: copies k.g1, k.g2) and its arm (r) across a unitig cut: no graph overlap and one read, so only --cutLinks makes
        # it a link. chain_bridges: the unassigned arm r joins k.g1 to the assigned chain z through it. unhonoured: r next to nothing is reported.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/cl.tsv", "w").write("#end_a\tend_b\tpieces\nk+\tr-\tua|ub\n")
            open(f"{d}/el.tsv", "w").write("#h\nk.g1+\tr-\t1\t20\t0\nr+\tz-\t0\tNA\t40000\n")
            open(f"{d}/g.tsv", "w").write("#h\nk.g1\t100000\tg1\nk.g2\t100000\tg2\nr\t50000\tunassigned\nz\t900000\tg1\n")
            for x in ((), ("--cutLinks", f"{d}/cl.tsv")):
                o = run("chain_bridges.py", f"{d}/el.tsv", f"{d}/g.tsv", f"{d}/b", *x); self.assertEqual(o.returncode, 0, o.stderr)
                with open(f"{d}/b.bridges.tsv") as f: rows = [l.split("\t")[:2] for l in f if l[0] != "#"]
                self.assertEqual(sorted(map(sorted, rows)), [] if not x else [["k.g1+", "z-"]])
            open(f"{d}/o.tsv", "w").write("#h\ng1\tx\tk.g1\t+\t0\ng1\tx\tz\t+\t1\ng1\tx\tr\t+\t2\ng2\tx\tk.g2\t+\t0\n")   # r placed, not next to its core
            open(f"{d}/br.tsv", "w").write("#h\n"); open(f"{d}/t.tsv", "w").write("#h\n"); open(f"{d}/ch.tsv", "w").write("#h\ng1\tc1\ng2\tc1\n")
            open(f"{d}/el2.tsv", "w").write("#h\nk.g1+\tr+\t1\t20\t0\n")
            open(f"{d}/cl2.tsv", "w").write("#h\nk+\tr+\tua|ub\n")
            for x, want in (((), False), (("--cutLinks", f"{d}/cl2.tsv"), True)):
                o = run("review/unhonoured.py", f"{d}/o.tsv", f"{d}/el2.tsv", f"{d}/br.tsv", f"{d}/t.tsv", f"{d}/ch.tsv", *x); self.assertEqual(o.returncode, 0, o.stderr)
                self.assertEqual("k.g1+" in o.stdout, want, o.stdout)
    def test_rescue_collapsed_redundant(self):
        # a1 (g1) and a2 (g2) anchor chromosome c1. x has a breakable 2x unique-read core: collapsed. y is covered in both groups by short
        # allele blocks (each under --minConflict): redundant. z is placed. w links only to x: it still finds c1 through x.
        with tempfile.TemporaryDirectory() as d:
            L = {"a1": 2000000, "a2": 2000000, "x": 300000, "y": 120000, "z": 200000, "w": 150000}
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{n}\t{'g1' if c == 'a1' else 'g2' if c == 'a2' else 'unassigned'}\n" for c, n in L.items()))
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o:
                for c, n in (("x", 40), ("y", 30), ("z", 30), ("w", 30)):
                    for i in range(n): o.write(f"{c}\t1\t{'x' if c == 'w' else 'a1' if i % 2 else 'a2'}\t1\n")
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o:
                for i in range(30): o.write("z\t1\ta1\t1\n")
            open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t0.0\n" for c, n in L.items()))
            open(f"{d}/b.tsv", "w").write("#h\ny\t0\t40000\ta1\t5000\t45000\t0.0\t+\ny\t40000\t70000\ta1\t9000\t39000\t0.0\t+\ny\t0\t70000\ta2\t1000\t71000\t0.0\t+\n")
            open(f"{d}/h.tsv", "w").write("#chain\n" + "x\t300000\tspecific\t80\t100000\t200000\t100\t160\t160\t0.25\t100000\t200000\tunitig/unitig\t1.00\tyes\n")
            o = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--hubCores", f"{d}/h.tsv", "--blocks", f"{d}/b.tsv")
            self.assertEqual(o.returncode, 0, o.stderr)
            C = {l.split("\t")[0]: (l.split("\t")[3], l.split("\t")[4]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["x"], ("unassigned", "collapsed")); self.assertEqual(C["y"], ("unassigned", "redundant"))
            self.assertEqual(C["z"], ("g1", "hic")); self.assertIn(C["w"][0], ("g1", "g2"))
            # without the options, the old calls
            shutil.copy(f"{d}/g.hic.tsv", f"{d}/g.tsv")
            o = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv")
            self.assertNotIn("collapsed", open(f"{d}/g.rescued.tsv").read())
    def test_rescue_graph_tiebreak(self):
        # x has rescued links to chromosome c1 and no unique Hi-C to either haplotype: a graph link to a2 alone decides it (call graph);
        # without --endLinks, or with links to both haplotypes, it is arbitrary
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nx\t300000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"x\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            def call(links):
                open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nx\t300000\tunassigned\n")
                open(f"{d}/el.tsv", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\n" + links)
                r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
                return {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["x"]
            self.assertEqual(call("x+\ta2-\t0\tNA\t9000\n"), ("g2", "graph"))
            self.assertEqual(call("x+\ta2-\t0\tNA\t9000\nx-\ta1+\t0\tNA\t9000\n")[1], "arbitrary")
            self.assertEqual(call("x+\ta2-\t1\tNA\t900\n")[1], "arbitrary")                     # too weak a link
    def test_rescue_cut_units(self):
        # x1 | x1b (shared core, no chromosome) | x1c (satellite arm, no Hi-C): the core takes x1's chromosome and x1c follows x1 into g2
        # (cut_arm_arbitrary); x1d, past a misjoin break after x1c, is no part of the unit and stays out. y1 | y1b was broken with no core (a misjoin): y1b stays out. z1 (satellite) | z1b (shared core) touch no
        # placed chain, but z1's unplaced neighbour w links to a2: the unit takes c1 through its graph component
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            L = dict(a1=3000000, a2=2000000, x1=1000000, x1b=200000, x1c=900000, x1d=500000, y1=800000, y1b=700000, z1=600000, z1b=100000, w=150000)
            G = dict(a1="g1", a2="g2", x1="g2", x1b="shared", z1b="shared")
            open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t{0.9 if c in ('x1c', 'x1d', 'y1b', 'z1') else 0.0}\n" for c, n in L.items()))
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("")
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/el.tsv", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\nz1+\tw-\t0\tNA\t20000\nw+\ta2-\t0\tNA\t20000\n")
            open(f"{d}/brk", "w").write("# D04\nx1\t1\th\nx1\t2\th\nx1\t3\tmisjoin\ny1\t1\tmisjoin\nz1\t1\th\n")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{n}\t{G.get(c, 'unassigned')}\n" for c, n in L.items()))
            open(f"{d}/g.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\nx1b\t200000\tunassigned\t5\t.\t1.1\nz1b\t100000\tunassigned\t3\t.\t1.0\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv", "--breaks", f"{d}/brk")
            self.assertEqual(r.returncode, 0, r.stderr)
            C = {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["x1c"], ("g2", "cut_arm_arbitrary")); self.assertNotIn("y1b", C); self.assertNotIn("x1d", C); self.assertEqual(C["z1"][1], "cut_arm_arbitrary")
            S = {l.split("\t")[0]: l.split("\t")[2:5] for l in open(f"{d}/g.shared.tsv") if l[0] != "#"}
            self.assertEqual(S["x1b"], ["c1", "5", "g1,g2"]); self.assertEqual(S["z1b"][0], "c1")
            self.assertTrue(os.path.exists(f"{d}/g.shared.hic.tsv"))
    def test_core_units(self):
        # a core with the pieces next to it, in piece order or across a unitig cut; a piece past a misjoin break is in no unit; two cores
        # with one piece between share a unit; a chain broken with no core has none
        sys.path.insert(0, f"{R}/scripts"); from chainlib import core_units
        N = ["x1", "x1b", "x1c", "x1d", "y1", "y1b", "q2", "q2b", "q2c", "q2d", "p3", "u4", "u4b"]
        U = core_units(N, {"x1", "y1", "q2", "u4"}, {"x1b", "q2b", "q2d", "p3"}, {frozenset(("u4b+", "p3-"))})
        self.assertEqual({x for x in U if U[x] == U["x1b"]}, {"x1", "x1b", "x1c"})
        self.assertEqual({x for x in U if U[x] == U["q2b"]}, {"q2", "q2b", "q2c", "q2d"})
        self.assertEqual({x for x in U if U[x] == U["p3"]}, {"p3", "u4b"})
        self.assertNotIn("x1d", U); self.assertNotIn("y1b", U); self.assertNotIn("u4", U)
        # a chain shared whole (never broken) is in no unit; a core still inside its piece (a hub_cores yes row) joins only the side it reaches
        self.assertEqual(core_units(["s9"], set(), {"s9"}), {})
        U = core_units(["v5", "v5b", "v5c"], {"v5"}, {"v5b": {"R"}}); self.assertEqual(set(U), {"v5b", "v5c"})
        self.assertEqual(core_units(["v5", "v5b"], {"v5"}, {"v5": set()}), {})
    def test_rescue_yes_core_side(self):
        # x1 | misjoin | x1b, with a hub_cores yes row on x1 whose run sits at x1's left end, away from the break: x1b, with no Hi-C, takes no
        # chromosome from x1. With the run at x1's right end, next to the break, x1b is x1's arm and follows it (cut_arm_arbitrary)
        for span, placed in (((0, 300000), False), ((700000, 1000000), True)):
            with tempfile.TemporaryDirectory() as d:
                open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
                L = dict(a1=3000000, a2=2000000, x1=1000000, x1b=600000)
                G = dict(a1="g1", a2="g2", x1="g2")
                open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t{0.9 if c == 'x1b' else 0.0}\n" for c, n in L.items()))
                with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("")
                with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
                open(f"{d}/brk", "w").write("# D04\nx1\t1000000\tmisjoin\n")
                open(f"{d}/hub.tsv", "w").write("#chain\tlength\tclass\tmedian_depth\trun_start\trun_end\trun_kb\trun_unique\trun_total\tarms_unique_frac\tbreak_left\tbreak_right\tbreak_kind\tcore_2x_frac\tbreakable\n"
                                                f"x1\t1000000\tspecific\t60\t{span[0]}\t{span[1]}\t300\t120\t120\t0.2\t.\t.\tend/end\t1.00\tyes\n")
                open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{n}\t{G.get(c, 'unassigned')}\n" for c, n in L.items()))
                open(f"{d}/g.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n")
                r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--breaks", f"{d}/brk", "--hubCores", f"{d}/hub.tsv")
                self.assertEqual(r.returncode, 0, r.stderr)
                C = {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
                if placed: self.assertEqual(C.get("x1b"), ("g2", "cut_arm_arbitrary"))
                else: self.assertNotIn("x1b", C)
    def test_rescue_rounds_after_unit_pass(self):
        # v's rescued Hi-C goes only to x1c, an arm of a chain broken around a shared core: no round can place v until the unit pass has
        # placed x1c, so the rounds run again after it and v takes x1c's chromosome
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            L = dict(a1=3000000, a2=2000000, x1=1000000, x1b=200000, x1c=900000, v=200000)
            G = dict(a1="g1", a2="g2", x1="g2", x1b="shared")
            open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t{0.9 if c == 'x1c' else 0.0}\n" for c, n in L.items()))
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("v\t1\tx1c\t1\n" * 40)
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/brk", "w").write("# D04\nx1\t1\th\nx1\t2\th\n")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{n}\t{G.get(c, 'unassigned')}\n" for c, n in L.items()))
            open(f"{d}/g.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\nx1b\t200000\tunassigned\t5\t.\t1.1\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--breaks", f"{d}/brk")
            self.assertEqual(r.returncode, 0, r.stderr)
            C = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["x1c"][3:5], ["g2", "cut_arm_arbitrary"]); self.assertEqual(C["v"][2], "c1")
            self.assertGreater(int(C["v"][7]), int(C["x1c"][7]))
    def test_rescue_copy_rechecked(self):
        # p (131 kb) is placed in round 1; q (206 kb) passes a round later through s, and holds p at de 0 over 90% at one haplotype's depth
        # together: p is a copy, found only once q is placed
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            L = dict(a1=3000000, a2=3000000, p=131000, q=206000, s=300000)
            open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t0.0\n" for c, n in L.items()))
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o:
                o.write("".join(f"{c}\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for c in "ps" for i in range(40)) + "".join("q\t1\ts\t1\n" for i in range(20)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/bl.tsv", "w").write("#h\nq\t0\t118000\tp\t3000\t121000\t0.0\t-\n")
            open(f"{d}/dw.tsv", "w").write("".join(f"{c}\t{i}\t{i + 10000}\t30\n" for c in "pq" for i in range(0, 200000, 10000)))
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t3000000\tg1\na2\t3000000\tg2\np\t131000\tunassigned\nq\t206000\tunassigned\ns\t300000\tunassigned\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--blocks", f"{d}/bl.tsv",
                    "--depthWindows", f"{d}/dw.tsv", "--hap", "60")
            self.assertEqual(r.returncode, 0, r.stderr)
            C = {l.split("\t")[0]: tuple(l.split("\t")[3:5] + [l.split("\t")[7].strip()]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["q"][2], "2"); self.assertEqual(C["p"][:2], ("unassigned", "copy"))
    def test_rescue_graph_of_arbitrary(self):
        # core k has no phase evidence (arbitrary); arm m links only to k, so its graph call rests on a coin flip (graph_of_arbitrary),
        # and n, m's allele, is excluded by it (allele_of_arbitrary). With k marked shared in the D14 edits, k is left to them, and m has
        # no grouped link at all (arbitrary)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
            open(f"{d}/al.tsv", "w").write("#h\nm\tn\t150000\t150000\t0.0\t1\n")
            open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t1\t0.0\n" for c in ("a1", "a2", "k", "m", "n")))
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"{c}\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for c in "kmn" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/el.tsv", "w").write("#end_a\tend_b\treads\tq_gap_median\tgraph_overlap\nk+\tm-\t0\tNA\t40000\n")
            def calls(*extra):
                open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nk\t400000\tunassigned\nm\t200000\tunassigned\nn\t150000\tunassigned\n")
                r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv", *extra)
                self.assertEqual(r.returncode, 0, r.stderr)
                return {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            C = calls()
            self.assertEqual(C["k"][1], "arbitrary"); self.assertEqual(C["m"], (C["k"][0], "graph_of_arbitrary"))
            self.assertEqual(C["n"][1], "allele_of_arbitrary"); self.assertNotEqual(C["n"][0], C["m"][0])
            open(f"{d}/ge.tsv", "w").write("# D14\nk\tshared\twith:a1\tD14: hub core\n")
            C = calls("--groupEdits", f"{d}/ge.tsv")
            self.assertNotIn("k", C); self.assertEqual(C["m"][1], "arbitrary")
    def test_hic_group_lends_cut_core(self):
        # chain x1 was broken into x1 and its shared 2x core x1b; x2's Hi-C goes to the core, with a weaker pull to b1. Without --breaks
        # x2 joins b1 (the core is left out of clustering); with it the core's rows count for x1, so x2 joins x1's group. A core over
        # --coreFrac of x1 is not lent. The shared call still reads the core's own rows
        with tempfile.TemporaryDirectory() as d:
            L = dict(a1=4000000, a2=4000000, b1=4000000, b2=4000000, x1=3000000, x1b=500000, x2=2000000)
            open(f"{d}/fai", "w").write("".join(f"{c}\t{n}\n" for c, n in L.items()))
            dep = dict(a1=40000, a2=40000, b1=40000, b2=40000, x1=30000, x1b=5000, x2=20000)
            lk = [("a1", "x1", 3000), ("a2", "b2", 100), ("a1", "b1", 100), ("b1", "b2", 50), ("a2", "b1", 50), ("a1", "b2", 50),
                  ("x2", "x1b", 2000), ("x2", "b1", 300), ("x2", "a1", 100), ("x2", "b2", 50), ("x2", "a2", 50)]
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t{n}\n" for c, n in dep.items()) + "".join(f"{x}\t{y}\t{n}\n" for x, y, n in lk))
            open(f"{d}/al", "w").write("#a\tb\tbp_a\tbp_b\n" + "".join(f"{x}\t{y}\t{n}\t{n}\t0.0\t1\n" for x, y, n in
                                       (("a1", "a2", 3000000), ("b1", "b2", 3000000), ("x1", "a2", 1000000), ("x2", "a2", 1000000))))
            open(f"{d}/sh", "w").write("x1b\n"); open(f"{d}/brk", "w").write("# D04\nx1\t3000000\tD04 hub\n")
            def groups(o, *extra):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/{o}", "--chroms", "2", "--ploidy", "2", "--hapFirst", "--shared", f"{d}/sh", *extra)
                self.assertEqual(r.returncode, 0, r.stderr)
                return {l.split("\t")[0]: l.split("\t")[2].strip() for l in open(f"{d}/{o}.tsv") if l[0] != "#"}
            G = groups("o0"); self.assertEqual(G["x2"], G["b1"])
            G = groups("o1", "--breaks", f"{d}/brk"); self.assertEqual(G["x2"], G["x1"]); self.assertEqual(G["x1"], G["a1"])
            self.assertEqual([l.split("\t")[3] for l in open(f"{d}/o1.shared.tsv") if l[0] != "#"], ["2000"])
            G = groups("o2", "--breaks", f"{d}/brk", "--coreFrac", "0.1"); self.assertEqual(G["x2"], G["b1"])
    def test_allele_table_dovetails(self):
        # chains A, B, C, D of one unitig each (100 kb). A's end = B's start, identical: a dovetail, set aside. A and C share an identical
        # start on the same strand: parallel alleles (a homozygous start), kept. A's start = D's start on opposite strands: a dovetail.
        # A and B also align at 1% in the middle: an allele block, kept. A near-full copy (C and D, 90 kb) stays an allele too.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/c.agp", "w").write("".join(f"{c}\t1\t100000\t1\tW\tu{c}\t1\t100000\t+\n" for c in "ABCD"))
            def paf(q, qs, qe, sd, t, ts, te, de): return f"u{q}\t100000\t{qs}\t{qe}\t{sd}\tu{t}\t100000\t{ts}\t{te}\t{qe-qs}\t{qe-qs}\t60\tde:f:{de}\n"
            with gzip.open(f"{d}/s.paf.gz", "wt") as o:
                o.write(paf("A", 70000, 100000, "+", "B", 0, 30000, 0.0) + paf("A", 0, 30000, "+", "C", 0, 30000, 0.0)
                        + paf("A", 0, 25000, "-", "D", 0, 25000, 0.0) + paf("A", 35000, 60000, "+", "B", 35000, 60000, 0.01)
                        + paf("C", 5000, 95000, "+", "D", 5000, 95000, 0.0))
            r = run("allele_table.py", f"{d}/c.agp", f"{d}/s.paf.gz", f"{d}/al"); self.assertEqual(r.returncode, 0, r.stderr)
            rows = lambda f: [l.split("\t") for l in open(f) if l[0] != "#"]
            self.assertEqual(sorted((s[0], s[3], s[1]) for s in rows(f"{d}/al.dovetails.tsv")), [("A", "B", "70000"), ("A", "D", "0")])
            self.assertEqual(sorted((s[0], s[3], s[1]) for s in rows(f"{d}/al.blocks.tsv")), [("A", "B", "35000"), ("A", "C", "0"), ("C", "D", "5000")])
            P = {(s[0], s[1]): int(s[2]) for s in rows(f"{d}/al.pairs.tsv")}
            self.assertEqual(P[("A", "B")], 25000); self.assertNotIn(("A", "D"), P)
    def test_allele_table_clip(self):
        # a (one unitig) and e (its last 5 kb trimmed: the neighbour f writes them) are alleles over 60 kb, and the alignment runs to the end of
        # e's unitig: dropped, or with --clip cut to 55 kb and kept. The part of an alignment left after the cut must still be --minLen.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/c.agp", "w").write("A\t1\t100000\t1\tW\tua\t1\t100000\t+\nE\t1\t55000\t1\tW\tue\t1\t55000\t+\nE\t55001\t155000\t2\tW\tuf\t1\t100000\t+\nG\t1\t90000\t1\tW\tug\t10001\t100000\t+\n")
            with gzip.open(f"{d}/s.paf.gz", "wt") as o:
                o.write("ua\t100000\t20000\t80000\t+\tue\t60000\t0\t60000\t60000\t60000\t60\tde:f:0.001\tcg:Z:60000M\n")
                o.write("ua\t100000\t0\t25000\t+\tug\t100000\t0\t25000\t25000\t25000\t60\tde:f:0.001\tcg:Z:25000M\n")
            rows = lambda: [l.split("\t")[:6] for l in open(f"{d}/al.blocks.tsv") if l[0] != "#"]
            r = run("allele_table.py", f"{d}/c.agp", f"{d}/s.paf.gz", f"{d}/al", "--clip"); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(rows(), [["A", "20000", "75000", "E", "0", "55000"]])
            r = run("allele_table.py", f"{d}/c.agp", f"{d}/s.paf.gz", f"{d}/al"); self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(rows(), [])
    def test_rescue_dovetail_link(self):
        # x's end overlaps a2's end identically (a dovetail, not an allele): it is a graph link to g2, so x goes with a2 (call graph)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nx\t300000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"x\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nx\t300000\tunassigned\n")
            open(f"{d}/dv.tsv", "w").write("#h\na2\t1940000\t2000000\tx\t0\t60000\t0.0\t+\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual({l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["x"], ("g2", "graph"))
            # x's other end overlaps a1 as well: it sits where the haplotypes meet, so it stays unassigned (call fork)
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nx\t300000\tunassigned\n")
            open(f"{d}/dv.tsv", "a").write("x\t250000\t300000\ta1\t0\t50000\t0.0\t+\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual({l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["x"], ("unassigned", "fork"))
    def test_rescue_dovetail_fork_later(self):
        # x (longer, so called first) runs into a2's end: graph, g2. z, shorter, is placed in g1 by unique Hi-C later in the round, and its end
        # runs into x's start. x now links to both groups: it sits where the haplotypes meet, so it ends unassigned (fork)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nx\t300000\t0.0\nz\t200000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o:
                o.write("".join(f"{c}\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for c in ("x", "z") for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("".join("z\t1\ta1\t1\n" for i in range(30)))
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nx\t300000\tunassigned\nz\t200000\tunassigned\n")
            open(f"{d}/dv.tsv", "w").write("#h\na2\t1940000\t2000000\tx\t250000\t300000\t0.0\t-\nz\t150000\t200000\tx\t0\t50000\t0.0\t+\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            C = {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["z"], ("g1", "hic")); self.assertEqual(C["x"], ("unassigned", "fork"))
    def test_rescue_bubble_arm(self):
        # y (g1) runs into x's start (y's end dovetails x, g1). b's start dovetails into the same start of x, and b's end is identical to
        # y's interior: b is y's other-haplotype arm, so g2 (call bubble_arm), not g1 by the graph link
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\ny\t2000000\t0.0\nx\t500000\t0.0\nz\t2000000\t0.0\nb\t180000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"b\t1\t{'y' if i % 2 else 'z'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\ny\t2000000\tg1\nx\t500000\tg1\nz\t2000000\tg2\nb\t180000\tunassigned\n")
            open(f"{d}/dv.tsv", "w").write("#h\ny\t1960000\t2000000\tx\t0\t40000\t0.0\t+\nb\t0\t50000\tx\t0\t50000\t0.0\t-\n")
            open(f"{d}/bl.tsv", "w").write("#h\ny\t1830000\t1862000\tb\t148000\t180000\t0.0\t+\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv", "--blocks", f"{d}/bl.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual({l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["b"], ("g2", "bubble_arm"))
    def test_rescue_longer_allele_displaces(self):
        # WatsonsChoice chr2 (0.3.11): s (30 kb) is identical to part of l (78 kb), so they are alleles. s passes the chromosome test in round 1
        # and takes g1 by a 12 kb link to a1; its 150 bp link to a2 is too short to count. l passes only in round 2 (its rescued links are to
        # s), and its own 36 kb link is to a1. l displaces s: l goes to g1 (graph), and s, placed again, to g2 (allele)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
            open(f"{d}/al.tsv", "w").write("#h\nl\ts\t30000\t30000\t0.0\t1\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nl\t78000\t0.0\ns\t30000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o:
                o.write("".join(f"s\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)) + "".join("l\t1\ts\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nl\t78000\tunassigned\ns\t30000\tunassigned\n")
            open(f"{d}/el.tsv", "w").write("#h\na1+\ts+\t0\tNA\t12432\na1+\tl+\t0\tNA\t36136\na2-\ts+\t0\tNA\t150\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv")
            self.assertEqual(r.returncode, 0, r.stderr); self.assertIn("l (78000 bp) displaces s", r.stdout)
            C = {l.split("\t")[0]: (l.split("\t")[3], l.split("\t")[4], l.split("\t")[7].strip()) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["l"], ("g1", "graph", "2")); self.assertEqual(C["s"], ("g2", "allele", "1"))
            # a longer chain with no call of its own (no link) displaces nothing: s keeps g1, and l goes to g2 by the allele rule
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nl\t78000\tunassigned\ns\t30000\tunassigned\n")
            open(f"{d}/el.tsv", "w").write("#h\na1+\ts+\t0\tNA\t12432\na2-\ts+\t0\tNA\t150\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv")
            self.assertEqual(r.returncode, 0, r.stderr); self.assertNotIn("displaces", r.stdout)
            C = {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
            self.assertEqual(C["s"], ("g1", "graph")); self.assertEqual(C["l"], ("g2", "allele"))
    def test_rescue_linked_neighbours_not_alleles(self):
        # x (40 kb) lies wholly inside its graph overlap with a2: a fraction-only "allele" that is really a path neighbour. With the end link,
        # it is no allele, and x goes with a2 (graph). The same block without a link stays an allele, so x is excluded from g2
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
            open(f"{d}/al.tsv", "w").write("#h\nx\ta2\t40000\t40000\t0.0\t1\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nx\t40000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"x\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            def call(links):
                open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nx\t40000\tunassigned\n")
                open(f"{d}/el.tsv", "w").write("#h\n" + links)
                r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--endLinks", f"{d}/el.tsv")
                self.assertEqual(r.returncode, 0, r.stderr)
                return {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["x"]
            self.assertEqual(call("a2+\tx+\t0\tNA\t49306\n"), ("g2", "graph"))
            self.assertEqual(call(""), ("g1", "allele"))
    def test_rescue_copy(self):
        # c is identical (de 0) over its whole length to part of a1, an allele by the table. Together they read 0.75x: one haplotype's
        # sequence twice, so c is left unassigned (call copy). At 1.8x together it is a homozygous stretch, and the allele call stands
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
            open(f"{d}/al.tsv", "w").write("#h\na1\tc\t150000\t150000\t0.0\t1\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nc\t150000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"c\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/bl.tsv", "w").write("#h\na1\t500000\t650000\tc\t0\t150000\t0.0\t+\n"); open(f"{d}/dv.tsv", "w").write("#h\n")
            for depth, want in ((20, ("unassigned", "copy")), (50, ("g2", "allele"))):
                open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nc\t150000\tunassigned\n")
                open(f"{d}/w.tsv", "w").write("#h\n" + "".join(f"a1\t{x}\t{x + 10000}\t{depth + 10}\nc\t{x - 500000}\t{x - 490000}\t{depth - 5}\n" for x in range(500000, 650000, 10000)))
                r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv",
                        "--blocks", f"{d}/bl.tsv", "--depthWindows", f"{d}/w.tsv", "--hap", "60")
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assertEqual({l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["c"], want)
    def test_rescue_dovetails_redundant(self):
        # y is a2's end plus b2's start (dovetails into both, g2) and 60% an allele of a1 (g1): all its sequence is placed, so redundant
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n"); open(f"{d}/al.tsv", "w").write("#h\n")
            open(f"{d}/rep.tsv", "w").write("#h\na1\t2000000\t0.0\na2\t2000000\t0.0\nb2\t2000000\t0.0\ny\t100000\t0.0\n")
            with gzip.open(f"{d}/r.tsv.gz", "wt") as o: o.write("".join(f"y\t1\t{'a1' if i % 2 else 'a2'}\t1\n" for i in range(40)))
            with gzip.open(f"{d}/u.tsv.gz", "wt") as o: o.write("")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t2000000\tg1\na2\t2000000\tg2\nb2\t2000000\tg2\ny\t100000\tunassigned\n")
            open(f"{d}/dv.tsv", "w").write("#h\na2\t1940000\t2000000\ty\t0\t60000\t0.0\t+\ny\t40000\t100000\tb2\t0\t60000\t0.0\t+\n")
            open(f"{d}/bl.tsv", "w").write("#h\na1\t500000\t560000\ty\t20000\t80000\t0.02\t+\n")
            r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--dovetails", f"{d}/dv.tsv", "--blocks", f"{d}/bl.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual({l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}["y"], ("unassigned", "redundant"))
    def test_rescue_swaps(self):
        # c_h1: Z - A | gap | Y - B; c_h2: Z2 - P - X - Q. A links only X; P, B and Q link both X and Y: swapping X and Y closes the gap.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/j.tsv", "w").write("#h\nc_h1\t50\tZ+\tA+\tdirect\nc_h1\t100\tA+\tY+\thic\nc_h1\t200\tY+\tB+\tdirect\n"
                                       "c_h2\t50\tZ2+\tP+\tdirect\nc_h2\t100\tP+\tX+\tdirect\nc_h2\t200\tX+\tQ+\tdirect\n")
            links = "#h\nZ+\tA-\t0\tNA\t50000\nZ2+\tP-\t0\tNA\t50000\nA+\tX-\t0\tNA\t50000\nX+\tB-\t0\tNA\t50000\nP+\tY-\t0\tNA\t50000\nY+\tQ-\t0\tNA\t50000\nP+\tX-\t0\tNA\t50000\nX+\tQ-\t0\tNA\t50000\nY+\tB-\t0\tNA\t50000\n"
            open(f"{d}/l.tsv", "w").write(links); open(f"{d}/b.tsv", "w").write("#h\n")
            o = run("review/rescue_swaps.py", f"{d}/j.tsv", f"{d}/l.tsv", f"{d}/b.tsv", f"{d}/o.tsv")
            self.assertEqual(o.returncode, 0, o.stderr)
            F = [l.split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"]
            self.assertEqual([(r[4], r[6], r[7]) for r in F], [("Y", "X", "c_h2")])
            open(f"{d}/l.tsv", "w").write(links.replace("P+\tY-\t0\tNA\t50000\n", ""))   # Y cannot take X's place: no swap
            run("review/rescue_swaps.py", f"{d}/j.tsv", f"{d}/l.tsv", f"{d}/b.tsv", f"{d}/o.tsv")
            self.assertEqual([l for l in open(f"{d}/o.tsv") if l[0] != "#"], [])
    # hic_order stage 3 on a synthetic diploid: group gA (chains a*, no links) and its homolog gB (chains b*, one graph-joined run),
    # allele blocks a_i <-> b_i. Pairs are drawn from gA's true layout with contact ~ 1/s; none within 500 kb of gA's junctions, so
    # every gA junction is Hi-C-blind and only the homolog and the rules decide.
    def _stage3(self, d, truth, start, homolog, alleles, n=60000, keep=None, extra=("--maxInformative", "1.01")):
        L = {c: 2_000_000 for c, _ in truth}; L.update({c: 2_000_000 for c in homolog})
        rng = np.random.default_rng(7); pos = {}; p = 0
        for c, o in truth: pos[c] = (p, o); p += L[c] + 20000
        tot = p; J = [pos[c][0] - 10000 for c, _ in truth[1:]]
        def where(x):
            for c, (s, o) in pos.items():
                if s <= x < s + L[c]: return c, (x - s if o == "+" else s + L[c] - 1 - x)
            return None
        with gzip.open(f"{d}/p.gz", "wt") as fh:
            for _ in range(n):
                x = rng.integers(0, tot); s = int(np.exp(rng.uniform(np.log(1e3), np.log(6e6)))); y = x + s
                if y >= tot or any(abs(x - j) < 500_000 or abs(y - j) < 500_000 for j in J): continue
                u, v = where(x), where(y)
                if u and v and (keep is None or keep(u[0], v[0])): fh.write(f"{u[0]}\t{u[1]}\t{v[0]}\t{v[1]}\n")
        open(f"{d}/fai", "w").writelines(f"{c}\t{l}\n" for c, l in L.items())
        open(f"{d}/g", "w").writelines([f"{c}\t{L[c]}\tgA\n" for c, _ in truth] + [f"{c}\t{L[c]}\tgB\n" for c in homolog])
        open(f"{d}/o", "w").writelines(["#group\trank\tchain\torientation\n"] + [f"gA\t{i+1}\t{c}\t{o}\n" for i, (c, o) in enumerate(start)]
                                       + [f"gB\t{i+1}\t{c}\t+\n" for i, c in enumerate(homolog)])
        open(f"{d}/links", "w").writelines(f"{x}+\t{y}-\t1\n" for x, y in zip(homolog, homolog[1:]))
        open(f"{d}/ab", "w").writelines(["#chain_a\tstart_a\tend_a\tchain_b\tstart_b\tend_b\tde\tstrand\n"]
                                        + [f"{x}\t0\t{L[x]}\t{y}\t0\t{L[y]}\t0.0\t{st}\n" for x, y, st in alleles])
        open(f"{d}/cal", "w").write("ratio_q10\t0.008\nratio_q50\t0.02\nratio_q90\t0.07\n")
        r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/fai", f"{d}/out", "--endLinks", f"{d}/links", "--linkBonus", "20000", "--minLen", "1000",
                "--minPairs", "1", "--orderIn", f"{d}/o", "--alleleBlocks", f"{d}/ab", "--calibration", f"{d}/cal", "--proposalsOut", f"{d}/prop",
                "--junctionsOut", f"{d}/junc", *extra)
        self.assertEqual(r.returncode, 0, r.stderr)
        P = [l.rstrip("\n").split("\t") for l in open(f"{d}/prop") if l[0] != "#"]
        return P, r.stderr
    def test_stage3_blind_homolog_order(self):
        # Hi-C is blind at every gA junction and a2/a3 carry almost no pairs: the homolog's run b1 b2 b3 b4 is proposed, and not applied
        with tempfile.TemporaryDirectory() as d:
            truth = [("a1", "+"), ("a2", "+"), ("a3", "+"), ("a4", "+")]
            P, err = self._stage3(d, truth, [("a1", "+"), ("a3", "+"), ("a2", "-"), ("a4", "+")], ["b1", "b2", "b3", "b4"],
                                  [(f"a{i}", f"b{i}", "+") for i in range(1, 5)], keep=lambda x, y: x == y or {x, y} <= {"a1", "a4"})
            self.assertEqual(len(P), 1, err); self.assertEqual(P[0][1], "no")
            to = P[0][7].split(); self.assertIn(to, (["run1+", "run3-", "run2+", "run4+"], ["run4-", "run2-", "run3+", "run1-"]), P[0])   # a1 a2 a3 a4
            self.assertEqual([l.split()[0] for l in open(f"{d}/out") if l[0] != "#"].count("gA"), 4)
    def test_stage3_never_moves_a_run_hic_can_see(self):
        # a2 is truly inverted on gA and every chain is informative; the homolog is collinear and would flip a2: the informativeness
        # gate keeps it, since Hi-C can see a2
        with tempfile.TemporaryDirectory() as d:
            truth = [("a1", "+"), ("a2", "-"), ("a3", "+")]
            P, err = self._stage3(d, truth, truth, ["b1", "b2", "b3"], [(f"a{i}", f"b{i}", "+") for i in range(1, 4)], extra=())
            self.assertEqual(P, [], err); self.assertIn("would move a run Hi-C can see", err)
    def test_stage3_no_ejection(self):
        # a2 is an insertion on gA (no allele) between a1 and a3, which the homolog joins directly: moving a2 to the end would join a1|a3
        # with support, but only by leaving a2 at a junction nothing supports, and a2's side gains nothing
        with tempfile.TemporaryDirectory() as d:
            truth = [("a1", "+"), ("a2", "+"), ("a3", "+")]
            P, err = self._stage3(d, truth, truth, ["b1", "b3"], [("a1", "b1", "+"), ("a3", "b3", "+")], keep=lambda x, y: x == y)
            self.assertEqual(P, [], err)
    def test_stage3_monotonic_breakable(self):
        # A junction with cross == 0 is breakable even in the old non-monotonic hole (e50 = 1.55, e90 = 5.4 >= 5, P(0|1.55) = 0.21 >= 0.2).
        # A junction with cross == 1 at e50 = 3.5 (e90 = 12.2 >= 5, e10 = 1.4 < 5) is NOT breakable.
        with tempfile.TemporaryDirectory() as d:
            L = {c: 2_000_000 for c in ("a1", "a2", "a3", "b1", "b2", "b3")}
            open(f"{d}/fai", "w").writelines(f"{c}\t{l}\n" for c, l in L.items())
            open(f"{d}/g", "w").writelines([f"a{i}\t2000000\tgA\n" for i in (1, 2, 3)] + [f"b{i}\t2000000\tgB\n" for i in (1, 2, 3)])
            open(f"{d}/o", "w").write("#group\trank\tchain\torientation\ngA\t1\ta1\t+\ngA\t2\ta2\t-\ngA\t3\ta3\t+\n"
                                      "gB\t1\tb1\t+\ngB\t2\tb2\t+\ngB\t3\tb3\t+\n")
            open(f"{d}/links", "w").write("b1+\tb2-\t1\nb2+\tb3-\t1\n")
            open(f"{d}/ab", "w").writelines(["#h\n"] + [f"a{i}\t0\t2000000\tb{i}\t0\t2000000\t0.0\t+\n" for i in (1, 2, 3)])
            open(f"{d}/cal", "w").write("ratio_q10\t0.008\nratio_q50\t0.02\nratio_q90\t0.07\n")
            # Case 1: 78 self pairs in each 500 kb end window -> e50 = 1.56, e90 = 5.46 >= 5; cross = 0 -> breakable, flips a2
            with gzip.open(f"{d}/p1.gz", "wt") as fh:
                for c in ("a1", "a2", "a3"):
                    for pos in (100_000, 1_900_000):
                        for k in range(78): fh.write(f"{c}\t{pos}\t{c}\t{pos + 1000 + k}\n")
            r = run("hic_order.py", f"{d}/g", f"{d}/p1.gz", f"{d}/fai", f"{d}/out1", "--endLinks", f"{d}/links", "--linkBonus", "20000",
                    "--minLen", "1000", "--minPairs", "1", "--orderIn", f"{d}/o", "--alleleBlocks", f"{d}/ab", "--maxInformative", "1.01", "--calibration", f"{d}/cal", "--proposalsOut", f"{d}/prop1")
            self.assertEqual(r.returncode, 0, r.stderr)
            P1 = [l.rstrip("\n").split("\t") for l in open(f"{d}/prop1") if l[0] != "#"]
            self.assertEqual(len(P1), 1, r.stderr)
            # Case 2: 175 self pairs per end window -> e50 = 3.5, e90 = 12.25, e10 = 1.4; 1 cross pair on a1|a2- -> NOT breakable
            with gzip.open(f"{d}/p2.gz", "wt") as fh:
                for c in ("a1", "a2", "a3"):
                    for pos in (100_000, 1_900_000):
                        for k in range(175): fh.write(f"{c}\t{pos}\t{c}\t{pos + 1000 + k}\n")
                fh.write("a1\t1900000\ta2\t1900000\n")
            r = run("hic_order.py", f"{d}/g", f"{d}/p2.gz", f"{d}/fai", f"{d}/out2", "--endLinks", f"{d}/links", "--linkBonus", "20000",
                    "--minLen", "1000", "--minPairs", "1", "--orderIn", f"{d}/o", "--alleleBlocks", f"{d}/ab", "--maxInformative", "1.01", "--calibration", f"{d}/cal", "--proposalsOut", f"{d}/prop2")
            self.assertEqual(r.returncode, 0, r.stderr)
            P2 = [l.rstrip("\n").split("\t") for l in open(f"{d}/prop2") if l[0] != "#"]
            self.assertEqual(P2, [], r.stderr)
            # Case 3: high-depth junction with cross = 220 (> 170! float limit) and e10 >= 5 must not overflow pcdf
            with gzip.open(f"{d}/p3.gz", "wt") as fh:
                for c in ("a1", "a2", "a3"):
                    for pos in (100_000, 1_900_000):
                        for k in range(700): fh.write(f"{c}\t{pos}\t{c}\t{pos + 1000 + k}\n")
                for k in range(220): fh.write(f"a1\t1900000\ta2\t{1900000 + k}\n")
            r = run("hic_order.py", f"{d}/g", f"{d}/p3.gz", f"{d}/fai", f"{d}/out3", "--endLinks", f"{d}/links", "--linkBonus", "20000",
                    "--minLen", "1000", "--minPairs", "1", "--orderIn", f"{d}/o", "--alleleBlocks", f"{d}/ab", "--maxInformative", "1.01", "--calibration", f"{d}/cal", "--proposalsOut", f"{d}/prop3")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual([l for l in open(f"{d}/prop3") if l[0] != "#"], [], r.stderr)
    def test_stage3_lowinfo_nolift_not_blocking(self):
        # A tiny (< 500 kb) low-info nolift chain placed between two blind runs must not block fixing them; a >= 500 kb one still does.
        for low_len, want_prop in ((100_000, 1), (600_000, 0)):
            with tempfile.TemporaryDirectory() as d:
                L = {"a1": 2_000_000, "a2": 2_000_000, "low": low_len, "a3": 2_000_000, "b1": 2_000_000, "b2": 2_000_000, "b3": 2_000_000}
                open(f"{d}/fai", "w").writelines(f"{c}\t{l}\n" for c, l in L.items())
                open(f"{d}/g", "w").writelines([f"{c}\t{L[c]}\tgA\n" for c in ("a1", "a2", "low", "a3")] + [f"b{i}\t2000000\tgB\n" for i in (1, 2, 3)])
                open(f"{d}/o", "w").write("#group\trank\tchain\torientation\ngA\t1\ta2\t-\ngA\t2\tlow\t+\ngA\t3\ta1\t+\ngA\t4\ta3\t+\n"
                                          "gB\t1\tb1\t+\ngB\t2\tb2\t+\ngB\t3\tb3\t+\n")
                open(f"{d}/links", "w").write("b1+\tb2-\t1\nb2+\tb3-\t1\n")
                open(f"{d}/ab", "w").writelines(["#h\n"] + [f"a{i}\t0\t2000000\tb{i}\t0\t2000000\t0.0\t+\n" for i in (1, 2, 3)])
                open(f"{d}/cal", "w").write("ratio_q10\t0.008\nratio_q50\t0.02\nratio_q90\t0.07\n")
                open(f"{d}/st", "w").write("#chain\tlength\twithin_per_mb\n" + "".join(f"{c}\t{L[c]}\t{50 if c == 'low' else 1000}\n" for c in L))
                with gzip.open(f"{d}/p.gz", "wt") as fh:
                    for k in range(500): fh.write(f"a3\t{600_000 + k}\ta3\t{700_000 + k}\n")
                r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/fai", f"{d}/out", "--endLinks", f"{d}/links", "--linkBonus", "20000",
                        "--minLen", "1000", "--minPairs", "1", "--stats", f"{d}/st", "--minWithin", "300", "--orderIn", f"{d}/o",
                        "--alleleBlocks", f"{d}/ab", "--maxInformative", "1.01", "--calibration", f"{d}/cal", "--proposalsOut", f"{d}/prop")
                self.assertEqual(r.returncode, 0, r.stderr)
                P = [l for l in open(f"{d}/prop") if l[0] != "#"]
                self.assertEqual(len(P), want_prop, (low_len, r.stderr))
    def test_stage3_ploidy3_interrupted_run_contradiction(self):
        # Triploid (gA, gB, gC): gB joins b1-b2 in one run; gC has c1 joined to 3 Mb cX in run 1 and c2 in separate run 2.
        # Even though c1 and c2 are in different runs on gC, gC continues > homMaxDist past c1+, so gC contradicts a1+|a2-.
        with tempfile.TemporaryDirectory() as d:
            L = {"a1": 2_000_000, "a2": 2_000_000, "b1": 2_000_000, "b2": 2_000_000, "c1": 2_000_000, "cX": 3_000_000, "c2": 2_000_000}
            open(f"{d}/fai", "w").writelines(f"{c}\t{l}\n" for c, l in L.items())
            open(f"{d}/g", "w").write("a1\t2000000\tgA\na2\t2000000\tgA\nb1\t2000000\tgB\nb2\t2000000\tgB\nc1\t2000000\tgC\ncX\t3000000\tgC\nc2\t2000000\tgC\n")
            open(f"{d}/o", "w").write("#group\trank\tchain\torientation\ngA\t1\ta1\t+\ngA\t2\ta2\t-\n"
                                      "gB\t1\tb1\t+\ngB\t2\tb2\t+\ngC\t1\tc1\t+\ngC\t2\tcX\t+\ngC\t3\tc2\t+\n")
            open(f"{d}/links", "w").write("b1+\tb2-\t1\nc1+\tcX-\t1\n")
            open(f"{d}/ab", "w").write("#h\na1\t0\t2000000\tb1\t0\t2000000\t0.0\t+\na2\t0\t2000000\tb2\t0\t2000000\t0.0\t+\n"
                                       "a1\t0\t2000000\tc1\t0\t2000000\t0.0\t+\na2\t0\t2000000\tc2\t0\t2000000\t0.0\t+\n")
            open(f"{d}/cal", "w").write("ratio_q10\t0.008\nratio_q50\t0.02\nratio_q90\t0.07\n")
            with gzip.open(f"{d}/p.gz", "wt") as fh:
                for k in range(200): fh.write(f"a1\t{600_000 + k}\ta1\t{700_000 + k}\n")
            r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/fai", f"{d}/out", "--endLinks", f"{d}/links", "--linkBonus", "20000",
                    "--minLen", "1000", "--minPairs", "1", "--orderIn", f"{d}/o", "--alleleBlocks", f"{d}/ab", "--maxInformative", "1.01", "--calibration", f"{d}/cal",
                    "--proposalsOut", f"{d}/prop", "--junctionsOut", f"{d}/junc")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual([l for l in open(f"{d}/prop") if l[0] != "#"], [], r.stderr)
    def test_hic_calibrate_ratio(self):
        # one graph-linked junction (a1|a2) with 200 self pairs in each 500 kb window and 20 across it: ratio 20 / sqrt(200 * 200) = 0.1;
        # the unlinked junction a2|a3 and pairs outside the windows are not counted
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/fai", "w").write("a1\t2000000\na2\t2000000\na3\t2000000\n")
            open(f"{d}/o", "w").write("#h\ng1\t1\ta1\t+\ng1\t2\ta2\t+\ng1\t3\ta3\t+\n")
            open(f"{d}/lk", "w").write("a1+\ta2-\tdirect\n")
            with gzip.open(f"{d}/p.gz", "wt") as fh:
                for i in range(200): fh.write(f"a1\t{1_600_000 + i * 1000}\ta1\t{1_700_000 + i * 1000}\n")
                for i in range(200): fh.write(f"a2\t{100_000 + i * 1000}\ta2\t{200_000 + i * 1000}\n")
                for i in range(20): fh.write(f"a1\t{1_800_000 + i * 1000}\ta2\t{100_000 + i * 1000}\n")
                for i in range(50): fh.write(f"a2\t{1_900_000}\ta3\t{100_000}\n")
                for i in range(50): fh.write(f"a1\t{100_000}\ta1\t{200_000}\n")
            r = run("hic_calibrate.py", f"{d}/o", f"{d}/p.gz", f"{d}/fai", f"{d}/lk", f"{d}/cal")
            self.assertEqual(r.returncode, 0, r.stderr)
            cal = {l.split("\t")[0]: float(l.split("\t")[1]) for l in open(f"{d}/cal")}
            self.assertEqual(cal["linked_junctions"], 1); self.assertAlmostEqual(cal["ratio_q50"], 0.1, places=4)
    def test_build_curated_overlap(self):
        # A ends with the 30 bp that B starts with, and the graph has no link: overlap:30 joins them with no gap, a wrong length does not
        import random; random.seed(1); q = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        x, sh, y = q(70), q(30), q(70)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/u.fa", "w").write(f">uA\n{x + sh}\n>uB\n{sh + y}\n")
            open(f"{d}/c.agp", "w").write("A\t1\t100\t1\tW\tuA\t1\t100\t+\nB\t1\t100\t1\tW\tuB\t1\t100\t+\n")
            open(f"{d}/o.tsv", "w").write("#h\ng1\t1\tA\t+\t.\t.\t.\t0\ng1\t2\tB\t+\t.\t.\t.\t0\n")
            open(f"{d}/l.tsv", "w").write("#h\n"); open(f"{d}/ch.tsv", "w").write("#h\n")
            open(f"{d}/s.tsv", "w").write("A\t100\t1000\nB\t100\t1000\n"); open(f"{d}/n.tsv", "w").write("g1\tchr1\tkeep\n")
            args = ["--order", f"{d}/o.tsv", "--agp", f"{d}/c.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv", "--stats", f"{d}/s.tsv",
                    "--names", f"{d}/n.tsv", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", "--curated", f"{d}/cur.tsv"]
            for n, want in ((30, x + sh + y), (31, x + sh + "N" * 100 + sh + y)):
                open(f"{d}/cur.tsv", "w").write(f"#h\nA+\tB-\toverlap:{n}\treason\n")
                o = run("build_scaffolds.py", *args)
                self.assertEqual(o.returncode, 0, o.stderr)
                self.assertEqual(open(f"{d}/b.fasta").read().split("\n")[1], want)
    def test_build_tail_chain_placed_once(self):
        # A's accepted tail runs to S then T; T is also in g2's order (a later rescue placed it): the tail is cut before T, so T is placed once
        import random; random.seed(3); q = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        with tempfile.TemporaryDirectory() as d:
            U = {c: q(100) for c in "AST"}
            open(f"{d}/u.fa", "w").write("".join(f">u{c}\n{x}\n" for c, x in U.items()))
            open(f"{d}/c.agp", "w").write("".join(f"{c}\t1\t100\t1\tW\tu{c}\t1\t100\t+\n" for c in "AST"))
            open(f"{d}/o.tsv", "w").write("#h\ng1\t1\tA\t+\t.\t.\t.\t0\ng2\t1\tT\t+\t.\t.\t.\t0\n")
            open(f"{d}/l.tsv", "w").write("#h\n"); open(f"{d}/ch.tsv", "w").write("#h\n")
            open(f"{d}/s.tsv", "w").write("A\t100\t1000\nS\t100\t1000\nT\t100\t1000\n"); open(f"{d}/n.tsv", "w").write("g1\tchr1_h1\tkeep\ng2\tchr1_h2\tkeep\n")
            open(f"{d}/t.tsv", "w").write("#end\tgroup\tpath\tlabel\tpairs\tbp\nA+\tg1\tS+,T+\tarbitrary\t0\t200\n")
            o = run("build_scaffolds.py", "--order", f"{d}/o.tsv", "--agp", f"{d}/c.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv",
                    "--stats", f"{d}/s.tsv", "--names", f"{d}/n.tsv", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", "--tails", f"{d}/t.tsv")
            self.assertEqual(o.returncode, 0, o.stderr); self.assertIn("tail at A+: T is placed by the order, tail cut to 1 of 2 chains", o.stdout)
            F = dict(zip(*[iter(x.lstrip(">") for x in open(f"{d}/b.fasta").read().split("\n") if x)] * 2))
            self.assertEqual((F["chr1_h1"], F["chr1_h2"]), (U["A"] + U["S"], U["T"]))
    def test_build_homolog_gap_evidence(self):
        # two Hi-C gaps; the one an accepted stage 3 proposal created (order_homolog_junctions.tsv) is written with linkage evidence
        # unspecified, the other stays proximity_ligation
        import random; random.seed(2); q = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/u.fa", "w").write("".join(f">u{c}\n{q(100)}\n" for c in "ABC"))
            open(f"{d}/c.agp", "w").write("".join(f"{c}\t1\t100\t1\tW\tu{c}\t1\t100\t+\n" for c in "ABC"))
            open(f"{d}/o.tsv", "w").write("#h\ng1\t1\tA\t+\t.\t.\t.\t0\ng1\t2\tB\t+\t.\t.\t.\t0\ng1\t3\tC\t+\t.\t.\t.\t0\n")
            open(f"{d}/l.tsv", "w").write("#h\n"); open(f"{d}/ch.tsv", "w").write("#h\n")
            open(f"{d}/s.tsv", "w").write("A\t100\t1000\nB\t100\t1000\nC\t100\t1000\n"); open(f"{d}/n.tsv", "w").write("g1\tchr1_h1\tkeep\n")
            open(f"{d}/hj.tsv", "w").write("#group\tleft_end\tright_end\treason\ng1\tB+\tC-\tD09: stage 3 proposal\n")
            o = run("build_scaffolds.py", "--order", f"{d}/o.tsv", "--agp", f"{d}/c.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv",
                    "--stats", f"{d}/s.tsv", "--names", f"{d}/n.tsv", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", "--homologJunctions", f"{d}/hj.tsv")
            self.assertEqual(o.returncode, 0, o.stderr)
            ev = [l.rstrip("\n").split("\t")[8] for l in open(f"{d}/b.agp") if l[0] != "#" and l.split("\t")[4] == "U"]
            self.assertEqual(ev, ["proximity_ligation", "unspecified"])
            # the builder leaves a chain out between two homolog-set ends: the gap that remains is still the homologs'
            open(f"{d}/hj.tsv", "w").write("#group\tleft_end\tright_end\treason\ng1\tA+\tX-\tD09\n")
            o = run("build_scaffolds.py", "--order", f"{d}/o.tsv", "--agp", f"{d}/c.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv",
                    "--stats", f"{d}/s.tsv", "--names", f"{d}/n.tsv", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", "--homologJunctions", f"{d}/hj.tsv")
            ev = [l.rstrip("\n").split("\t")[8] for l in open(f"{d}/b.agp") if l[0] != "#" and l.split("\t")[4] == "U"]
            self.assertEqual(ev, ["unspecified", "proximity_ligation"])
    def test_homolog_direction(self):
        # u1 and u2 align forward (unitig strand +), but u2 lies reversed in s_h2: s_h2 is written in reverse against s_h1
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/a.agp", "w").write("s_h1\t1\t50000\t1\tW\tu1\t1\t50000\t+\ns_h2\t1\t50000\t1\tW\tu2\t1\t50000\t-\n"
                                       "t_h1\t1\t50000\t1\tW\tu3\t1\t50000\t+\nt_h2\t1\t50000\t1\tW\tu4\t1\t50000\t+\n")
            with gzip.open(f"{d}/p.paf.gz", "wt") as o:
                o.write("u1\t50000\t0\t40000\t+\tu2\t50000\t0\t40000\t39000\t40000\t60\n")
                o.write("u3\t50000\t0\t40000\t+\tu4\t50000\t0\t40000\t39000\t40000\t60\n")
            o = run("review/homolog_direction.py", f"{d}/a.agp", f"{d}/p.paf.gz", f"{d}/o.tsv")
            self.assertEqual(o.returncode, 0, o.stderr)
            R = {l.split("\t")[0]: l.rstrip("\n").split("\t")[4] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            self.assertEqual(R, {"s_h2": "inverted", "t_h2": "forward"})
    def test_stable_key(self):
        # a renumbered chain keeps its key; copies keep their suffix; a chain missing from the AGP falls back to its name
        sys.path.insert(0, f"{R}/scripts"); import chainlib
        P = {"chain0007": [("utg9", "+"), ("utg2", "-")], "chain8001": [("utg5", "+")]}
        Q = {"chain0012": [("utg9", "+"), ("utg2", "-")], "chain8003": [("utg5", "+")]}
        self.assertEqual(chainlib.stable_key(P, "chain0007.g05"), chainlib.stable_key(Q, "chain0012.g05"))
        self.assertEqual(chainlib.stable_path(P, ["chain8001+", "chain0007-"]), chainlib.stable_path(Q, ["chain8003+", "chain0012-"]))
        self.assertEqual(chainlib.stable_key(P, "chainX"), (("chainX",), ""))
    def rescue_fixture(self, d, L, groups, rescued, unique, alleles="", blocks=""):
        """chromosome c1 with groups g1 (a1) and g2 (a2); rescued and unique pairs as {chain: [(partner, n)]}"""
        open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{n}\t{groups.get(c, 'unassigned')}\n" for c, n in L.items()))
        open(f"{d}/g.chroms.tsv", "w").write("#group\tchrom\ng1\tc1\ng2\tc1\n")
        for f, P in (("r", rescued), ("u", unique)):
            with gzip.open(f"{d}/{f}.tsv.gz", "wt") as o:
                for c, v in P.items():
                    for y, n in v: o.write(f"{c}\t1\t{y}\t1\n" * n)
        open(f"{d}/al.tsv", "w").write("#chain_a\tchain_b\tbp_a\tbp_b\tmedian_de\tblocks\n" + alleles)
        open(f"{d}/rep.tsv", "w").write("#h\n" + "".join(f"{c}\t{n}\t0.0\n" for c, n in L.items()))
        open(f"{d}/b.tsv", "w").write("#chain_a\tstart_a\tend_a\tchain_b\tstart_b\tend_b\tde\tstrand\n" + blocks)
        r = run("rescue/rescue_groups.py", f"{d}/g", f"{d}/r.tsv.gz", f"{d}/u.tsv.gz", f"{d}/al.tsv", f"{d}/rep.tsv", "--blocks", f"{d}/b.tsv")
        self.assertEqual(r.returncode, 0, r.stderr)
        return {l.split("\t")[0]: tuple(l.split("\t")[3:5]) for l in open(f"{d}/g.rescued.tsv") if l[0] != "#"}
    def test_rescue_short_allele(self):
        # s1 (30 kb) and s2 (40 kb) are identical over 30 kb, under --minConflict, and both have unique Hi-C to g1. The allele floor of
        # 0.8 x the shorter chain makes them alleles, so s1 goes to g2 (call allele); with the fixed 50 kb floor both went to g1.
        L = {"a1": 2000000, "a2": 2000000, "s1": 30000, "s2": 40000}
        R = {c: [("a1", 10), ("a2", 10)] for c in ("s1", "s2")}; U = {c: [("a1", 30)] for c in ("s1", "s2")}
        with tempfile.TemporaryDirectory() as d:
            C = self.rescue_fixture(d, L, {"a1": "g1", "a2": "g2"}, R, U, alleles="s1\ts2\t30000\t30000\t0.0\t1\n")
            self.assertEqual(C["s2"], ("g1", "hic")); self.assertEqual(C["s1"], ("g2", "allele"))
    def test_rescue_shared_cover(self):
        # x (80 kb) is a de 0 interior copy of the shared chain sh: sequence every group holds, so redundant. At de 0.01 it is an allele-
        # like near-copy and is placed; a dovetail with sh (not in --blocks) never counts.
        L = {"a1": 2000000, "a2": 2000000, "sh": 500000, "x": 80000}
        R = {"x": [("a1", 10), ("a2", 10)]}
        for de, want in (("0.0", ("unassigned", "redundant")), ("0.01", None)):
            with tempfile.TemporaryDirectory() as d:
                C = self.rescue_fixture(d, L, {"a1": "g1", "a2": "g2", "sh": "shared"}, R, {}, blocks=f"x\t0\t80000\tsh\t100000\t180000\t{de}\t+\n")
                if want: self.assertEqual(C["x"], want)
                else: self.assertIn(C["x"][0], ("g1", "g2"))
    def test_group_copies(self):
        # c (60 kb) is a de 0 copy of b in g1: listed. e is a copy of b but in g2: not listed. f copies b at de 0.01: not listed.
        # s.g1 is a shared copy whose base chain s holds c2 in g1; the shorter of an equal pair is chosen by name.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\nb\t500000\tg1\nc\t60000\tg1\ne\t60000\tg2\nf\t60000\tg1\ns.g1\t300000\tg1\ns.g2\t300000\tg2\nc2\t50000\tg1\n")
            open(f"{d}/b.tsv", "w").write("#h\nc\t0\t60000\tb\t1000\t61000\t0.0\t+\ne\t0\t60000\tb\t1000\t61000\t0.0\t+\nf\t0\t60000\tb\t1000\t61000\t0.01\t+\nc2\t0\t45000\ts\t0\t45000\t0.001\t-\n")
            r = run("review/group_copies.py", f"{d}/g.tsv", f"{d}/b.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            got = sorted((l.split("\t")[0], l.split("\t")[3], l.split("\t")[5]) for l in r.stdout.splitlines() if l[0] != "#")
            self.assertEqual(got, [("c", "b", "g1"), ("c2", "s", "g1")])
    def test_clip_blocks(self):
        # random alignments cut to random kept ranges, on both strands and orientations, against a base-by-base walk
        import random; sys.path.insert(0, f"{R}/scripts"); import chainlib
        rnd = random.Random(3); n = 0
        for _ in range(1500):
            ops = [(rnd.randint(1, 30), "MID"[k % 2 and rnd.choice((1, 2))]) for k in range(rnd.choice((1, 3, 5, 7)))]
            ql = sum(k for k, o in ops if o in "MI"); tl = sum(k for k, o in ops if o in "MD"); qs, ts = rnd.randint(0, 9), rnd.randint(0, 9); Q, T_ = qs + ql + 5, ts + tl + 5
            a, u = rnd.randint(0, Q - 2), rnd.randint(0, T_ - 2); b, v = rnd.randint(a + 1, Q), rnd.randint(u + 1, T_); sd, o1, o2 = (rnd.choice("+-") for _ in range(3))
            P = {"q": [("A", 100, a, b, o1)], "t": [("B", 200, u, v, o2)]}; f = ["q", Q, qs, qs + ql, sd, "t", T_, ts, ts + tl, 0, 0, 60, "cg:Z:" + "".join(f"{k}{o}" for k, o in ops)]
            x, y = (qs if sd == "+" else qs + ql - 1), ts; hit = []
            for k, o in ops:
                for _ in range(k):
                    if o == "M" and a <= x < b and u <= y < v: hit.append((x, y))
                    if o in "MI": x += 1 if sd == "+" else -1
                    if o in "MD": y += 1
            got = chainlib.clip_blocks(P, [str(z) for z in f])
            if a <= qs and qs + ql <= b and u <= ts and ts + tl <= v: hit = [(qs, ts), (qs + ql - 1, ts + tl - 1)]
            if not hit: self.assertEqual(got, []); continue
            n += 1; L = lambda z, s, g, h, o: (s + min(z) - g, s + max(z) + 1 - g) if o == "+" else (s + h - max(z) - 1, s + h - min(z))
            self.assertEqual(got, [("A", *L([h[0] for h in hit], 100, a, b, o1), "B", *L([h[1] for h in hit], 200, u, v, o2), sd if o1 == o2 else "-+"[sd == "-"], 0, 0)])
        self.assertGreater(n, 500)
    def test_groups_of_shared_copies(self):
        # a chromosome whose haplotypes are both collapsed has two groups with no chain of their own: they count, and are named
        sys.path.insert(0, R); from agentssembler import report as rp
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/10_groups"); w = lambda n, t: open(f"{d}/10_groups/{n}", "w").write(t)
            w("groups.tsv", "#c\ta\tb\na\t9000000\tg01\nb\t8000000\tg02\ns\t9000000\tshared\nt\t9000000\tshared\n"); w("groups.chroms.tsv", "g01\tc0\ng02\tc0\ng03\tc1\ng04\tc1\n"); w("groups.shared.tsv", "#c\ns\t9000000\tc1\nt\t9000000\tunassigned\n")
            c = dict(chromosomes=2, ploidy=2, sample="x"); out, al = rp.r_group(d, c, dict(group_method="cluster")); self.assertIn("Groups: 4 of 4 (g03, g04 hold copies", out[0]); self.assertFalse([x for x in al if "expected" in x], al)
            w("groups.shared.tsv", "#c\ns\t9000000\tc0\n"); out, al = rp.r_group(d, c, dict(group_method="cluster")); self.assertTrue(al[0].startswith("2 groups, 4 expected"), al)
    def test_placed_copies(self):
        # s1: u1 | u2 u3 | gap | u4. u2 and u3 are two chains that together copy u1 (a mosaic):
        # 33x + 33x at --hap 66 is one copy. s2: u5 and u6 are alike at full depth: two copies. s3: u7's end and u8's start, across a gap: one
        # overlap written twice. u9 copies u1 on another scaffold: not listed.
        with tempfile.TemporaryDirectory() as d:
            A = [("s1", "u1", 1, 60000), ("s1", "u2", 1, 30000), ("s1", "u3", 1, 30000), ("s1", None, 0, 100), ("s1", "u4", 1, 50000), ("s2", "u5", 1, 40000), ("s2", "u6", 1, 40000),
                 ("s3", "u7", 1, 80000), ("s3", None, 0, 100), ("s3", "u8", 1, 80000), ("s4", "u9", 1, 60000)]; at = {}; L = []
            for s, u, x, y in A:
                n = y - x + 1 if u else y; p = at.get(s, 0); at[s] = p + n; L.append(f"{s}\t{p + 1}\t{p + n}\t1\t" + (f"W\t{u}\t{x}\t{y}\t+\n" if u else f"U\t{n}\tscaffold\tyes\tproximity_ligation\n"))
            open(f"{d}/a.agp", "w").write("".join(L)); depth = dict(u1=33, u2=33, u3=33, u4=66, u5=66, u6=66, u7=33, u8=33, u9=66)
            open(f"{d}/c.agp", "w").write("".join(f"c{u}\t1\t{y}\t1\tW\t{u}\t1\t{y}\t+\n" for _, u, x, y in A if u))
            open(f"{d}/w.tsv", "w").write("#h\n" + "".join(f"c{u}\t{k}\t{k + 10000}\t{depth[u]}\t0\t0\n" for _, u, x, y in A if u for k in range(0, y, 10000)))
            aln = lambda q, qs, qe, t, ts, te: f"{q}\t90000\t{qs}\t{qe}\t+\t{t}\t90000\t{ts}\t{te}\t{qe - qs}\t{qe - qs}\t60\tde:f:0.001\tcg:Z:{qe - qs}M\n"
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write(aln("u1", 0, 30000, "u2", 0, 30000) + aln("u1", 30000, 60000, "u3", 0, 30000) + aln("u5", 0, 40000, "u6", 0, 40000) + aln("u7", 50000, 80000, "u8", 0, 30000) + aln("u1", 0, 60000, "u9", 0, 60000))
            r = run("review/placed_copies.py", f"{d}/a.agp", f"{d}/p.gz", f"{d}/c.agp", f"{d}/w.tsv", "--hap", "66"); self.assertEqual(r.returncode, 0, r.stderr)
            got = sorted((s[0], int(s[6]), s[12], s[13], s[15]) for s in (l.split("\t") for l in r.stdout.splitlines()) if s[0][0] != "#")
            self.assertEqual(got, [("s1", 60000, "0", "one_copy", "cu2,cu3"), ("s2", 40000, "0", "two_copies", "cu6"), ("s3", 30000, "gap", "one_copy", "cu8")])
            sys.path.insert(0, R); from agentssembler.report import placed_copies_report as rep
            os.makedirs(f"{d}/x"); open(f"{d}/x/t.tsv", "w").write(r.stdout)
            out, al = rep(d, {"ploidy": 1}, "x/t.tsv"); self.assertIn(": 1, ", out[0]); self.assertIn("1 stretch is written twice", al[0]); self.assertNotIn("s3", al[0])
            self.assertIn("2 stretches are", rep(d, {"ploidy": 1}, "x/t.tsv", final=True)[1][0]); self.assertEqual(rep(d, {"ploidy": 2}, "x/t.tsv"), ([], []))
    def test_inward_telomeres(self):
        sys.path.insert(0, R); from agentssembler.report import inward_telomeres
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/t.tsv", "w").write("#chain\tlength\ta\tb\tcall\nt1\t1\t.\t.\tT-\nt2\t1\t.\t.\t-T\n")
            row = lambda g, k, c, o: f"{g}\t{k}\t{c}\t{o}\t1\t1\t0\t0\tno\n"
            # g1: t1+ first (telomere out), t2+ last (out): no alarm. g2: t1- in the middle faces x: alarm with 1 chain beyond.
            open(f"{d}/o.tsv", "w").write("#h\n" + row("g1", 1, "t1", "+") + row("g1", 2, "x", "+") + row("g1", 3, "t2", "+")
                                          + row("g2", 1, "y", "+") + row("g2", 2, "t1", "-") + row("g2", 3, "x", "+") + row("g2", ".", "t2", "+"))
            self.assertEqual(inward_telomeres(f"{d}/o.tsv", f"{d}/t.tsv"), [("g2", "t1-", 1)])
    def test_order_edit_check(self):
        # the search joins a+ b+ c+ by links a+/b- and b+/c-. The edit writes b- (one character): both links lost, and both
        # neighbours of b named as joined at the wrong ends. Unplacing c instead loses its link only to an unplaced chain.
        with tempfile.TemporaryDirectory() as d:
            row = lambda c, o, k: f"g1\t{k}\t{c}\t{o}\t100000\t1\t0\t0\tno\n"
            open(f"{d}/raw.tsv", "w").write("#h\n" + row("a", "+", 1) + row("b", "+", 2) + row("c", "+", 3))
            open(f"{d}/l.tsv", "w").write("a+\tb-\tdirect\nb+\tc-\tdirect\n")
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na\t100000\tg1\nb\t100000\tg1\nc\t100000\tg1\n")
            for fin, lost, wrong, lu, same in (([("a", "+"), ("b", "-"), ("c", "+")], "a+/b-,b+/c-", 2, ".", "yes"), ([("a", "+"), ("b", "+")], ".", 0, "b+/c-", "raw_less_unplaced")):
                open(f"{d}/fin.tsv", "w").write("#h\n" + "".join(row(c, o, k + 1) for k, (c, o) in enumerate(fin)))
                r = run("review/order_edit_check.py", f"{d}/raw.tsv", f"{d}/fin.tsv", f"{d}/l.tsv", f"{d}/g.tsv", f"{d}/x"); self.assertEqual(r.returncode, 0, r.stderr)
                v = [l.rstrip("\n").split("\t") for l in open(f"{d}/x.tsv") if l[0] != "#"][0]
                self.assertEqual((v[3], v[6], len(v[8].split(";")) if v[8] != "." else 0, v[9]), (same, lost, wrong, lu))
                self.assertEqual(sum(1 for _ in open(f"{d}/x.orders.tsv")), 2)
    def test_score_orders(self):
        # --scoreOrders: an order that honours the link scores linkBonus more in priors than one that does not
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na\t100000\tg1\nb\t100000\tg1\n")
            open(f"{d}/f.fai", "w").write("a\t100000\nb\t100000\n")
            with gzip.open(f"{d}/p.tsv.gz", "wt") as o:
                for i in range(200): o.write(f"a\t{i * 400}\ta\t{i * 400 + 5000}\nb\t{i * 400}\tb\t{i * 400 + 3000}\na\t{99000 - i}\tb\t{1000 + i}\n")
            open(f"{d}/l.tsv", "w").write("a+\tb-\tdirect\n")
            open(f"{d}/o.tsv", "w").write("good\tg1\ta+,b+\nbad\tg1\ta+,b-\n")
            r = run("hic_order.py", f"{d}/g.tsv", f"{d}/p.tsv.gz", f"{d}/f.fai", f"{d}/s.tsv", "--endLinks", f"{d}/l.tsv", "--linkBonus", "20000", "--scoreOrders", f"{d}/o.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            S = {l.split("\t")[0]: [float(x) for x in l.rstrip("\n").split("\t")[3:]] for l in open(f"{d}/s.tsv") if l[0] != "#"}
            self.assertEqual(S["good"][1] - S["bad"][1], 20000.0); self.assertGreater(S["good"][2], S["bad"][2])
    @unittest.skipUnless((os.environ.get("MINIMAP2") or shutil.which("minimap2")) and shutil.which("samtools"), "needs minimap2 and samtools")
    def test_audit_short_trim(self):
        # a 150 bp trim whose sequence is in the kept flank: found with -x sr (trim cover 1), where asm20 found nothing
        import random; random.seed(3); mm = os.environ.get("MINIMAP2") or shutil.which("minimap2")
        X = "".join(random.choice("ACGT") for _ in range(30000)); Y = "".join(random.choice("ACGT") for _ in range(30000))
        with tempfile.TemporaryDirectory() as d:
            pre = X + "N" * 100 + X[-1000:-850] + Y   # gap at 30000; the right side starts with the trimmed 150 bp, a copy from the left flank
            open(f"{d}/pre.fa", "w").write(">s1\n" + pre + "\n"); subprocess.run(["samtools", "faidx", f"{d}/pre.fa"], check=True)
            open(f"{d}/a.agp", "w").write("s1\t1\t30000\t1\tW\tuL\t1\t30000\t+\ns1\t30001\t60000\t2\tW\tuR\t1\t30000\t+\n")
            open(f"{d}/r.tsv", "w").write("#gap_id\tleft\tright\tfilled\tmethod\ttrim_left\ttrim_right\tfill_bp\ns1:30001\tuL+\tuR+\tyes\treads_overlap\t0\t150\t0\n")
            with gzip.open(f"{d}/p.paf.gz", "wt") as o: o.write("")
            r = run("rawreads/audit_joins.py", "--agp", f"{d}/a.agp", "--paf", f"{d}/p.paf.gz", "--report", f"raw={d}/r.tsv,{d}/pre.fa", "--minimap2", mm, "--hapDepth", "30", "--out", f"{d}/o.tsv")
            self.assertEqual(r.returncode, 0, r.stderr)
            v = [l.rstrip("\n").split("\t") for l in open(f"{d}/o.tsv") if l[0] != "#"][0]
            self.assertEqual(v[16], "1.0"); self.assertNotIn("trim_has_no_copy", v[18])
    def test_shared_pair_weight(self):
        # a and b are shared (copies .g1 and .g2): their pairs score at half weight with --sharedPairWeight 0.5; c is not a copy
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na.g1\t100000\tg1\nb.g1\t100000\tg1\nc\t100000\tg1\na.g2\t100000\tg2\nb.g2\t100000\tg2\n")
            open(f"{d}/f.fai", "w").write("".join(f"{x}\t100000\n" for x in ("a.g1", "b.g1", "c", "a.g2", "b.g2")))
            with gzip.open(f"{d}/p.tsv.gz", "wt") as o:
                for i in range(200): o.write(f"c\t{i * 400}\tc\t{i * 400 + 5000}\na.g1\t{99000 - i}\tb.g1\t{1000 + i}\n")
            open(f"{d}/o.tsv", "w").write("x\tg1\ta.g1+,b.g1+\n")
            S = {}
            for wt in ("1", "0.5"):
                r = run("hic_order.py", f"{d}/g.tsv", f"{d}/p.tsv.gz", f"{d}/f.fai", f"{d}/s.tsv", "--sharedPairWeight", wt, "--scoreOrders", f"{d}/o.tsv")
                self.assertEqual(r.returncode, 0, r.stderr)
                S[wt] = float([l for l in open(f"{d}/s.tsv") if l[0] != "#"][0].split("\t")[5])
            self.assertAlmostEqual(S["0.5"], 0.5 * S["1"], delta=0.1); self.assertLess(S["1"], -100)
    def test_order_kernel_identical(self):
        # hic_order.py's C kernel (order_kernel.c) against its Python path: the same order, LLRs, log and --scoreOrders values, to the
        # byte, with a score-table bound small enough to be emptied many times, and when no compiler is found (Python, with one log line).
        # One end links to two others; low-information
        # chains exercise stage 2; shared copies (.g1/.g2) take --sharedPairWeight. tests/order_identity.py compares with another revision.
        sys.path.insert(0, f"{R}/scripts"); import order_kernel
        import random; rr = random.Random(5)
        names = {"g1": [f"chain{k:04d}" for k in (7, 30, 200, 1000, 12, 3)] + ["s.g1", "t.g1"], "g2": ["chain0500", "chain0009", "s.g2", "t.g2"]}
        L = {c: rr.randint(4, 80) * 5000 + rr.choice([2500, 0, 2499, 2501]) for g in names for c in names[g]}
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\n" + "".join(f"{c}\t{L[c]}\t{g}\n" for g in names for c in names[g]))
            open(f"{d}/f.fai", "w").write("".join(f"{c}\t{L[c]}\n" for c in rr.sample(sorted(L), len(L))))
            with gzip.open(f"{d}/p.tsv.gz", "wt") as o:
                for g in names:
                    cs = names[g]
                    for c in cs:
                        for _ in range(40): u = rr.randint(0, L[c]); o.write(f"{c}\t{u}\t{c}\t{min(L[c], u + rr.randint(100, 90000))}\n")
                    for i, x in enumerate(cs):
                        for y in cs[i + 1:]:
                            for _ in range(rr.choice([0, 3, 20, 60])): o.write(f"{x}\t{rr.randint(0, L[x])}\t{y}\t{rr.randint(0, L[y])}\n")
            g1 = names["g1"]
            open(f"{d}/l.tsv", "w").write(f"{g1[0]}+\t{g1[1]}-\n{g1[0]}+\t{g1[2]}+\n{g1[3]}-\t{g1[4]}+\n")
            open(f"{d}/t.tsv", "w").write(f"#h\n{g1[5]}\t0\t0\t0\tT-\n{g1[6]}\t0\t0\t0\t-T\n")
            open(f"{d}/s.tsv", "w").write("#chain\tlength\twithin\n" + "".join(f"{c}\t{L[c]}\t{rr.choice([50, 5000])}\n" for c in L))
            open(f"{d}/o.tsv", "w").write(f"a\tg1\t{','.join(c + '+' for c in g1)}\nb\tg1\t{g1[2]}-,{g1[0]}+\nc\tg2\t\n")
            base = [f"{d}/g.tsv", f"{d}/p.tsv.gz", f"{d}/f.fai"]
            opt = ["--endLinks", f"{d}/l.tsv", "--linkBonus", "20000", "--telomeres", f"{d}/t.tsv", "--stats", f"{d}/s.tsv", "--minWithin", "123",
                   "--minLen", "1000", "--minPairs", "1", "--sharedPairWeight", "0.5"]
            def go(tag, *x, env=None):
                o = {}
                for k, more in (("order", []), ("scores", ["--scoreOrders", f"{d}/o.tsv"])):
                    r = subprocess.run([sys.executable, f"{R}/scripts/hic_order.py", *base, f"{d}/{tag}.{k}", *opt, *more, *x], capture_output=True, text=True, env=env)
                    self.assertEqual(r.returncode, 0, r.stderr); o[k] = (open(f"{d}/{tag}.{k}").read(), r.stderr)
                return o
            py = go("py", "--noKernel")
            self.assertNotIn("kernel", py["order"][1])
            nocc = go("nocc", env=dict(os.environ, PATH="/nonexistent", CC=""))
            self.assertEqual(nocc["order"][0], py["order"][0]); self.assertIn("order kernel not used (no C compiler", nocc["order"][1])
            # the round cap (0.3.17): one move per climb here stops climbs, and the log counts them; the default cap stops none
            cap = go("cap", "--noKernel", "--minRounds", "1", "--roundsPerChain", "0")
            self.assertIn("climbs stopped by the round cap (max(1, 0 x chains)): kick 1, stage 2 1", cap["order"][1])
            self.assertNotIn("round cap", py["order"][1])
            if not order_kernel.compiler(): self.skipTest("no C compiler: only the Python path ran")
            for tag, x in (("c", ["--kernelDir", f"{d}/k"]), ("tiny", ["--kernelDir", f"{d}/k", "--memoGB", "1e-7"])):
                o = go(tag, *x); warn = {k: [l for l in v[1].splitlines() if "score tables need" in l] for k, v in o.items()}
                self.assertEqual({k: (v[0], "".join(l + "\n" for l in v[1].splitlines() if l not in warn[k])) for k, v in o.items()}, py, tag)
                self.assertEqual([len(w) for w in warn.values()], [2, 2] if tag == "tiny" else [0, 0])   # one per group that outgrows the bound
            self.assertEqual(os.stat(glob.glob(f"{d}/k/order_kernel.*.so")[0]).st_mode & 0o777, 0o755)
            self.assertEqual(glob.glob(f"{d}/*.part"), [])
            self.assertEqual(go("capk", "--kernelDir", f"{d}/k", "--minRounds", "1", "--roundsPerChain", "0"), cap)
            self.assertEqual(len(glob.glob(f"{d}/k/order_kernel.*.so")), 1)
            r = run("hic_order.py", *base, f"{d}/x", *opt, "--kernelDir", f"{d}/k", "--memoGB", "1e-7", "--kernelLog", f"{d}/klog")
            self.assertEqual(r.returncode, 0, r.stderr)
            K = {l.split("\t")[0]: [int(x) for x in l.split("\t")[3:8]] for l in open(f"{d}/klog")}   # then seconds per phase
            self.assertEqual(sorted(K), ["g1", "g2"]); self.assertGreater(K["g2"][4], 0)   # the tables were emptied at the bound
            sys.path.insert(0, f"{R}/scripts"); import hic_order as ho   # knots: increasing, and knot_index inverts knot_sep
            ks = [ho.knot_sep(k) for k in range(900)]; self.assertEqual(ks, sorted(set(ks))); self.assertEqual(ks[0], -ho.TOFF)
            for k in range(899):
                self.assertEqual(ho.knot_index(ks[k] + ho.TOFF)[:2], (k, 0))
                k2, r_, sh = ho.knot_index(ks[k + 1] + ho.TOFF - 1); self.assertEqual((k2, r_), (k, (1 << sh) - 1)); self.assertEqual(ks[k + 1] - ks[k], 1 << sh)
    def test_order_kernel_moves(self):
        # order_kernel.c scores a move by the pair terms it changes, carrying sums from one block size to the next. Against total() of
        # every candidate order: scan() (the first move over a threshold, and the margin), dbl(), llr() and insert(), over thresholds
        # that stop the search early, late and never; links, telomeres, low-information chains, a negative gap, two groups in one order.
        sys.path.insert(0, f"{R}/scripts"); import order_kernel, hic_order as ho, random
        if not order_kernel.compiler(): self.skipTest("no C compiler")
        import collections, math
        fl = lambda o: "-" if o == "+" else "+"; rv = lambda t: [(c, fl(o)) for c, o in reversed(t)]
        rr = random.Random(11); found = 0
        with tempfile.TemporaryDirectory() as d:
            for case, (n, gap) in enumerate([(1, 20000), (2, 20000), (3, -7500), (5, 17500), (6, 20000), (7, -7500)]):
                cs = [f"c{k}" for k in rr.sample(range(99), n)]; L = {c: rr.randint(1000, 900000) for c in cs}
                gs = [cs] if case % 2 else [cs[:n // 2], cs[n // 2:]]
                low = set(rr.sample(cs, n // 3)); A = {(a, b): 1 for g in gs for a in g for b in g if a < b and rr.random() < 0.8}
                NB = [collections.defaultdict(set), collections.defaultdict(set)]
                for a, b in A:
                    for st in (0, 1):
                        if st or not {a, b} & low: NB[st][a].add(b); NB[st][b].add(a)
                bonus = {frozenset(((rr.choice(cs), rr.choice("+-")), (rr.choice(cs), rr.choice("+-")))): rr.randint(1, 10 ** 10) for _ in range(6)}
                tel = {c: rr.choice(["T-", "-T", "TT"]) for c in cs[:2]}
                xm = ho.TOFF + (1 << 24); kn = ho.knot_index(xm)[0] + 2; rows = {}
                def row(*k):
                    if k not in rows: rows[k] = np.array([rr.randint(-10 ** 10, 10 ** 10) for _ in range(kn)], dtype=np.int64)
                    return rows[k]
                lib, why = order_kernel.load(f"{d}/{case}"); self.assertIsNotNone(lib, why)   # its own copy: the kernel's state is per library
                K = order_kernel.Kernel(lib, L, gap, gs, A, NB, low, bonus, tel, 2 * 10 ** 9, row, kn, xm, 10 ** 6)
                for st in (False, True) * (8 if n > 4 else 1):
                    o = [(c, rr.choice("+-")) for c in rr.sample(cs, n)]; T = lambda t: K.total(t, st); base = T(o)
                    for ol in (False, True):
                        C = []; M = [-math.inf]   # the candidates in order, without the swaps' second forms and those that change nothing; scores for the margin
                        inf_ = lambda t: [v for v in t if st or v[0] not in low]   # what must change, beyond reading the other way round, to count
                        for size in range(1, n + 1):
                            for x in range(n - size + 1):
                                seg = o[x:x + size]; b = o[:x] + o[x + size:]; al = all(c in low for c, _ in seg)
                                if ol and not al: continue
                                for pos in range(len(b) + 1):
                                    for w in (0, 1):
                                        t = b[:pos] + (rv(seg) if w else seg) + b[pos:]
                                        if t != o and inf_(t) not in (inf_(o), rv(inf_(o))): M.append(T(t))
                                        if not w and (pos == x or not ol and (0 < x - pos <= size or 0 < pos - x < size)): continue
                                        C.append((size, x, pos, w, T(t)))
                        top = max([v[4] for v in C], default=base)
                        for cur in [1e12, base, (top + base) / 2] + sorted({v[4] - 1e-3 for v in C})[::-1][:15]:
                            want = next((v[:5] for v in C if v[4] > cur + 1e-6), None) or (None, max(M))
                            self.assertEqual(K.scan(o, cur, st, ol, low), want, (case, st, ol)); found += want[0] is not None
                    D = [(i, j, k, T(o[:i] + rv(o[i:j]) + rv(o[j:k]) + o[k:])) for i in range(n - 1) for j in range(i + 1, n) for k in range(j + 1, n + 1)]
                    for cur in [1e12, base] + sorted({v[3] - 1e-3 for v in D})[::-1][:20]:
                        self.assertEqual(K.dbl(o, cur, st, list(range(n + 1))), next((v for v in D if v[3] > cur + 1e-6), None))
                    self.assertEqual(K.llr(o, st), [(max([T(b[:q] + [(c, w)] + b[q:]) for q in range(n) if q != m for w in "+-"], default=-math.inf), T(o[:m] + [(c, fl(x))] + o[m + 1:]))
                                                    for m, (c, x) in enumerate(o) for b in [o[:m] + o[m + 1:]]])
                    c = o[-1][0]; I = [(p, w, T(o[:-1][:p] + [(c, w)] + o[:-1][p:])) for p in range(n) for w in "+-"]
                    self.assertEqual(K.insert(o[:-1], c, st), next(v for v in I if v[2] == max(u[2] for u in I)))
        self.assertGreater(found, 10)
    def test_order_killed_run_leaves_no_order(self):
        # stage 09 takes an order file that is there as complete, so a run stopped while writing must leave only NAME.part
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g", "w").write("#h\na\t900000\tg1\nb\t900000\tg1\n"); open(f"{d}/f", "w").write("a\t900000\nb\t900000\n")
            with gzip.open(f"{d}/p.gz", "wt") as o:
                for k in range(200): o.write(f"a\t{800000 + k * 400}\tb\t{k * 300}\na\t{k * 1000}\ta\t{k * 1000 + 5000}\n")
            code = ("import sys, os; sys.path.insert(0, sys.argv.pop(1)); import hic_order as h\n"
                    "os.replace = lambda *x: os._exit(9)\nh.main()")
            r = subprocess.run([sys.executable, "-c", code, f"{R}/scripts", f"{d}/g", f"{d}/p.gz", f"{d}/f", f"{d}/o", "--noKernel"], capture_output=True, text=True)
            self.assertEqual(r.returncode, 9, r.stderr); self.assertFalse(os.path.exists(f"{d}/o")); self.assertIn("a", open(f"{d}/o.part").read())
            r = run("hic_order.py", f"{d}/g", f"{d}/p.gz", f"{d}/f", f"{d}/o", "--noKernel"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(len(open(f"{d}/o").readlines()), 3); self.assertFalse(os.path.exists(f"{d}/o.part"))
    def test_order_report(self):
        # the 09 report reads the real search's logs only, not the cross-check's or stage 3's; slow and capped searches raise alarms
        sys.path.insert(0, R); from agentssembler import report
        line = lambda g, m: (f"# {g}: search: escapes improved the first climb by 5.0 (telomere 0, double reversal 1, link kick 0 of 2 tried); margin {m} "
                             "(the best single block move scores this much lower); links honoured 1 of 1; telomeric ends facing out 0, telomeric chains 0\n")
        with tempfile.TemporaryDirectory() as d:
            b = f"{d}/12_shared/by_chrom"; os.makedirs(b)
            open(f"{b}/c0.log", "w").write(line("g1", "0.0") + line("g2", "3.5")); open(f"{b}/c0.xcheck.log", "w").write(line("g1", "0.0") + line("g2", "0.0"))
            open(f"{b}/c0.stage3.log", "w").write("# g1: 3 ordered, 0 not ordered, iterations 0\n")
            out, al = report.r_order(d, {}, {})[:2]; s = [x for x in out if x.startswith("Order search")]
            self.assertEqual(len(s), 1); self.assertIn("2 groups; escapes improved the first climb in 2: g1 (+5), g2 (+5)", s[0]); self.assertIn("(margin 0): 1 (g1)", s[0])
            self.assertFalse([x for x in al if "order search" in x.lower()])
            open(f"{b}/c0.xcheck.log", "a").write("# order kernel not used (no C compiler): scoring in Python, same results, slower\n")
            open(f"{b}/c0.log", "a").write("# g2: climbs stopped by the round cap (max(200, 10 x chains)): greedy 1\n# g1: score tables need up to 5.0 GB, more than --memoGB 4: this group will be slow\n")
            al = report.r_order(d, {}, {})[1]
            self.assertTrue(any("c0.xcheck.log: order kernel not used" in x and "c0.log: g1: score tables need" in x for x in al), al)
            self.assertTrue(any("round cap in g2," in x for x in al), al)
    def test_order_crosscheck(self):
        # g1: the cross-check order scores higher under the real objective (better: an edit row); g2: lower (disagrees: no row, its junctions listed)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/c.tsv", "w").write("#h\ng1\t2\t2\tyes\t1\t1\t.\t.\t.\t.\ng2\t2\t2\tyes\t1\t0\ta+/b-\t.\t.\t.\n")
            open(f"{d}/s.tsv", "w").write("#h\nraw\tg1\t2\t-100.0\t0.0\t-100.0\nedited\tg1\t2\t-50.0\t0.0\t-50.0\nraw\tg2\t2\t-10.0\t20000.0\t-20010.0\nedited\tg2\t2\t-90.0\t0.0\t-90.0\n")
            row = lambda g, k, c, o: f"{g}\t{k}\t{c}\t{o}\t1\t1\t0\t0\tno\n"
            open(f"{d}/x.tsv", "w").write("#h\n" + row("g1", 1, "b", "+") + row("g1", 2, "a", "-") + row("g1", ".", "z", "+") + row("g2", 1, "a", "+") + row("g2", 2, "b", "-"))
            # the real order: g1 is the cross-check's read the other way (no junction changed); g2 has c between a and b
            open(f"{d}/r.tsv", "w").write("#h\n" + row("g1", 1, "a", "+") + row("g1", 2, "b", "-") + row("g2", 1, "a", "+") + row("g2", 2, "c", "+") + row("g2", 3, "b", "-"))
            r = run("review/order_crosscheck.py", f"{d}/c.tsv", f"{d}/s.tsv", f"{d}/x.tsv", f"{d}/o", f"{d}/r.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            V = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:3] + l.rstrip("\n").split("\t")[8:] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            self.assertEqual(V, {"g1": ["better", "50.0", "."], "g2": ["disagrees", "-80.0", "a+|c-,c+|b+"]})
            E = [l.split("\t") for l in open(f"{d}/o.edits.tsv") if l[0] != "#"]
            self.assertEqual([(e[1], e[2], e[3]) for e in E], [("order", "g1", "b+,a-")])
    def test_refine_chroms_guard_and_noop(self):
        # --refineChroms needs --hapFirst; with no suspect group (every group near the median, every chromosome paired) the groups are
        # exactly those without it, and the log says nothing ran. The suspect line is printed either way, for the D05 alarm.
        with tempfile.TemporaryDirectory() as d:
            N = [f"{c}{i}" for c in "ab" for i in (1, 2)]
            open(f"{d}/fai", "w").write("".join(f"{n}\t2000000\t0\t0\t0\n" for n in N))
            open(f"{d}/links", "w").write("".join(f"{n}\t.\t1000\n" for n in N) + "a1\tb1\t1\n")
            open(f"{d}/al", "w").write("a1\ta2\t1500000\t1500000\t0.01\t3\nb1\tb2\t1500000\t1500000\t0.01\t3\n")
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "2", "--refineChroms"); self.assertNotEqual(r.returncode, 0)
            self.assertIn("--hapFirst", r.stderr)
            out = {}
            for x in ((), ("--refineChroms",)):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "2", "--hapFirst", *x); self.assertEqual(r.returncode, 0, r.stderr)
                self.assertIn("# suspect groups (over 1.6 x the median 2.0 Mb, or unpaired): none", r.stdout); out[x] = open(f"{d}/o.tsv").read()
            self.assertIn("# refine chroms: no suspect group", r.stdout)
            self.assertEqual(out[()], out[("--refineChroms",)])
    def test_refine_chroms_unpaired_set(self):
        # Three chromosomes, one haplotype chain each (x1/x2, y1/y2, z1/z2), plus u, a piece allelic to both z chains. The clustering puts
        # x1 with y1 (Hi-C 40), leaving y2 unpaired as a set of its own group, and y2 has strong Hi-C (300) only to its allele partner y1:
        # mis-mapped reads. With nothing left once its own group is excluded, y2 used to score against 0 and move to any set with Hi-C,
        # making a 41.5 Mb chromosome of four haplotypes. It is now placed like a shared chain, best set over the runner-up with its
        # allele partners left out, so it stays apart from the x and z chromosomes.
        with tempfile.TemporaryDirectory() as d:
            L = {"x1": 10, "x2": 10, "y1": 9, "y2": 9.5, "z1": 8, "z2": 8, "u": 3}
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            lk = {(a, b): 10 for i, a in enumerate(L) for b in list(L)[i + 1:]}
            lk.update({("x1", "y1"): 40, ("y1", "y2"): 300, ("x1", "x2"): 30, ("z1", "z2"): 30, ("z1", "u"): 0, ("z2", "u"): 0})
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t{int(v * 1000)}\n" for c, v in L.items()) + "".join(f"{a}\t{b}\t{n}\n" for (a, b), n in lk.items()))
            al = [("x1", "x2", 8e6), ("y1", "y2", 8e6), ("z1", "z2", 7e6), ("z1", "u", 2.5e6), ("z2", "u", 2.5e6)]
            open(f"{d}/al", "w").write("".join(f"{a}\t{b}\t{int(n)}\t{int(n)}\t0.01\t3\n" for a, b, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--refineChroms", "--noAlleleRepair")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("unpaired group of 9.5 Mb", r.stdout)
            self.assertNotIn("refined chromosome c0: 41.5 Mb", r.stdout)
            grp = {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            chrom = dict(l.split() for l in open(f"{d}/o.chroms.tsv"))
            cy2 = chrom[grp["y2"]]
            self.assertNotEqual(cy2, chrom[grp["x2"]]); self.assertNotEqual(cy2, chrom[grp["z1"]])
    def test_refine_then_allele_repair(self):
        # refine_chroms regroups (or empties) chromosomes that held unpaired groups. Those groups used to stay listed as unpaired, and
        # the allele repair then read a group that no longer existed (KeyError in 0.3.31; a thinned IrPhSD-like library hit it). A small
        # case found by random search: eight unpaired groups after clustering, three chromosomes regrouped by refine.
        with tempfile.TemporaryDirectory() as d:
            L = {"a0": 10, "b0": 8, "c0": 2, "a1": 10, "b1": 10, "c1": 3, "a2": 12, "b2": 6, "c2": 2, "a3": 12, "b3": 6}
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}
            lk.update({("a0", "b0"): 0, ("a0", "c2"): 300, ("b0", "a1"): 80, ("c0", "c1"): 300, ("a1", "b1"): 0, ("a1", "c1"): 0,
                       ("a1", "b3"): 300, ("a2", "b2"): 0, ("a2", "c2"): 0})
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t{int(v * 1000)}\n" for c, v in L.items()) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("")
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "4", "--ploidy", "2", "--hapFirst", "--refineChroms")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("# refined chromosome", r.stdout); self.assertIn("# final flags:", r.stdout)
            self.assertEqual({l.split()[0] for l in open(f"{d}/o.tsv") if l[0] != "#"}, set(L))
    def test_allele_repair(self):
        # Two chromosomes, each haplotype two seeds (a1+a3 / a2+a4, b1+b3 / b2+b4), alleles a1-a2, a3-a4, b1-b2, b3-b4. The library is
        # flat: b3 has Hi-C 11 to its own haplotype's b1 and 14 to a1 (background 10), so clustering puts b3 with a1 and a3. Its alleles
        # are in the b set, and Hi-C does not hold it (X 1.2, its Hi-C to a1+a3 under 1.10 x that to b1): the repair moves it to b1.
        # With b3-a1 at 18 Hi-C holds it (X 1.4): it stays, and the final flags name it and its allele partner. --noAlleleRepair
        # leaves b3 with a1 and prints no flags.
        L = {"a1": 10, "a3": 10, "a2": 10, "a4": 10, "b1": 10, "b3": 5, "b2": 10, "b4": 5}
        al = [("a1", "a2", 10e6), ("a3", "a4", 10e6), ("b1", "b2", 10e6), ("b3", "b4", 5e6)]
        def go(d, ba, *extra):
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}
            lk.update({("a1", "a3"): 50, ("a2", "a4"): 50, ("b2", "b4"): 50, ("b1", "b3"): 11, ("a1", "b3"): ba})
            for x, y, _ in al: lk[(x, y)] = 0
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(n)}\t{int(n)}\t0.01\t3\n" for x, y, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "2", "--ploidy", "2", "--hapFirst", "--flatGate", "0", *extra)
            self.assertEqual(r.returncode, 0, r.stderr)
            grp = {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            return r.stdout, grp
        with tempfile.TemporaryDirectory() as d:
            log, grp = go(d, 14)
            self.assertIn("# allele relocation (after clustering): b3 (5.00 Mb) in c0 is allelic to c1", log)
            self.assertEqual(grp["b3"], grp["b1"]); self.assertEqual(grp["a1"], grp["a3"]); self.assertEqual(grp["a2"], grp["a4"]); self.assertEqual(grp["b2"], grp["b4"])
            self.assertIn("# final flags: 0", log)
            log, grp = go(d, 14, "--noAlleleRepair")
            self.assertEqual(grp["b3"], grp["a1"]); self.assertNotIn("final flags", log); self.assertNotIn("allele repair", log)
            log, grp = go(d, 18)
            self.assertEqual(grp["b3"], grp["a1"]); self.assertNotIn("# allele relocation", log)
            self.assertIn("# WARNING (D06): b3 (5.00 Mb) in c0 is allelic to c1", log); self.assertIn("its allele partner b4 in c1", log)
            self.assertIn("# final flags: 1", log)
    def test_allele_repair_split_and_alarm(self):
        # x and y are two chromosomes whose haplotypes link equally within and across (60): clustering merges x1+y1 and x2+y2, so they
        # pair as one set. z's second haplotype is three pieces with no Hi-C between them (z2a-c): one pairs with z1 and the other two
        # are unpaired, and the repair adds them to the z set (its alleles name it). That leaves two sets for three chromosomes, and the
        # x+y set's allele blocks (x1-x2, y1-y2) have no more Hi-C between them within a group than across (two_block X 1.0): it is
        # split into two sets. The final flags name the four-group z set, and the 07 report lists them.
        sys.path.insert(0, R); from agentssembler import report
        L = {"x1": 10, "y1": 10, "x2": 10, "y2": 10, "z1": 9, "z2a": 3, "z2b": 3, "z2c": 3}
        al = [("x1", "x2", 10e6), ("y1", "y2", 10e6), ("z1", "z2a", 3e6), ("z1", "z2b", 3e6), ("z1", "z2c", 3e6)]
        with tempfile.TemporaryDirectory() as d:
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}
            lk.update({("x1", "y1"): 60, ("x1", "y2"): 60, ("x2", "y1"): 60, ("x2", "y2"): 60})
            for x, y, _ in al: lk[(x, y)] = 0
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(n)}\t{int(n)}\t0.01\t3\n" for x, y, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--flatGate", "0")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("# WARNING (D05): set split: 2 sets for 3 chromosomes", r.stdout)
            grp = {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            chrom = dict(l.split() for l in open(f"{d}/o.chroms.tsv"))
            cs = {c: chrom[grp[c]] for c in L}
            self.assertEqual(len(set(cs.values())), 3); self.assertEqual(cs["x1"], cs["x2"]); self.assertEqual(cs["y1"], cs["y2"]); self.assertNotEqual(cs["x1"], cs["y1"])
            self.assertEqual(len({cs[c] for c in ("z1", "z2a", "z2b", "z2c")}), 1)
            self.assertRegex(r.stdout, r"# WARNING \(D05\): c\d+ has 4 groups for ploidy 2")
            os.makedirs(f"{d}/10_groups"); open(f"{d}/10_groups/hic_group.log", "w").write(r.stdout)
            al_ = report.grouping_log_alarms(d, 6)
            self.assertTrue(any(x.startswith("Allele repair (allele_repair) left") for x in al_), al_)
            self.assertTrue(any("set split" in x and x.endswith("(10_groups/hic_group.log, D05)") for x in al_), al_)
            self.assertFalse(any("D05 note" in x for x in al_), al_)
    def test_allele_repair_merges_extra_group(self):
        # z's second haplotype is two pieces with no Hi-C between them (z2a, z2b, background only): z2b is left unpaired and the repair adds
        # it to the z set as a third group. Of the three pairs only z2a-z2b has no allele conflict, and z1 is allelic to both (a bridge),
        # so they merge, and the merge is a D05 warning that the 07 report lists. With an allele between z2a and z2b too, no pair is
        # conflict-free and the set stays at three groups for D05. --mergeVetoes none and the default give the same merge here.
        sys.path.insert(0, R); from agentssembler import report
        def go(d, L, al, hic=(), *extra):
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}; lk.update(dict(hic))
            for x, y, _ in al: lk[(x, y)] = 0
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(n)}\t{int(n)}\t0.01\t3\n" for x, y, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--flatGate", "0", *extra)
            self.assertEqual(r.returncode, 0, r.stderr)
            return r.stdout, {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
        L = {"x1": 10, "x2": 10, "y1": 10, "y2": 10, "z1": 9, "z2a": 5, "z2b": 4}
        al = [("x1", "x2", 10e6), ("y1", "y2", 10e6), ("z1", "z2a", 5e6), ("z1", "z2b", 4e6)]
        with tempfile.TemporaryDirectory() as d:
            for extra in ((), ("--mergeVetoes", "none")):
                log, grp = go(d, L, al, (), *extra)
                self.assertIn("was added to it as group 3", log)
                self.assertEqual(grp["z2a"], grp["z2b"]); self.assertNotEqual(grp["z1"], grp["z2a"]); self.assertEqual(len(set(grp.values())), 6)
                self.assertRegex(log, r"# WARNING \(D05\): c\d+: the 4\.0 Mb group \(added by the allele repair\) \(z2b\) and the 5\.0 Mb group \(z2a\) have no allele conflict.*merged as one haplotype")
                self.assertNotRegex(log, r"has 3 groups for ploidy 2")
            os.makedirs(f"{d}/10_groups"); open(f"{d}/10_groups/hic_group.log", "w").write(log)
            self.assertTrue(any("merged as one haplotype" in x and x.endswith("(10_groups/hic_group.log, D05)") for x in report.grouping_log_alarms(d, 6)))
            log, grp = go(d, L, al + [("z2a", "z2b", 1e6)])
            self.assertNotEqual(grp["z2a"], grp["z2b"]); self.assertNotIn("merged as one haplotype", log)
            self.assertRegex(log, r"# WARNING \(D05\): c\d+ has 3 groups for ploidy 2 .*every pair of its groups has an allele conflict")
    def test_allele_repair_extra_group_two_free_pairs(self):
        # z1 is two chains (z1a+z1b, Hi-C 60); z2a conflicts with both. z2b (two chains, 6 Mb, attached by its summed alleles) is allelic to
        # z1 below the per-pair conflict threshold, so it has no conflict with z1 or z2a: two pairs are conflict-free and the alleles do not
        # choose. 0.3.33 as first written tested only the smallest group (z2a), saw one conflict-free partner and merged it into z2b.
        L = {"x1": 10, "x2": 10, "y1": 10, "y2": 10, "z1a": 4.5, "z1b": 4.5, "z2a": 4, "z2b1": 3, "z2b2": 3}
        al = [("x1", "x2", 10e6), ("y1", "y2", 10e6), ("z1a", "z2a", 2e6), ("z1b", "z2a", 2e6)] + [(x, y, 0.29e6) for x in ("z1a", "z1b") for y in ("z2b1", "z2b2")]
        with tempfile.TemporaryDirectory() as d:
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}; lk.update({("z1a", "z1b"): 60, ("z2b1", "z2b2"): 60})
            for x, y, _ in al: lk[(x, y)] = 0
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(n)}\t{int(n)}\t0.01\t3\n" for x, y, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--flatGate", "0", "--mergeVetoes", "none")
            self.assertEqual(r.returncode, 0, r.stderr)
            grp = {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"}
            self.assertEqual(len({grp[c] for c in ("z1a", "z2a", "z2b1")}), 3); self.assertNotIn("merged as one haplotype", r.stdout)
            self.assertRegex(r.stdout, r"has 3 groups for ploidy 2 .*2 pairs of its groups have no allele conflict, so the alleles do not choose a merge")
    def _hg(self, d, L, al, hic, chroms, *extra, zero_alleles=True):
        lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}; lk.update(hic)
        if zero_alleles:
            for x, y, _ in al: lk[(x, y)] = 0
        open(f"{d}/fai", "w").write("".join(f"{c}\t{int(round(v * 1e6))}\t0\t0\t0\n" for c, v in L.items()))
        open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
        open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(round(n * 1e6))}\t{int(round(n * 1e6))}\t0.01\t3\n" for x, y, n in al))
        r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", str(chroms), "--ploidy", "2", "--hapFirst", "--flatGate", "0", *extra)
        grp = {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"} if r.returncode == 0 else {}
        return r, grp
    def test_allele_repair_extra_group_foreign_veto(self):
        # The added group (z2b+z2d, 5.5 Mb) is the larger piece, and z2d is allelic to the x set. The default foreign veto screens only the
        # smaller piece, so it merges; foreignall screens both, keeps the set at three groups, and the D05 warning gives the reason.
        # (Screening an added larger piece by default was tried after the 0.3.33 review: it lost two right merges and blocked no wrong one.)
        L = {"x1": 10, "x2": 10, "y1": 10, "y2": 10, "z1": 9, "z2a": 5, "z2b": 4, "z2d": 1.5}
        al = [("x1", "x2", 10), ("y1", "y2", 10), ("z1", "z2a", 5), ("z1", "z2b", 4), ("z2d", "x1", 1.4)]
        with tempfile.TemporaryDirectory() as d:
            r, grp = self._hg(d, L, al, {("z2b", "z2d"): 60}, 3, "--mergeVetoes", "foreignall")
            self.assertEqual(r.returncode, 0, r.stderr); self.assertNotEqual(grp["z2a"], grp["z2b"]); self.assertEqual(grp["z2b"], grp["z2d"])
            self.assertIn("are not merged: z2d is allelic to c", r.stdout)
            self.assertRegex(r.stdout, r"# WARNING \(D05\): c\d+ has 3 groups for ploidy 2 .*but the merge was not made \(z2d is allelic to c\d+ over 1\.40 Mb")
            r, grp = self._hg(d, L, al, {("z2b", "z2d"): 60}, 3)
            self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual(grp["z2a"], grp["z2b"]); self.assertIn("merged as one haplotype", r.stdout)
    def test_merge_vetoes_option_checked(self):
        # A misspelt veto used to switch every veto off without a word.
        with tempfile.TemporaryDirectory() as d:
            L = {"x1": 10, "x2": 10}; al = [("x1", "x2", 10)]
            for v, ok in (("foriegn", False), ("none,bridge", False), ("foreign, bridge", True), ("none", True)):
                r, _ = self._hg(d, L, al, {}, 1, "--mergeVetoes", v)
                self.assertEqual(r.returncode == 0, ok, (v, r.stderr))
    def test_reloc_to_unpaired_sibling_keeps_its_chains(self):
        # Found by fuzzing (seed 201621, shrunk): a pair is undone, its sibling (c1h2p0) stays unpaired at index 1, and a relocated part made
        # "the pair of the unpaired" group was written to (m,1), wiping the sibling: a 13.7 Mb chain ended unassigned. It now goes to a new index.
        L = {"c0h1p0": 18.8, "c0h1p1": 2.5, "c0h2p0": 4.3, "c0h2p1": 17.1, "c1h1p0": 20.9, "c1h1p1": 7.4, "c1h2p0": 13.7, "c1h2p1": 14.6}
        al = [("c0h1p0", "c0h2p1", 7.7), ("c1h1p0", "c1h2p0", 5.3), ("c1h1p1", "c1h2p1", 6.2), ("c1h2p0", "c1h2p1", 0.4)]
        with tempfile.TemporaryDirectory() as d:
            r, grp = self._hg(d, L, al, {("c1h1p0", "c1h1p1"): 18}, 2, zero_alleles=False)
            self.assertEqual(r.returncode, 0, r.stderr); self.assertIn("pair undone", r.stdout)
            self.assertNotEqual(grp["c1h2p0"], "unassigned"); self.assertEqual(grp["c1h2p0"], grp["c1h2p1"]); self.assertEqual(grp["c1h1p0"], grp["c1h1p1"])
    def test_split_sets_after_undone_pair(self):
        # Found by fuzzing 0.3.33 (seed 9154, shrunk): a pair undone after the moves leaves a set's groups at (k,1) and a later group at
        # (k,2), and split_sets read (k,0),(k,1) and stopped with a KeyError. 0.3.32 has the same fault.
        L = {"c0h1p0": 1.8, "c0h1p1": 4.7, "c0h1p2": 4.5, "c0h1p3": 3.1, "c0h2p0": 1.7, "c0h2p1": 12.4, "c1h1p0": 2.0, "c1h1p1": 1.3, "c1h1p2": 8.9,
             "c1h1p3": 4.8, "c1h2p0": 0.3, "c1h2p1": 16.8, "c2h1p0": 6.9, "c2h1p1": 3.4, "c2h1p2": 6.1, "c2h2p0": 6.6, "c2h2p1": 9.8}
        hic = {("c0h1p0", "c0h1p3"): 23, ("c0h1p0", "c2h2p1"): 2, ("c0h1p1", "c0h2p0"): 30, ("c0h1p2", "c0h1p3"): 17, ("c0h1p3", "c0h2p0"): 22,
               ("c0h1p3", "c1h1p2"): 1, ("c0h2p0", "c0h2p1"): 22, ("c0h2p0", "c1h1p3"): 5, ("c0h2p0", "c1h2p1"): 6, ("c0h2p0", "c2h1p0"): 5,
               ("c0h2p0", "c2h2p0"): 4, ("c0h2p1", "c1h1p1"): 4, ("c0h2p1", "c1h1p2"): 0, ("c0h2p1", "c1h2p1"): 0, ("c0h2p1", "c2h1p2"): 2,
               ("c0h2p1", "c2h2p1"): 5, ("c1h1p0", "c1h1p3"): 18, ("c1h1p1", "c1h1p3"): 22, ("c1h1p1", "c2h2p1"): 3, ("c1h2p1", "c2h1p2"): 6,
               ("c1h2p1", "c2h2p0"): 5, ("c2h1p0", "c2h1p2"): 11, ("c2h1p1", "c2h1p2"): 21, ("c2h2p0", "c2h2p1"): 24}
        al = [("c0h1p0", "c0h2p0", 1.3), ("c0h1p1", "c0h2p1", 2.5), ("c0h1p2", "c0h2p1", 3.3), ("c0h1p2", "c2h1p0", 0.6), ("c0h1p3", "c0h2p1", 2.6),
              ("c1h1p0", "c2h1p0", 1.1), ("c1h1p1", "c1h2p1", 0.7), ("c1h1p3", "c1h2p1", 3.9), ("c2h1p0", "c2h2p0", 3.8)]
        with tempfile.TemporaryDirectory() as d:
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}; lk.update(hic)
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(round(v * 1e6))}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(round(n * 1e6))}\t{int(round(n * 1e6))}\t0.01\t3\n" for x, y, n in al))
            r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--flatGate", "0")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("pair undone (after moves)", r.stdout); self.assertIn("# WARNING (D05): set split", r.stdout)
    def test_allele_repair_extra_group_bridge_veto(self):
        # The third group is two chains held together by Hi-C (z1a+z1b, 60): z1a is allelic to z2a only and z1b to z2b only. z2a and z2b
        # have no conflict, but no single chain of the third group is allelic to both, so a phase switch inside it is as likely as one
        # haplotype either side of a collapsed stretch (IrPhSD_3252 thinned to 25%). --mergeVetoes bridge vetoes the merge; none makes it.
        L = {"x1": 10, "x2": 10, "y1": 10, "y2": 10, "z1a": 5, "z1b": 4, "z2a": 5, "z2b": 4}
        al = [("x1", "x2", 10e6), ("y1", "y2", 10e6), ("z1a", "z2a", 5e6), ("z1b", "z2b", 4e6)]
        with tempfile.TemporaryDirectory() as d:
            lk = {(x, y): 10 for i, x in enumerate(L) for y in list(L)[i + 1:]}; lk[("z1a", "z1b")] = 60
            for x, y, _ in al: lk[(x, y)] = 0
            open(f"{d}/fai", "w").write("".join(f"{c}\t{int(v * 1e6)}\t0\t0\t0\n" for c, v in L.items()))
            open(f"{d}/links", "w").write("".join(f"{c}\t.\t1000\n" for c in L) + "".join(f"{x}\t{y}\t{n}\n" for (x, y), n in lk.items()))
            open(f"{d}/al", "w").write("".join(f"{x}\t{y}\t{int(n)}\t{int(n)}\t0.01\t3\n" for x, y, n in al))
            out = {}
            for v in ("bridge,foreign", "none"):
                r = run("hic_group.py", f"{d}/links", f"{d}/al", f"{d}/fai", f"{d}/o", "--chroms", "3", "--ploidy", "2", "--hapFirst", "--flatGate", "0", "--mergeVetoes", v)
                self.assertEqual(r.returncode, 0, r.stderr)
                out[v] = (r.stdout, {l.split()[0]: l.split()[2] for l in open(f"{d}/o.tsv") if l[0] != "#"})
            log, grp = out["bridge,foreign"]
            self.assertNotEqual(grp["z2a"], grp["z2b"]); self.assertIn("no chain of the third group is allelic to both", log)
            self.assertRegex(log, r"has 3 groups for ploidy 2 .*one pair of its groups has no allele conflict, but the merge was not made")
            log, grp = out["none"]
            self.assertEqual(grp["z2a"], grp["z2b"]); self.assertIn("merged as one haplotype", log)
    def test_refine_chroms_alarm(self):
        # The 07 report names refine_chroms when hic_group.log has suspect groups and refinement did not run, and reports the run when it did
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/10_groups"); f = f"{d}/10_groups/hic_group.log"
            sus = "# suspect groups (over 1.6 x the median 18.3 Mb, or unpaired): c0 74.0 Mb, c8 27.3 Mb; merge-score ratio at the target 1.02\n"
            open(f, "w").write(sus + "# WARNING: unpaired group of 27.3 Mb\n")
            al = report.grouping_log_alarms(d, 18)
            self.assertTrue(any("refine_chroms=true" in x and "no merge-score cliff" in x for x in al), al)
            open(f, "w").write("# suspect groups (over 1.6 x the median 30.0 Mb, or unpaired): none; merge-score ratio at the target 2.91\n")
            self.assertEqual(report.grouping_log_alarms(d, 18), [])
            open(f, "w").write(sus + "# WARNING: unpaired group of 27.3 Mb\n# WARNING (D05): 10 chromosome sets for 9 chromosomes after refinement; not merged: c6 11.8 Mb (smallest).\n"
                               "# refine chroms: 16 moves, 7 haplotype-specific seeds changed chromosome (47.0 Mb); 6 chromosomes regrouped; 21 groups; suspect after: none\n")
            al = report.grouping_log_alarms(d, 18)
            self.assertTrue(any(x.startswith("Chromosome refinement ran") for x in al), al)
            self.assertTrue(any("10 chromosome sets" in x for x in al), al)
            self.assertFalse(any("unpaired group" in x or "refine_chroms=true" in x for x in al), al)
    def test_crosscheck_alarm(self):
        # A disagreeing junction that stage 3 also found contradicted by a homolog is an alarm; one with no other signal is a listed line
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/12_shared"); os.makedirs(f"{d}/edits"); open(f"{d}/edits/order_edits.tsv", "w").write("#h\n")
            open(f"{d}/12_shared/order_crosscheck.tsv", "w").write("#h\ng14\tdisagrees\t-1884.8\t-1884.8\t13\t13\t.\t.\tx+|y-\ng15\tdisagrees\t-20.0\t-20.0\t3\t3\t.\t.\tp+|q+\n")
            open(f"{d}/12_shared/order_junctions.tsv", "w").write("#h\ng14\tcurrent\tx+\ty-\thic\t1\t1\t39\t1\t1\tno\tyes\t0\t1\n")
            out, al = report.r_order(d, {"chromosomes": 9, "ploidy": 2}, {})[:2]
            self.assertTrue(any(x.startswith("In g14 the cross-check search disagrees") and "stage 3 found the homolog contradicting x+|y-" in x for x in al), al)
            self.assertFalse(any("g15" in x for x in al), al)
            self.assertTrue(any(x.startswith("- g15: the cross-check disagrees at p+|q+") for x in out), out)
    def test_group_edit_with_moved(self):
        # with: resolves on the input grouping. A row naming a chain that another row moves is listed in with_moved.tsv; one naming a chain
        # that stays put is not. Here x is moved from g01 (c0) to g02 (c1), and s is made shared "with:x": it gets c0, where x no longer is.
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/in.tsv", "w").write("#chain\tlength\tgroup\nx\t100\tg01\ny\t100\tg02\nz\t100\tg03\ns\t100\tunassigned\nt\t100\tunassigned\n")
            open(f"{d}/in.chroms.tsv", "w").write("g01\tc0\ng02\tc1\ng03\tc1\n")
            open(f"{d}/e.tsv", "w").write("x\tgroup\twith:y\tmove\ns\tshared\twith:x\tshare\nt\tshared\twith:z\tshare\n")
            r = run("apply_group_edits.py", f"{d}/in", f"{d}/e.tsv", f"{d}/out"); self.assertEqual(r.returncode, 0, r.stderr)
            W = [l.rstrip("\n").split("\t") for l in open(f"{d}/out.with_moved.tsv") if l[0] != "#"]
            self.assertEqual(W, [["s", "shared", "x", "c0", "c1"]]); self.assertIn("WARNING: s shared with:x", r.stderr)
    def test_group_edits_at_cores(self):
        # x1 was cut into x1 (core, shared) | x1b (arm, g02) | x1c (core) at D04. An old row written for the whole x takes its core out of shared: into the
        # arm's group the cut holds (unshared only), into the other group it is parted as well (cut_apart). A shared row on a chain no edit moves is quiet
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/g.tsv", "w").write("#chain\tlength\tgroup\na1\t900\tg01\na2\t900\tg02\nx1\t80\tshared\nx1b\t80\tg02\nx1c\t7\tshared\ny1\t9\tshared\nz1\t9\tunassigned\n")
            open(f"{d}/g.shared.tsv", "w").write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n" + "".join(f"{c}\t{n}\tc0\t5\tg01,g02\t3\n" for c, n in (("x1", 80), ("x1c", 7), ("y1", 9))))
            open(f"{d}/g.chroms.tsv", "w").write("g01\tc0\ng02\tc0\n"); open(f"{d}/cl", "w").write("#end_a\tend_b\tpieces\nx1+\tx1b-\tua|ub\nx1b+\tx1c-\tub|uc\n")
            def go(edits, *extra):
                open(f"{d}/e", "w").write(edits); r = run("apply_group_edits.py", f"{d}/g", f"{d}/e", f"{d}/o", *extra); self.assertEqual(r.returncode, 0, r.stderr)
                with open(f"{d}/o.edit_cores.tsv") as f: return [l.rstrip("\n").split("\t") for l in f if l[0] != "#"], r.stderr
            cl = ("--cutLinks", f"{d}/cl"); un = lambda g: ["unshared", "x1", ".", "g01,g02", g, ".", "80", "3"]
            Q, err = go("x1\tgroup\twith:a2\told arm\n", *cl); self.assertEqual(Q, [un("g02")]); self.assertIn("one of 3 pieces", err)
            Q, err = go("x1\tgroup\twith:a1\told arm\n", *cl); self.assertEqual(Q, [un("g01"), ["cut_apart", "x1+", "x1b-", "g02", "g01", "g02", "80", "3"]]); self.assertIn("edits part x1+ and x1b-", err)
            self.assertEqual(go("x1\tgroup\twith:a1\told arm\n")[0], [un("g01")])                       # no --cutLinks, no cut test
            self.assertEqual(go("x1b\tgroup\twith:a1\tthe arm moves; its cores are in both\nz1\tshared\twith:a1\tr\n", *cl), ([], ""))
            self.assertEqual([r[:2] for r in go("y1\tunassigned\t.\tr\n", *cl)[0]], [["unshared", "y1"]])
            sys.path.insert(0, R); from agentssembler import report
            os.makedirs(f"{d}/w/10_groups"); os.makedirs(f"{d}/w/12_shared"); go("x1\tgroup\twith:a1\told arm\n", *cl); shutil.copy(f"{d}/o.edit_cores.tsv", f"{d}/w/10_groups/final.edit_cores.tsv")
            al = " ".join(report.r_bridges(f"{d}/w", {"ploidy": 1}, {})[1]); self.assertIn("1 group edit takes a chain out of shared", al); self.assertIn("x1+ in g01 and x1b- in g02", al)
    def test_cut_skip_links(self):
        # one unitig cut into k (core) | m (arm, g1 only) | n (core) | p (core): in g2, k is linked to n across m; n to p by their own cut
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/cl", "w").write("#end_a\tend_b\tpieces\nk+\tm-\tua|ub\nm+\tn+\tub|uc\nn-\tp-\tuc|ud\n")
            base = "".join(f"{c}.{g}\t60000\t{g}\n" for c in "knp" for g in ("g1", "g2")) + "m\t280000\tg1\nX\t250000\tg2\n"
            def go(groups=base, ends="", br="", al=None):
                open(f"{d}/g", "w").write("#chain\tlength\tgroup\n" + groups); open(f"{d}/e", "w").write("#h\n" + ends); open(f"{d}/b", "w").write("#h\n" + br); x = []
                if al is not None: open(f"{d}/al", "w").write("#h\n" + al); x = ["--alleles", f"{d}/al"]
                r = run("make_order_links.py", f"{d}/g", f"{d}/e", f"{d}/b", f"{d}/o", "--cutLinks", f"{d}/cl", *x); self.assertEqual(r.returncode, 0, r.stderr)
                with open(f"{d}/o") as f: return [tuple(l.split()) for l in f]
            skip = lambda rows: [r[:2] for r in rows if r[2] == "cut_skip"]
            self.assertEqual(sorted(go()), sorted([("k.g1+", "m-", "direct"), ("m+", "n.g1+", "direct"), ("n.g1-", "p.g1-", "direct"), ("n.g2-", "p.g2-", "direct"), ("k.g2+", "n.g2+", "cut_skip")]))
            self.assertEqual(skip(go(ends="k.g2+\tX-\t9\t20\t9000\n")), [])                            # the end has a link of its own
            self.assertEqual(skip(go(br="n.g2+\tX-\tyes\tq+\t10\t9000\n")), [])                       # or a bridge
            self.assertEqual(skip(go(al="X\tm\t200000\t210000\t0.01\t3\n")), [])                      # m's allele is in g2: it goes between
            self.assertEqual(skip(go(al="X\tm\t20000\t21000\t0.01\t1\n")), [("k.g2+", "n.g2+")])       # too little of it to say so
            self.assertEqual(skip(go(base.replace("n.g2\t60000\tg2\n", ""))), [("k.g2+", "p.g2-")])      # across two pieces
            self.assertEqual(skip(go(base.replace("m\t280000\tg1", "m\t280000\tunassigned"))), [("k.g1+", "n.g1+"), ("k.g2+", "n.g2+")])
            # x1 (core) | x1b (arm, g1), cut; x1b | x1c (core), a break between unitigs with a graph link: x1 to x1c in g2. Not without a cut on the way,
            # nor to a piece that is not the next one, nor where neither side of the break is shared
            open(f"{d}/cl", "w").write("#end_a\tend_b\tpieces\nx1+\tx1b-\tua|ub\n")
            sb = "".join(f"{c}.{g}\t60000\t{g}\n" for c in ("x1", "x1c") for g in ("g1", "g2")) + "x1b\t280000\tg1\n"; ln = "x1b+\tx1c.g1-\t0\tNA\t88000\n"
            self.assertEqual(skip(go(sb, ln)), [("x1.g2+", "x1c.g2-")])
            self.assertEqual(skip(go(sb, ln.replace("88000", "800"))), [])
            self.assertEqual(skip(go(sb.replace("x1c", "x1d"), ln.replace("x1c", "x1d"))), [])
            self.assertEqual(skip(go(sb.replace("x1c.g1\t60000\tg1\n", "").replace("x1c.g2", "x1c"), ln.replace(".g1", ""))), [])
            open(f"{d}/cl", "w").write("#end_a\tend_b\tpieces\nq1+\tq1b-\tua|ub\n"); self.assertEqual(skip(go(sb, ln + "x1.g1+\tx1b-\t0\tNA\t9000\n")), [])
            # hic_calibrate.py learns from adjacent sequence: a cut_skip junction is not one
            with gzip.open(f"{d}/p.gz", "wt") as o:
                for i in range(300): o.write(f"k\t{i * 100}\tk\t{i * 100 + 5000}\nn\t{i * 100}\tn\t{i * 100 + 5000}\nk\t{59000 - i * 10}\tn\t{i * 10}\n")
            open(f"{d}/fai", "w").write("k\t60000\nn\t60000\n"); open(f"{d}/or", "w").write("#h\ng\t1\tk\t+\ng\t2\tn\t+\n")
            for kind, want in (("direct", "1"), ("cut_skip", "0")):
                open(f"{d}/ol", "w").write(f"k+\tn-\t{kind}\n"); r = run("hic_calibrate.py", f"{d}/or", f"{d}/p.gz", f"{d}/fai", f"{d}/ol", f"{d}/hc"); self.assertEqual(r.returncode, 0, r.stderr)
                with open(f"{d}/hc") as f: self.assertRegex(f.read(), rf"linked_junctions\t{want}\b")
    def test_hand_links_after_a_break(self):
        # chain0001 was broken into chain0001 | b | c, the first edge a unitig cut; b is a shared core. chain0004 is shared and has copies only
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/agp", "w").write("".join(f"{c}\t1\t9\t1\tW\tutg{i}l\t1\t9\t+\n" for i, c in enumerate(("chain0001", "chain0001b", "chain0001c", "chain0002", "chain0003"))))
            open(f"{d}/br", "w").write("# D04\nchain0001 60000 inside core\nchain0001 110000 hub\n"); open(f"{d}/cl", "w").write("#end_a\tend_b\tpieces\nchain0001+\tchain0001b-\ta|b\n")
            G = "#chain\tlength\tgroup\nchain0001\t60000\tg1\nchain0001b.g1\t50000\tg1\nchain0001b.g2\t50000\tg2\nchain0001c\t800000\tg1\nchain0002\t90000\tg1\nchain0003\t90000\tg2\nchain0004.g1\t9\tg1\nchain0004.g2\t9\tg2\n"
            def go(hand, ends="", groups=G, cut=True):
                for n, t in (("h", "# D09\n" + hand), ("e", "#h\n" + ends), ("g", groups)): open(f"{d}/{n}", "w").write(t)
                r = run("review/hand_links.py", f"{d}/h", f"{d}/agp", f"{d}/g", f"{d}/e", f"{d}/br", *(["--cutLinks", f"{d}/cl"] if cut else [])); self.assertEqual(r.returncode, 0, r.stderr)
                return [tuple(l.split("\t")) for l in r.stdout.splitlines()[1:]]
            row = "chain0002-\tchain0001+\tttt\twhy\n"; old = "chain0001c+\tchain0002-\t0\tNA\t85448\n"
            self.assertEqual(go(row, old), [("moved_end", "chain0001+", "chain0002-", "ttt", "chain0001c+", "chain0001b-")])
            self.assertEqual(go(row.replace("chain0002", "utg:utg3l"), old)[0][:3], ("moved_end", "chain0001+", "chain0002-"))
            self.assertEqual(go(row), [("against_cut", "chain0001+", "chain0002-", "ttt", ".", "chain0001b-")])                 # no graph link, but it outranks the cut link
            self.assertEqual(go(row, cut=False), [("old_name", "chain0001+", "chain0002-", "ttt", "chain0001c+", ".")])
            self.assertEqual(go(row, "chain0001+\tchain0002-\t9\t20\t9000\n", cut=False), [])                                # the graph has it where the row says
            self.assertEqual(go("chain0001+\tchain0001b.g1-\tcurated\n"), [])                                                # the cut link itself
            self.assertEqual(go("chain0001+\tchain0001c-\tcurated\n", cut=False), [])                                        # names a later piece: written since
            self.assertEqual(go("chain0001-\tchain0002+\tttt\nchain0002+\tchain0003-\tttt\n"), [])                          # the left end did not move
            self.assertEqual(go("chain0002+\tchain0004-\tttt\nchain0002-\tchain0009+\tttt\n"),
                             [("gone", "chain0004-", "chain0002+", "ttt", "chain0004.g1-,chain0004.g2-", "."), ("gone", "chain0009+", "chain0002-", "ttt", ".", ".")])
            # the core in g2, whose arm is not there: its hand link there has nothing to outrank
            self.assertEqual(go("chain0001b.g2-\tchain0003+\tttt\n"), [])
class CountModel(unittest.TestCase):
    """group_joint.py, order_count.py and compare_models.py (settings group_method: joint, order_method: count)"""
    def genome(self, d, seed=1, chroms=3):
        """chains cut from made-up chromosomes, two haplotypes each (the last chromosome has one), one shared chain; Hi-C pairs fall as 1/distance.
        -> {chain: (chromosome, haplotype, start, end, strand)}"""
        import numpy as np, gzip
        rg = np.random.default_rng(seed); C = {}; n = 0
        for k in range(chroms):
            for h in (0, 1):
                if k == chroms - 1 and h: continue
                p = 0
                while p < 30e6:
                    e = min(p + int(rg.uniform(3e6, 7e6)), 30_000_000); e = 30_000_000 if 30e6 - e < 1e6 else e
                    if k == 0 and h == 0 and p == 0: C["s0"] = (k, 2, 0, 4_000_000, "+"); p = 4_000_000; continue
                    if k == 0 and h == 1 and p == 0: p = 4_000_000; continue
                    C[f"c{n}"] = (k, h, p, e, "+-"[int(rg.integers(2))]); n += 1; p = e
        S = {(k, h): sorted((v[2], c) for c, v in C.items() if v[0] == k and v[1] in (h, 2)) for k in range(chroms) for h in ((0, 1) if k < chroms - 1 else (0,))}
        def at(k, h, x):
            st = np.array([a for a, _ in S[(k, h)]]); return [S[(k, h)][i][1] for i in np.searchsorted(st, x, side="right") - 1]
        P = []
        def put(k, h, x, k2, h2, y):
            for c, u, e, v in zip(at(k, h, x), x, at(k2, h2, y), y):
                f = lambda c, u: int(u - C[c][2] + 1 if C[c][4] == "+" else C[c][3] - u); P.append((c, f(c, u), e, f(e, v)))
        for k, h in S:
            x = rg.uniform(0, 30e6, 25000); y = x + 10 ** rg.uniform(4, 7.47, 25000) * rg.choice([-1, 1], 25000); q = (y > 0) & (y < 30e6); put(k, h, x[q], k, h, y[q])
        K = list(S)
        for a in K:
            for b in K:
                if a <= b: m = 900 if a[0] == b[0] and a != b else 300; put(*a, rg.uniform(0, 30e6, m), *b, rg.uniform(0, 30e6, m))
        with gzip.open(f"{d}/pairs.tsv.gz", "wt") as o: o.writelines("\t".join(map(str, r)) + "\n" for r in P)
        T = {}; L = {}
        for a, _, b, _ in P:
            T[a] = T.get(a, 0) + 1; T[b] = T.get(b, 0) + 1
            if a != b: e = tuple(sorted((a, b))); L[e] = L.get(e, 0) + 1
        w = lambda f, t: self.write(f"{d}/{f}", t)
        w("links.tsv", "".join(f"{c}\t.\t{n}\n" for c, n in T.items()) + "".join(f"{a}\t{b}\t{n}\n" for (a, b), n in L.items())); w("fai", "".join(f"{c}\t{v[3] - v[2]}\n" for c, v in C.items())); w("shared", "s0\n")
        al = "#\n"
        for a, v in C.items():
            for b, u in C.items():
                ov = min(v[3], u[3]) - max(v[2], u[2])
                if v[0] == u[0] and v[1] == 0 and u[1] == 1 and ov > 2e5: al += f"{a}\t{b}\t{int(ov * .8)}\t{int(ov * .8)}\t0.01\t3\n"
        w("alleles", al); return C
    def write(self, f, t):
        with open(f, "w") as o: o.write(t)
    def rows(self, f):
        with open(f) as fh: return [l.rstrip("\n").split("\t") for l in fh if l[0] != "#"]
    def rows_of(self, t): return [l.split("\t") for l in t.splitlines() if l and l[0] != "#"]
    def py(self, *a):
        o = subprocess.run([sys.executable, *map(str, a)], capture_output=True, text=True); self.assertEqual(o.returncode, 0, o.stderr); return o.stdout + o.stderr

    def test_group_joint(self):
        """sets and haplotypes of a small genome, its shared chain on both haplotypes, and the chromosome with one haplotype called so"""
        with tempfile.TemporaryDirectory() as d:
            C = self.genome(d); log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 3, "--ploidy", 2, "--shared", f"{d}/shared")
            G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; ch = dict(self.rows(f"{d}/g.chroms.tsv")); self.assertEqual(G.pop("s0"), "shared")
            self.assertEqual(len(ch), 5); by = {}
            for c, g in G.items(): by.setdefault(g, set()).add(C[c][:2])
            self.assertTrue(all(len(v) == 1 for v in by.values()), by); self.assertEqual(len({next(iter(v)) for v in by.values()}), 5)
            for g, v in by.items(): self.assertEqual({next(iter(by[x]))[0] for x in by if ch[x] == ch[g]}, {next(iter(v))[0]})
            sh = self.rows(f"{d}/g.shared.tsv")[0]; self.assertEqual({next(iter(by[g])) for g in sh[4].split(",")}, {(0, 0), (0, 1)}); self.assertEqual(sh[2], ch[sh[4].split(",")[0]])
            self.assertEqual(len([l for l in log.splitlines() if l.startswith("# WARNING (D05)") and "one haplotype with no homolog" in l]), 1, log)
            log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 2, "--shared", f"{d}/shared"); self.assertIn("3 chromosome sets for 4 chromosomes", log)

    def model(self, d, spans, depth, seed=1, trans=0.002, uneven=0.0, extra="", arms=None):
        """a grouping case by expected counts: spans [(chromosome, haplotype, start, end)] in Mb. Contact on one haplotype falls as 1/distance, a
        tenth of it shows on the homolog, and `trans` per Mb^2 everywhere, which varies by e^`uneven` between pairs of chains. extra: more lines for the allele table. arms (where, a, b): the arms of
        chromosome 0, which meet there, touch only a x background, and chromosomes 1 and 2 touch b x. -> chains"""
        import numpy as np
        rg = np.random.default_rng(seed); N = len(spans); C = [f"c{i:03d}" for i in range(N)]; T = [0] * N; L = []
        F = lambda x: x * np.log(x) - x if x > 0 else 0.0
        for i, (k, h, s, e) in enumerate(spans):
            for j in range(i):
                k2, h2, s2, e2 = spans[j]; m = trans * (e - s) * (e2 - s2) * float(np.exp(rg.normal(0, uneven)))
                far = arms and k == k2 == 0 and (s >= arms[0]) != (s2 >= arms[0]); m *= arms[1] if far else arms[2] if arms and {k, k2} == {1, 2} else 1.0
                if k == k2 and not far: a, b, c, g = (s, e, s2, e2) if s <= s2 else (s2, e2, s, e); m += (1.0 if h == h2 else 0.1) * (F(max(g - a, 0.1)) - F(max(g - b, 0.1)) - F(max(c - a, 0.1)) + F(max(c - b, 0.1)) if c >= b else 3.0 * (min(b, g) - c))
                n = int(rg.poisson(max(m, 0) * depth))
                if n: L.append(f"{C[j]}\t{C[i]}\t{n}\n"); T[i] += n; T[j] += n
        al = [f"{C[j]}\t{C[i]}\t{int(o * 8e5)}\t{int(o * 8e5)}\t0.01\n" for i, (k, h, s, e) in enumerate(spans) for j, (k2, h2, s2, e2) in enumerate(spans[:i]) for o in [min(e, e2) - max(s, s2)] if k == k2 and h != h2 and o > 0.1]
        self.write(f"{d}/links.tsv", "".join(f"{c}\t.\t{n}\n" for c, n in zip(C, T)) + "".join(L)); self.write(f"{d}/fai", "".join(f"{c}\t{int((v[3] - v[2]) * 1e6)}\n" for c, v in zip(C, spans))); self.write(f"{d}/alleles", "#\n" + "".join(al) + extra); return C
    def grouped(self, d, spans, C, chroms):
        """runs group_joint.py; checks that no set or group mixes chromosomes or haplotypes -> (groups by chain, sets, log)"""
        log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", chroms, "--ploidy", 2); G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; ch = dict(self.rows(f"{d}/g.chroms.tsv")); sets = {}; of = {}
        for c, v in zip(C, spans):
            if G[c] in ch: sets.setdefault(ch[G[c]], set()).add(v[0]); of.setdefault(G[c], set()).add(v[:2])
        self.assertTrue(all(len(v) == 1 for v in sets.values()), (sets, log)); self.assertTrue(all(len(v) == 1 for v in of.values()), (of, log)); return G, sets, log

    def repeat_case(self, d, seed):
        """Late repeats from phase zero with sparse contacts and at most one rival peer."""
        import numpy as np
        spans = [(k, h, 2*x, 2*x+2) for k in range(5) for h in (0, 1) for x in range(10)]
        self.model(d, spans, 100, seed=seed, trans=0.004)
        rng = np.random.default_rng(seed)
        with open(d+"/links.tsv", "a") as links, open(d+"/fai", "a") as lengths, open(d+"/repeat", "w") as rep:
            for i in range(100):
                c = f"r{i:02d}"
                print(c, 30000, sep="\t", file=lengths)
                print(c, 30000, 0.9, sep="\t", file=rep)
                for start, n in ((0, 1+i%8), (10, int(i >= 50))):
                    for j in rng.choice(10, n, replace=False):
                        print(c, f"c{start+j:03d}", int(rng.integers(1, 8)), sep="\t", file=links)
        self.py(f"{R}/scripts/group_joint.py", d+"/links.tsv", d+"/alleles", d+"/fai", d+"/g",
                "--chroms", 5, "--ploidy", 2, "--repeat", d+"/repeat")
        return ({r[0]: r for r in self.rows(d+"/g.decisions.tsv")}, self.rows(d+"/g.repeat_phase.tsv"))

    def test_repeat_phase_is_advisory(self):
        with tempfile.TemporaryDirectory() as d:
            decisions, audit = self.repeat_case(d, 1)
            self.assertEqual({r[8] for r in audit}, {"0", "1"})
            self.assertEqual({r[0] for r in audit},
                             {c for c, row in decisions.items() if c.startswith("r") and row[4] == "accepted"})
            for r in audit:
                self.assertEqual(len(r), 9)
                self.assertEqual(r[1:4], decisions[r[0]][1:4])
                self.assertEqual(r[3], decisions["c000"][3])
                self.assertNotEqual(r[3], r[4])
                self.assertGreaterEqual(float(r[5]), 3)
                if float(r[6]) != 3:  # printed margins are rounded
                    self.assertEqual(float(r[6]) < 3, r[8] == "1")

    def test_phase_join_review(self):
        import gzip
        from pathlib import Path
        sys.path.insert(0, R)
        from agentssembler.report import group_cases
        spans = [(k, h, 2*x, 2*x+2) for k in range(5) for h in (0, 1) for x in range(10)]
        with tempfile.TemporaryDirectory() as d:
            chains = self.model(d, spans, 100, trans=.004)
            w = Path(d)
            g = w/"10_groups"
            g.mkdir()
            agp, pairs = w/"chains.agp", w/"pairs.gz"
            with agp.open("w") as f:
                for c in chains:
                    if c in ("c000", "c001", "c002"):
                        print(c, 1, 1000000, 1, "W", c+"a", 1, 1000000, "+", file=f)
                        print(c, 1000001, 2000000, 2, "W", c+"b", 1, 1000000, "-", file=f)
                    else:
                        print(c, 1, 2000000, 1, "W", c, 1, 2000000, "+", file=f)
            with gzip.open(pairs, "wt") as f:
                for i, c in enumerate(chains[:3]):
                    # Two directions, one contact position on either side of
                    # the cut. The third example relies on one rival peer.
                    for pos, peers in [(1000000, ("c004", "c005")),
                                       (1000001, ("c014", "c015" if i != 2 else "c014"))]:
                        if i == 1:
                            pos = 2000001-pos
                        f.write(f"{c} {pos} {peers[0]} 50\n"*5)
                        f.write(f"{peers[1]} 50 {c} {pos}\n"*6)
                    f.write(f"c01{i} 1 {c} 1000000\n"*50)  # allele
                    f.write(f"{c} 1000001 c020 1\n"*50)  # another chromosome
            def run(*extra):
                self.py(f"{R}/scripts/group_joint.py", w/"links.tsv", w/"alleles", w/"fai", g/"groups",
                        "--ploidy", 2, "--chroms", 5, *extra)
                return {r[0]: r for r in self.rows(g/"groups.decisions.tsv")}
            initial = run()
            original = (g/"groups.margins.tsv").read_bytes()
            result = run("--phaseJoins", agp, pairs)
            self.assertEqual((g/"groups.margins.tsv").read_bytes(), original)
            self.assertEqual([c for c in chains if initial[c][4] != result[c][4]], chains[:2])
            self.assertEqual([result[c][4::2] for c in chains[:2]], [["review", "phase_switch"]]*2)
            a, b = self.rows(g/"groups.review.tsv")
            self.assertIn("after 1000000 bp", a[3])
            self.assertIn("left 11/0, right 0/11", a[3])
            self.assertIn("left 0/11, right 11/0", b[3])
            self.assertIn("all 2 phase_switch cases", " ".join(group_cases(d)[1]))

    def test_join_boundaries(self):
        from pathlib import Path
        sys.path.insert(0, f"{R}/scripts")
        from phase_switch import joins
        with tempfile.TemporaryDirectory() as d:
            agp = Path(d)/"chains.agp"
            agp.write_text("c 1 20 1 W a\nc 21 30 2 N 10\nc 31 50 3 W b\nc 51 100 4 W x\n")
            self.assertEqual(joins(agp, {"c": 100}), {"c": [50]})
            with self.assertRaises(ValueError):
                joins(agp, {"c": 101})
            agp.write_text("c 1 20 1 W a\nc 20 50 2 W b\n")
            with self.assertRaises(ValueError):
                joins(agp, {"c": 50})

    def test_phase_join_margin(self):
        from collections import Counter
        import math
        sys.path.insert(0, f"{R}/scripts")
        from phase_switch import strongest, strength
        groups = dict(a=0, b=0, c=1, d=1, e=2, f=2)
        left, right = Counter(a=30, b=5), Counter(c=5, d=30)
        threshold = 5*math.log(2)
        self.assertEqual(strength(left, Counter()), threshold)
        self.assertLess(strength(left, Counter(x=1)), 3.)
        def check(r, m=3.):
            return strongest([1, 2], [left, Counter(), r], 0, groups, m)
        self.assertEqual(check(right, threshold)[1:3], (1, 1))
        self.assertIsNone(check(right, threshold+.01))
        self.assertIsNone(check(left))
        self.assertIsNone(check(Counter(c=30, f=30)))  # never pool rivals
        self.assertEqual(check(Counter(e=20, f=20))[2], 2)

    def test_late_branch_review(self):
        """Only the phase evidence of a fork-dependent placement is held out."""
        from pathlib import Path
        sys.path.insert(0, R)
        from agentssembler.report import group_cases
        spans = [(k, h, 2*x, 2*x+2) for k in range(5) for h in (0, 1) for x in range(10)]
        with tempfile.TemporaryDirectory() as d:
            self.model(d, spans, 100, trans=0.004)
            w = Path(d)
            g = w/"10_groups"
            g.mkdir()
            with (w/"fai").open("a") as f:
                for c in ("late", "other", "fork", "safe"):
                    print(c, 30000, sep="\t", file=f)
            with (w/"links.tsv").open("a") as f:
                f.write("late\tc010\t2\nother\tc011\t1\n")
                for c in ("c002", "c003", "c004", "c005"):
                    print("safe", c, 1, sep="\t", file=f)
            (w/"connectors").write_text("fork\n")
            (w/"repeats").write_text("late\t30000\t0.9\n")
            edges = ("late+\tc000-\t0\tNA\t15000\nother-\tc001+\t0\tNA\t15000\n"
                     "safe+\tc002-\t0\tNA\t15000\n")

            def run_links(text):
                (w/"edges").write_text(text)
                self.py(f"{R}/scripts/group_joint.py", w/"links.tsv", w/"alleles", w/"fai", g/"groups",
                        "--ploidy", 2, "--chroms", 5, "--endLinks", w/"edges",
                        "--connectors", w/"connectors", "--repeat", w/"repeats")
                return {r[0]: r for r in self.rows(g/"groups.decisions.tsv")}

            initial = run_links(edges)
            original = (g/"groups.margins.tsv").read_bytes()
            data = run_links(edges + "late+\tfork-\t0\tNA\t22000\nother-\tfork+\t0\tNA\t22000\n"
                             "safe+\tfork-\t0\tNA\t22000\n")
            self.assertEqual(original, (g/"groups.margins.tsv").read_bytes())
            for c in ("late", "other"):
                self.assertEqual(initial[c][4], "accepted")
                self.assertEqual(data[c][4::2], ["review", "branched_phase"])
            self.assertEqual(data["late"][3], data["c000"][3])
            self.assertEqual(data["c000"][4], "accepted")
            self.assertEqual(data["safe"][4], "accepted")
            self.assertEqual(data["fork"][4], "unplaced")
            self.assertFalse(self.rows(g/"groups.repeat_phase.tsv"))
            issue, = [r for r in self.rows(g/"groups.review.tsv") if r[2].startswith("late=")]
            self.assertIn("late+ to c000- or fork-", issue[3])
            self.assertIn("c000=", issue[4])
            queue, = self.rows(g/"groups.queue.tsv")
            self.assertEqual(queue[0:3], ["branched_phase", ".", "2"])
            self.assertEqual(set(queue[-1].split(",")), {data[c][5] for c in ("late", "other")})
            self.assertIn("all 2 branched_phase cases", " ".join(group_cases(d)[1]))

    def test_late_sole_allele(self):
        """A single allele can propose a grouping, but cannot certify the chromosome on its own."""
        from pathlib import Path
        spans = [(k, h, 2*x, 2*x+2) for k in range(5) for h in (0, 1) for x in range(10)]
        with tempfile.TemporaryDirectory() as d:
            self.model(d, spans, 100, trans=0.004)
            for name, text in (("fai", "late\t90000\n"), ("alleles", "c000\tlate\t70000\t70000\t0.01\n")):
                with (Path(d)/name).open("a") as f:
                    f.write(text)
            self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai",
                    f"{d}/g", "--chroms", 5, "--ploidy", 2)
            data = {r[0]: r for r in self.rows(f"{d}/g.decisions.tsv")}
            self.assertEqual(data["late"][2], data["c000"][2])
            self.assertNotEqual(data["late"][3], data["c000"][3])
            self.assertEqual(data["late"][4::2], ["review", "sole_allele"])
            self.assertEqual(data["c000"][4], "accepted")
            issue, = [r for r in self.rows(f"{d}/g.review.tsv") if r[1] == "sole_allele"]
            self.assertTrue(issue[4].startswith("c000="))


    def test_group_joint_sparse(self):
        """a fragmented assembly where most pairs of chains have no Hi-C: the background is read from how many, not taken to be nothing"""
        spans = [(k, h, 2.0 * x, 2.0 * x + 2) for k in range(5) for h in (0, 1) for x in range(20)]
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 25, trans=0.004); G, sets, log = self.grouped(d, spans, C, 5); self.assertIn("from the pairs of chains with no Hi-C", log); self.assertEqual(len(sets), 5, log); self.assertLess(sum(g == "unassigned" for g in G.values()), 20)

    def test_group_joint_split_chromosome(self):
        """too many sets: the two arms that clearly touch are joined, not the two whole chromosomes that touch a little, though those have four times
        the contacts; with the arms left in two sets the report says so"""
        spans = [(k, h, 10.0 * x, 10.0 * x + 10) for k in range(7) for h in (0, 1) for x in range(8)]
        def sets(seed, uneven, arms, chroms):   # the arms are not phased to each other here, so only the sets are checked
            with tempfile.TemporaryDirectory() as d:
                C = self.model(d, spans, 60, seed=seed, uneven=uneven, arms=arms); log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", chroms, "--ploidy", 2)
                G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; ch = dict(self.rows(f"{d}/g.chroms.tsv")); out = {}
                for c, v in zip(C, spans): out.setdefault(ch.get(G[c]), set()).add(v[0])
                return sorted(map(sorted, out.values())), log
        got, log = sets(2, 0.5, (40.0, 1.7, 1.4), 7); self.assertEqual(got, [[k] for k in range(7)], log)
        self.assertNotIn("# displaced:", log); self.assertIn("# not displaced:", log)   # whole haplotypes with a few stray pairs to another chromosome's: once named, by Hi-C pairs counted over all pairs of chains
        got, log = sets(1, 0.2, (40.0, 2.2, 1.0), 8); self.assertEqual(got, [[0], [0]] + [[k] for k in range(1, 7)], log); self.assertIn("look like one chromosome in two sets", log)
        got, log = sets(1, 0.2, (40.0, 2.2, 1.0), 7); self.assertEqual(got, [[k] for k in range(7)], log); self.assertNotIn("look like one chromosome", log)

    def test_group_joint_identical_copies(self):
        """a chain identical to a longer one of its own haplotype goes to the other haplotype where that lacks the sequence, and is left out where it has it"""
        for gap in (True, False):
            spans = [(k, h, 10.0 * x, 10.0 * x + 10) for k in range(4) for h in (0, 1) for x in range(5) if not (gap and (k, h, x) == (0, 1, 2))] + [(0, 0, 20.0, 23.0)]; n = len(spans); last = f"c{n - 1:03d}"
            with tempfile.TemporaryDirectory() as d:
                C = self.model(d, spans, 100, extra=f"c002\t{last}\t2700000\t2700000\t0.00001\n"); log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 2)
                G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; M = {r[0]: r for r in self.rows(f"{d}/g.margins.tsv")}; other = C[spans.index((0, 1, 10.0, 20.0))]
                self.assertEqual((G[last], M[last][6]), (G[other], "identical") if gap else ("unassigned", "own_allele"), log)

    def test_group_joint_ploidy_one(self):
        """at ploidy 1 a chain identical to a longer one of its chromosome is left out: there is no other haplotype to put it on (once each made a group of its own)"""
        spans = [(k, 0, 10.0 * x, 10.0 * x + 10) for k in range(4) for x in range(5)] + [(0, 0, 20.0, 23.0)]; last = f"c{len(spans) - 1:03d}"
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 100, extra=f"c002\t{last}\t2700000\t2700000\t0.00001\n"); log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 1)
            G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; self.assertEqual(G.pop(last), "unassigned", log); self.assertEqual(len(set(G.values())), 4, log); self.assertNotIn("unassigned", G.values())
            self.assertEqual({r[0]: r[6] for r in self.rows(f"{d}/g.margins.tsv")}[last], "own_allele"); self.assertEqual(len(self.rows(f"{d}/g.chroms.tsv")), 4)

    def test_group_joint_satellite_alleles_at_ploidy_one(self):
        """two satellite chains that align as alleles: with one copy's reads between them the shorter is left out, with two copies' reads, or no depth given, both stay"""
        spans = [(k, 0, 10.0 * x, 10.0 * x + 10) for k in range(4) for x in range(5)] + [(0, 0, 20.0, 23.0)]; last = f"c{len(spans) - 1:03d}"
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 100, extra=f"c002\t{last}\t2700000\t2700000\t0.004\n"); self.write(f"{d}/rep", "".join(f"{c}\t1\t{0.7 if c in ('c002', last) else 0.01}\n" for c in C))
            for dep, want in ((33, "unassigned"), (66, None), (0, None)):
                self.write(f"{d}/cls", "".join(f"{c}\t1\t{dep if c in ('c002', last) else 66}\n" for c in C)); x = ("--classDepth", f"{d}/cls", "--hap", 66) if dep else ()
                log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 4, "--ploidy", 1, "--repeat", f"{d}/rep", *x)
                G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; self.assertEqual(G[last], want or G["c002"], (dep, log)); self.assertNotEqual(G["c002"], "unassigned", log); self.assertEqual({r[0]: r[6] for r in self.rows(f"{d}/g.margins.tsv")}[last] == "own_allele", bool(want))

    def test_group_joint_far_pairs(self):
        """two chains of one chromosome that touch no more than strangers count little against a set where the pair says nothing of haplotypes (a shared
        chain, or ploidy 1), and in full between chains of a haplotype, whose missing contact is what tells the haplotypes apart"""
        sys.path.insert(0, f"{R}/scripts"); import group_joint as gj, numpy as np
        v = np.array([-36.0, -5.0, 0.0, 5.0, 40.0]); z = np.zeros(5); hc, _, hs = gj.robust(v, z, v, False); h1, _, s1 = gj.robust(v, z, v, True); f = np.log(0.1)
        self.assertLess(hc[0], -35); self.assertTrue(np.allclose(hs, s1) and np.allclose(h1, hs)); self.assertTrue(f - 0.01 < hs[0] < f + 0.01 and hs[0] < hs[1] < hs[2] < hs[3] < hs[4] < 7, hs)
        self.assertTrue(np.allclose(hs[3:], hc[3:], atol=0.11))   # what speaks for a set is as it was

    def test_group_joint_whole_chromosomes(self):
        """chains that are whole chromosomes or arms; X keeps its one haplotype though a small chain is its allele"""
        import numpy as np
        rg = np.random.default_rng(3); spans = []
        for k in range(16):
            n = float(rg.uniform(50, 150))
            for h in ((0, 1) if k < 15 else (0,)): c = float(rg.uniform(0.3, 0.7)) * n; spans += [(k, h, 0.0, c), (k, h, c, n)] if rg.random() < 0.6 or k == 15 else [(k, h, 0.0, n)]
        x = [i for i, v in enumerate(spans) if v[0] == 15]; spans += [(15, 0, 5.0, 5.2)]; n = len(spans)
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 200, trans=0.005, uneven=0.2, extra=f"c{x[0]:03d}\tc{n - 1:03d}\t60000\t60000\t0.01\n"); G, sets, log = self.grouped(d, spans, C, 16); self.assertEqual(len(sets), 16, log)
            self.assertEqual(len({G[C[i]] for i in x}), 1, log); self.assertNotIn(G[C[x[0]]], ("unassigned", "shared"), log); self.assertIn("one haplotype with no homolog", log)

    def test_group_joint_own_allele(self):
        """a chain that Hi-C holds to a haplotype where a longer chain is its allele is left out and named, its allele on the other
        haplotype notwithstanding; nothing else is"""
        spans = [(k, h, 10.0 * x, 10.0 * x + 10) for k in range(4) for h in (0, 1) for x in range(5)] + [(0, 0, 20.0, 23.0)]; n = len(spans)
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 100, extra=f"c002\tc{n - 1:03d}\t2700000\t2700000\t0.01\n")
            G, sets, log = self.grouped(d, spans, C, 4); self.assertEqual(len(sets), 4, log); self.assertEqual([c for c in C if G[c] == "unassigned"], [C[-1]], log); self.assertIn("own_allele", log)
            self.assertEqual({r[0]: r[6] for r in self.rows(f"{d}/g.margins.tsv")}[C[-1]], "own_allele")


    def test_evaladopt(self):
        """a chromosome left out is not a chromosome recovered, and swapped haplotypes are counted"""
        with tempfile.TemporaryDirectory() as d:
            for x in ("12_broken", "10_groups"): os.makedirs(f"{d}/{x}")
            C = [(f"{k}{h}{i}", f"g{k}{h}", f"c{k}") for k in range(3) for h in "ab" for i in range(2)]; w = self.write; w(f"{d}/12_broken/chains.fasta.fai", "".join(f"{c}\t1000000\n" for c, _, _ in C)); w(f"{d}/10_groups/final.chroms.tsv", "".join(sorted({f"{g}\t{k}\n" for _, g, k in C})))
            w(f"{d}/10_groups/final.tsv", "".join(f"{c}\t1000000\t{g}\n" for c, g, _ in C)); w(f"{d}/10_groups/final.shared.tsv", "#\n"); w(f"{d}/r.chroms.tsv", "g0a\tc7\ng0b\tc7\ng1a\tc8\ng1b\tc8\n")
            w(f"{d}/r.tsv", "".join(f"{c}\t1000000\t{'unassigned' if k == 'c2' else 'g1b' if c == '1a0' else g}\n" for c, g, k in C)); o = self.py(f"{R}/scripts/review/evaladopt.py", d, f"{d}/r")
            for t in ("recovered 2/3", "left out 4.0 Mb", "other haplotype 1.0 Mb", "c2:0.00"): self.assertIn(t, o)

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_order_count(self):
        """the true order from Hi-C alone; a false link kept and flagged, since links outrank Hi-C; a telomere faces out; --scoreOrders"""
        F = {"+": "-", "-": "+"}
        with tempfile.TemporaryDirectory() as d:
            C = self.genome(d, 3); g1 = sorted((v[2], c, v[4]) for c, v in C.items() if v[0] == 1 and v[1] == 0); self.write(f"{d}/groups", "#\n" + "".join(f"{c}\t{v[3] - v[2]}\t{'g01' if any(c == x[1] for x in g1) else 'unassigned'}\n" for c, v in C.items()))
            true = [c + o for _, c, o in g1]; back = [x[:-1] + F[x[-1]] for x in reversed(true)]; n = len(true); self.assertGreater(n, 4)
            def order(links="#\n", tel="#\n"):
                self.write(f"{d}/l", links); self.write(f"{d}/t", tel); self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/pairs.tsv.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, "--junctionsOut", f"{d}/j", "--flagsOut", f"{d}/f")
                return [r[2] + r[3] for r in self.rows(f"{d}/o") if r[1] != "."]
            self.assertIn(order(), (true, back)); J = self.rows(f"{d}/j"); self.assertEqual(len(J), n - 1); self.assertGreater(min(float(r[5]) for r in J), 3)
            x, y = true[0], true[-1]; o = order(links=f"#\n{x}\t{y[:-1]}{F[y[-1]]}\tdirect\n"); self.assertTrue(any({a, b} == {x, y} or {a, b} == {x[:-1] + F[x[-1]], y[:-1] + F[y[-1]]} for a, b in zip(o, o[1:])), o)
            self.assertIn("link_against_hic", {r[1] for r in self.rows(f"{d}/f")})
            m = true[2]; t = "T-" if m[-1] == "+" else "-T"; o = order(tel=f"#\n{m[:-1]}\t1\t.\t.\t{t}\n"); self.assertIn(m if o[0][:-1] == m[:-1] else m[:-1] + F[m[-1]], (o[0], o[-1])); self.assertIn("telomere_against_hic", {r[1] for r in self.rows(f"{d}/f")})
            self.write(f"{d}/q", "".join(f"{k}\tg01\t{','.join(v)}\n" for k, v in (("t", true), ("b", back), ("w", true[1:] + true[:1])))); self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/pairs.tsv.gz", f"{d}/fai", f"{d}/sc", "--kernelDir", d, "--scoreOrders", f"{d}/q")
            sc = {r[0]: float(r[3]) for r in self.rows(f"{d}/sc")}; self.assertAlmostEqual(sc["t"], sc["b"], delta=0.2); self.assertGreater(sc["t"], sc["w"] + 10)

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_order_search(self):
        """the C search against whole sums: every move it can make, the climb's end, and the search on lumps (Wide) against the plain one"""
        import ctypes, numpy as np
        sys.path.insert(0, f"{R}/scripts"); import order_count as oc, itertools
        with tempfile.TemporaryDirectory() as d:
            lib = oc.library(d); rg = np.random.default_rng(5); kn = 12 * 18; sep = np.concatenate([2.0 ** (16 + o) * (1 + np.arange(18) / 16) - 65536 for o in range(12)])
            def made(n, noise):
                ln = rg.integers(200000, 3000000, n); S = 2 * n; T = np.zeros((S * (S - 1) // 2, kn), np.float32); p = np.r_[0, np.cumsum(ln + 20000)]
                for q in range(S):
                    for r in range(q):
                        u, v = r // 2, q // 2
                        if u != v: true = (r % 2 == 1 and q % 2 == 0); s0 = p[v] - p[u] - ln[u]; T[q * (q - 1) // 2 + r] = (1.0 if true else 0.4) * 40 / (1 + sep / 1e6 + s0 / 3e6) - 6 + rg.normal(0, noise)
                return oc.Search(lib, T, kn, ln, 20000, np.zeros(S))
            S = made(5, 8.0); o = (oc.I_(rg.permutation(5)), oc.I_(rg.integers(0, 2, 5))); v, t, _, done = S.climb(o, 100); self.assertTrue(done); self.assertAlmostEqual(v, S.total(t), places=2)
            for ty in range(5):                                                                # no move of any kind beats the order the climb ended at
                for i, j, k in itertools.combinations(range(6), 3): self.assertLess(S.total(S.apply(t, (ty, i, j, k))), v + 0.02)
            jl = S.losses(t)[0]; best = min(v - S.total(S.apply(t, (ty, i, j, k))) for ty in range(1, 5) for i, j, k in itertools.combinations(range(6), 3) if 2 in (i, j, k)); self.assertLessEqual(jl[2], best + 0.02)
            S = made(36, 1.0); W = oc.Wide(S); W.WIN, W.LUMPS = 14, 12; o = (oc.I_(np.arange(36)), oc.I_(np.zeros(36)))
            P = W.packed(o, [0, 5, 6, 20, 36]); a = P.total((oc.I_([0, 1, 2, 3]), oc.I_([0, 0, 0, 0]))); b = P.total((oc.I_([2, 0, 1, 3]), oc.I_([1, 0, 0, 0]))); S.bonus(S.tb)
            o2 = W.unpack(o, [0, 5, 6, 20, 36], (oc.I_([2, 0, 1, 3]), oc.I_([1, 0, 0, 0]))); self.assertAlmostEqual(b - a, S.total(o2) - S.total(o), delta=1e-2 * abs(b - a) + 0.5)
            start = (oc.I_(np.r_[np.arange(20, 30), np.arange(0, 20), np.arange(30, 36)]), oc.I_(np.zeros(36))); f = S.climb(start, 200); w = W.climb(start, 200); self.assertAlmostEqual(f[0], w[0], delta=0.05); self.assertEqual(oc.canon(f[1]), oc.canon(w[1]))

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_faint_places(self):
        """a unit's own score and the room it makes, against whole sums; the place taken pays for harm and earns nothing for room; confidences and moves follow the new places"""
        import itertools, numpy as np
        sys.path.insert(0, f"{R}/scripts"); import order_count as oc
        with tempfile.TemporaryDirectory() as d:
            lib = oc.library(d); kn = 12 * 18; sep = np.concatenate([2.0 ** (16 + o) * (1 + np.arange(18) / 16) - 65536 for o in range(12)])
            for seed in range(12):
                rg = np.random.default_rng(seed); n = 7; ln = rg.integers(100000, 3000000, n); a, b = rg.normal(0, 30, (2, n * (2 * n - 1), 1)); T = (a / (1 + sep / 1e6) + b / (1 + sep / 1e5)).astype(np.float32); S = oc.Search(lib, T, kn, ln, 20000, np.zeros(2 * n))
                o = (oc.I_(rg.permutation(5)), oc.I_(rg.integers(0, 2, 5))); own, shift = S.places(o, 5); base = S.total(o); put = lambda o, v, p, t: (oc.I_(np.insert(o[0], p, v)), oc.I_(np.insert(o[1], p, t)))
                for p in range(6):
                    for t in (0, 1): self.assertAlmostEqual(S.total(put(o, 5, p, t)) - base, own[p, t] + shift[p], places=2)
                self.assertEqual((shift[0], shift[5]), (0.0, 0.0))                                       # outside, nobody makes room
                val = {(p, t): own[p, t] + min(shift[p], 0) for p in range(6) for t in (0, 1)}; (p, t), best = max(val.items(), key=lambda x: x[1])
                jl = np.arange(10.0, 16.0); hu = np.arange(10.0).reshape(5, 2); ul = hu + 50; tie = [(1.0, (2, i, j, k)) for i, j, k in itertools.combinations(range(6), 3)]
                q, (jl2, hu2, ul2, tie2) = oc.put_faint(S, np.zeros(2 * n), o, [5], (jl, hu, ul, tie)); self.assertEqual([x.tolist() for x in q], [x.tolist() for x in put(o, 5, p, t)])
                turn, move = best - val[p, 1 - t], best - max(v for (x, _), v in val.items() if x != p); np.testing.assert_allclose(ul2[p], (turn, move)); np.testing.assert_allclose(hu2[p], (turn, move))
                np.testing.assert_allclose(jl2[[p, p + 1]], move); np.testing.assert_allclose(np.delete(jl2, [p, p + 1]), np.delete(jl, p)); np.testing.assert_allclose(np.delete(ul2, p, 0), ul)
                for (_, m), (_, m2) in zip(tie, tie2):                                                  # the same move of the others, whatever the faint unit goes with
                    x, y = S.apply(o, m), S.apply(q, m2); k = y[0] != 5; self.assertEqual((x[0].tolist(), x[1].tolist()), (y[0][k].tolist(), y[1][k].tolist()))
                # a telomere faces out at the left end, then at both
                tb = np.zeros(2 * n); tb[2 * o[0][0] + o[1][0]] = oc.BIG; self.assertNotEqual(oc.put_faint(S, tb, o, [5, 6], (jl, hu, ul, tie))[0][0][0], 5); tb[2 * o[0][-1] + 1 - o[1][-1]] = oc.BIG
                q, (jl2, hu2, ul2, _) = oc.put_faint(S, tb, o, [5, 6], (jl, hu, ul, tie)); self.assertEqual((q[0][0], q[0][-1]), (o[0][0], o[0][-1])); self.assertEqual((sorted(q[0].tolist()), len(jl2), len(hu2), len(ul2)), (list(range(7)), 8, 7, 7))

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_faint_chain(self):
        """a chain Hi-C hardly sees is no spacer between two neighbours that show few pairs, and still goes where its own pairs say; a link holds it as any other"""
        import numpy as np, gzip
        cut = [0, 5e6, 9e6, 10.5e6, 14e6, 18e6, 23e6]; true = ["c0", "c1", "c3", "c4", "c5"]                    # c2, 1.5 Mb, is seen at one read in 25
        def run(d, stray, faint, link=""):
            rg = np.random.default_rng(4); x = rg.uniform(0, 23e6, 90000); y = x + 10 ** rg.uniform(3.5, 7.3, 90000); k = y < 23e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y)); f = lambda c, u: int(u - cut[c] + 1)
            k = ((a != 2) | (rg.random(len(x)) < .04)) & ((b != 2) | (rg.random(len(x)) < .04)) & ~((a <= 3) & (b >= 4) & (rg.random(len(x)) < .7)); x, y, a, b = x[k], y[k], a[k], b[k]
            if stray: k = (a == 2) == (b == 2); x, y, a, b = x[k], y[k], a[k], b[k]                          # nothing says where c2 is but 12 stray pairs
            with gzip.open(f"{d}/p.gz", "wt") as o:
                o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a, x, b, y)); o.writelines(f"c2\t{int(rg.uniform(1, 1.5e6))}\tc{j}\t{int(rg.uniform(1, 3e6))}\n" for j in (0, 1, 3, 4, 5, 0, 1, 3, 4, 5, 0, 5))
            self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(6))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(6))); self.write(f"{d}/l", "#\n" + link); self.write(f"{d}/t", "#\n")
            log = self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, *faint); r = [x for x in self.rows(f"{d}/o") if x[1] != "."]
            o = [x[2] for x in r]; self.assertEqual(sorted(o), [f"c{i}" for i in range(6)], log); return (o if o.index("c0") < o.index("c5") else o[::-1]), {x[2]: x for x in r}, log
        with tempfile.TemporaryDirectory() as d:
            o, _, log = run(d, True, ("--faint", "0")); self.assertEqual(o, ["c0", "c1", "c3", "c2", "c4", "c5"], log)     # the fault: it stands where c3 and c4 show too few pairs
            o, r, log = run(d, True, ()); self.assertEqual([c for c in o if c != "c2"], true, log); self.assertIn("c2", (o[0], o[-1]), log); self.assertIn("1 of them Hi-C hardly sees", log); self.assertLess(float(r["c2"][7]), 10)
            o, r, log = run(d, False, ()); self.assertEqual(o, [f"c{i}" for i in range(6)], log); self.assertGreater(float(r["c2"][7]), 10)
            o, _, log = run(d, True, (), "c2-\tc1-\tdirect\n"); self.assertEqual(abs(o.index("c1") - o.index("c2")), 1, log); self.assertIn("0 of them Hi-C hardly sees", log)

    def test_choose_links(self):
        """competing links at one end: the hand-made one, then more links, then more Hi-C"""
        sys.path.insert(0, f"{R}/scripts"); import order_count as oc
        e = lambda a, b: tuple(sorted(((a[:-1], a[-1]), (b[:-1], b[-1])))); hic = {e("a+", "b-"): 1.0, e("a+", "c-"): 9.0}; jn = lambda x, y: hic.get(tuple(sorted((x, y))), 0.0)
        ch, out = oc.choose_links({k: False for k in hic}, jn); self.assertEqual(set(ch), {e("a+", "c-")}); self.assertEqual(set(out), {e("a+", "b-")})
        ch, _ = oc.choose_links({e("a+", "b-"): True, e("a+", "c-"): False}, jn); self.assertEqual(set(ch), {e("a+", "b-")})

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_competing_links(self):
        """a link that skips a chain has more Hi-C across it than the true one, and is still not used; the junctions are then all true"""
        import numpy as np, gzip
        F = {"+": "-", "-": "+"}; rg = np.random.default_rng(2); cut = [0, 6e6, 6.3e6, 12e6, 17e6, 21e6, 24e6]; n = len(cut) - 1; S = "+-++-+"
        with tempfile.TemporaryDirectory() as d:
            x = rg.uniform(0, 24e6, 60000); y = x + 10 ** rg.uniform(3.5, 7.3, 60000); k = y < 24e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y)); k = ((a != 1) | (rg.random(len(x)) < 0.3)) & ((b != 1) | (rg.random(len(x)) < 0.3))
            f = lambda c, u: int(u - cut[c] + 1 if S[c] == "+" else cut[c + 1] - u)
            with gzip.open(f"{d}/p.gz", "wt") as o: o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a[k], x[k], b[k], y[k]))
            self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(n))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(n))); e = lambda i, j: f"c{i}{S[i]}\tc{j}{F[S[j]]}\tdirect\n"
            self.write(f"{d}/l", "#\n" + e(0, 1) + e(0, 2)); self.write(f"{d}/t", "#\n"); log = self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, "--junctionsOut", f"{d}/j", "--flagsOut", f"{d}/f")
            o = [r[2] + r[3] for r in self.rows(f"{d}/o") if r[1] != "."]; true = [f"c{i}{S[i]}" for i in range(n)]; self.assertIn(o, (true, [v[:-1] + F[v[-1]] for v in reversed(true)]), log); self.assertIn("changed 1 times", log)

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_links_outrank_hic(self):
        """c1 lies between c0 and c2 by two links, and Hi-C hardly sees it outside itself; a third link skips it. The two are kept, and the rival is listed"""
        import numpy as np, gzip
        rg = np.random.default_rng(5); cut = [0, 6e6, 6.4e6, 12e6, 17e6, 21e6]; n = len(cut) - 1
        with tempfile.TemporaryDirectory() as d:
            x = rg.uniform(0, 21e6, 60000); y = x + 10 ** rg.uniform(3.5, 7.3, 60000); k = y < 21e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y)); k = (a == b) | ((a != 1) & (b != 1))
            f = lambda c, u: int(u - cut[c] + 1)
            with gzip.open(f"{d}/p.gz", "wt") as o: o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a[k], x[k], b[k], y[k]))
            self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(n))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(n)))
            self.write(f"{d}/l", "#\nc0+\tc1-\tdirect\nc1+\tc2-\tdirect\nc0+\tc2-\tdirect\n"); self.write(f"{d}/t", "#\n"); log = self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, "--junctionsOut", f"{d}/j", "--flagsOut", f"{d}/f")
            o = [r[2] for r in self.rows(f"{d}/o") if r[1] != "."]; true = [f"c{i}" for i in range(n)]; self.assertIn(o, (true, true[::-1]), log); self.assertIn("but fewer links would be honoured", open(f"{d}/f").read())

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_flags_of_a_chain_hic_hardly_sees(self):
        """no pairs across the links of a chain whose reads place nowhere is no evidence against them, as it is for one Hi-C sees; and a chain with
        too few pairs to show which way round it lies is flagged"""
        import numpy as np, gzip
        cut = [0, 6e6, 6.6e6, 12e6, 17e6, 21e6]; n = len(cut) - 1; L = "#\nc0+\tc1-\tdirect\nc1+\tc2-\tdirect\n"
        with tempfile.TemporaryDirectory() as d:
            def flags(keep, links, seed=5, tie=5):
                """c1 keeps this share of its pairs with itself, and with the others. Turning a chain is in doubt under twice the tie"""
                rg = np.random.default_rng(seed); x = rg.uniform(0, 21e6, 60000); y = x + 10 ** rg.uniform(3.5, 7.3, 60000); k = y < 21e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y))
                r = rg.random(len(x)); k = np.where((a == 1) & (b == 1), r < keep[0], ((a != 1) & (b != 1)) | (r < keep[1])); f = lambda c, u: int(u - cut[c] + 1)
                with gzip.open(f"{d}/p.gz", "wt") as o: o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a[k], x[k], b[k], y[k]))
                self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(n))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(n))); self.write(f"{d}/l", links); self.write(f"{d}/t", "#\n")
                self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, "--junctionsOut", f"{d}/j", "--flagsOut", f"{d}/f", "--tie", tie); return self.rows(f"{d}/f")
            self.assertNotIn("link_against_hic", {r[1] for r in flags((0.0, 0.001), L)})
            self.assertIn("link_against_hic", {r[1] for r in flags((1.0, 1.0), L.replace("c1-", "c4+").replace("c1+\tc2-", "c3-\tc2-"))})
            self.assertEqual([r for r in flags((1.0, 1.0), "#\n") if r[1] == "uncertain_turn"], []); F = [r for r in flags((0.1, 0.03), "#\n", 8, 6) if r[1] == "uncertain_turn"]; self.assertEqual([r[2][:2] for r in F], ["c1"], F)

    def test_build_count_confidence(self):
        """order_count.py's confidences: a piece stays at --minConf, linked or not; without it the old rule holds, which a linked piece cannot meet"""
        with tempfile.TemporaryDirectory() as d:
            w = lambda f, t: self.write(f"{d}/{f}", t); C = "ABCDEF"; conf = dict(A="inf", B="33.2", C="33.2", D="132.3", E="3.6", F="612.0"); dense = dict(A=1000, F=1000)
            w("u.fa", "".join(f">u{c}\n{'ACGT' * 5000}\n" for c in C)); w("c.agp", "".join(f"{c}\t1\t20000\t1\tW\tu{c}\t1\t20000\t+\n" for c in C))
            w("o.tsv", "#h\n" + "".join(f"g1\t{i + 1}\t{c}\t+\t20000\t9\t50\t{conf[c]}\tno\n" for i, c in enumerate(C))); w("l.tsv", "#h\nB+\tC-\t0\t0\t6000\n"); w("ch.tsv", "#h\n")
            w("s.tsv", "".join(f"{c}\t20000\t{dense.get(c, 5)}\n" for c in C)); w("n.tsv", "g1\tchr1_h1\tkeep\n")
            last = []
            def out(*a):
                o = run("build_scaffolds.py", "--order", f"{d}/o.tsv", "--agp", f"{d}/c.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv", "--stats", f"{d}/s.tsv", "--names", f"{d}/n.tsv", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", *a); last[:] = o.args[2:]; self.assertEqual(o.returncode, 0, o.stderr)
                return "".join(r[0] for r in self.rows(f"{d}/b.placement.tsv") if r[4] == "unplaced:hic_not_decisive")
            self.assertEqual(out(), "BCDE"); self.assertEqual(out("--minConf", "20"), "E"); log = run("build_scaffolds.py", *last).stdout; self.assertIn("B+C 0.04 Mb (confidence 33), D 0.02 Mb (confidence 132)", log); self.assertNotIn("A 0.02 Mb", log)

    def test_left_out_report(self):
        """the chains the builder leaves out are listed, and those an order edit moved raise an alarm"""
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            for x in ("12_shared", "13_scaffold", "edits"): os.makedirs(f"{d}/{x}")
            self.write(f"{d}/13_scaffold/p", "#h\n" + "".join(f"{c}\t{n}\tg1\thic_not_decisive\t{q}\t20\t80\t700\t0\n" for c, n, q in (("A", 1037113, 0), ("B", 300000, 2.8))))
            self.write(f"{d}/12_shared/order.tsv", "#h\ng1\t1\tC\t+\t5000000\t9\t50\t60\t.\ng1\t2\tA\t-\t1037113\t64\t0\t0\tedit\ng1\t3\tB\t+\t300000\t5\t3.3\t2.8\tno\n")
            out, al = report.left_out(d, "13_scaffold/p", "s"); self.assertIn("2 chains, 1.3 Mb; of 100 kb or more, 2: A 1.04 Mb in g1: its place has confidence 0, 20 needed, with 80 Hi-C pairs/Mb in itself, 700 needed; B 0.30 Mb in g1: its place has confidence 3,", out[0]); self.assertEqual(al, [])
            self.write(f"{d}/edits/order_edits.tsv", "#h\n.\torder\tg1\tC+,A-,B+\t.\twhy\n"); out, al = report.left_out(d, "13_scaffold/p", "s"); self.assertEqual(len(al), 1); self.assertIn("A 1.04 Mb.", al[0]); self.assertNotIn("B 0.30", al[0])

    def test_compare_reads_identity(self):
        """the q20 count is by MAPQ alone; the table says how well the best read across a gap matches, beside what is usual there"""
        import gzip
        with tempfile.TemporaryDirectory() as d:
            gz = lambda f, t: gzip.open(f"{d}/{f}", "wt").write(t); self.write(f"{d}/a.agp", "s_h1\t1\t50000\t1\tW\tu1\t1\t50000\t+\ns_h1\t50001\t50100\t2\tU\t100\tscaffold\tyes\tproximity_ligation\ns_h1\t50101\t100100\t3\tW\tu2\t1\t50000\t+\n"); self.write(f"{d}/fai", "s_h1\t100100\n")
            gz("r.gz", "r1\t30000\t20\nr2\t30000\t20\n"); gz("cl.gz", "r1\t30000\n"); al = lambda n, m: f"{n}\t30000\t0\t30000\t+\ts_h1\t100100\t35000\t65000\t{m}\t30000\t60\n"; gz("raw.gz", al("r1", 27000) + al("r2", 1500)); gz("cor.gz", al("r1", 29000))
            o = run("rawreads/compare_reads.py", f"{d}/x", f"{d}/r.gz", f"{d}/cl.gz", f"{d}/a.agp,{d}/fai,{d}/raw.gz,{d}/cor.gz"); self.assertEqual(o.returncode, 0, o.stderr)
            r = [l.rstrip("\n").split("\t") for l in open(f"{d}/x.sites.tsv")]; g = dict(zip(r[0], r[1])); self.assertEqual((g["kind"], g["raw_span"], g["raw_spanq20"], g["corr_spanq20"], g["raw_spanq20_match"], g["corr_spanq20_match"]), ("gap", "2", "2", "1", "0.9", "0.967"))
            gz("raw.gz", al("r2", 1500) + "".join(f"n{i}\t30000\t0\t30000\t+\ts_h1\t100100\t{a}\t{a + 30000}\t27000\t30000\t60\n" for i in range(12) for a in (1000 + 500 * i, 69000 - 500 * i)))
            o = run("rawreads/compare_reads.py", f"{d}/y", f"{d}/r.gz", f"{d}/cl.gz", f"{d}/a.agp,{d}/fai,{d}/raw.gz,{d}/cor.gz"); self.assertEqual(o.returncode, 0, o.stderr)
            r = [l.rstrip("\n").split("\t") for l in open(f"{d}/y.sites.tsv")]; g = dict(zip(r[0], r[1]))   # one read across, at 5% where reads beside the gap give 90%
            self.assertEqual((g["raw_spanq20"], g["raw_spanq20_match"], g["raw_match_med"]), ("1", "0.05", "0.9"))
            os.makedirs(f"{d}/w/17_raw_reads"); shutil.copy(f"{d}/y.sites.tsv", f"{d}/w/17_raw_reads/cmp.sites.tsv"); self.write(f"{d}/w/17_raw_reads/audit.tsv", "#gap\tscaffold\tpos\tverdict\n")
            from agentssembler import report
            self.assertIn("s_h1:50001 1 reads, 0.05 (0.90)", " ".join(report.r_raw(f"{d}/w", {}, {})[0]))

    def test_joint_leaves_connectors(self):
        """a connector joined to both haplotypes, whose overlap with one reads as an allele, is in no group, nor is a chain with graph links alone; no other chain moves"""
        with tempfile.TemporaryDirectory() as d:
            C = self.genome(d); h = {k: sorted((v[2], c, v[4]) for c, v in C.items() if v[:2] == (1, k)) for k in (0, 1)}; go = lambda *a: self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 3, "--ploidy", 2, "--shared", f"{d}/shared", "--endLinks", f"{d}/e", *a)
            ends = lambda k: (h[k][0][1] + h[k][0][2], h[k][1][1] + {"+": "-", "-": "+"}[h[k][1][2]]); E = ["#"]
            for n in ("chain8001", "x1"): E += [f"{ends(0)[0]}\t{n}-\t0\tNA\t90000", f"{ends(0)[1]}\t{n}+\t0\tNA\t80000"]
            E += [f"{ends(1)[0]}\tchain8001-\t0\tNA\t90000", f"{ends(1)[1]}\tchain8001+\t0\tNA\t80000"]; self.write(f"{d}/e", "\n".join(E) + "\n"); self.write(f"{d}/conn", "chain8001\tu1\n")
            with open(f"{d}/fai", "a") as o: o.write("chain8001\t150000\nx1\t150000\n")
            with open(f"{d}/alleles", "a") as o: o.write(f"{ends(0)[0][:-1]}\tchain8001\t90000\t90000\t0.0\t1\n")
            go(); G0 = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; self.assertNotEqual(G0["chain8001"], "unassigned")     # not told that it is one, its overlap puts it in a group
            log = go("--connectors", f"{d}/conn"); G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; self.assertEqual((G["chain8001"], G["x1"]), ("unassigned", "unassigned")); self.assertIn("1 connectors left for the bridges", log); self.assertIn("1 chains have graph links but no Hi-C", log)
            self.assertEqual({r[0]: r[6] for r in self.rows(f"{d}/g.margins.tsv")}["chain8001"], "connector"); part = lambda G: {frozenset(c for c in C if G[c] == g) for g in set(G.values())} - {frozenset()}; self.assertEqual(part(G), part(G0))

    def test_joint_cut_links(self):
        """the two sides of a unitig cut are a link for group_joint.py: an arm with no Hi-C follows the chain it was cut from, and an arm cut
        from a shared core takes the core's set against a weak Hi-C lean, with no haplotype; no other chain moves"""
        with tempfile.TemporaryDirectory() as d:
            C = self.genome(d); spec = sorted(c for c, v in C.items() if v[:2] == (1, 0))[0]
            with open(f"{d}/fai", "a") as o: o.write("arm1\t80000\narm2\t80000\n")
            with open(f"{d}/links.tsv", "a") as o: o.write("".join(f"arm1\t{c}\t3\n" for c in C))
            self.write(f"{d}/cut", f"#end_a\tend_b\tpieces\narm1-\ts0+\tu1a|u1b\narm2+\t{spec}-\tu2a|u2b\n")
            def go(*a):
                log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 3, "--ploidy", 2, "--shared", f"{d}/shared", *a)
                return {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}, {r[0]: r for r in self.rows(f"{d}/g.margins.tsv")}, self.rows(f"{d}/g.shared.tsv")[0][2], log
            G0, M0, s0, _ = go(); self.assertEqual((G0["arm1"], G0["arm2"]), ("unassigned", "unassigned")); self.assertNotEqual(M0["arm1"][3].split(":")[0], s0)   # its few pairs lean elsewhere
            G, M, s0, log = go("--cutLinks", f"{d}/cut"); self.assertIn("2 links (2 across unitig cuts)", log)
            self.assertEqual(G["arm2"], G[spec]); self.assertEqual(G["arm1"], "unassigned"); self.assertEqual(M["arm1"][3].split(":")[0], s0)
            self.assertGreaterEqual(float(M["arm1"][4]), 3.0); self.assertLess(float(M["arm1"][5]), 3.0); self.assertEqual({c: G[c] for c in C}, {c: G0[c] for c in C})
        with open(f"{R}/stages/07_group.sh") as f: self.assertIn("JA+=($CL)", f.read())

    def polygenome(self, d, ploidy, chroms=3, seed=1, collapsed=(), mismap=0.0, cmin=3e6, cmax=7e6, cis=25000, size=30_000_000, hap=20.0):
        """a made-up genome of any ploidy: chains cut from each haplotype of each chromosome; stretches where some haplotypes are collapsed
        into one shared chain (collapsed: [(chromosome, start, end, (haplotypes))]); Hi-C pairs falling as 1/distance, a share of their ends
        (mismap) read on another haplotype of the chromosome at the same place, as reads in stretches that haplotypes share are.
        Writes links.tsv, fai, alleles, shared, class (depth). -> {chain: (chromosome, haplotypes, start, end)}"""
        import numpy as np, collections
        rg = np.random.default_rng(seed); C = {}; n = 0; col = collections.defaultdict(list)
        for i, (k, s, e, hs) in enumerate(collapsed):
            C[f"s{i}"] = (k, tuple(hs), s, e)
            for h in hs: col[(k, h)].append((s, e))
        for k in range(chroms):
            for h in range(ploidy):
                p = 0
                while p < size:
                    c = next(((s, e) for s, e in col[(k, h)] if s <= p < e), None)
                    if c: p = c[1]; continue
                    e = min(p + int(rg.uniform(cmin, cmax)), size, *[s for s, _ in col[(k, h)] if s > p]); e = size if size - e < cmin / 3 and not any(s >= e for s, _ in col[(k, h)]) else e
                    C[f"c{n}"] = (k, (h,), p, e); n += 1; p = e
        S = {(k, h): sorted((v[2], c) for c, v in C.items() if v[0] == k and h in v[1]) for k in range(chroms) for h in range(ploidy)}; st = {t: np.array([a for a, _ in v]) for t, v in S.items()}
        at = lambda k, h, x: [S[(k, h)][i][1] for i in np.searchsorted(st[(k, h)], x, side="right") - 1]
        T = collections.Counter(); L = collections.Counter()
        def put(k, h, x, k2, h2, y):
            ha = np.full(len(x), h); hb = np.full(len(y), h2)
            for arr in (ha, hb) if mismap else ():
                q = rg.random(len(arr)) < mismap; arr[q] = (arr[q] + rg.integers(1, ploidy, q.sum())) % ploidy
            for hx in range(ploidy):
                for hy in range(ploidy):
                    q = (ha == hx) & (hb == hy)
                    for c, e in zip(at(k, hx, x[q]), at(k2, hy, y[q])) if q.any() else ():
                        T[c] += 1; T[e] += 1
                        if c != e: L[tuple(sorted((c, e)))] += 1
        for k, h in S:
            x = rg.uniform(0, size, cis); y = x + 10 ** rg.uniform(4, np.log10(size), cis) * rg.choice([-1, 1], cis); q = (y > 0) & (y < size); put(k, h, x[q], k, h, y[q])
        for a in S:
            for b in S:
                if a <= b: m = int(cis * (0.036 if a[0] == b[0] and a != b else 0.012)); put(*a, rg.uniform(0, size, m), *b, rg.uniform(0, size, m))
        w = lambda f, t: self.write(f"{d}/{f}", t)
        w("links.tsv", "".join(f"{c}\t.\t{n}\n" for c, n in T.items()) + "".join(f"{a}\t{b}\t{n}\n" for (a, b), n in L.items())); w("fai", "".join(f"{c}\t{v[3] - v[2]}\n" for c, v in C.items()))
        w("shared", "".join(f"{c}\n" for c, v in C.items() if len(v[1]) > 1)); w("class", "#chain\tlength\tmedian\n" + "".join(f"{c}\t{v[3] - v[2]}\t{hap * len(v[1]):.1f}\n" for c, v in C.items()))
        al = "#\n"; cs = list(C.items())
        for i, (a, v) in enumerate(cs):
            for b, u in cs[i + 1:]:
                ov = min(v[3], u[3]) - max(v[2], u[2])
                if v[0] == u[0] and not set(v[1]) & set(u[1]) and ov > 2e5: al += f"{a}\t{b}\t{int(ov * .8)}\t{int(ov * .8)}\t0.01\t3\n"
        w("alleles", al); return C
    def polygroups(self, d, C, ploidy, chroms=3, *extra):
        """runs group_joint.py on a polygenome and checks what must hold whatever the case: every group is one haplotype of one chromosome, no
        haplotype is in two groups, each set is one chromosome, and some naming of each set's groups by its true haplotypes (the one their
        own chains give, where they have any) puts every shared chain that was not called arbitrary on exactly the haplotypes it was
        collapsed from. -> (group of each chain, rows of the margins, of the shared and of the dosage table by chain, the log)"""
        import collections, itertools
        sh = any(len(v[1]) > 1 for v in C.values())
        log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", chroms, "--ploidy", ploidy, *(("--shared", f"{d}/shared", "--classDepth", f"{d}/class", "--hap", 20) if sh else ()), *extra)
        G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; ch = dict(self.rows(f"{d}/g.chroms.tsv")); M = {r[0]: r for r in self.rows(f"{d}/g.margins.tsv")}; by = collections.defaultdict(set)
        S = {r[0]: r for r in self.rows(f"{d}/g.shared.tsv")} if sh else {}; D = {r[0]: r for r in self.rows(f"{d}/g.dosage.tsv")} if os.path.exists(f"{d}/g.dosage.tsv") else {}
        for c, g in G.items():
            if g not in ("shared", "unassigned"): by[g].add((C[c][0], C[c][1][0]))
        self.assertTrue(all(len(v) == 1 for v in by.values()), by); truth = {g: next(iter(v)) for g, v in by.items()}; self.assertEqual(len(set(truth.values())), len(truth)); sets = collections.defaultdict(set); gs = collections.defaultdict(list)
        for g, c in ch.items():
            gs[c].append(g)
            if g in truth: sets[c].add(truth[g][0])
        self.assertTrue(all(len(v) == 1 for v in sets.values()), sets); self.assertEqual(len(gs), chroms)
        for c, grp in gs.items():
            mine = [x for x, r in S.items() if r[2] == c and D.get(x, ".")[-1] != "arbitrary"]; self.assertLessEqual(len(grp), ploidy)
            for x in mine: self.assertIn(C[x][0], sets[c] or {C[x][0]})
            self.assertTrue(any(all(truth.get(g, (0, nm[g]))[1] == nm[g] for g in grp) and all({nm[g] for g in S[x][4].split(",")} == set(C[x][1]) for x in mine) for nm in (dict(zip(grp, pm)) for pm in itertools.permutations(range(ploidy), len(grp)))), (c, {x: S[x][4] for x in mine}))
        return G, M, S, D, log
    def test_joint_many_haplotypes(self):
        """group_joint.py above ploidy 2: three and four haplotypes of each chromosome come out as that many groups, with nothing unassigned,
        also where chains are short and 15% of Hi-C ends are read on another haplotype; and the log says it was never run on a real genome"""
        for ploidy, kw in ((3, {}), (4, {}), (3, dict(seed=7, mismap=0.15, cmin=1e6, cmax=3e6)), (4, dict(seed=9, mismap=0.2, cmin=1e6, cmax=3e6))):
            with tempfile.TemporaryDirectory() as d:
                C = self.polygenome(d, ploidy, **kw); G, M, S, D, log = self.polygroups(d, C, ploidy)
                self.assertEqual(len(set(G.values())), 3 * ploidy, (ploidy, kw)); self.assertNotIn("unassigned", G.values()); self.assertIn(f"# WARNING (D05): group_method joint at ploidy {ploidy} has been run on made-up genomes and one real build only", log); self.assertFalse(D)
    def test_joint_dosage(self):
        """above ploidy 2 a shared chain is in as many haplotypes as its depth says, the ones its alleles and Hi-C leave: two of three
        collapsed along a whole chromosome go to two groups that hold nothing else, and the third haplotype's chains, which have no allele
        but the shared chains, are one group (not two, by distance, and not unassigned); in a tetraploid with 2x, 3x and 4x stretches each
        is on the right haplotypes, a chain opposite one is placed by it, and a stretch with no single-haplotype chain at all is called arbitrary"""
        seg = lambda k, hs, cuts: [(k, a, b, hs) for a, b in zip(cuts, cuts[1:])]; W = [0, 4_000_000, 9_500_000, 13_000_000, 19_000_000, 24_500_000, 30_000_000]
        with tempfile.TemporaryDirectory() as d:
            C = self.polygenome(d, 3, seed=16, mismap=0.15, collapsed=seg(0, (0, 1), W)); G, M, S, D, log = self.polygroups(d, C, 3)
            third = {G[c] for c, v in C.items() if v[:2] == (0, (2,))}; self.assertEqual(len(third), 1); self.assertNotIn("unassigned", third); self.assertEqual(len(D), 6); self.assertLessEqual({r[-1] for r in D.values()}, {"alleles", "hic"})
            self.assertEqual({(r[4], r[6]) for r in D.values()}, {("2", third.pop())}); self.assertEqual(len({r[5] for r in D.values()}), 1); self.assertEqual(len(dict(self.rows(f"{d}/g.chroms.tsv"))), 9); self.assertNotIn("unassigned", G.values())
            # Missing depth defaults to full ploidy. No such call can be accepted silently.
            self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/missing",
                    "--chroms", 3, "--ploidy", 3, "--shared", f"{d}/shared")
            calls = {r[0]: r for r in self.rows(f"{d}/missing.decisions.tsv")}
            self.assertTrue(all(calls[x][4] != "accepted" for x in S))
            self.assertTrue(any("dosage" in calls[x][6] for x in S))
            self.assertIn("depth unknown", open(f"{d}/missing.review.tsv").read())
        with tempfile.TemporaryDirectory() as d:
            C = self.polygenome(d, 4, seed=31, mismap=0.15, cmin=1e6, cmax=4e6, collapsed=seg(0, (0, 1), W[:4]) + seg(0, (2, 3), W[:3]) + seg(1, (0, 1, 2), W[2:5]) + [(2, 0, 3_000_000, (0, 1, 2, 3)), (2, 20_000_000, 23_000_000, (1, 3))])
            G, M, S, D, log = self.polygroups(d, C, 4); self.assertNotIn("unassigned", G.values()); self.assertEqual(len(dict(self.rows(f"{d}/g.chroms.tsv"))), 12)
            self.assertEqual({c: len(S[c][4].split(",")) for c in S}, {c: len(v[1]) for c, v in C.items() if len(v[1]) > 1}); self.assertNotIn("s7", D)       # the 4x stretch is in every haplotype: no dosage row
            arb = {c for c, r in D.items() if r[-1] == "arbitrary"}; self.assertLessEqual(arb, {"s0", "s1", "s3", "s4"}); self.assertTrue(arb); self.assertFalse(set(S["s0"][4].split(",")) & set(S["s3"][4].split(","))); self.assertFalse(set(S["s1"][4].split(",")) & set(S["s4"][4].split(",")))
            self.assertIn("by_shared", {r[6] for r in M.values()}); self.assertTrue(all(float(r[5]) >= 3 for r in M.values() if r[6] == "by_shared"))
            calls = {r[0]: r for r in self.rows(f"{d}/g.decisions.tsv")}
            for c in S:
                self.assertEqual(calls[c][4], "review")
                self.assertIn("dosage", calls[c][6])
            for c, r in M.items():
                if r[6] == "by_shared":
                    self.assertNotEqual(calls[c][4], "accepted")
            for c, r in D.items(): self.assertEqual(int(r[4]), len(C[c][1]))
    def test_joint_cut_core_dosage(self):
        """above ploidy 2 a 100 kb core cut out of a unitig, two haplotypes' of three, goes to the haplotypes of the arms on its two sides: its own Hi-C is
        too little to say, and the cut links are. The other cores and the chains of single haplotypes stay where they were"""
        with tempfile.TemporaryDirectory() as d:
            cores = [(k, s, s + 100_000, h) for k in range(3) for s, h in ((6_000_000, (0, 1)), (14_000_000, (1, 2)), (22_000_000, (0, 2)))]
            C = self.polygenome(d, 3, seed=6, mismap=0.15, collapsed=cores, cmin=1e6, cmax=5e6); left = {(v[0], v[1][0], v[3]): c for c, v in C.items() if len(v[1]) == 1}; right = {(v[0], v[1][0], v[2]): c for c, v in C.items() if len(v[1]) == 1}
            self.write(f"{d}/cut", "#\n" + "".join(f"{left[k, h[0], s]}+\ts{i}-\tx|y\ns{i}+\t{right[k, h[1], e]}-\ty|z\n" for i, (k, s, e, h) in enumerate(cores)))
            def go(*a):
                self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 3, "--ploidy", 3, "--shared", f"{d}/shared", "--classDepth", f"{d}/class", "--hap", 20, *a)
                G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; name = {}
                for c, v in C.items():
                    if len(v[1]) == 1 and G[c] != "unassigned": name.setdefault(G[c], set()).add((v[0], v[1][0]))
                self.assertTrue(all(len(v) == 1 for v in name.values()))
                return {c: g for c, g in G.items() if c[0] == "c"}, sum({x for g in r[4].split(",") for x in name[g]} == {(C[r[0]][0], h) for h in C[r[0]][1]} for r in self.rows(f"{d}/g.shared.tsv"))
            (G0, n0), (G1, n1) = go(), go("--cutLinks", f"{d}/cut"); self.assertEqual(n1, 9); self.assertLess(n0, 9); self.assertEqual(G0, G1)

    def test_joint_translocation(self):
        """A block that lies on one chromosome and has its alleles on another is grouped by its Hi-C, and named. The alleles are worth
        several times what the few pairs of long chains are, and used to take it back to the chromosome it came from. In a diploid all
        four ends of the exchange are named: neither arrangement is the first. Without an exchange nothing is named. The last two
        genomes have what real builds showed and round 19's lacked: stray pairs and graph links between chromosomes, short stray
        alignments, chains of 0.2-0.8 Mb, and a chain that runs 3 Mb past the breakpoint"""
        sys.path.insert(0, f"{R}/tests/grouping"); import real_like_cases as rl, importlib.util, numpy as np
        spec = importlib.util.spec_from_file_location("gj", f"{R}/scripts/group_joint.py"); gj = importlib.util.module_from_spec(spec); spec.loader.exec_module(gj)
        E = np.zeros((6, 6), bool); E[0, 1] = E[1, 0] = E[1, 2] = E[2, 1] = E[4, 5] = E[5, 4] = True; self.assertEqual(gj.components(E)[0].tolist(), [0, 0, 0, 1, 2, 2])
        # touching(): a pair needs its score and 20 Hi-C pairs, and is not one where an allele of either shows the other as much
        H = np.full((4, 4), 6.9); n = np.full((4, 4), 100); n[0, 2] = n[2, 0] = 8; H[0, 3] = H[3, 0] = 2.0; P = np.zeros((4, 4), bool); own = np.ones(4, bool); Rr = np.full((4, 4), 20.0)
        t = gj.touching(H, P, Rr, n, own, 3.0); self.assertTrue(t[0, 1] and t[1, 2] and not t[0, 2] and not t[0, 3] and not t[1, 1])
        P[2, 3] = P[3, 2] = True; t = gj.touching(H, P, Rr, n, own, 3.0); self.assertFalse(t[2, 3] or t[1, 2] or t[1, 3]); self.assertTrue(t[0, 1])   # 1 shows 3, the allele of 2, as much as it shows 2
        # displaced(): chains 0-2 are in set 1 with their alleles (7, 8) and touch the larger block 3-6, which is in set 0 with its
        # alleles (9, 10), in two pairs that agree (1-3, 2-3). Every pair of chains across the two blocks has 500 Hi-C pairs, as two large blocks do by their
        # size. What counts is what the pairs that touch hold, against the pairs of its own chains that touch: 600 against 10,000 is a
        # stray pair or two, 3,000 is a junction
        ln = np.array([5e6] * 3 + [10e6] * 4 + [8e6] * 2 + [20e6] * 2); sets = np.array([1] * 3 + [0] * 4 + [1, 1, 0, 0]); P = np.zeros((11, 11), bool); AB = np.zeros((11, 11)); t = np.zeros((11, 11), bool); n = np.zeros((11, 11))
        for i, j, bp in ((0, 7, 5e6), (1, 7, 5e6), (2, 8, 5e6), (0, 9, 1e6), (3, 9, 5e6), (4, 9, 5e6), (5, 10, 5e6), (6, 10, 5e6)): P[i, j] = P[j, i] = True; AB[i, j] = AB[j, i] = bp
        n[np.ix_([0, 1, 2], [3, 4, 5, 6])] = 500; n = np.maximum(n, n.T); own = np.ones(11, bool); none = np.zeros(11, bool)
        for i, j, k in ((0, 1, 5000), (1, 2, 5000), (3, 4, 9000), (4, 5, 9000), (5, 6, 9000), (1, 3, 300), (2, 3, 300)): t[i, j] = t[j, i] = True; n[i, j] = n[j, i] = k
        mark, out, no = gj.displaced(t, P, AB, n, own, ln, sets, none, none); self.assertFalse(mark.any()); self.assertEqual([(m.tolist(), K.tolist()) for m, K, _ in no], [([0, 1, 2], [3, 4, 5, 6])]); self.assertIn("600 Hi-C pairs, and those between its own chains 10000", no[0][2])
        n[1, 3] = n[3, 1] = n[2, 3] = n[3, 2] = 1500; mark, out, no = gj.displaced(t, P, AB, n, own, ln, sets, none, none); self.assertEqual(np.flatnonzero(mark).tolist(), [0, 1, 2]); self.assertEqual(no, [])
        self.assertEqual((out[0][0].tolist(), out[0][1].tolist(), out[0][2], out[0][3]), ([0, 1, 2], [3, 4, 5, 6], 3000, 2)); self.assertEqual((out[0][4].tolist(), out[0][8].tolist()), ([7, 8, 9], [7, 8]))   # every chain its alleles are in; and those in its home, for the log: not chain 9, which is in the set it lies in
        never = none.copy(); never[1] = True; self.assertEqual(gj.displaced(t, P, AB, n, own, ln, sets, none, never)[1:], ([], []))                    # a naming that was withdrawn is not made again
        t[1, 3] = t[3, 1] = False; self.assertIn("1 pair", gj.displaced(t, P, AB, n, own, ln, sets, none, none)[2][0][2]); t[1, 3] = t[3, 1] = True     # no pair of chains decides alone
        # An allele in another set than its own alleles, which no chain of that set touches, says nothing of where a chain's home is: it
        # may be the one in the wrong place. Chains 7 and 8 moved to set 2, where nothing touches them, name nothing; touched there, they do
        c = sets.copy(); c[7:9] = 2; self.assertEqual(gj.displaced(t, P, AB, n, own, ln, c, none, none)[1], []); t2 = t.copy(); c2 = np.append(c, 2); P2 = np.pad(P, ((0, 1), (0, 1))); AB2 = np.pad(AB, ((0, 1), (0, 1))); n2 = np.pad(n, ((0, 1), (0, 1))); t2 = np.pad(t, ((0, 1), (0, 1))); t2[7, 11] = t2[11, 7] = t2[8, 11] = t2[11, 8] = True
        self.assertEqual(np.flatnonzero(gj.displaced(t2, P2, AB2, n2, np.ones(12, bool), np.append(ln, 5e6), c2, np.zeros(12, bool), np.zeros(12, bool))[0]).tolist(), [0, 1, 2])
        c = sets.copy(); c[:3] = 0
        # with_alleles(): grouped by their Hi-C the chains are in set 0 and 15 of their 16 Mb of alleles in set 1, so the naming holds; were they in set 1 it would not
        PA = np.where(P, AB, 0); self.assertFalse(gj.with_alleles(np.array([0, 1, 2]), c, PA, ln)); self.assertTrue(gj.with_alleles(np.array([0, 1, 2]), sets, PA, ln)); self.assertFalse(gj.with_alleles(np.array([7]), sets, np.zeros((11, 11)), ln))
        T = ((0, 0, 1, 0, 20_000_000),)
        for ploidy, trans, kw, lines in ((3, T, {}, 2), (2, T, {}, 4), (3, (), dict(mismap=0.1), 0), (3, T, dict(over=3e6, tmin=3e5, tmax=4e6, **rl.REAL), 2), (2, (), rl.REAL, 0)):
            with tempfile.TemporaryDirectory() as d:
                C = rl.gen(d, ploidy=ploidy, chroms=4, seed=1, trans=trans, **kw); r = rl.tc.score(d, C, f"{R}/scripts/group_joint.py", ploidy, 4, trans, extra=("--endLinks", f"{d}/end_links"))
                self.assertIsNotNone(r); sets, moved, others, said = r; self.assertEqual(sets, 4); self.assertEqual(set(others), {"right"}, (ploidy, kw, others))
                self.assertEqual(sum(l.startswith("# displaced") for l in said), lines, said)
                if trans: self.assertEqual(set(moved), {"right"}, (ploidy, kw, moved))
    def test_joint_whole_chromosome_chain(self):
        """a chain that is a whole chromosome is a set of its own: with both haplotypes in it (all its Hi-C to other chains is background, and
        against a balance of totals it stood several times over every chain and joined the largest set), and at ploidy 1 with every
        chromosome in one chain (each was left unassigned, having nothing in its set to lose). Few, long chains: the background is still fitted"""
        sys.path.insert(0, f"{R}/scripts"); import group_joint
        far = np.zeros((7, 7), bool); far[np.ix_([0, 1, 2], [3, 4])] = True; far |= far.T                 # two sets and two chains apart from them
        self.assertEqual([(a.tolist(), sorted(b.tolist())) for a, b in group_joint.two_sides(far)], [([0, 1, 2], [3, 4])])
        far[3, 4] = far[4, 3] = True; self.assertEqual(group_joint.two_sides(far), [])                    # three sides: every factor is fixed
        for ch, kw in ((6, {}), (9, dict(cmin=2e7, cmax=3.1e7))):
            with tempfile.TemporaryDirectory() as d:
                C = self.polygenome(d, 2, ch, seed=7, collapsed=[(0, 0, 30_000_000, (0, 1))], **kw); G, M, S, D, log = self.polygroups(d, C, 2, ch)
                sets = dict(self.rows(f"{d}/g.chroms.tsv")); mine = S["s0"][2]; self.assertNotEqual(mine, "unassigned"); self.assertEqual(len(set(sets.values())), ch)
                self.assertFalse([c for c, g in G.items() if sets.get(g) == mine], "the whole chromosome's set holds no other chain"); self.assertIn(f"{mine} is shared chains only", log)
        with tempfile.TemporaryDirectory() as d:
            C = self.polygenome(d, 1, 6, seed=7, cmin=3.1e7, cmax=3.2e7); self.assertEqual(len(C), 6); G, M, S, D, log = self.polygroups(d, C, 1, 6)
            self.assertEqual(len(set(G.values())), 6); self.assertNotIn("unassigned", G.values())
        # most of the genome in such chains: they join each other, and the chains left outside are too few to show it. Begun again from each chain's own level
        t = np.array([3.0, 3, 3, 3, 1, 1]); E = 100 * (1 - np.eye(6)); n = E * np.outer(t, t); n[4, 5] = n[5, 4] = 1000
        self.assertTrue(np.allclose(group_joint.own_level(n, E, ~np.eye(6, dtype=bool), np.ones(6), 0.2), t, rtol=0.02))
        with tempfile.TemporaryDirectory() as d:
            C = self.polygenome(d, 2, 6, seed=7, collapsed=[(k, 0, 30_000_000, (0, 1)) for k in range(5)]); G, M, S, D, log = self.polygroups(d, C, 2, 6)
            self.assertEqual(len({S[f"s{k}"][2] for k in range(5)} - {"unassigned"}), 5, log); self.assertIn("from each chain's own level", log); self.assertIn("which is used", log)
        with tempfile.TemporaryDirectory() as d:                                                    # two chains to a haplotype or one: under 200 pairs of chains
            C = self.polygenome(d, 2, 6, seed=6201, cmin=2e7, cmax=3.1e7); G, M, S, D, log = self.polygroups(d, C, 2, 6); self.assertNotIn("unassigned", G.values()); self.assertEqual(len(set(G.values())), 12)

    def test_joint_many_parts(self):
        """the pieces: the best matching of two sets' haplotypes; phasing into three, which never uses more haplotypes than it is given;
        and the number of haplotypes a set's alleles ask for"""
        import numpy as np
        sys.path.insert(0, f"{R}/scripts"); import group_joint as gj
        B = np.array([[0, 5, 1], [4, 0, 0], [0, 1, 3.0]]); v, p = gj.best_perm(B); self.assertEqual((v, p.tolist()), (12.0, [1, 0, 2])); rg = np.random.default_rng(1)
        big = rg.normal(size=(8, 8)); v8, p8 = gj.best_perm(big); self.assertEqual(sorted(p8.tolist()), list(range(8))); self.assertTrue(all(v8 >= big[q, np.arange(8)].sum() - 1e-9 for q in (np.roll(p8, 1), p8[::-1], np.arange(8))))
        t = np.repeat([0, 1, 2], 6); W = np.where(t[:, None] == t[None], 1.0, -2.0); np.fill_diagonal(W, 0); h = gj.phase_many(W, rg.integers(0, 3, 18), 3, rg, 4); self.assertEqual(len({tuple(sorted(np.flatnonzero(h == y).tolist())) for y in range(3)}), 3); self.assertTrue(all(len(set(h[t == y].tolist())) == 1 for y in range(3)))
        self.assertLessEqual(len(set(gj.phase_many(W, np.arange(18) % 5, 2, rg, 4).tolist())), 2)
        AL = np.zeros((7, 7), bool)
        for i, j in ((0, 1), (0, 2), (1, 2), (3, 4)): AL[i, j] = AL[j, i] = True
        g = gj.Many(np.zeros((7, 7), np.float32), np.zeros((7, 7), np.float32), np.zeros(7, bool), np.full(7, 1e6), 4, rg, AL, 0.1)
        self.assertEqual([g.need(np.array(m)) for m in ([0, 1, 2, 3, 4, 5, 6], [3, 4, 5, 6], [5, 6], [0])], [3, 2, 1, 1])
        g.ln = np.array([1e5, 1e5, 1e5, 5e6, 5e6, 5e6, 5e6]); self.assertEqual(g.need(np.arange(7)), 2)      # three that are alleles of each other, in 1.5% of the bp: not a third haplotype
        with open(f"{R}/stages/07_group.sh") as f: st = f.read()
        self.assertIn('JA+=(--classDepth 11_ont_chains/chain_class.tsv --hap "$AS_HAP")', st); self.assertNotIn("ploidy 1 and 2 only", st)

    def test_build_curated_overlap_indels(self):
        """the same end on two chains, with a few differences and stray bases at both chain ends: written once, from the row's first chain, the same whichever way the scaffold runs; unrelated or allelic ends stay a gap; and the reads that test the join"""
        import random, gzip; random.seed(3); q = lambda n: "".join(random.choice("ACGT") for _ in range(n)); rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        x, sh, y, sa, sb = q(3000), q(20000), q(4000), q(207), q(60); sh2 = sh[:4000] + sh[4003:9000] + q(150) + sh[9000:15000] + rc(sh[15000]) + sh[15001:]; far = "".join(c if random.random() > 0.01 else rc(c) for c in sh)
        with tempfile.TemporaryDirectory() as d:
            for b, joins in ((sh2, True), (q(20147), False), (far, False)):
                A, B = x + sh + sa, sb + b + y; la, lb = len(A), len(B); self.write(f"{d}/u.fa", f">uA\n{A}\n>uB\n{rc(B)}\n"); self.write(f"{d}/c.agp", f"A\t1\t{la}\t1\tW\tuA\t1\t{la}\t+\nB\t1\t{lb}\t1\tW\tuB\t1\t{lb}\t+\n")
                self.write(f"{d}/l", "#h\n"); self.write(f"{d}/s", f"A\t{la}\t1000\nB\t{lb}\t1000\n"); self.write(f"{d}/n", "g1\tchr1\tkeep\n")   # B lies reversed in its file, so its + end is the shared one
                for order, row, want in (("A+ B-", "A+\tB+\toverlap:20207", x + sh + y), ("B+ A-", "A+\tB+\toverlap:20207", rc(x + sh + y)), ("A+ B-", f"B+\tA+\toverlap:{len(b) + 60}", x + b + y), ("B+ A-", f"B+\tA+\toverlap:{len(b) + 60}", rc(x + b + y))):
                    self.write(f"{d}/o", "#h\n" + "".join(f"g1\t{i + 1}\t{c[0]}\t{c[1]}\t.\t.\t.\t0\n" for i, c in enumerate(order.split()))); self.write(f"{d}/cur", row + "\tx\n")
                    o = self.py(f"{R}/scripts/build_scaffolds.py", "--order", f"{d}/o", "--agp", f"{d}/c.agp", "--links", f"{d}/l", "--choices", f"{d}/l", "--stats", f"{d}/s", "--names", f"{d}/n", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", "--curated", f"{d}/cur")
                    got = open(f"{d}/b.fasta").read().split("\n")[1]; self.assertEqual("N" not in got, joins, o); self.assertIn("joined" if joins else "not joined", o); oj = self.rows_of(open(f"{d}/b.overlap_joins.tsv").read()); self.assertEqual(len(oj), joins)
                    if not joins: break
                    self.assertEqual(got, want, (order, row, o))
                    if row.startswith("A+"):   # the overlap in the scaffold, and reads: 2 through it, 3 that stop at its last base with 4 kb left over, 1 at its first, and a short repeat hit that counts for nothing
                        lo = 3000 if order == "A+ B-" else 4000; hi = lo + 20000; P = lambda n, ql, qs, qe, st, ts, te: "".join(f"r{i}\t{ql}\t{qs}\t{qe}\t{st}\tchr1\t27000\t{ts}\t{te}\t9\t9\t60\ttp:A:P\n" for i in range(n))
                        with gzip.open(f"{d}/p.gz", "wt") as f: f.write(P(2, 25500, 0, 25500, "+", lo - 2500, hi + 2500) + P(3, 12000, 0, 8010, "+", hi - 8000, hi + 10) + P(1, 9000, 0, 6050, "-", lo - 50, lo + 6000) + P(50, 9000, 0, 154, "+", lo, lo + 154))
                        self.py(f"{R}/scripts/validate/join_reads.py", f"{d}/b.agp", f"{d}/jr", f"{d}/p.gz", "--overlaps", f"{d}/b.overlap_joins.tsv", "--overlapsOut", f"{d}/ojr")
                        self.assertEqual(self.rows_of(open(f"{d}/ojr").read()), [["chr1", str(lo + 1), str(hi), "A+", "B+", "20207", "2", "0", "2", "2", "1", "3", "turns"]])
            sys.path.insert(0, R); from agentssembler import report; os.makedirs(f"{d}/17_raw_reads"); os.makedirs(f"{d}/13_scaffold"); shutil.copy(f"{d}/ojr", f"{d}/17_raw_reads/overlap_join_reads.tsv")
            out, al = report.r_raw(d, {"sample": "s"}, {}); self.assertTrue(any("A+|B+ 20 kb: 2 through, 2 and 2 pass its edges, 1 and 3 turn away" in z for z in out), out); self.assertTrue(any("turn away at an edge" in z and "3 at" in z for z in al), al)
            self.write(f"{d}/13_scaffold/build.log", "curated overlap A+ B+ 20207 bp: identity under 0.998, not joined, left as a gap\n"); self.assertTrue(any("did not pass the sequence check" in z for z in report.r_build(d, {"sample": "s"}, {})[1]))
            self.write(f"{d}/13_scaffold/build.log", "tail at chain0096.g18+: chain0096b is placed by the order, tail cut to 0 of 1 chains\n")
            os.makedirs(f"{d}/10_groups", exist_ok=True); self.write(f"{d}/10_groups/groups.rescued.tsv", "#chain\tlength\tchrom\tgroup\tcall\nchain0096b\t1\tc1\tg17\tcut_arm_arbitrary\n")
            o, a_ = report.r_build(d, {"sample": "s"}, {})
            self.assertIn("Tails cut because the order places one of their chains: 1 (13_scaffold/build.log).", o)
            self.assertTrue(any("chain0096.g18+ before chain0096b (rescue call cut_arm_arbitrary)" in z for z in a_))

    def test_stub_links(self):
        """a chain Hi-C does not see, linked at one end only, does not compete with a link between two others; one that leads on, is seen, or is joined by hand does"""
        sys.path.insert(0, f"{R}/scripts"); import order_count as oc
        e = lambda a, b: tuple(sorted(((a[:-1], a[-1]), (b[:-1], b[-1])))); ab, ax, xb, bc, cy = e("a+", "b-"), e("a+", "x-"), e("x+", "b-"), e("b+", "c-"), e("c+", "y-"); seen = lambda c: c in "abc"
        self.assertEqual(set(oc.without_stubs({ab: False, ax: False, bc: False, cy: False}, seen)), {ab, bc, cy})             # y is a stub with no rival: it stays
        for L, s in (({ab: False, ax: False, xb: False}, seen), ({ab: False, ax: True}, seen), ({ab: False, ax: False}, lambda c: True)): self.assertEqual(set(oc.without_stubs(L, s)), set(L))

    def test_written_twice(self):
        """overlaps between facing ends that the order does not join: with a chain between, beside a Hi-C gap, and through a short chain; not a linked one, nor ends that face away"""
        with tempfile.TemporaryDirectory() as d:
            w = lambda f, t: self.write(f"{d}/{f}", t); w("fai", "".join(f"{c}\t{n}\n" for c, n in dict(A=10 ** 6, B=10 ** 6, C=10 ** 6, D=10 ** 6, x=30000, k=100000).items()))
            w("e", "#\nA+\tB-\t0\tNA\t70000\nB+\tC+\t0\tNA\t60000\nC-\tk-\t0\tNA\t80000\nD-\tk+\t0\tNA\t50000\nA-\tD+\t0\tNA\t90000\n"); w("l", "#\nB+\tC+\tdirect\n")
            def out(o, l="l"): w("o", "#\n" + "".join(f"g1\t{i + 1}\t{c[0]}\t{c[1]}\t1\n" for i, c in enumerate(o.split()))); return [r[1:] for r in self.rows_of(self.py(f"{R}/scripts/review/written_twice.py", f"{d}/o", f"{d}/{l}", f"{d}/e", f"{d}/fai"))]
            self.assertEqual(out("A+ x+ B+ C- D+"), [["A+", "B+", "70000", "1", "30000", "graph"], ["C-", "D+", "30000", "0", "0", "chain"]]); w("l2", "#\nB+\tC+\tdirect\nA+\tB-\tdirect\nC-\tD-\tbridge\n"); self.assertEqual(out("A+ B+ C- D+", "l2"), [])
            sys.path.insert(0, R); from agentssembler import report; os.makedirs(f"{d}/12_shared"); w("12_shared/written_twice.tsv", "#h\ng1\tA+\tB+\t70000\t1\t30000\n"); al = report.r_order(d, {}, {})[1]; self.assertTrue(any("writes 1 graph overlap twice, 70 kb" in x and "A+|B+ 70 kb (1 between, 30 kb)" in x for x in al), al)
            # the same sequence at both ends without a graph link: a row to join neighbours, also where a plain hand link holds them, but not where the builder already merges them
            w("dv", "A\t930000\t1000000\tB\t0\t70003\t0.0\t+\nC\t0\t40000\tD\t0\t40000\t0.0\t-\nA\t0\t60000\tC\t940000\t1000000\t0.0\t+\nB\t500000\t560000\tD\t940000\t1000000\t0.0\t+\n"); w("e0", "#\n")
            def seq(o, l): w("o", "#\n" + "".join(f"g1\t{i + 1}\t{c[0]}\t{c[1]}\t1\n" for i, c in enumerate(o.split()))); w("l3", l); t = self.rows_of(self.py(f"{R}/scripts/review/written_twice.py", f"{d}/o", f"{d}/l3", f"{d}/e0", f"{d}/fai", "--dovetails", f"{d}/dv", "--proposals", f"{d}/pr")); return [r[1:] for r in t], [l.split("\t")[:3] for l in open(f"{d}/pr") if l[0] != "#"]
            self.assertEqual(seq("A+ B+ x+ C- D+", "#\nC-\tD-\tcurated\n"), ([["A+", "B+", "70000", "0", "0", "sequence"], ["C-", "D+", "40000", "0", "0", "sequence"]], [["A+", "B-", "overlap:70000"], ["C-", "D-", "overlap:40000"]]))
            self.assertEqual(seq("B- A- x+ D+", "#\n"), ([["B-", "A-", "70000", "0", "0", "sequence"]], [["B-", "A+", "overlap:70003"]])); self.assertEqual(seq("A+ B+", "#\nA+\tB-\toverlap:70000\n"), ([], [])); self.assertEqual(seq("A+ x+ B+", "#\n"), ([["A+", "B+", "70000", "1", "30000", "sequence"]], []))
            w("12_shared/written_twice.tsv", "#h\ng1\tA+\tB+\t70000\t0\t0\tsequence\n"); al = report.r_order(d, {}, {})[1]; self.assertTrue(any("1 pair of neighbours has the same sequence" in x and "overlap_joins.edits.tsv" in x for x in al), al); self.assertFalse(any("graph overlap" in x for x in al), al)

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_rival_not_ordered(self):
        """a link whose only rival goes to a chain too thin to be ordered is a link like any other, also where another tangle has the links chosen again and Hi-C would break it"""
        import numpy as np, gzip
        rg = np.random.default_rng(6); cut = [0, 5e6, 9e6, 14e6, 17e6, 21e6]; n = len(cut) - 1
        with tempfile.TemporaryDirectory() as d:
            x = rg.uniform(0, 21e6, 60000); y = x + 10 ** rg.uniform(3.5, 7.3, 60000); k = y < 21e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y)); f = lambda c, u: int(u - cut[c] + 1)
            with gzip.open(f"{d}/p.gz", "wt") as o: o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a, x, b, y))
            self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(n + 1))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(n)) + "c5\t9000\n")
            # c1+ c3- is made by hand against Hi-C, its rival c1+ c5- goes to the thin chain; c4 has two links to choose from
            self.write(f"{d}/l", "#\nc1+\tc3-\tcurated\nc1+\tc5-\tbridge\nc4-\tc0-\tbridge\nc4-\tc2+\tbridge\n"); self.write(f"{d}/t", "#\n")
            log = self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d)
            o = [r[2] for r in self.rows(f"{d}/o") if r[1] != "."]; self.assertEqual(sorted(o), [f"c{i}" for i in range(n)], log); self.assertEqual(abs(o.index("c1") - o.index("c3")), 1, (o, log))

    @unittest.skipUnless(shutil.which("gcc") or shutil.which("cc"), "no C compiler")
    def test_pile_up(self):
        """two chains carry copies of one stretch, and the reads of it fall on both: thousands of pairs along a diagonal, where no order could put them, must not draw the chains together"""
        import numpy as np, gzip
        rg = np.random.default_rng(8); cut = [0, 5e6, 9e6, 14e6, 17e6, 21e6]; n = len(cut) - 1
        with tempfile.TemporaryDirectory() as d:
            x = rg.uniform(0, 21e6, 60000); y = x + 10 ** rg.uniform(3.5, 7.3, 60000); k = y < 21e6; x, y = x[k], y[k]; a, b = (np.searchsorted(cut, v, side="right") - 1 for v in (x, y)); f = lambda c, u: int(u - cut[c] + 1)
            t = rg.uniform(0, 3e5, 6000); e = rg.normal(0, 3000, 6000)
            with gzip.open(f"{d}/p.gz", "wt") as o:
                o.writelines(f"c{i}\t{f(i, u)}\tc{j}\t{f(j, v)}\n" for i, u, j, v in zip(a, x, b, y)); o.writelines(f"c0\t{int(6e5 + u)}\tc3\t{int(6e5 + u + v)}\n" for u, v in zip(t, e))
            self.write(f"{d}/groups", "#\n" + "".join(f"c{i}\t.\tg01\n" for i in range(n))); self.write(f"{d}/fai", "".join(f"c{i}\t{int(cut[i + 1] - cut[i])}\n" for i in range(n))); self.write(f"{d}/l", "#\n"); self.write(f"{d}/t", "#\n")
            log = self.py(f"{R}/scripts/order_count.py", f"{d}/groups", f"{d}/p.gz", f"{d}/fai", f"{d}/o", "--endLinks", f"{d}/l", "--telomeres", f"{d}/t", "--kernelDir", d, "--flagsOut", f"{d}/f")
            o = [r[2] for r in self.rows(f"{d}/o") if r[1] != "."]; true = [f"c{i}" for i in range(n)]; self.assertIn(o, (true, true[::-1]), log); self.assertIn("pile_up\tc0 and c3", open(f"{d}/f").read())

    def test_worker_message(self):
        """a worker process that exits must hand over its message: the pool would wait for it for ever"""
        sys.path.insert(0, f"{R}/scripts"); import order_count as oc
        oc._solve = lambda g: sys.exit("why"); self.addCleanup(delattr, oc, "_solve"); self.assertEqual(oc._run("g01"), ("g01", "why"))

    def test_phase_blocks(self):
        """two runs of chains phased apart: no chain gains by turning alone, and the search still finds the order that is worth more"""
        import numpy as np
        sys.path.insert(0, f"{R}/scripts"); import group_joint as gj; n = 24; W = np.zeros((n, n))
        for i in range(n):
            for j in range(i):
                if i - j <= 3: W[i, j] = W[j, i] = 1.0 if {i, j} & {11, 12} == {11, 12} or (i < 12) != (j < 12) else 8.0
        z = np.where(np.arange(n) < 12, 1.0, -1.0); self.assertTrue(((W * z[:, None] * z[None]).sum(1) > 0).all()); v, b = min(gj.blocks(W, z), key=lambda t: t[0]); self.assertLess(v, 0); self.assertEqual(len(b), 12)
        self.assertEqual(len(set(gj.phase(W, z, np.random.default_rng(1), 0).tolist())), 1)

    def test_group_joint_x_and_y(self):
        """X and Y align over their shared ends only. They are two haplotypes, not one: Hi-C does not hold them together as it does the arms of X"""
        spans = [(k, h, x * 70.0, (x + 1) * 70.0) for k in range(5) for h in (0, 1) for x in range(2)] + [(5, 0, 0.0, 80.0), (5, 0, 80.0, 155.0), (6, 0, 0.0, 60.0)]; n = len(spans)
        with tempfile.TemporaryDirectory() as d:
            C = self.model(d, spans, 100, trans=0.005, uneven=0.1, extra=f"c{n - 3:03d}\tc{n - 1:03d}\t3700000\t3700000\t0.0125\n")
            log = self.py(f"{R}/scripts/group_joint.py", f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/g", "--chroms", 6, "--ploidy", 2); G = {r[0]: r[2] for r in self.rows(f"{d}/g.tsv")}; x1, x2, y = (G[c] for c in C[-3:])
            self.assertEqual(x1, x2, log); self.assertNotIn("unassigned", (x1, y), log); self.assertNotEqual(x1, y, log); self.assertIn("right for X with Y", log)

    def test_group_joint_small_shared_stretch(self):
        """two chromosomes share a short duplication: it must not switch off the Hi-C that keeps them apart. And arms that only a little Hi-C phases
        to each other are said to be so"""
        spans = [(k, h, x * 50.0 / (1 + h), (x + 1) * 50.0 / (1 + h)) for k in range(6) for h in (0, 1) for x in range(2 * (1 + h))]; at = lambda k, h: next(i for i, v in enumerate(spans) if v[:2] == (k, h))
        with tempfile.TemporaryDirectory() as d:
            dup = "".join(f"c{min(at(k, h), at(k + 1, g)):03d}\tc{max(at(k, h), at(k + 1, g)):03d}\t300000\t300000\t0.005\n" for k in (0, 2) for h in (0, 1) for g in (0, 1))
            C = self.model(d, spans, 40, trans=0.02, uneven=0.2, extra=dup); G, sets, log = self.grouped(d, spans, C, 6); self.assertEqual(len(sets), 6, log); self.assertIn("# weakest phase of c0", log); self.assertEqual(len(self.rows(f"{d}/g.margins.tsv")[0]), 8)

    def test_method_settings(self):
        """a method that does not exist stops the run; the stages name both scripts; compare_models.py will not write inside WORK"""
        sys.path.insert(0, R); from agentssembler import cli
        self.assertEqual((cli.DEFAULTS["group_method"], cli.DEFAULTS["order_method"]), ("cluster", "count"))
        for k, v in cli.METHODS.items(): self.assertIn(cli.DEFAULTS[k], v)
        with open(f"{R}/stages/07_group.sh") as f: self.assertIn("group_joint.py", f.read())
        with open(f"{R}/stages/09_order.sh") as f: self.assertIn("order_count.py", f.read())
        with tempfile.TemporaryDirectory() as d:
            o = subprocess.run([sys.executable, f"{R}/scripts/review/compare_models.py", d, f"{d}/out"], capture_output=True, text=True); self.assertNotEqual(o.returncode, 0); self.assertIn("outside WORK", o.stderr)


    def test_order_method_of_a_standing_order(self):
        """a build ordered by the search before count was the default keeps the search, so that stage 10 reads its confidences on their scale, until stage 09 is reset"""
        sys.path.insert(0, R); from agentssembler import cli
        with tempfile.TemporaryDirectory() as d:
            for x in ("12_shared", "decisions", "state"): os.makedirs(f"{d}/{x}")
            conf = lambda t: self.write(f"{d}/config.yaml", "sample: x\nchromosomes: 2\nploidy: 2\ninputs: {}\n" + t); m = lambda: cli.settings(d)["order_method"]; conf("")
            self.assertEqual(m(), "count"); self.write(f"{d}/12_shared/order_links.tsv", ""); self.assertEqual(m(), "count")   # stage 09 stopped before an order
            self.write(f"{d}/12_shared/order.raw.tsv", ""); self.assertEqual(m(), "search")
            conf("settings: {order_method: count}\n"); self.assertEqual(m(), "count"); conf("settings: {hops: 8}\n"); self.assertEqual(m(), "search")
            self.write(f"{d}/decisions/D09.yaml", "decision: D09\nset: {order_method: count}\n"); self.assertEqual(m(), "count"); os.remove(f"{d}/decisions/D09.yaml")
            self.write(f"{d}/12_shared/order_count.log", ""); self.assertEqual(m(), "count"); os.remove(f"{d}/12_shared/order_count.log"); self.assertEqual(m(), "search")
            o = subprocess.run([sys.executable, f"{R}/bin/agentssembler", "reset", d, "09_order"], capture_output=True, text=True); self.assertEqual(o.returncode, 0, o.stderr); self.assertEqual(m(), "count")
        for f in ("08_bridges", "09_order", "10_arms_tails"):
            with open(f"{R}/stages/{f}.sh") as fh: self.assertNotIn("AS_ORDER_METHOD:-search", fh.read())    # one default, the driver's

    def test_split_unitigs_inside_breaks(self):
        # u1 (40 bp) holds a 2x core at 15-30 in chain c (forward) and chain d (reversed); u2 follows u1 in c with a 5 bp overlap.
        # Inside breaks c 15 and d 10 cut u1 into u1a 0-15, u1b 15-30, u1c 30-40; c 40 is a junction already.
        import random; random.seed(3); G = {u: "".join(random.choice("ACGT") for _ in range(n)) for u, n in (("u1", 40), ("u2", 30))}
        rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
        def seqs(agp, U):
            S = {}
            for l in open(agp):
                if l[0] == "#": continue
                t = l.rstrip("\n").split("\t"); x = U[t[5]][int(t[6]) - 1:int(t[7])]; S[t[0]] = S.get(t[0], "") + (x if t[8] == "+" else rc(x))
            return S
        def fasta(f):
            X = {}; n = None
            for l in open(f):
                if l[0] == ">": n = l[1:].strip(); X[n] = ""
                else: X[n] += l.strip()
            return X
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/u.fa", "w").write("".join(f">{u}\n{x}\n" for u, x in G.items()))
            open(f"{d}/u.fa.fai", "w").write("".join(f"{u}\t{len(x)}\n" for u, x in G.items()))
            open(f"{d}/u.gfa", "w").write("S\tu1\t*\tLN:i:40\nS\tu2\t*\tLN:i:30\nL\tu1\t+\tu2\t+\t5M\nL\tu2\t-\tu1\t-\t5M\nL\tu9\t+\tu1\t+\t17M\n")
            open(f"{d}/c.agp", "w").write("c\t1\t40\t1\tW\tu1\t1\t40\t+\nc\t41\t65\t2\tW\tu2\t6\t30\t+\nd\t1\t40\t1\tW\tu1\t1\t40\t-\n")
            open(f"{d}/b", "w").write("c 15 inside D04 hub\nc 40 D04 junction\nd\t10\tinside\n")
            with gzip.open(f"{d}/s.paf.gz", "wt") as o:   # u2 forward on u1 10-40; u2 reversed on u1 0-30 with an insertion and a deletion
                o.write("u2\t30\t0\t30\t+\tu1\t40\t10\t40\t30\t30\t60\ttp:A:P\tde:f:0.0\tNM:i:0\tcg:Z:30M\n")
                o.write("u2\t30\t0\t30\t-\tu1\t40\t0\t30\t28\t32\t60\ttp:A:P\tde:f:0.0\tcg:Z:10M2I8M2D10M\n")
            open(f"{d}/cn.tsv", "w").write("#h\nu1\t40\t50\t40\t5\t50\t1\t0\tnormal\tkeep\nu2\t30\t25\t25\t0\t25\t1\t0\tnormal\tkeep\n")
            open(f"{d}/du.tsv", "w").write("#h\nu1\t40\t50\t40\t5\t1\t2\nu2\t30\t25\t25\t0\t1\t2\n")
            open(f"{d}/w.tsv", "w").write("#h\n" + "".join(f"u1\t{x}\t{x + 10}\t{50 if x in (10, 20) else 25}\t20\t1\n" for x in (0, 10, 20, 30)))
            split = lambda *x: run("split_unitigs.py", f"{d}/b", f"{d}/c.agp", f"{d}/u.fa", f"{d}/u.gfa", f"{d}/s.paf.gz", f"{d}/cn.tsv", f"{d}/du.tsv", f"{d}/w.tsv",
                                   f"{d}/out", f"{d}/cuts.tsv", f"{d}/s.agp", f"{d}/sb.txt", "--hap", "25", *x)
            # refused before anything is written: u9's 17 bp overlap covers u1a (15 bp), so the cut at 15 lies inside a graph overlap; and
            # the pieces are under the default --minPiece
            for x, msg in (((), "under --minPiece"), (("--minPiece", "1"), "u9+ u1+ 17M")):
                r = split(*x); self.assertNotEqual(r.returncode, 0); self.assertIn(msg, r.stderr)
                self.assertFalse(any(os.path.exists(f"{d}/{f}") for f in ("out", "out.partial", "cuts.tsv", "s.agp", "sb.txt")))
            open(f"{d}/u.gfa", "w").write("S\tu1\t*\tLN:i:40\nS\tu2\t*\tLN:i:30\nL\tu1\t+\tu2\t+\t5M\nL\tu2\t-\tu1\t-\t5M\nL\tu9\t+\tu1\t+\t12M\n")
            r = split("--minPiece", "1"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertFalse(any(f.endswith(".partial") for f in os.listdir(d)))          # written under .partial names, renamed at the end
            self.assertEqual([l.split("\t")[:4] for l in open(f"{d}/cuts.tsv") if l[0] != "#"],
                             [["u1", "u1a", "0", "15"], ["u1", "u1b", "15", "30"], ["u1", "u1c", "30", "40"]])
            P = fasta(f"{d}/out/unitigs.fasta")
            self.assertEqual(seqs(f"{d}/c.agp", G), seqs(f"{d}/s.agp", P))                 # the same chains, from the pieces
            self.assertEqual(open(f"{d}/sb.txt").read(), "c\t15\nc 40 D04 junction\nd\t10\n")
            gfa = open(f"{d}/out/unitigs.gfa").read()
            for x in ("L\tu1a\t+\tu1b\t+\t0M", "L\tu1c\t-\tu1b\t-\t0M", "L\tu1c\t+\tu2\t+\t5M", "L\tu2\t-\tu1c\t-\t5M"): self.assertIn(x, gfa)
            self.assertIn("L\tu9\t+\tu1a\t+\t12M", gfa)                                  # a 12 bp overlap fits in u1a (15 bp)
            paf = [l.rstrip("\n").split("\t") for l in gzip.open(f"{d}/out/unitigs_self.paf.gz", "rt")]
            self.assertEqual([x[:11] for x in paf], [
                ["u2", "30", "0", "5", "+", "u1a", "15", "10", "15", "5", "5"], ["u2", "30", "5", "20", "+", "u1b", "15", "0", "15", "15", "15"],
                ["u2", "30", "20", "30", "+", "u1c", "10", "0", "10", "10", "10"],
                ["u2", "30", "13", "30", "-", "u1a", "15", "0", "15", "15", "17"], ["u2", "30", "0", "13", "-", "u1b", "15", "0", "15", "13", "15"]])
            self.assertEqual([x[-1] for x in paf[3:]], ["cg:Z:10M2I5M", "cg:Z:3M2D10M"])
            cn = {l.split("\t")[0]: l.split("\t") for l in open(f"{d}/out/copy_number.tsv") if l[0] != "#"}
            self.assertEqual([cn[u][6] for u in ("u1a", "u1b", "u1c", "u2")], ["1", "2", "1", "1"])   # the core piece reads 2x
            # break_chain.py runs unchanged on the pieces; the core's arms join it across the cuts with no overlap
            with gzip.open(f"{d}/p.gz", "wt") as o: o.write("c\t5\tc\t20\n")
            r = run("break_chain.py", f"{d}/sb.txt", f"{d}/s.agp", f"{d}/p.gz", f"{d}/bo", f"{d}/out/unitigs.fasta"); self.assertEqual(r.returncode, 0, r.stderr)
            B = seqs(f"{d}/bo/chains.agp", P)
            self.assertEqual((B["c"], B["cb"]), (G["u1"][:15], G["u1"][15:30] + G["u1"][30:40]))
            self.assertEqual((B["d"], B["db"]), (rc(G["u1"][30:40]), rc(G["u1"][:30])))
            r = run("cut_links.py", f"{d}/bo/chains.agp", f"{d}/cuts.tsv", f"{d}/cl.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(sorted(tuple(l.split("\t")[:2]) for l in open(f"{d}/cl.tsv") if l[0] != "#"), [("c+", "cb-"), ("db-", "d+")])
            # order links: cb is shared, with a copy in each group; the cut links c to its copy in c's group only
            open(f"{d}/g.tsv", "w").write("c\t15\tg1\ncb.g1\t25\tg1\ncb.g2\t25\tg2\ncc\t30\tg1\n"); open(f"{d}/e.tsv", "w").write("#h\n"); open(f"{d}/br.tsv", "w").write("#h\n")
            r = run("make_order_links.py", f"{d}/g.tsv", f"{d}/e.tsv", f"{d}/br.tsv", f"{d}/ol.tsv", "--cutLinks", f"{d}/cl.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/ol.tsv").read(), "c+\tcb.g1-\tdirect\n")
            # the build joins c and cb.g1 across the cut with nothing trimmed and no gap, though no read or graph overlap links them
            open(f"{d}/o.tsv", "w").write("#h\ng1\t1\tc\t+\t.\t.\t.\t0\ng1\t2\tcb.g1\t+\t.\t.\t.\t0\n")
            open(f"{d}/l.tsv", "w").write("#h\nc+\tcb.g1-\t0\tNA\t0\n"); open(f"{d}/ch.tsv", "w").write("#h\n")
            open(f"{d}/st.tsv", "w").write("c\t15\t1000\ncb.g1\t25\t1000\n"); open(f"{d}/n.tsv", "w").write("g1\tchr1\tkeep\n")
            agp = f"{d}/bo/chains.agp"; open(f"{d}/cp.agp", "w").write(open(agp).read().replace("cb\t", "cb.g1\t"))
            args = ["--order", f"{d}/o.tsv", "--agp", f"{d}/cp.agp", "--links", f"{d}/l.tsv", "--choices", f"{d}/ch.tsv", "--stats", f"{d}/st.tsv",
                    "--names", f"{d}/n.tsv", "--unitigs", f"{d}/out/unitigs.fasta", "--out", f"{d}/sc"]
            for extra, want in (([], G["u1"][:15] + "N" * 100 + G["u1"][15:40]), (["--cutLinks", f"{d}/cl.tsv"], G["u1"][:40])):
                o = run("build_scaffolds.py", *args, *extra); self.assertEqual(o.returncode, 0, o.stderr)
                self.assertEqual(open(f"{d}/sc.fasta").read().split("\n")[1], want)
            # masking for read mapping: the core on both haplotypes, an arm on one: only the core is masked, not the whole unitig
            open(f"{d}/m.agp", "w").write("s_h1\t1\t15\t1\tW\tu1a\t1\t15\t+\ns_h1\t16\t30\t2\tW\tu1b\t1\t15\t+\ns_h2\t1\t15\t1\tW\tu1b\t1\t15\t+\n")
            open(f"{d}/m.fa", "w").write(f">s_h1\n{G['u1'][:30]}\n>s_h2\n{G['u1'][15:30]}\n")
            r = run("mask_shared.py", f"{d}/m.agp", f"{d}/m.fa", f"{d}/mk"); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/mk.h2.fasta").read().split("\n")[1], G["u1"][:15] + "N" * 15)


class PhaseBreaks(unittest.TestCase):
    def setUp(self):
        from pathlib import Path
        sys.path.insert(0, f"{R}/scripts")
        import phase_breaks
        self.b = phase_breaks
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.w = w = Path(self.tmp.name)
        for folder in ("04_copynumber", "07_chains2", "08_final_chains", "11_ont_chains", "12_broken", "10_groups"):
            (w/folder).mkdir()
        self.agp = w/"12_broken/chains.agp"
        self.pairs = w/"12_broken/pairs.tsv.gz"
        self.paf = w/"11_ont_chains/ont_vs_chains.paf.gz"
        self.out = w/"10_groups/groups.phase_breaks.tsv"
        (w/"04_copynumber/copy_number.tsv").write_text("u 12000\nv 16000\nt 12000\nd 15000\n")
        (w/"12_broken/chains.fasta.fai").write_text("xb 24000\ny 24000\n")
        # xb regained 1 kb of overlap when a previous cut was applied.
        self.agp.write_text("xb 1 12000 1 W u 1 12000 +\nxb 12001 24000 2 W v 1 12000 -\n"
                            "y 1 12000 1 W t 1 12000 +\ny 12001 24000 2 W d 3001 15000 +\n")
        (w/"08_final_chains/chains.agp").write_text(
            "x 1 7000 1 W z 1 7000 -\nx 7001 18000 2 W u 1001 12000 +\nx 18001 30000 3 W v 1 12000 -\n"
            "y 1 12000 1 W t 1 12000 +\ny 12001 24000 2 W d 3001 15000 +\n")
        extra = "L\tv\t+\tl\t+\t500M\nL\tt\t+\td\t+\t3000M\n"
        (w/"07_chains2/dovetails.gfa").write_text(extra)
        (w/"07_chains2/links.gfa").write_text(
            "L\tu\t+\tv\t-\t4000M\nL\tu\t+\tk\t+\t5000M\nL\tk\t+\td\t+\t4000M\n"
            "L\tv\t+\tl\t+\t5000M\nL\tl\t+\tt\t-\t2000M\n"+extra)
        self.changes = [phase_breaks.Switch("xb", 12000, "A", "B", (), "", (7., 4.), True),
                        phase_breaks.Switch("y", 12000, "B", "A", (11000,), "", (2., 9.), False)]
        with gzip.open(self.pairs, "wt") as f:
            f.write("xb 7000 y 13001\n"*3+"y 9000 xb 13001\n"*4)
            f.write("xb 7001 y 13001\ny 9001 xb 13001\nxb 7000 y 13000\nxb 8000 xb 13001\n")
            f.write("xb 13001 xb 7000\ny 9000 y 13001\n")
        self.reads()

    def reads(self, extra=()):
        with gzip.open(self.paf, "wt") as f:
            for name, start, end, q, kind in [("a", 6000, 14000, 20, "P")]*2 + [
                    ("b", 6001, 14000, 20, "P"), ("c", 5000, 13999, 60, "P"),
                    ("d", 2000, 17000, 255, "P"), ("e", 0, 20000, 50, "S"),
                    ("f", 200, 15000, 19, "P")] + list(extra):
                print(name, 20000, 0, end-start, "-", "xb", 24000, start, end, 1, 1, q, "tp:A:"+kind,
                      sep="\t", file=f)

    def audit(self):
        import csv
        self.b.write_breaks(self.w, (self.agp, self.pairs), self.changes, self.out)
        with self.out.open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_projection_overlap_and_routes(self):
        a, b = self.audit()
        self.assertEqual([a[k] for k in ("d04_chain", "d04_bp", "restore_bp", "graph_edge")],
                         ["x", "18000", "4000", "1"])
        self.assertEqual([b[k] for k in ("d04_chain", "d04_bp", "restore_bp", "graph_edge")],
                         ["y", "12000", "3000", "0"])
        self.assertEqual([a[k] for k in ("nominal", "nominal_q20", "outer", "outer_q20")], ["4", "2", "3", "1"])
        self.assertEqual(a["review"], "check_pair")
        self.assertEqual(b["review"], "check_pair")
        self.assertEqual([a[k] for k in ("via_left", "via_right", "window_bp", "original", "peer_original",
                                        "reroute_left", "reroute_right")], ["k-", "l-", "7000", "1", "1", "3", "4"])
        self.assertEqual([b[k] for k in ("via_left", "via_right", "reroute_left", "reroute_right")],
                         ["l+", "k+", "4", "3"])
        self.assertEqual(b["other_cuts"], "11000")
        self.assertEqual(b["localized"], "0")
        self.reads([("g", 0, 18000, 40, "P"), ("h", 0, 18000, 40, "P")])
        self.assertEqual([r["review"] for r in self.audit()], ["read_support", "uncertain_cut"])

    def test_ambiguous_or_incomplete_inputs(self):
        agp = self.w/"08_final_chains/chains.agp"
        agp.write_text(agp.read_text().replace("v 1 12000 -", "v 1 12000 +"))
        self.assertEqual([r["review"] for r in self.audit()], ["unmapped", "uncertain_cut"])
        adj = self.b.graph(self.w)
        sites = self.b.sites(self.w, self.changes)
        self.assertFalse(self.b.exchanges(sites, adj, {"k"}))
        adj["u+"]["m+"] = adj["d-"]["m-"] = 500
        self.assertFalse(self.b.exchanges(sites, adj, set()))
        with self.assertRaises(ValueError):
            self.b.write_breaks(self.w, (agp, self.pairs), self.changes, self.out)
        self.changes = []
        self.assertEqual(self.audit(), [])

    def test_route_geometry(self):
        from phase_routes import original_joins, Region, middle, aligned
        joins = [("old", 12000, "u+", "v-", 4000)]
        forward = Region("old", 24000, 8000, 12000, True)
        index = original_joins(joins, {"old": 24000})
        self.assertEqual(index["u+", "v+"], forward)
        self.assertEqual(index["v+", "u+"], forward.reverse())
        self.assertFalse(original_joins(joins*2, {"old": 24000}))
        self.assertEqual(middle("k-", 8000, 5000, 4000), Region("k", 8000, 4000, 5000, True))
        self.assertEqual(middle("k+", 8000, 5000, 4000), Region("k", 8000, 3000, 4000, False))
        self.assertEqual(middle("l-", 8000, 5000, 2000), Region("l", 8000, 5000, 6000, True))
        with self.assertRaises(ValueError):
            middle("l-", 4000, 5000, 2000)
        self.assertEqual(aligned("2000=4000D2000X", 6000, 14000, 4000, forward, 2000), 4000)
        self.assertEqual(aligned("2000M2000I6000M", 6000, 14000, 10000, forward, 2000), 2000)
        for cigar, bases in [("1D7999M", 7999), ("7999M1D", 7999), ("8000M", 7999),
                             ("8000M1S", 8000), ("8000M", 8001), ("2000M1S6000M", 8000)]:
            self.assertIsNone(aligned(cigar, 6000, 14000, bases, forward, 2000))

    def test_routes_same_sides(self):
        from phase_routes import routes
        cuts = {"x": dict(peer="y", peer_side_for_left="left", left_exit="u+", right_exit="v+",
                          via_left="k-", via_right="l+"),
                "y": dict(peer="x", peer_side_for_left="left", left_exit="t+", right_exit="d-",
                          via_left="k+", via_right="l-")}
        adj = {"u+": {"k-": 5000}, "t+": {"k+": 4000}, "v+": {"l+": 5000}, "d-": {"l-": 2000}}
        lengths = dict.fromkeys("uvtdkl", 8000)
        left, right = routes(cuts, adj, lengths)
        self.assertEqual(left[0][:5], ("x", "left", "y", "left", "k-"))
        self.assertEqual(right[0][:5], ("x", "right", "y", "right", "l+"))
        self.assertFalse(right[1].forward)
        cuts["y"]["via_right"] = "l+"
        with self.assertRaisesRegex(ValueError, "nonreciprocal"):
            list(routes(cuts, adj, lengths))

    def test_matched_intervals(self):
        from phase_routes import compare
        query = (12000, 0, 8000, True)
        new = (query, 3, 20, 0)
        old = (query, 5, 254, 2000)
        via = {c: [new] for c in "abcdefgh"}
        direct = dict(a=[old], b=[(query, 3, 255, 0)], c=[(query, 2, 19, 0)],
                      d=[((12000, 0, 8000, False), 5, 25, 0)],
                      e=[((12000, 1, 8001, True), 5, 25, 0)],
                      f=[old], g=[old], h=[old])
        via["g"].append(new)
        direct["h"].append(old)
        self.assertEqual(compare(via, (direct, {"f": [old]})), (8, 3, 1, 1, 1, 0, 1, 1, 0))

    def test_route_audit(self):
        import phase_routes as routes
        sys.path.insert(0, R)
        from agentssembler.report import group_cases
        self.audit()
        w = self.w
        g = w/"10_groups"
        prefix = g/"groups"
        sizes = w/"04_copynumber/copy_number.tsv"
        sizes.write_text(sizes.read_text()+"k 8000\nl 8000\n")
        self.assertEqual([r[-1] for r in routes.audit(w, prefix)], ["missing_inputs"]*2)
        stage = w/"07_chains2"
        (stage/"chains.joins.tsv").write_text("old 12000 u+ v- 4000\nother 12000 t+ d+ 3000\n")
        (stage/"chains.fasta.fai").write_text("old 24000\nother 24000\n")
        (w/"02_ont_map").mkdir()
        def hit(f, name, target, sign="+", kind="P", gap=False):
            n, start = (8000, 0) if target in ("k", "l") else (24000, 6000)
            length, cigar = (10000, "3000M2000D5000M") if gap else (8000, "8000M")
            print(name, 8000, 0, 8000, sign, target, n, start, start+length, 8000, length, 25,
                  "tp:A:"+kind, "cg:Z:"+cigar, "NM:i:"+str(length-8000), sep="\t", file=f)
        with gzip.open(w/"02_ont_map/ont_vs_unitigs.paf.gz", "wt") as f:
            hit(f, "a", "k")
            hit(f, "b", "l")
            hit(f, "c", "k", kind="S")
            for u in ("k", "l"):
                hit(f, "duplicate", u)
        with gzip.open(stage/"ont_vs_chains.paf.gz", "wt") as f:
            hit(f, "a", "old", gap=True)
            hit(f, "b", "other", "-")
        left, right = routes.audit(w, prefix)
        self.assertEqual(left[8:], (-1000, 1, 1, 1, 0, 0, 2000, 1, 1, 0, 2, 8000, "compared"))
        self.assertEqual(right[8:], (1000, 1, 1, 0, 1, 0, 0, 1, 0, 0, 2, 8000, "compared"))
        routes.save_routes(w, prefix)
        (g/"groups.decisions.tsv").write_text("xb\t24000\tc0\tA\treview\tR1\tphase_switch\n"
                                              "y\t24000\tc0\tB\treview\tR2\tphase_switch\n")
        (g/"groups.review.tsv").write_text("R1\tphase_switch\txb=c0:A\tjoin\t.\n"
                                           "R2\tphase_switch\ty=c0:B\tjoin\t.\n")
        notes, alarms = group_cases(str(w))
        self.assertIn("2 have matched", " ".join(notes))
        self.assertIn("1/1 matched intervals", " ".join(alarms))
        path = g/"groups.phase_routes.tsv"
        path.write_text(path.read_text().replace("xb\tleft", "z\tleft"))
        self.assertIn("Inconsistent reciprocal", " ".join(group_cases(str(w))[1]))
        (stage/"chains.joins.tsv").write_text("")
        sizes.write_text(sizes.read_text().replace("k 8000", "k 3000"))
        self.assertEqual([r[-1] for r in routes.audit(w, prefix)], ["invalid_overlap", "unmapped_join"])
        self.changes = []
        self.audit()
        routes.save_routes(w, prefix)
        self.assertEqual(len(path.read_text().splitlines()), 1)

    def test_report_checks_both_sides(self):
        sys.path.insert(0, R)
        from agentssembler.report import group_cases
        self.audit()
        g = self.w/"10_groups"
        (g/"groups.decisions.tsv").write_text("xb\t24000\tc0\tA\treview\tR1\tphase_switch\n"
                                              "y\t24000\tc0\tB\treview\tR2\tphase_switch\n")
        (g/"groups.review.tsv").write_text("R1\tphase_switch\txb=c0:A\tjoin\t.\n"
                                           "R2\tphase_switch\ty=c0:B\tjoin\t.\n")
        notes, alarms = group_cases(str(self.w))
        self.assertIn("xb with y", " ".join(alarms))
        self.assertIn("groups.phase_breaks.tsv", " ".join(notes))
        self.out.write_text(self.out.read_text().replace("xb\t12000", "z\t12000"))
        self.assertIn("Inconsistent phase break table", " ".join(group_cases(str(self.w))[1]))

    def test_inside_cut_on_the_same_chain(self):
        """A phase break and a unitig cut inside on one chain. Chain x is a+ b- c+; b holds a 2x core at its far end, cut out by an inside break, and the
        join a|b is broken for phase. Stage 06's own steps give x (a), xb (b's arm), xc (b's core), xd (c). A later warning at the join of a
        piece is taken back to its D04 position, its overlap is measured on the piece, its graph link is found, and the cut unitig is no free detour"""
        from phase_switch import joins
        run = lambda script, *a: subprocess.run([sys.executable, f"{R}/scripts/{script}", *map(str, a)], capture_output=True, text=True)
        w = self.w; import random; random.seed(5); U = {u: "".join(random.choice("ACGT") for _ in range(n)) for u, n in (("a", 30000), ("b", 40000), ("c", 30000), ("e", 20000))}
        for x in ("00_inputs", "03_unitig_align"): (w/x).mkdir()
        fa = w/"00_inputs/unitigs.fasta"; fa.write_text("".join(f">{u}\n{q}\n" for u, q in U.items())); (w/"00_inputs/unitigs.fasta.fai").write_text("".join(f"{u}\t{len(q)}\t0\t1\t2\n" for u, q in U.items()))
        L = "L\ta\t+\tb\t-\t4000M\nL\tb\t+\ta\t-\t4000M\nL\tb\t-\tc\t+\t3000M\nL\tc\t-\tb\t+\t3000M\nL\tb\t-\te\t+\t2000M\n"
        (w/"00_inputs/unitigs.gfa").write_text("".join(f"S\t{u}\t*\tLN:i:{len(q)}\n" for u, q in U.items()) + L)
        (w/"07_chains2/dovetails.gfa").write_text(""); (w/"07_chains2/links.gfa").write_text(L)
        old = w/"08_final_chains/chains.agp"; old.write_text("##agp-version 2.1\n" + "\n".join("\t".join(x.split()) for x in (
            "x 1 30000 1 W a 1 30000 +", "x 30001 66000 2 W b 1 36000 -", "x 66001 93000 3 W c 3001 30000 +", "y 1 20000 1 W e 1 20000 +")) + "\n")
        cn = "".join(f"{u}\t{len(q)}\t30\t30\t0\t30\t1\t1\t.\tkeep\n" for u, q in U.items()); (w/"04_copynumber/copy_number.tsv").write_text(cn); (w/"04_copynumber/depth.unitigs.tsv").write_text(cn)
        (w/"04_copynumber/depth.windows.tsv").write_text("".join(f"{u}\t{i}\t{i+10000}\t30\t30\t0\n" for u, q in U.items() for i in range(0, len(q), 10000)))
        with gzip.open(w/"03_unitig_align/unitigs_self.paf.gz", "wt") as f: f.write("")
        with gzip.open(w/"pairs.gz", "wt") as f: f.write("x\t29000\tx\t31000\nx\t50000\tx\t60000\nx\t70000\ty\t10\n")
        def stage06(breaks):
            """stage 06 from D04's breaks to the cut links. -> {chain: [unitig + strand]}"""
            import shutil
            shutil.rmtree(w/"12_broken"); (w/"12_broken").mkdir(); b = w/"12_broken/breaks.txt"; b.write_text(breaks)
            r = run("split_unitigs.py", b, old, fa, w/"00_inputs/unitigs.gfa", w/"03_unitig_align/unitigs_self.paf.gz", w/"04_copynumber/copy_number.tsv", w/"04_copynumber/depth.unitigs.tsv",
                    w/"04_copynumber/depth.windows.tsv", w/"12_broken/unitigs", w/"12_broken/unitig_cuts.tsv", w/"12_broken/chains.split.agp", w/"12_broken/breaks.split.txt", "--hap", 30); self.assertEqual(r.returncode, 0, r.stderr)
            r = run("break_chain.py", w/"12_broken/breaks.split.txt", w/"12_broken/chains.split.agp", w/"pairs.gz", w/"12_broken", w/"12_broken/unitigs/unitigs.fasta"); self.assertEqual(r.returncode, 0, r.stderr)
            r = run("cut_links.py", self.agp, w/"12_broken/unitig_cuts.tsv", w/"12_broken/cut_links.tsv"); self.assertEqual(r.returncode, 0, r.stderr)
            P = {}; size = {}
            for c, _, e, _, _, u, _, _, s in self.b.rows(self.agp): P.setdefault(c, []).append(u + s); size[c] = int(e)
            (w/"12_broken/chains.fasta.fai").write_text("".join(f"{c}\t{n}\n" for c, n in size.items())); self.size = size; return P
        inside = "x 56000 inside D04 hub: right edge of the arm\n"; phase = "x 30000 D04 phase: a+ to b+ is unphased\n"; edge = "x 66000 D04 hub: the core's other end\n"      # b's 1..10000 is the core
        P = stage06(inside + phase + edge)
        self.assertEqual(P, {"x": ["a+"], "xb": ["bb-"], "xc": ["ba-"], "xd": ["c+"], "y": ["e+"]})
        self.assertEqual((w/"12_broken/cut_links.tsv").read_text().splitlines()[1:], ["xc-\txb+\tba|bb"])
        self.assertEqual(self.size, {"x": 30000, "xb": 30000, "xc": 10000, "xd": 30000, "y": 20000})              # b regains the 4 kb it shares with a, and c its 3 kb
        with gzip.open(w/"12_broken/pairs.tsv.gz", "rt") as f: self.assertEqual([l.split() for l in f], [["x", "29000", "xb", "5000"], ["xb", "24000", "xc", "4000"], ["xd", "7000", "y", "10"]])
        # the same cut without the phase break: a and b's arm are still one chain, and grouping warns of the join between them
        self.assertEqual(stage06(inside + edge), {"x": ["a+", "bb-"], "xb": ["ba-"], "xc": ["c+"], "y": ["e+"]})
        self.assertEqual({c: v for c, v in joins(self.agp, self.size).items()}, {"x": [30000]})                   # the cut itself is no join of any chain, so it cannot be called a switch
        with gzip.open(self.paf, "wt") as f: f.write("")
        self.changes = [self.b.Switch("x", 30000, "A", "B", (), "", (7., 4.), True)]; r, = self.audit()
        self.assertEqual([r[k] for k in ("d04_chain", "d04_bp", "left_exit", "right_exit", "restore_bp", "graph_edge", "review")], ["x", "30000", "a+", "bb+", "4000", "1", "check_join"])
        # with the core kept beside c, a warning there: the join is the end of b's first piece
        self.assertEqual(stage06(inside), {"x": ["a+", "bb-"], "xb": ["ba-", "c+"], "y": ["e+"]})
        self.changes = [self.b.Switch("xb", 10000, "A", "B", (), "", (7., 4.), True)]; r, = self.audit()
        self.assertEqual([r[k] for k in ("d04_chain", "d04_bp", "left_exit", "right_exit", "restore_bp", "graph_edge")], ["x", "66000", "ba-", "c-", "3000", "1"])
        adj = self.b.graph(w); self.assertEqual((adj["a+"], adj["bb+"], adj["ba-"], adj["e-"]), ({"bb+": 4000}, {"a+": 4000}, {"c-": 3000, "e-": 2000}, {"ba-": 2000}))
        self.assertFalse([k for k in adj if k[:-1] == "b"])                                                       # b is used, as its pieces

    def test_component_vs_chain_preference(self):
        from phase_switch import switches
        # A signal from the two ends cannot phase the middle component.
        self.agp.write_text("a 1 5000 1 W u 1 5000 +\na 5001 10000 2 W v 1 5000 +\n"
                            "a 10001 15000 3 W w 1 5000 +\n")
        alleles = self.w/"alleles"
        alleles.write_text("")
        retained = {c: ("c0", "A" if c in "abc" else "B") for c in "abcde"}
        def run(extra):
            with gzip.open(self.pairs, "wt") as f:
                f.write("a 5000 b 1\na 1 c 5\na 10001 d 5\ne 5 a 15000\n"*8 + extra)
            row, = switches(self.agp, self.pairs, alleles, {"a": 15000}, retained, 3.)
            return row
        ambiguous = run("")
        self.assertEqual((ambiguous.cut, ambiguous.alternatives), (5000, (10000,)))
        self.assertFalse(ambiguous.localized)
        self.assertEqual(ambiguous.adjacent[1], 0)
        located = run("a 5001 d 5\na 9999 e 5\n"*8)
        self.assertTrue(located.localized)
        self.assertEqual(located.cut, 5000)

    def test_reverse_exchange_and_stale_mapping(self):
        from dataclasses import replace
        sites = self.b.sites(self.w, self.changes)
        sites["y"] = replace(sites["y"], change=replace(self.changes[1], left="A", right="B"))
        edges = [("xb", "y", 0, ("j-", 5000, 3000), ("m+", 5000, 4000))]
        with gzip.open(self.pairs, "wt") as f:
            f.write("xb 7000 y 9000\n"*6+"y 13001 xb 13001\n"*8)
        evidence = self.b.contacts(self.pairs, sites, edges)
        self.assertEqual(evidence["y"][2:4], ("j+", "m-"))
        self.assertEqual(evidence["y"][-2:], (6, 8))
        with gzip.open(self.paf, "wt") as f:
            f.write("bad\t30000\t0\t24000\t+\txb\t25000\t0\t24000\t1\t1\t40\ttp:A:P\n")
        with self.assertRaisesRegex(ValueError, "length mismatch"):
            self.audit()


class CloneKey(unittest.TestCase):
    """tests/grouping/clone_key.py: groupings against somebody else's phased assembly of the same clone"""
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, f"{R}/tests/grouping")
        import clone_key
        cls.ck = clone_key

    def test_key_names(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            d = Path(d); a, b = d/"a.fa.gz", d/"b.fa"
            with gzip.open(a, "wb") as f: f.write(b">k_hap1_01 x\r\nACGTACGTAC\r\nACGT\r\n>scaffold_12\r\nACGTACGTACGT\r\n>k_hap1_02\r\nACG\r\n")
            b.write_text(">k_hap2_01\nACGTACGTACGT\n")
            # Windows line ends, unplaced sequence and short sequences: only chr01 is long enough and named
            self.assertEqual(self.ck.write_key((a, b), d/"k", r"hap\d_(\d+)$", 10), {"1|k_hap1_01": ("01", 1), "2|k_hap2_01": ("01", 2)})
            self.assertEqual((d/"k").read_text().count(">"), 4); self.assertNotIn("\r", (d/"k").read_text())
            with self.assertRaisesRegex(ValueError, "same chromosomes"): self.ck.write_key((a, b), d/"k", r"(\d+)$", 10)

    def test_labels(self):
        L = {"1|a": ("1", 1), "2|a": ("1", 2)}
        hits = [f"c {i} 1|a {5000+i} 31" for i in range(8)] + [f"c {100000+i} {k}|a 7 31" for i in range(10) for k in (1, 2)] + [f"c {200000+i} 2|a 9 31" for i in range(7)]
        hits += [f"c {300000+i} 2|a 9 31" for i in range(8)] + [f"c {300100+i} 1|a 9 31" for i in range(2)] + ["c 1 1|scrap 5 31"]*50
        bins, mixed = self.ck.label_bins(["#query"]+hits, L, 8, .8)
        self.assertEqual({b: x[:2] for b, x in bins["c"].items()}, {0: ("1", 1), 3: ("1", 2)})   # bin 1 holds both, bin 2 too few words
        self.assertAlmostEqual(mixed, 1/3); self.assertEqual(self.ck.label_bins([], L, 8, .8), ({}, 1.0))

    def bins(self, **chains):
        """name="1a*5 2b*1": five bins on chromosome 1 haplotype 1, then one on chromosome 2 haplotype 2"""
        out = {}
        for c, t in chains.items():
            v = [(x[0], "ab".index(x[1])+1, 0) for x, n in (y.split("*") for y in t.split()) for _ in range(int(n))]; out[c] = dict(enumerate(v))
        return out

    def test_score(self):
        B = self.bins(a="1a*50", b="1b*40 1a*2", c="2a*60", d="2b*50", e="1a*10", f="1b*5", g="2a*7", h="2b*3", i="1a*4")
        good = dict(a=("s", "x"), b=("s", "y"), c=("t", "p"), d=("t", "q"), e=("s", "x"), f=("s", "y"), g=("t", "p"), h=("t", "q"), i=("s", "x"))
        T, V, _ = self.ck.score(B, {}, good)
        self.assertEqual((round(T["right"], 1), round(T["in_chain"], 1), set(V.values())), (22.9, .2, {"right"}))   # b's two odd bins are not grouping's
        # group names carry no meaning, in either haplotype or set
        self.assertEqual(self.ck.score(B, {}, {c: ("ts"[s == "t"], {"x": "q", "y": "p", "p": "y", "q": "x"}[g]) for c, (s, g) in good.items()})[0], T)
        bad = dict(good, e=("s", "y"), g=("s", "x")); del bad["f"], bad["h"]
        T, V, _ = self.ck.score(B, {}, bad, {"h"})
        self.assertEqual({k: round(T[k], 1) for k in ("wrong_hap", "wrong_set", "left_out", "shared")}, dict(wrong_hap=1.0, wrong_set=.7, left_out=.5, shared=.3))
        self.assertEqual((V["e"], V["g"], V["f"], V["h"], V["a"]), ("wrong_hap", "wrong_set", "left_out", "shared", "right"))
        # a chromosome in two sets: the smaller is wrong. A third group in a set is no haplotype of it
        V = self.ck.score(B, {}, dict(good, e=("u", "z"), f=("s", "z")))[1]; self.assertEqual((V["e"], V["f"], V["a"]), ("wrong_set", "wrong_hap", "right"))
        # a set with one group
        self.assertEqual(self.ck.score(B, {}, dict(a=("s", "x"), i=("s", "x")))[1]["i"], "right")

    def test_score_translocation(self):
        """a runs over the junction and w lies wholly on the moved piece: both belong with chromosome 1"""
        B = self.bins(a="1a*50 2a*6", b="1b*50", w="2a*10", c="2a*40", d="2b*50"); M = {("a", i): "1" for i in range(50, 56)} | {("w", i): "1" for i in range(10)}
        g = dict(a=("s", "x"), b=("s", "y"), c=("t", "p"), d=("t", "q"), w=("s", "x"))
        T, V, lab = self.ck.score(B, M, g); self.assertEqual((round(T["sv_ok"], 1), T["sv_wrong"], T["wrong_set"], T["in_chain"], V["w"], lab["w"]), (1.6, 0, 0, 0, "sv_ok", ("2", 1, 10)))
        T, V, _ = self.ck.score(B, M, dict(g, w=("t", "p"))); self.assertEqual((round(T["sv_ok"], 1), T["sv_wrong"], V["w"], V["a"]), (.6, 1.0, "sv_wrong", "right"))
        self.assertEqual(self.ck.score(B, {}, dict(g, w=("t", "p")))[1]["w"], "right")          # without the mask the key's own answer counts

    def test_translocated(self):
        n = self.ck.BIN
        def agp(*r): return [[o, str(s+1), str(e), "1", "W", c, str(a+1), str(b), sg] for o, s, e, c, a, b, sg in r]
        # chain c: unitig u over the junction, then v. The scaffold holds it reversed after chain k's unitig
        chains = agp(("c", 0, 10*n, "u", 0, 10*n, "+"), ("c", 10*n, 14*n, "v", 0, 4*n, "-"), ("k", 0, 20*n, "w", 0, 20*n, "+"))
        final = agp(("S", 0, 20*n, "w", 0, 20*n, "+"), ("S", 20*n, 24*n, "v", 0, 4*n, "+"), ("S", 24*n, 34*n, "u", 0, 10*n, "-"))
        B = self.bins(k="1a*20", c="2a*5 1a*9"); at = self.ck.on_scaffolds(B, chains, final); pos = {(c, b): p for _, p, _, c, b in at}
        self.assertEqual(len(at), 34); self.assertEqual((pos["k", 0]//n, pos["c", 13]//n, pos["c", 0]//n), (0, 20, 33))
        M, seg = self.ck.translocated(B, at, [], n); self.assertEqual((set(M), set(M.values())), ({("c", i) for i in range(5)}, {"1"})); self.assertEqual(seg[0][3:], ("1", "2", .5, "unitig:u"))
        # a whole chain from elsewhere, with nothing across the junction, is an error until a graded call lies on it
        B = self.bins(k="1a*20", c="2a*14"); at = self.ck.on_scaffolds(B, chains, final); M, seg = self.ck.translocated(B, at, [], n); self.assertEqual((M, seg[0][-1]), ({}, "none"))
        call = lambda sc, x: [("translocation", "high", sc, x, x)]
        self.assertEqual(len(self.ck.translocated(B, at, call("S", 20*n), n)[0]), 14)
        for e in (call("S", 5*n), call("other", 20*n)): self.assertEqual(self.ck.translocated(B, at, e, n)[0], {})

    def test_cluster_flags(self):
        """every option stage 07 can give hic_group.py is given here, and no other"""
        from pathlib import Path
        lines = [l for l in Path(R, "stages/07_group.sh").read_text().splitlines() if re.search(r"(^|[^J])ARGS\+?=\(", l)]
        want = set(re.findall(r"--\w+", " ".join(l.split("#")[0] for l in lines))) | {"--cutLinks"}
        with tempfile.TemporaryDirectory() as d:
            for f in ("12_broken/breaks.txt", "12_broken/cut_links.tsv", "11_ont_chains/chain_class.tsv"): (Path(d)/f).parent.mkdir(exist_ok=True); (Path(d)/f).write_text("x\n")
            env = dict(AS_CHROMS="9", AS_PLOIDY="2", AS_SEED_LEN="1", AS_MIN_WITHIN="1", AS_HAP="30", AS_HAP_FIRST="true", AS_REFINE_CHROMS="true", AS_ALLELE_REPAIR="false", AS_COLLAPSED="true", AS_FOUND_SETS="true")
            self.assertEqual({x for x in map(str, self.ck.cluster_flags(Path(d), env)) if x.startswith("--")}, want)
            self.assertNotIn("--noAlleleRepair", self.ck.cluster_flags(Path(d), dict(env, AS_ALLELE_REPAIR="true")))

    def test_key_check(self):
        B = {"c": {0: ("1", 1, 2_500_000)}}
        def res(name, *v): return name, 0, [1], dict(zip(("cluster", "joint"), ({"c": x} for x in v))), {"c": ("1", 1, 1)}, [], B
        self.assertEqual(self.ck.key_check([res("p", "wrong_hap", "wrong_hap"), res("q", "wrong_hap", "right"), res("r", "wrong_hap", "wrong_hap")]), [("1", 1, 2, 2, 3, "p,r")])


class CutRecover(unittest.TestCase):
    """tests/ordering/cut_recover.py: pieces cut out of long unitigs, and whether stage 09 puts them back"""
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, f"{R}/tests/ordering")
        import cut_recover
        cls.cr = cut_recover

    def test_choose(self):
        import random
        n = 10_000_000; row = lambda c, a, b, u: [c, str(a+1), str(b), "1", "W", u, "1", str(b-a), "+"]
        agp = [row("a", 0, n, "u1"), row("a", n, 2*n, "u2"), row("b", 0, 900_000, "u3"), row("c.g01", 0, n, "u4"), row("d", 0, n, "u5"), row("e", 0, n, "u6")]
        group = {"a": "g01", "b": "g01", "c.g01": "g01", "d": "unassigned"}
        for seed in range(20):
            v = self.cr.choose(agp, group, [50_000, 1_000_000], 50_000, 100_000, 1_000_000, 2e6, random.Random(seed)); self.assertTrue(v)
            self.assertEqual({c for c, _, _ in v}, {"a"})                                            # not too short, copied, ungrouped or in no group
            self.assertEqual({e-s for _, s, e in v}, {50_000, 1_000_000})
            for _, s, e in v: self.assertTrue(any(u+150_000 <= s and e <= u+n-150_000 for u in (0, n))); self.assertTrue(s >= 1_050_000 and e <= 2*n-1_050_000)
            for (_, _, e), (_, s, _) in zip(v, v[1:]): self.assertGreaterEqual(s-e, 1_100_000)       # a whole anchor and both gaps
        self.assertEqual(self.cr.choose(agp[2:3], group, [1_000_000], 50_000, 100_000, 1_000_000, 2e6, random.Random(1)), [])

    def test_cut_and_lift(self):
        """each kept base is found where the piece's own sequence has it, on either strand"""
        import random
        rng = random.Random(5); seq = "".join(rng.choices("ACGT", k=400)); rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA")); strands = set()
        for _ in range(12):
            P, truth = self.cr.cut([("c", 100, 130), ("c", 250, 300)], {"c": 400}, 10, rng); v = P["c"]; strands |= {p.strand for p in v}
            self.assertEqual([(p.a, p.b) for p in v], [(0, 90), (100, 130), (140, 240), (250, 300), (310, 400)])
            self.assertEqual([(t[1], t[0], t[2]) for t in truth], [tuple(v[:3]), tuple(v[2:])]); self.assertEqual(len({p.name for p in v}), 5)
            s = {p.name: seq[p.a:p.b] if p.strand == "+" else rc(seq[p.a:p.b]) for p in v}; strand = {p.name: p.strand for p in v}; lost = 0
            for x in range(1, 401):
                at = self.cr.lift(P, "c", x)
                if at is None: lost += 1; continue
                b = s[at[0]][at[1]-1]; self.assertEqual(b if strand[at[0]] == "+" else rc(b), seq[x-1])
            self.assertEqual(lost, 40)
        self.assertEqual(strands, {"+", "-"}); self.assertEqual(self.cr.lift(P, "other", 7), ("other", 7))

    def test_judge(self):
        import itertools
        Q = self.cr.Piece
        def order(*g): return [["g01", str(i+1), c[:-1], c[-1], "1", "9", "30.0", "20.0", "."] for i, c in enumerate(g)]
        for sl, sp, sr in itertools.product("+-", repeat=3):
            l, p, r = Q("L", "c", 0, 9, sl), Q("P", "c", 10, 19, sp), Q("R", "c", 20, 29, sr); T = [(p, l, r)]; f = self.cr.FLIP
            L, C, D = "L"+sl, "P"+sp, "R"+sr; t = lambda x: x[0]+f[x[1]]
            for want, o in (("right", (L, C, D)), ("right", ("x+", L, C, D, "y-")), ("turned", (L, t(C), D)), ("interrupted", (L, "x+", C, D)), ("one_side", (L, C, "x+")), ("one_side", (L, C, t(D))),
                            ("moved", (L, D, C)), ("moved", (C, "x+", L, D)), ("moved", (L, "x+", t(C), D)), ("out", (L, D))):
                back = tuple(t(x) for x in reversed(o))                                              # the same scaffold written the other way
                for v in (o, back): self.assertEqual(self.cr.judge(order(*v), T)[0][0], want, (v, want))
        self.assertEqual(self.cr.judge(order(L, C, D), T), [("right", 20.0)])
        self.assertEqual(self.cr.judge(order(L, D)+[["g01", ".", "P", "+", "1", "0", "0", "0", "."]], T), [("out", 0.0)])
        # an unordered chain is between nothing, and groups do not run into each other
        o = order(L, C)+[["g02", "1", "R", sr, "1", "9", "1", "1", "."]]; self.assertEqual(self.cr.judge(o, T)[0][0], "one_side")

    def test_lay_out(self):
        """links and telomeres go to the outer ends of the cut chain, on the right strand; pairs in the gaps go; the build is not written to"""
        import random
        from pathlib import Path
        for seed in range(6):
            with tempfile.TemporaryDirectory() as d:
                w, o = Path(d)/"w", Path(d)/"o"; D = w/"12_shared"; D.mkdir(parents=True); (w/"10_groups").mkdir()
                for f, x in (("groups.tsv", "#c\nc\t400\tg01\ne\t50\tg01\n"), ("chains.fasta.fai", "c\t400\t0\t0\t0\ne\t50\t0\t0\t0\n"), ("order_links.base.tsv", "c-\te+\tdirect\nc+\te-\tcut_skip\n"),
                             ("telomeres.tsv", "c\t400\t0\t80\t-T\ne\t50\t0\t0\t--\n"), ("../10_groups/final.chroms.tsv", "g01\tc0\n")): (D/f).write_text(x)
                with gzip.open(D/"pairs.tsv.gz", "wt") as f: f.write("c\t10\tc\t350\nc\t95\te\t5\nc\t110\te\t50\ne\t1\te\t2\nc\t1\te\t3\n")
                before = {f: f.read_bytes() for f in w.rglob("*") if f.is_file()}; rng = random.Random(seed)
                P, _ = self.cr.cut([("c", 100, 130)], {"c": 400}, 10, rng); a, p, b = P["c"]; seen = self.cr.lay_out(w, o, P, rng, False); q = o/"12_shared"
                table = lambda f: {tuple(x) for x in self.cr.rows(q/f)}
                self.assertEqual(table("order_links.base.tsv"), {(a.name+a.strand.translate({43: 45, 45: 43}), "e+", "direct"), (b.name+b.strand, "e-", "cut_skip")})
                self.assertEqual({x[0]: x[4] for x in table("telomeres.tsv")}, {a.name: "--", p.name: "--", b.name: "-T" if b.strand == "+" else "T-", "e": "--"})
                self.assertEqual(table("groups.tsv"), {(x.name, str(x.b-x.a), "g01") for x in P["c"]} | {("e", "50", "g01")})
                with gzip.open(q/"pairs.tsv.gz", "rt") as f: got = [tuple(l.split()) for l in f]
                at = lambda x, y: (x.name, str(y-x.a if x.strand == "+" else x.b-y+1))
                self.assertEqual(got, [at(a, 10)+at(b, 350), at(p, 110)+("e", "50"), ("e", "1", "e", "2"), at(a, 1)+("e", "3")]); self.assertEqual(seen, {a.name: 2, b.name: 1, p.name: 1})
                self.assertEqual({f: f.read_bytes() for f in w.rglob("*") if f.is_file()}, before); self.assertFalse(any(f.is_symlink() for f in o.rglob("*")))

    def test_pass_mark(self):
        """count: a piece with another chain in its junction is not right, and each of the three conditions can fail alone"""
        import types
        from pathlib import Path
        a = types.SimpleNamespace(gap=50000, seed=1, code=Path("x"), scramble=False)
        def mark(search, count, builds=1):
            R = [[f"b{b}", 1, m, "g", "c", i, i+9, 50000, 100, f"p{i}", "l", "r", v, q, 1] for b in range(builds) for m, x in (("search", search), ("count", count)) for i, (v, q) in enumerate(x)]
            return [("yes" in l, l) for l in self.cr.report(R, ["search", "count"], a)[0].splitlines() if re.match(r"\d\. ", l)]
        ok = lambda n: [("right", "30.0")]*n
        self.assertEqual([x for x, _ in mark(ok(80)+[("moved", "1.0")]*20, ok(100))], [True]*3)
        self.assertEqual([x for x, _ in mark(ok(100), ok(100))], [True, False, True])                                    # no better
        self.assertEqual([x for x, _ in mark(ok(100), ok(90)+[("turned", "2.0")]*10)], [False, False, True])
        self.assertEqual([x for x, _ in mark(ok(60)+[("out", "0.0")]*40, ok(90)+[("interrupted", "30.0")]*10)], [True, True, False])
        self.assertIn("none so confident", mark(ok(60)+[("out", "0.0")]*40, [("right", "3.0")]*100)[2][1])

    def test_sign_test(self):
        self.assertEqual((self.cr.sign_test(0, 0), self.cr.sign_test(3, 3)), (1.0, 1.0)); self.assertAlmostEqual(self.cr.sign_test(0, 6), 2/64); self.assertAlmostEqual(self.cr.sign_test(9, 1), 22/1024)


class ModeTrial(unittest.TestCase):
    """tests/mode_trial: the raw level runs through every stop without a judgement, and the sheet's figures are those of the files"""
    def put(self, d, files):
        from pathlib import Path
        for f, x in files.items(): (Path(d)/f).parent.mkdir(parents=True, exist_ok=True); (Path(d)/f).write_text(x)
    def test_raw_run(self):
        sys.path.insert(0, R); from agentssembler import cli
        go = lambda d: subprocess.run([sys.executable, f"{R}/tests/mode_trial/raw_run.py", d, "--code", f"{d}/code"], capture_output=True, text=True)
        with tempfile.TemporaryDirectory() as d:
            ids = [s.id for s in cli.STAGES]; done = ids[:ids.index("06_evidence")+1]; late = ids[len(done):ids.index("11_build")+1]
            for x in ("agentssembler", "bin"): shutil.copytree(f"{R}/{x}", f"{d}/code/{x}")          # the real driver, over stages that only say they ran
            self.put(d, {f"code/stages/{i}.sh": f"echo {i} >> {d}/ran\n" for i in ids})
            self.put(d, {**{f"state/{i}.done": "{}" for i in done}, "logs/x": "", "reports/x": "", "reads": "x", "edits/group_edits.tsv": "#chain\n", "config.yaml": f"sample: x\nchromosomes: 2\nploidy: 2\ninputs: {{unitigs_fasta: {d}/reads, unitigs_gfa: {d}/reads, corrected_reads: {d}/reads, hic_r1: {d}/reads, hic_r2: {d}/reads}}\nsettings: {{collapsed: true}}\n"})
            o = go(d); self.assertNotEqual(o.returncode, 0); self.assertIn("belongs to the shared start", o.stderr)          # D01 is not this script's to take
            self.put(d, {f"decisions/{x}.yaml": f"decision: {x}\nreason: seen\nset: null\n" for x in ("D01", "D03", "D04")}); o = go(d); self.assertEqual(o.returncode, 0, o.stdout+o.stderr)
            want = {g for st in cli.STAGES if st.id in done+late[:-1] for g, _ in st.gates}; got = {f[:-5] for f in os.listdir(f"{d}/decisions")}; self.assertEqual(got, want); self.assertNotIn("D13", got); self.assertLessEqual({"D05", "D09", "D16"}, got)
            with open(f"{d}/ran") as f: self.assertEqual(f.read().split(), late)                                              # once each, in order, and nothing past stage 11
            for x in want-{"D01", "D03", "D04"}:
                with open(f"{d}/decisions/{x}.yaml") as f: self.assertIn("none taken", f.read())
            self.put(d, {"edits/order_links.tsv": "#a\nc1+\tc2-\tcurated\n"}); o = go(d); self.assertNotEqual(o.returncode, 0); self.assertIn("order_links.tsv", o.stderr)
            os.remove(f"{d}/edits/order_links.tsv"); os.remove(f"{d}/state/06_evidence.done"); self.assertIn("stage 06 is not done", go(d).stderr)
    def score(self, *a):
        o = subprocess.run([sys.executable, f"{R}/tests/mode_trial/score.py", *map(str, a)], capture_output=True, text=True); self.assertEqual(o.returncode, 0, o.stderr); return [l.split("\t") for l in o.stdout.splitlines()[1:]]
    def test_score_build(self):
        a = "S\t1\t100\t1\tW\tu\t1\t100\t+\nS\t101\t150\t2\tW\tv\t1\t50\t+\nS\t151\t250\t3\tU\t100\tscaffold\tyes\tx\nS\t251\t290\t4\tW\tw\t1\t40\t+\nT\t1\t70\t1\tW\tz\t1\t70\t+\n"
        big = "\n".join("\t".join([r.split("\t")[0], str((int(r.split("\t")[1])-1)*10**6+1), str(int(r.split("\t")[2])*10**6), *r.split("\t")[3:]]) for r in a.splitlines())+"\n"; g = lambda *c: "".join(f"g{i}\tComplete\tS\n"*n for i, n in enumerate(c))
        with tempfile.TemporaryDirectory() as d:
            self.put(d, {"config.yaml": "ploidy: 2\n", "13_scaffold/x.graph.agp": big, "15_final/x.final.agp": "S\t1\t9\t1\tW\tu\t1\t9\t+\n", "15_final_raw/x.final.agp": big, "15_final_raw/x.final.unplaced.fasta": ">a\nACGT\nAC\n", "12_shared/written_twice.tsv": "#h\ng\ta\tb\t40000\ng\tc\td\t20000\n",
                "edits/group_edits.tsv": "#c\nc1\t.\nc2\t.\n", "archive/1/x": "", "reports/05_hic_chains.md": "## Alarms\n\n- early\n", "reports/07_group.md": "- not one\n## Alarms\n\n- one\n- two\n\n## Decisions\n\n- D05\n", "reports/09_order.md": "no alarms\n",
                "reports/15_validate.md": "Telomeric ends 3 of 4; telomere to telomere 1 of 2.\nGene copies short of 2 per gene, on any scaffold: 7 of 10 (70%), in 5 genes\n", "16_validate/compleasm/h1/l/full_table_busco_format.tsv": "# x\n"+g(1, 2, 1), "16_validate/compleasm/h2/l/full_table_busco_format.tsv": g(1, 1, 0), "16_validate/compleasm/h1_unloc/l/full_table_busco_format.tsv": g(9, 9, 9)})
            v = {r[4]: r[5] for r in self.score("build", d, "--genome", "x", "--level", "guided", "--arm", "B", "--agent", "one")}
            self.assertEqual({k: v[k] for k in ("placed_Mb", "gaps", "contig_N50_Mb", "scaffolds", "unplaced_Mb", "written_twice_kb", "telomere_to_telomere", "gene_copies_short", "genes_over_ploidy", "edits:group_edits.tsv", "alarms_from_stage_07", "resets")},
                             dict(placed_Mb="260.0", gaps="1", contig_N50_Mb="150.0", scaffolds="2", unplaced_Mb="0.0", written_twice_kb="60", telomere_to_telomere="1", gene_copies_short="7", genes_over_ploidy="1", alarms_from_stage_07="2", resets="1", **{"edits:group_edits.tsv": "2"}))
            r = self.score("build", d, "--genome", "x", "--level", "raw", "--arm", "A"); v = {x[4]: x[5:] for x in r}; self.assertEqual(v["placed_Mb"], ["260.0", "13_scaffold/x.graph.agp"]); self.assertEqual(v["unplaced_Mb"], ["NA", "missing"]); self.assertNotIn("gene_copies_short", v)
    def test_score_key(self):
        with tempfile.TemporaryDirectory() as d:
            self.put(d, {"summary.tsv": "build\tmethod\twrong_set_Mb\twrong_hap_Mb\tsv_wrong_Mb\tleft_out_Mb\tright_Mb\n"+"".join(f"b\t{m}\t1\t2\t3\t4\t5\n" for m in ("cluster", "joint", "adopted")),
                "chains.tsv": "build\tchain\tMb\tcluster\tjoint\tadopted\nb\tchain0001\t5\twrong_hap\twrong_set\tright\nb\tchain0002\t3\twrong_set\twrong_hap\tright\nb\tchain00021\t2\tsv_wrong\tright\tright\n",
                "b/cluster.log": "# D05 note (see the final flags): chain0001\n# WARNING (D05): c1: chain0002 is odd\n", "b/joint/groups.decisions.tsv": "#c\nchain0001\t5\tc1\tg1\taccepted\t.\nchain0002\t3\tc1\tg1\treview\tJ1\n"})
            v = {(r[2], r[4]): r[5] for r in self.score("key", d)}; self.assertEqual((v["cluster", "silent_wrong_Mb"], v["joint", "silent_wrong_Mb"]), ("7.0", "5.0")); self.assertNotIn(("adopted", "silent_wrong_Mb"), v)   # a name that only begins the same is another chain


class PhaseMarkers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, f"{R}/tests/grouping")
        import marker_phase
        cls.audit = marker_phase

    @unittest.skipUnless(shutil.which("c++"), "marker audit needs a C++17 compiler")
    def test_exact_markers(self):
        """Compare all observed coordinates to a string implementation, including reverse hits."""
        from pathlib import Path
        from collections import defaultdict
        import random
        rng = random.Random(38)
        def sequence():
            return "".join(rng.choices("ACGT", k=150))
        def rc(s):
            return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        a, b, c, e = [sequence() for _ in range(4)]
        query = {"a": a+"N"+b, "dup": b, "c": c+"N"+e}
        panel = {"x": rc(a)+"N"+c, "extra": b+"N"+c}
        def positions(records, k):
            found = defaultdict(list)
            for name, seq in records.items():
                for i in range(len(seq)-k+1):
                    w = seq[i:i+k]
                    if "N" not in w:
                        found[min(w, rc(w))].append((name, i))
            return {w: items[0] for w, items in found.items() if len(items) == 1}
        with tempfile.TemporaryDirectory() as d:
            exe = Path(d)/"markers"
            subprocess.run(["c++", "-std=c++17", "-pthread", f"{R}/tests/grouping/unique_markers.cpp", "-o", exe], check=True)
            files = [Path(d)/name for name in ("query", "panel")]
            for f, records in zip(files, (query, panel)):
                f.write_text("".join(f">{name} test\n{seq[:75].lower()}\n{seq[75:]}\n" for name, seq in records.items()))
            for k in (5, 21, 31):
                left, right = positions(query, k), positions(panel, k)
                expected = [(*left[w], *right[w], k) for w in left.keys() & right.keys()]
                def scan(stride, *focus):
                    out = subprocess.check_output([exe, *files, str(k), str(stride), *focus], text=True, stderr=subprocess.PIPE)
                    return [(x, int(i), y, int(j), int(n)) for x, i, y, j, n in
                            (row.split() for row in out.splitlines()[1:])]
                self.assertCountEqual(scan(1), expected)
                self.assertTrue(set(scan(2)) < set(expected))
                self.assertTrue(scan(2))
                subset = Path(d)/"subset"
                subset.write_text(">a\n"+a[:80]+"N"+b+"\n")
                keys = {min(w, rc(w)) for seq in (a[:80], b)
                        for i in range(len(seq)-k+1) for w in [seq[i:i+k]]}
                self.assertCountEqual(scan(1, subset),
                                      [(*left[w], *right[w], k) for w in left.keys() & right.keys() & keys])
            self.assertNotEqual(subprocess.run([exe, *files, "32", "1"], capture_output=True).returncode, 0)

    def test_marker_windows(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            agp = Path(d)/"p.agp"
            agp.write_text("p\t1\t50\t1\tW\th1-x\t1\t50\t-\n"
                           "p\t51\t100\t2\tW\th2-y\t1\t50\t+\n"
                           "p\t101\t150\t3\tW\tunknown\t1\t50\t+\n")
            p = self.audit.components(agp, ("h1-", "h2-"))
            hits = ["c 0 p 19 31", "c 10 p 20 31", "c 20 p 50 31", "c 30 p 100 31"]
            tally = self.audit.tally(hits, p, {"c": 100}, 20)
            self.assertEqual(tally["c"], {0: [1, 0], 1: [0, 1]})
            with self.assertRaises(ValueError):
                self.audit.tally(["c 70 p 0 31"], p, {"c": 100}, 20)
        bins = {i: [1, 0] for i in range(4)}
        vote = self.audit.summarize
        self.assertEqual(vote(bins, 5, .8)[0], "sparse")
        bins[4] = [0, 999]
        self.assertEqual(vote(bins, 5, .8)[:3], ("A", 4, 1))
        bins[5] = [1, 1]
        self.assertEqual(vote(bins, 5, .8)[0], "mixed")

    def test_marker_orientation_excludes_query_and_review(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            p = str(Path(d)/"groups")
            a, b = {i: [1, 0] for i in range(5)}, {i: [0, 1] for i in range(5)}
            counts = dict(x=a, y=a, z=a, r=a, u=b, v=b, w=b, late=b)
            labels = {c: "left" if c in "xyzr" or c == "late" else "right" for c in counts}
            Path(p+".chroms.tsv").write_text("left\tk\nright\tk\n")
            Path(p+".tsv").write_text("".join(f"{c}\t100\t{g}\n" for c, g in labels.items()))
            Path(p+".margins.tsv").write_text("".join(
                f"{c}\t100\t{g}\t.\t.\t.\t{'after' if c == 'late' else 'core'}\n" for c, g in labels.items()))
            Path(p+".decisions.tsv").write_text("".join(
                f"{c}\t100\tk\t{g}\t{'review' if c == 'r' else 'accepted'}\t.\t.\n" for c, g in labels.items()))
            def calls():
                return {r[0]: r[-1] for r in self.audit.audit(p, counts, 5, .8, 3)}
            self.assertEqual(calls()["late"], "opposite")
            self.assertEqual(calls()["r"], "support")
            self.assertEqual(calls()["x"], "unoriented")
            counts.update(u=a, v=a, w=a)
            self.assertEqual(calls()["late"], "unoriented")


class JoinPhase(unittest.TestCase):
    """join_phase.py and phase_trial.py: does a chain join keep to one haplotype?"""
    FL = {"+": "-", "-": "+"}
    def rc(self, x): return x[::-1].translate(str.maketrans("ACGT", "TGCA"))
    def lines(self, f):
        with open(f) as h: return [l.rstrip("\n").split("\t") for l in h if l[0] != "#"]
    def script(self, name, *a):
        r = run(name, *map(str, a)); self.assertEqual(r.returncode, 0, r.stderr); return r.stdout + r.stderr
    def make(self, d, turned=()):
        """Two haplotypes of 200 kb with a SNV every 500 bp, but none in 85-125 kb, and a patch of 202 differences at 60.0-60.8 kb where they are otherwise
        alike from 52 kb to 68 kb. Unitigs a1 a2 a3 of one, b1 b2 b3 of the other, meeting at 55-65 kb (the patch) and at 100-110 kb (alike). On another
        chromosome p1 and p2 meet where they differ from q1.
        turned: unitigs written on the other strand. -> (sequence of each unitig, its haplotype and start)"""
        import random; random.seed(3); A = [random.choice("ACGT") for _ in range(200000)]; B = A[:]; other = dict(zip("ACGT", "CATG"))
        for i in list(range(250, 200000, 500)) + list(range(60000, 60800, 4)):
            if not (85000 <= i < 125000 or 52000 <= i < 68000 and not 60000 <= i < 60800): B[i] = other[A[i]]
        P = [random.choice("ACGT") for _ in range(50000)]; Q = [other[x] if i % 500 == 250 else x for i, x in enumerate(P)]
        H = {"a": "".join(A), "b": "".join(B), "p": "".join(P), "q": "".join(Q)}
        at = {"1": (0, 65000), "2": (55000, 110000), "3": (100000, 200000)}
        U = {h + n: (h, x, y) for h in "ab" for n, (x, y) in at.items()}; U.update(p1=("p", 0, 30000), p2=("p", 20000, 50000), q1=("q", 0, 50000))
        S = {u: H[h][x:y] for u, (h, x, y) in U.items()}
        with open(f"{d}/u.fa", "w") as o, open(f"{d}/u.fa.fai", "w") as f:
            at_ = 0
            for u, q in S.items():
                q = self.rc(q) if u in turned else q; o.write(f">{u}\n{q}\n"); f.write(f"{u}\t{len(q)}\t{at_ + len(u) + 2}\t{len(q)}\t{len(q) + 1}\n"); at_ += len(u) + len(q) + 3
        with gzip.open(f"{d}/self.paf.gz", "wt") as o:
            for u, (h, x, y) in U.items():
                for v, (g, z, w) in U.items():
                    lo, hi = max(x, z), min(y, w)
                    if u >= v or hi - lo < 1000 or (h in "ab") != (g in "ab"): continue
                    m, n = y - x, w - z; q = (lo - x, hi - x) if u not in turned else (y - hi, y - lo); t = (lo - z, hi - z) if v not in turned else (w - hi, w - lo)
                    o.write("\t".join(map(str, (u, m, *q, "+" if (u in turned) == (v in turned) else "-", v, n, *t, hi - lo, hi - lo, 60, "NM:i:0", "tp:A:P", f"cg:Z:{hi - lo}M"))) + "\n")
        return H, U
    def end(self, u, turned): return u + ("-" if u in turned else "+")
    def test_overlap_verdicts(self):
        for turned in ((), ("a1", "b2"), ("a1", "a2", "a3", "p2", "q1"), ("b1", "b2", "b3", "p1")):
            with tempfile.TemporaryDirectory() as d:
                self.make(d, turned); e = lambda u: self.end(u, turned)
                with open(f"{d}/j", "w") as o:
                    o.write("#chain\tpos\tleft\tright\toverlap\n")
                    for i, (l, r, n) in enumerate([("a2", "a3", 10000), ("a1", "a2", 10000), ("p1", "p2", 10000), ("a2", "b3", 10000)]): o.write(f"c{i}\t1\t{e(l)}\t{e(r)}\t{n}\n")
                    f = lambda u: u + self.FL[e(u)[-1]]; o.write(f"c4\t1\t{f('p2')}\t{f('p1')}\t10000\n")      # c2 read from the other end
                self.script("join_phase.py", f"{d}/j", f"{d}/u.fa", f"{d}/self.paf.gz", f"{d}/o"); R = self.lines(f"{d}/o")
                self.assertEqual([r[5] for r in R], ["unphased", "weak", "phased", "unphased", "phased"], turned)
                self.assertEqual((R[1][6], R[1][7]), ("1", "202"))        # 202 differences in one patch are one observation
                self.assertEqual(R[2][6:10], R[4][6:10]); self.assertEqual((R[2][6], R[2][7], R[2][9]), ("10", "20", "q1"))   # a site every 500 bp, counted 1 kb apart
                # only the unitigs of --keep are alleles: without the other haplotype nothing is left to compare, except for a2-b3, where a3 lies over the join
                with open(f"{d}/k", "w") as o: o.write("a1\na2\na3\np1\np2\n")
                self.script("join_phase.py", f"{d}/j", f"{d}/u.fa", f"{d}/self.paf.gz", f"{d}/o", "--keep", f"{d}/k"); self.assertEqual([(r[5], r[9]) for r in self.lines(f"{d}/o")], [("no_allele", ".")] * 3 + [("unphased", "a3"), ("no_allele", ".")])
    def test_reads(self):
        """reads over the alike stretch: they keep a2-a3, and show that a2-b3 changes haplotype, whichever chain they were mapped to; a short read or an unmapped one says nothing"""
        sk = os.environ.get("SEQKIT") or shutil.which("seqkit")
        if not sk: self.skipTest("needs seqkit: on PATH, or SEQKIT=")
        for turned in ((), ("a2", "b3"), ("a3", "b2", "b3")):
            with tempfile.TemporaryDirectory() as d:
                H, U = self.make(d, turned); e = lambda u: self.end(u, turned); reads = {}; paf = []
                for name, l, r in (("good", "a2", "a3"), ("bad", "a2", "b3"), ("bad2", "b2", "a3")):
                    for h in "ab":
                        for i in range(3): reads[f"{name}.{h}{i}"] = (name, h, 80000 + 300 * i, 130000 + 300 * i, i % 2)
                    reads[f"{name}.short"] = (name, "a", 90000, 120000, 0)
                with open(f"{d}/r.fa", "w") as o:
                    for n, (_, h, x, y, back) in reads.items(): q = H[h][x:y]; o.write(f">{n}\n{self.rc(q) if back else q}\n")
                    o.write(f">stray\n{H['a'][80000:130000]}\n")
                with open(f"{d}/agp", "w") as a, open(f"{d}/j", "w") as j:
                    for name, l, r in (("good", "a2", "a3"), ("bad", "a2", "b3"), ("bad2", "b2", "a3")):
                        p = 55000; j.write(f"{name}\t{p}\t{e(l)}\t{e(r)}\t10000\n")
                        a.write(f"{name}\t1\t{p}\t1\tW\t{l}\t1\t{p}\t{e(l)[-1]}\n{name}\t{p + 1}\t{p + 90000}\t2\tW\t{r}\t" + ("10001\t100000\t+" if e(r)[-1] == "+" else "1\t90000\t-") + "\n")
                with gzip.open(f"{d}/m.gz", "wt") as o:
                    for n, (c, h, x, y, back) in reads.items(): o.write(f"{n}\t{y - x}\t0\t{y - x}\t{'-' if back else '+'}\t{c}\t145000\t{x - 55000}\t{y - 55000}\t1\t1\t60\ttp:A:P\n")
                args = ["join_phase.py", f"{d}/j", f"{d}/u.fa", f"{d}/self.paf.gz", f"{d}/o", "--mapped", f"{d}/m.gz", "--agp", f"{d}/agp", "--reads", f"{d}/r.fa", "--seqkit", sk]
                self.script(*args); R = {r[0]: r for r in self.lines(f"{d}/o")}
                self.assertEqual({k: (r[5], *r[12:15]) for k, r in R.items()}, {"good": ("reads_keep", "6", "6", "0"), "bad": ("reads_switch", "6", "0", "6"), "bad2": ("reads_switch", "6", "0", "6")}, turned)
                self.assertEqual({r[11] for r in R.values()}, {"40501"})           # the last site before the stretch to the first after it, both counted
                # above ploidy 2 a read with another allele on both sides may be of a third haplotype, and says nothing about this chain
                self.script(*args, "--ploidy", 3); self.assertEqual(self.lines(f"{d}/o")[0][12:15], ["3", "3", "0"])
                self.script(*args, "--minReads", 7); self.assertEqual({r[5] for r in self.lines(f"{d}/o")}, {"unphased"})
    def test_trial(self):
        """a chain made of one haplotype and then the other is proposed for a break at that join only; one that keeps to its haplotype is not, and the chains are left as they were"""
        with tempfile.TemporaryDirectory() as d:
            C = CountModel.genome(CountModel(), d); of = {}
            for c, v in C.items(): of.setdefault(v[:2], []).append((v[2], c))
            for v in of.values(): v.sort()
            (_, a1), (_, a2), (_, a3) = of[1, 0][:3]; b3 = next(c for s, c in of[1, 1] if s > C[a2][2]); (_, g1), (_, g2) = of[1, 1][:2] if b3 not in [c for _, c in of[1, 1][:2]] else of[0, 0][:2]
            joined = {"bad": [a1, b3], "good": [g1, g2]}; into = {c: (n, k) for n, v in joined.items() for k, c in enumerate(v)}
            size = {c: v[3] - v[2] for c, v in C.items()}; n = {k: size[v[0]] for k, v in joined.items()}
            with open(f"{d}/agp", "w") as o, open(f"{d}/u.fa.fai", "w") as f, open(f"{d}/tab", "w") as t:
                for c, x in size.items():
                    f.write(f"{c}\t{x}\t0\t60\t61\n")
                    if c not in into: o.write(f"{c}\t1\t{x}\t1\tW\t{c}\t1\t{x}\t+\n")
                for k, (x, y) in joined.items():
                    o.write(f"{k}\t1\t{size[x]}\t1\tW\t{x}\t1\t{size[x]}\t+\n{k}\t{size[x] + 1}\t{size[x] + size[y]}\t2\tW\t{y}\t1\t{size[y]}\t+\n"); t.write(f"old\t5\t{y}-\t{x}-\t9\tunphased\t0\t0\t1.00\tz\t1\t.\t.\t.\t.\n")
            with gzip.open(f"{d}/pairs.tsv.gz", "rt") as f, gzip.open(f"{d}/p.gz", "wt") as o:
                for l in f:
                    x, i, y, j = l.split(); i, j = int(i), int(j)
                    (x, i), (y, j) = ((into[c][0], p + n[into[c][0]] * into[c][1]) if c in into else (c, p) for c, p in ((x, i), (y, j))); o.write(f"{x}\t{i}\t{y}\t{j}\n")
            with gzip.open(f"{d}/self.gz", "wt") as o:
                for x, v in C.items():
                    for y, u in C.items():
                        lo, hi = max(v[2], u[2]), min(v[3], u[3])
                        if v[0] != u[0] or (v[1], u[1]) != (0, 1) or hi - lo < 2e5: continue
                        side = lambda w: (lo - w[2], hi - w[2]) if w[4] == "+" else (w[3] - hi, w[3] - lo)
                        o.write("\t".join(str(int(z)) if not isinstance(z, str) else z for z in (x, size[x], *side(v), "+" if v[4] == u[4] else "-", y, size[y], *side(u), hi - lo, hi - lo, 60, "de:f:0.01")) + "\n")
            open(f"{d}/gfa", "w").write(f"L\t{a1}\t+\t{b3}\t+\t9M\nL\t{g1}\t+\t{g2}\t+\t9M\n"); before = open(f"{d}/agp").read()
            self.script("phase_trial.py", f"{d}/tab", f"{d}/agp", f"{d}/p.gz", f"{d}/self.gz", f"{d}/u.fa", f"{d}/gfa", f"{d}/out", "--chroms", 3, "--ploidy", 2)
            R = {r[0]: r for r in self.lines(f"{d}/out.tsv")}; self.assertEqual({k: r[-1] for k, r in R.items()}, {"bad": "break", "good": "same"}, R)
            self.assertEqual(R["bad"][1:4], [str(size[a1]), a1 + "+", b3 + "+"]); L = open(f"{d}/out.txt").read().splitlines(); self.assertEqual(len(L), 1); self.assertTrue(L[0].startswith(f"bad {size[a1]} D04 phase"), L)
            self.assertEqual(open(f"{d}/agp").read(), before); self.assertEqual([x for x in os.listdir(d) if x.startswith("tmp")], [])
            # nothing open: tables with no rows, and no grouping
            open(f"{d}/tab", "w").write("#\n"); self.assertIn("nothing to test", self.script("phase_trial.py", f"{d}/tab", f"{d}/agp", f"{d}/p.gz", f"{d}/self.gz", f"{d}/u.fa", f"{d}/gfa", f"{d}/out", "--chroms", 3, "--ploidy", 2)); self.assertEqual(open(f"{d}/out.txt").read(), "")
    def test_trial_calls(self):
        sys.path.insert(0, f"{R}/scripts"); import phase_trial as t
        from collections import Counter, defaultdict
        J = lambda p, v="unphased", k=0, s=0: t.Join("c", p, "x+", "y+", 5, v, k, s)
        group = {"c": "g1", "cb": "g2", "cc": "g2"}; chrom = {"g1": "k", "g2": "k", "g3": "m"}; size = dict.fromkeys(("c", "cb", "cc"), 500000); margin = defaultdict(lambda: 9.)
        hic = lambda **k: defaultdict(lambda: defaultdict(Counter), {q: defaultdict(Counter, {g: Counter({f"{g}{i}": m for i in range(3)}) for g, m in v.items()}) for q, v in k.items()})
        firm = hic(c=dict(g1=20, g2=1), cb=dict(g1=1, g2=20), cc=dict(g1=1, g2=20))
        def calls(joins, group=group, size=size, margin=margin, hic=firm): return [r[-1] for r in t.call(joins, ["c", "cb", "cc"][:len(joins) + 1], size, group, chrom, margin, hic, 3., 100000)]
        two = [J(5), J(9)]; self.assertEqual(calls(two), ["break", "same"])
        self.assertEqual(calls(two, size=dict(size, c=99999)), ["thin", "same"]); self.assertEqual(calls(two, margin=defaultdict(lambda: 2.)), ["thin", "same"])
        self.assertEqual(calls(two, hic=hic(c=dict(g1=20, g2=1), cb=dict(g1=20, g2=19))), ["thin", "same"])       # grouped apart, but its Hi-C does not say so
        self.assertEqual(calls(two, hic=hic(c=dict(g1=20, g2=1), cb=dict(g1=1, g2=2))), ["lean", "same"])
        self.assertEqual(calls(two, group=dict(group, cb="g3")), ["other_set", "other_set"]); self.assertEqual(calls(two, group={"c": "g1"}), ["no_call", "no_call"])
        # the middle piece is unplaced: one of the two joins is the change, the worse verdict or the more reads against it
        gone = {"c": "g1", "cc": "g2"}; self.assertEqual(calls([J(5, "weak"), J(9)], group=gone), ["between", "break"]); self.assertEqual(calls([J(5, s=2), J(9)], group=gone), ["break", "between"])
        self.assertEqual(calls([J(5, "reads_switch", 0, 4)], group={}), ["break"])                                # the reads need no grouping
        many = [J(p) for p in (10, 20, 400, 900)]; self.assertEqual([j.pos for j in t.thin_out(many, 1000, 2)], [400, 900]); self.assertEqual(t.thin_out(many, 1000), many)
    def test_repeat_table(self):
        """chain_repeat.py by sorting gives the table of the base-at-a-time loop, ties and other letters included"""
        import random; random.seed(5); q = lambda n: "".join(random.choice("ACGT") for _ in range(n)); x = q(700); y = q(90)
        with tempfile.TemporaryDirectory() as d:
            open(f"{d}/f", "w").write("".join(f">s{i}\n{z}\n" for i, z in enumerate((x, y * 9 + x, x + y + x + y[:60] + y, x + "N" + x, "ACGT" * 40, x[:31], "A" * 32, y + x[:200] + y + x[200:233] + y))))
            sys.path.insert(0, f"{R}/scripts"); self.script("chain_repeat.py", f"{d}/f", f"{d}/o", 1); src = open(f"{R}/scripts/chain_repeat.py").read(); self.assertIn("rep, tot, top, share, at = arrays(s)", src)
            open(f"{d}/slow.py", "w").write(src.replace("rep, tot, top, share, at = arrays(s)", "rep, tot, top, share, at = loop(s)")); r = subprocess.run([sys.executable, f"{d}/slow.py", f"{d}/f", f"{d}/p", "1"], capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(open(f"{d}/o").read(), open(f"{d}/p").read()); self.assertEqual(len(self.lines(f"{d}/o")), 8)


    def test_break_rule(self):
        """stage 04's own line: a join under 3 spanning reads is broken, and so is one where reads change haplotype; at ploidy 1 there is no second table"""
        with open(os.path.join(R, "stages", "04_chains.sh")) as f: line = next(l for l in f if l.startswith("[ -e 08_final_chains/breaks.txt ]"))
        for pj, want in (("07_chains2/joins.phase.tsv", ["u3+ u4-", "u5+ u6+"]), ("", ["u3+ u4-"])):
            with tempfile.TemporaryDirectory() as d:
                for x in ("07_chains2", "08_final_chains", "edits"): os.makedirs(f"{d}/{x}")
                with open(f"{d}/07_chains2/joins.verify.tsv", "w") as o: o.write("#h\nc1\t10\tu1+\tu2+\t9000\t30\nc1\t20\tu3+\tu4+\t9000\t2\nc2\t10\tu5+\tu6-\t9000\t50\n")
                with open(f"{d}/07_chains2/joins.phase.tsv", "w") as o:
                    o.write("#h\n" + "".join("\t".join(("c", "1", l, r, "2", v, *"." * 9)) + "\n" for l, r, v in (("u1+", "u2+", "phased"), ("u3+", "u4+", "unphased"), ("u5+", "u6-", "reads_switch"))))
                r = subprocess.run(["bash", "-c", 'set -euo pipefail; has_rows() { [ -s "$1" ] && grep -qv "^#" "$1"; }; PJ=' + pj + "\n" + line], cwd=d, capture_output=True, text=True); self.assertEqual(r.returncode, 0, r.stderr)
                with open(f"{d}/08_final_chains/breaks.txt") as f: self.assertEqual(f.read().splitlines(), want)
    def test_report(self):
        """the stage reports: joins broken by rule are listed, only `break` raises the alarm, and a build made before these tables, or at ploidy 1, gets no line"""
        sys.path.insert(0, R); from agentssembler import report
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual((report.join_phase_lines(d), report.phase_trial_lines(d)), ([], ([], [])))
            for x in ("07_chains2", "10_groups"): os.makedirs(f"{d}/{x}")
            with open(f"{d}/07_chains2/joins.phase.tsv", "w") as o:
                o.write("#h\nc1\t100\tu1+\tu2+\t9000\tphased\t5\t9\t1.00\tu9\t1\t.\t.\t.\t.\nc2\t200\tu3+\tu4-\t9000\treads_switch\t0\t0\t1.00\tu8\t2\t30000\t5\t1\t4\nc3\t1\tu5+\tu6-\t9\tno_allele\t.\t.\t0.00\t.\t0\t.\t.\t.\t.\n")
            L = report.join_phase_lines(d); self.assertIn("1 phased by their overlap, 0 by reads; 1 open", L[0]); self.assertEqual(L[2], "- c2 at 200: u3+ to u4-, reads keep 1, switch 4, overlap 9,000")
            row = lambda c, call, right=200000: "\t".join(map(str, (c, 500000, "u1+", "u2+", 9000, "unphased", 0, 0, 500000, right, "g01", "g02", 50, 20, "90/10", "5/40", call))) + "\n"
            with open(f"{d}/10_groups/phase_breaks.d04.tsv", "w") as o: o.write("#h\n" + row("c1", "lean") + row("c2", "same"))
            L, al = report.phase_trial_lines(d); self.assertEqual((len(L), al), (2, [])); self.assertIn("lean: c1 at 500,000", L[1])
            with open(f"{d}/10_groups/phase_breaks.d04.tsv", "a") as o: o.write(row("c3", "break") + row("c4", "break", 400000))
            L, al = report.phase_trial_lines(d); self.assertEqual([l.split()[2] for l in L[1:]], ["c4", "c3", "c1"]); self.assertEqual(len(al), 1); self.assertTrue(al[0].startswith("2 joins look like"))

class CountDecisions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests/grouping"]
        import group_joint, count_decisions, order_count, real_builds
        cls.gj, cls.audit, cls.oc, cls.rb = group_joint, count_decisions, order_count, real_builds

    def test_phase_contact_exclusions(self):
        from pathlib import Path
        from phase_contacts import counts
        with tempfile.TemporaryDirectory() as d:
            w = Path(d)
            (w/"10_groups").mkdir()
            (w/"12_broken").mkdir()
            (w/"10_groups/alleles.pairs.tsv").write_text("allele\tx\t20000\t20000\n")
            (w/"10_groups/end_links.tsv").write_text("x-\tlink+\t0\tNA\t12000\n")
            with gzip.open(w/"12_broken/pairs.tsv.gz", "wt") as f:
                for name in ("link", "allele", "other", "disputed", "x"):
                    print("x", 50, name, 1, sep="\t", file=f)
                f.write("x\t25\tb\t1\nb\t50\tx\t26\nx\t100\tb\t1\n")
            labels = {c: ("k", "g") for c in ("x", "link", "allele", "b", "disputed")}
            labels["other"] = ("j", "h")
            result = counts(w, {"x"}, set(labels)-{"disputed"}, {"x": 100}, labels)
            self.assertEqual(result["x"], {("b", 0): 1, ("b", 1): 1, ("b", 3): 1})

    def test_branched_link_orientation_and_support(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"links"
            def check(*rows):
                path.write_text("".join(f"{x}\t{y}\t{r}\tNA\t{o}\n" for x, y, r, o in rows))
                return self.audit.phase_links(path, {"b": 0, "a": 1, "t": 2}, [False, False, True], 5000)
            direct = ("a+", "b-", 0, 5000)
            reverse = ("b-", "a+", 0, 8000)
            weak = ("b-", "t+", 2, 4999)
            fork = ("t+", "b-", 3, -1)
            # Duplicate edges, the opposite end and subthreshold evidence cannot cause a fork.
            self.assertEqual(check(direct, reverse, weak, ("b+", "t+", 4, -1)), ({(0, 1)}, {}))
            pairs, forks = check(fork, direct)
            self.assertEqual(pairs, {(0, 1)})
            self.assertEqual(forks, {(0, 1): ("b-", "a+", "t+")})
            self.assertEqual(check(reverse, fork), (pairs, forks))
            self.assertEqual(check(direct, fork, ("b+", "a-", 0, 7000)), (pairs, {}))

    def test_cut_links_in_review(self):
        """the two sides of a unitig cut are a link whatever end_links.tsv says of them, never a branched one, but they take their ends: another link there
        is one of two. Two sides placed apart are a review case that names the cut; an arm beside its shared core is not"""
        from pathlib import Path
        from group_junctions import routes
        cut = {frozenset(("a+", "b-"))}; ix = {"a": 0, "b": 1, "t": 2}; no = [False] * 3
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"links"; path.write_text("a+\tb-\t0\tNA\t0\nb-\tt+\t3\t10\t-1\n")
            self.assertEqual(self.audit.phase_links(path, ix, no, 5000), ({(1, 2)}, {}))
            self.assertEqual(self.audit.phase_links(path, ix, no, 5000, cut), ({(0, 1), (1, 2)}, {(1, 2): ("b-", "t+", "a+")}))
            self.assertEqual(self.audit.phase_links(None, ix, no, 5000, cut), ({(0, 1)}, {}))
            self.assertEqual(self.audit.phase_links(path, ix, [True, False, False], 5000, cut)[0], {(1, 2)})      # a connector is no anchor, cut or not
            for place, want in ((("1", "A"), []), (("1", "B"), ["direct_phase"]), (("2", "C"), ["direct_set"])):
                review = self.audit.GroupReview("abt", [10000] * 3, {"a": ("1", "A"), "b": place}); review.links(path, set(), 5000, cut)
                self.assertEqual([(k, c, "unitig cut" in e) for k, c, e, _ in review.issues], [(k, ("a", "b"), True) for k in want])
            review = self.audit.GroupReview("abt", [10000] * 3, {"a": ("1", "A"), "b": ("1", "A,B")}); review.links(path, set(), 5000, cut); self.assertFalse(review.issues)
        # the junction table: a direct path of no overlap, and a way through an unplaced piece
        edges = [("a+", "b-", "0", "NA", "0"), ("b+", "t-", "0", "NA", "6000")]; size = dict.fromkeys("abt", 10000)
        self.assertEqual(dict(routes(edges, size, set("abt"))), {("b+", "t-"): ("linear", ".", -6000)})
        self.assertEqual(dict(routes(edges, size, set("abt"), cuts=cut)), {("a+", "b-"): ("linear", ".", 0), ("b+", "t-"): ("linear", ".", -6000)})
        self.assertEqual(dict(routes(edges, size, set("at"), cuts=cut)), {("a+", "t-"): ("linear", "b+", 4000)})
        with open(f"{R}/stages/07_group.sh") as f: self.assertIn('10_groups/alleles.pairs.tsv "$JE" $CL', f.read())

    def test_reciprocal_phase_exchange(self):
        # The two chains reinforce one another by 12. The phase of the
        # pair as a whole depends on a disputed anchor worth another 7.
        h = np.array([0, 1, 0, 1, 0, 2])
        lengths = np.array([5, 6, 10, 12, 20, 100])
        valid = np.array([True, True, True, True, False, True])
        W = np.zeros((6, 6))
        for i, j, w in ((0, 1, -12), (2, 3, -11), (0, 2, 1), (1, 3, 1),
                        (0, 4, 7), (1, 5, 100)):
            W[i, j] = W[j, i] = w
        find = self.gj.phase_exchanges
        for labels in (h, np.array([2, 0, 1])[h]):
            part, loss, full, peers = list(find(W, labels, lengths, valid, 3))[0]
            self.assertEqual((list(part), loss, full, list(peers)), ([0, 1], 2, 9, [4]))
            self.assertFalse(list(find(W, labels, lengths, valid, 2)))
        # The complement has exactly the same cut cost with retained anchors.
        part, loss, full, peers = list(find(W, h, -lengths+110, valid, 3))[0]
        self.assertEqual((list(part), loss, full, list(peers)), ([2, 3], 2, 2, []))
        W[0, 2] = W[2, 0] = -5
        self.assertEqual(list(find(W, h, lengths, valid, 3))[0][1], -4)
        self.assertFalse(list(find(W, np.zeros(6), lengths, valid, 3)))
        self.assertFalse(list(find(W, h, lengths, h == 1, 3)))

    def test_block_phase_cut_against_explicit_swap(self):
        rng = np.random.default_rng(7)
        count = 0
        for _ in range(20):
            W = rng.normal(size=(15, 15))
            W += W.T
            h = np.tile([0, 1, 2], 5)
            lengths = rng.integers(1, 100, len(h))
            eligible = np.arange(len(h)) < 12
            for part, loss, full, witnesses in self.gj.phase_exchanges(W, h, lengths, eligible, 3):
                count += 1
                a, b = set(h[part])
                swapped = h.copy()
                swapped[part] = np.where(h[part] == a, b, a)
                for keep, expected in ((eligible, loss), (np.ones_like(eligible), full)):
                    def score(y):
                        same = y[:, None] == y
                        return np.triu(W * same * keep[:, None] * keep, 1).sum()
                    self.assertAlmostEqual(score(h)-score(swapped), expected)
                self.assertFalse(eligible[witnesses].any())
        self.assertGreater(count, 0)

    def test_bridge_geometry_and_recruitment(self):
        from bridge_targets import layout, windows, sequence
        from itertools import product
        L = dict(a=15, b=18, x=9, y=11)
        for e, f, g, h in product("+-", repeat=4):
            from group_junctions import flip
            a, b, x, y = "a"+e, "b"+f, "x"+g, "y"+h
            path = [x, y]
            ov = {frozenset(pair): cut for pair, cut in zip(((a, flip(x)), (x, flip(y)), (y, b)), (7, 3, 8))}
            t = layout(L, ov, a, b, path, 4)
            self.assertEqual(t[:5], (25, 4, 11, 13, 21))
            self.assertTrue(t.possible(4))
            self.assertFalse(t.possible(5))
            intervals = dict(windows(L, a, b, path, t))
            self.assertEqual(intervals["a"], (4, 15) if e == "+" else (0, 11))
            self.assertEqual(intervals["b"], (6, 18) if f == "+" else (0, 12))
            self.assertEqual(intervals["y"], (0, 11))
            # Split a consistent DNA string at known overlap coordinates.
            s = "CGAAGTATCGGAAGGCTCTGTGTGCCTCTCGACTATAGTTTCTTAGCGT"
            def rc(v):
                return v.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            seqs = {name[:-1]: v if name[-1] == "+" else rc(v) for name, v in
                    [(a, s[:15]), (x, s[8:17]), (y, s[14:25]), (flip(b), s[17:35])]}
            self.assertEqual(sequence(seqs, a, b, path, t), s[4:29])
            reverse = [flip(y), flip(x)]
            rt = layout(L, ov, b, a, reverse, 4)
            self.assertEqual(sequence(seqs, b, a, reverse, rt), rc(s[4:29]))
            old = layout(L, ov, a, b, path, 4, expanded=False)
            self.assertEqual(sequence(seqs, a, b, path, old), s[11:29])

    def test_short_and_intersecting_overlaps(self):
        from bridge_targets import layout
        lengths = {"a": 12, "b": 20, "x": 9}
        ov = {frozenset(("a+", "x-")): 7, frozenset(("x+", "b-")): 8}
        def build():
            return layout(lengths, ov, "a+", "b-", ["x+"], 10)
        t = build()
        self.assertLess(t.right_start, t.left_stop)
        self.assertEqual((t.left_start, t.size-t.right_stop), (5, 10))
        self.assertTrue(t.possible(5))
        lengths["a"] = 6
        self.assertEqual(build().graph, "overlong")
        self.assertFalse(build().possible(1))
        ov.clear()
        self.assertEqual(build().graph, "unknown")
        self.assertFalse(build().possible(1))

    def test_bridge_across_a_unitig_cut(self):
        """a link of overlap 0, as end_links.tsv has the two sides of a cut, is a known join with nothing trimmed: the path spells the sequence as it was"""
        from bridge_targets import layout, sequence, anchored
        import random; random.seed(2); q = "".join(random.choice("ACGT") for _ in range(400)); seqs = {"a": q[:120], "k": q[120:200], "b": q[180:]}
        t = layout({c: len(x) for c, x in seqs.items()}, {frozenset(("a+", "k-")): 0, frozenset(("k+", "b-")): 20}, "a+", "b-", ["k+"], 100)
        self.assertEqual((t.graph, t.trims, t.left_start, t.left_stop, t.right_start, t.right_stop, t.size), ("known", (0, 20), 100, 100, 160, 180, 280))
        self.assertEqual(sequence(seqs, "a+", "b-", ["k+"], t), q[20:300]); self.assertTrue(t.possible(50))
        row = lambda s, e: ["r", "300", "0", str(e - s), "+", "x", str(t.size), str(s), str(e), "1", "1", "60", f"tp:A:P\tcg:Z:{e - s}M"]
        self.assertEqual([anchored(t, row(*x), 50) for x in ((50, 230), (51, 230), (50, 229))], [True, False, False])

    def test_outer_reads_and_ambiguous_paths(self):
        from bridge_targets import Target
        from choose_bridges import count_spans, write_results
        from types import SimpleNamespace
        from pathlib import Path
        from agentssembler.report import r_bridges
        target = Target(40, 5, 12, 23, 35, (7, 12), "known")
        targets = {f"a+_b-_{i}": target for i in (0, 1)}
        def row(read, path=0, quality=20, cigar="40M", tag="P"):
            return f"{read}\t40\t0\t40\t+\ta+_b-_{path}\t40\t0\t40\t40\t40\t{quality}\ttp:A:{tag}\tcg:Z:{cigar}\n"
        lines = [row("x"), row("x"), row("y"), row("y", 1), row("unknown", quality=255),
                 row("bad", quality=19), row("secondary", tag="S"), row("gap", cigar="10M5D25M"),
                 row("short", cigar="1D39M"), row("no_cigar", cigar=""), row("other", 1)]
        counts, evidence = count_spans(lines, targets, 2, 5)
        self.assertEqual(evidence["a+_b-_0"], {"x", "y"})
        self.assertEqual(evidence["a+_b-_1"], {"y", "other"})
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)/"13_scaffold/bridges/outer"
            out.mkdir(parents=True)
            ranked = out.parent/"choices.tsv"
            ranked.write_text("a+\tb-\tyes\ty+\t1\t1\t1\t20\t.\n")
            write_results(SimpleNamespace(out=out, anchor=5, auditChoices=ranked),
                          {("a+", "b-"): [["x+"], ["y+"]]}, targets, {"x": 20, "y": 20}, counts, evidence)
            data = self.rb.rows(out/"anchors.tsv")
            self.assertEqual([r[12] for r in data], ["1", "1"])
            self.assertEqual(data[0][3:5], ["0", "1"])
            notes, alarms = r_bridges(d, {"ploidy": 2}, {})
            self.assertIn("1 had qualifying outer reads", " ".join(notes))
            self.assertIn("change the ranking at 1 junction", " ".join(alarms))
            self.assertIn("a+\tb-\tyes\ty+", ranked.read_text())
            ranked.write_text("a+\tb-\tyes\tx+\t1\t1\t1\t20\t.\n")
            args = SimpleNamespace(out=out, anchor=5, auditChoices=ranked)
            paths = {("a+", "b-"): [["x+"], ["y+"]]}
            write_results(args, paths, targets, {"x": 20, "y": 20}, counts, evidence)
            _, alarms = r_bridges(d, {"ploidy": 2}, {})
            self.assertNotIn("change the ranking", " ".join(alarms))
            self.assertIn("support 1 alternative path", " ".join(alarms))
            ranked.write_text(ranked.read_text()*2)
            with self.assertRaisesRegex(ValueError, "duplicate ranked junction"):
                write_results(args, paths, targets, {"x": 20, "y": 20}, counts, evidence)

    def test_bridge_audit_empty_and_failed_mapping(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory(prefix="bridge test ") as d:
            w = Path(d)
            (w/"seq").write_text(">a\nACTG\n>b\nCTGA\n>x\nTGCT\n")
            (w/"edges").write_text("a+\tx-\t0\tNA\t2\nx+\tb-\t0\tNA\t2\n")
            (w/"paths").write_text("a+\tb-\tyes\tx+\t4\t2\n")
            (w/"ranked").write_text("a+\tb-\tyes\tx+\t0\t0\t0\t4\t.\n")
            with gzip.open(w/"reads.gz", "wt"):
                pass
            seqkit = w/"mock seqkit"
            seqkit.write_text('#!/bin/sh\nif [ "$1" = grep ]; then printf ">r\\nACTG\\n"; else cat > "$5"; fi\n')
            seqkit.chmod(0o755)
            def audit(dest):
                return run("choose_bridges.py", w/"paths", w/"edges", w/"seq", w/"reads.gz",
                           w/"reads", dest, "--auditChoices", w/"ranked", "--anchor", "2",
                           "--seqkit", seqkit, "--minimap2", "/bin/false")
            result = audit(w/"outer")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(self.rb.rows(w/"outer/anchors.tsv")[0][8:13], ["1", "0", "0", "0", "0"])
            self.assertNotEqual(audit(w).returncode, 0)
            with gzip.open(w/"reads.gz", "wt") as f:
                f.write("r\t8\t0\t4\t+\tb\t4\t0\t4\t4\t4\t60\n")
            result = audit(w/"failed")
            self.assertNotEqual(result.returncode, 0)
            self.assertTrue((w/"failed/mm2.log").exists())
            self.assertFalse((w/"failed/reads.paf.gz").exists())
            self.assertFalse((w/"failed/anchors.tsv").exists())
            (w/"failed/choices.tsv").touch()
            self.assertIn("separate audit directory", audit(w/"failed").stderr)

    def test_sole_allele_sources_and_queue(self):
        from agentssembler.report import group_cases
        from pathlib import Path
        check = self.audit.sole_allele
        eligible = {0, 1}.__contains__
        self.assertEqual(check([(0, 10), (2, 2)], {0: 9, 2: 5}, {2}, eligible), 0)
        self.assertIsNone(check([], {0: 9, 1: 5}, set(), eligible))
        self.assertIsNone(check([(1, 1)], {0: 9}, set(), eligible))
        self.assertIsNone(check([], {0: 9}, {0}, eligible))
        self.assertIsNone(check([], {0: 0}, set(), eligible))
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"10_groups"
            folder.mkdir()
            audit = self.audit.GroupReview("abcd", [12]*4, {c: ("1", c) for c in "abcd"})
            for c in "abc":
                audit.add("sole_allele", [c], "one partner", ["d"])
            audit.add("weak_phase", ["c"], "low")
            self.assertEqual(audit.write(str(folder/"groups")), 3)
            queue = self.rb.rows(folder/"groups.queue.tsv")
            self.assertEqual(len(queue), 2)
            self.assertIn("all 2 sole_allele cases", " ".join(group_cases(d)[1]))

    def test_end_counts_and_peak(self):
        import junction_evidence as je
        from group_junctions import peak
        self.assertEqual(je.bands(40, 9), ("-", 3))
        self.assertEqual(je.bands(40, 10), ("-", 4))
        self.assertEqual(je.bands(40, 20), ("+", 7))
        self.assertIsNone(je.bands(3, 1))
        self.assertIsNone(je.bands(2000000, 500000))
        with tempfile.TemporaryDirectory() as d:
            path = d+"/pairs.gz"
            with gzip.open(path, "wt") as f:
                f.write("b\t40\ta\t1\nb\t40\ta\t11\na\t11\tb\t30\na\t1\ta\t40\n")
            counts = je.contacts(path, {"a": 40, "b": 40})
            self.assertEqual(counts[("a-", "b+")][:4], [1, 0, 1, 1])
            self.assertEqual(len(counts), 1)
        self.assertEqual(peak([10, 4, 3, 2, 2, 5], 4), (5, True))
        self.assertEqual(peak([10, 4, 3, 2, 5, 2], 5), (5, False))
        self.assertFalse(peak([10, 4, 5, 2, 5, 2], 1)[1])

    def test_read_anchors(self):
        import junction_evidence as je
        a = (0, 10000, "+", "a", 20000, 10000, 20000)
        b = (5000, 15000, "-", "b", 20000, 10000, 20000)
        self.assertEqual(list(je.read_pairs([b, a, a])), [(("a+", "b+"), -5000)])
        self.assertFalse(list(je.read_pairs([a, (4999, *b[1:])])))
        self.assertFalse(list(je.read_pairs([a, b, (6000, *b[1:])])))
        self.assertFalse(list(je.read_pairs([a, (*b[:2], "+", *b[3:])])))
        with tempfile.TemporaryDirectory() as d:
            path = d+"/reads.gz"
            with gzip.open(path, "wt") as f:
                for chain in ("a", "b", "a"):
                    for read, mq, tag in (("x", 20, "P"), ("y", 255, "P"), ("z", 60, "S")):
                        start, strand = (0, "+") if chain == "a" else (5000, "-")
                        print(read, 15000, start, start+10000, strand, chain, 20000, 10000, 20000,
                              9999, 10000, mq, "tp:A:"+tag, sep="\t", file=f)
            self.assertEqual(dict(je.spans(path)), {("a+", "b+"): [-5000]})

    def test_physical_routes(self):
        from group_junctions import routes
        edges = [("b+", "x+", "0", ".", "6000"), ("x-", "a+", "0", ".", "5000")]
        def paths(links, placed="abc"):
            return dict(routes(links, {"x": 10000}, set(placed)))
        self.assertEqual(paths(edges), {("a+", "b+"): ("linear", "x+", -1000)})
        self.assertFalse(paths([edges[0], ("x+", "a+", "0", ".", "5000")]))
        self.assertNotIn(("a+", "b+"), paths(edges, "abcx"))
        self.assertEqual(paths(edges+[("c-", "b+", "0", ".", "7000")])["a+", "b+"][0], "branched")

    def test_junction_report_and_missing_orientation(self):
        from pathlib import Path
        from agentssembler.report import group_cases
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"10_groups"
            folder.mkdir()
            pre = str(folder/"groups")
            audit = self.audit.GroupReview("ab", [10000]*2, {"a": ("1", "A"), "b": ("2", "B")})
            audit.add("rejected", ["a"], "one contact", ["b"])
            audit.write(pre)
            (folder/"links").write_text("b+\ta-\t0\tNA\t5000\n")
            (folder/"alleles").write_text("a\tb\t6000\t7100\n")
            (folder/"hits").write_text("a-\tb+\t10\t1\t1\t1\t5\t4\t.\n")
            result = run("group_junctions.py", pre, folder/"links", folder/"alleles", folder/"hits")
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = self.rb.rows(pre+".junctions.tsv")
            self.assertEqual(len(rows), 4)
            self.assertEqual(sum(r[15] == "yes" for r in rows), 1)
            self.assertIn("Inspect a- to b+", " ".join(group_cases(d)[1]))

    def test_bridge_outer_flanks(self):
        from pathlib import Path
        from adjudicate import bridge_reads, adjacent
        with tempfile.TemporaryDirectory() as d:
            work = Path(d)
            for name in ("13_scaffold/bridges", "10_groups", "12_shared"):
                (work/name).mkdir(parents=True)
            (work/"12_shared/order.tsv").write_text("G\t1\ta\t+\nG\t.\tz\t.\nG\t2\tb\t+\n")
            self.assertEqual(adjacent(work), {("a+", "b-")})
            (work/"12_shared/base.bridges.tsv").write_text("a+\tb-\tyes\tx+\n")
            (work/"10_groups/end_links.tsv").write_text("a+\tx-\t0\t.\t20000\nx+\tb-\t0\t.\t5000\n")
            (work/"13_scaffold/bridges/choices.tsv").write_text("a+\tb-\tyes\tx+\t3\t3\t3\n")
            with gzip.open(work/"13_scaffold/bridges/reads.paf.gz", "wt") as f:
                for read, start in (("x", 5000), ("x", 5000), ("y", 5001)):
                    print(read, 60000, 0, 55000-start, "+", "a+_b-_0", 80000, start, 55000,
                          48000, 55000-start, 60, "tp:A:P", sep="\t", file=f)
            result, = bridge_reads(work, dict.fromkeys("abx", 40000))
            self.assertEqual(result[5:], (3, 2, 1, 1))


    def test_thresholds(self):
        t = np.zeros((4, 4), bool)
        for x, y in [(0, 1), (1, 2), (0, 3), (1, 3)]:
            t[x, y] = t[y, x] = True
        for length in [19, 20, 21]:
            for count in [99, 100, 101]:
                n = t.astype(int)*500
                n[0, 3] = n[3, 0] = 50
                n[1, 3] = n[3, 1] = count-50
                why, *_ = self.gj.junction_support(t, n, np.array([10, 10, length, 50]), np.arange(3), np.array([3]))
                self.assertEqual(not why, length <= 20 and count >= 100, (length, count))
        # A singleton has no internal contacts. Two local external pairs still suffice.
        self.assertFalse(self.gj.junction_support(t, n, np.ones(4), np.array([3]), np.array([0, 1]))[0])
        P = np.zeros((3, 3), bool)
        P[0, 1] = P[1, 0] = True
        for count in (19, 20, 21):
            for ratio in (1.49, 1.5, 1.51):
                r = np.ones((3, 3))
                r[0, 2] = r[2, 0] = ratio
                t = self.gj.touching(np.full((3, 3), 3.), P, r, np.full((3, 3), count), np.ones(3, bool), 3.)
                self.assertEqual(t[0, 2], count >= 20 and ratio >= 1.5)

    def test_local_support(self):
        # Four contacts connected in a row. No central pair can see all four.
        t = np.zeros((8, 8), bool)
        for i in range(4):
            t[i, i+4] = True
            if i:
                t[i-1, i] = t[i+3, i+4] = True
        t |= t.T
        why, _, a, b = self.gj.junction_support(t, t*100, np.ones(8), np.arange(4), np.arange(4, 8))
        self.assertIn("equally", why)
        self.assertEqual(len(a), 3)
        t = np.ones((112, 112), bool)
        self.assertIn("locality", self.gj.junction_support(t, t, np.ones(112), np.arange(56), np.arange(56, 112))[0])

    def test_rank_eligible_before_rejecting(self):
        n = np.zeros((10, 10))
        for i, j in [(0, 1), (2, 3), (2, 4), (3, 4), (5, 6), (1, 5), (1, 6), (0, 2), (0, 3), (0, 4)]:
            n[i, j] = n[j, i] = 100
        a = np.zeros_like(n)
        for i, j, bp in [(0, 7, 2), (1, 7, 4), (2, 8, 3), (3, 8, 3), (4, 8, 3), (5, 9, 5), (6, 9, 5)]:
            a[i, j] = a[j, i] = bp*100
        sets = np.array([0, 0, 1, 1, 1, 2, 2, 0, 1, 2])
        own = np.ones(10, bool)
        lengths = np.array([2, 4, 3, 3, 3, 5, 5, 6, 9, 10])*100
        run = lambda: self.gj.displaced(n > 0, a > 0, a, n, own, lengths, sets, ~own, ~own)
        for bp in (79, 80, 81):
            a[1, 7] = a[7, 1] = bp
            mark, seams, no = run()
            self.assertEqual(mark[1], bp >= 80)
            if bp >= 80:
                self.assertEqual(seams[0].target.tolist(), [5, 6])
        lengths[:2] = 300
        a[1, 7] = a[7, 1] = 300
        mark, seams, no = run()
        self.assertFalse(mark.any())
        self.assertEqual([r[2] for r in no], ["multiple qualifying targets"]*2)

    def test_seams_commute_and_preserve_links(self):
        def seam(i, j):
            p, target, partner = np.array([i]), np.arange(2, 6), np.array([1-i])
            return self.gj.Seam(p, target, 200, 2, partner, partner, np.array([i, i]), np.array([j, j+1]), partner)
        v = [seam(0, 2), seam(1, 4)]
        away = np.arange(6) < 2
        G = np.zeros((6, 6))
        G[0, 5] = G[5, 0] = 8
        A = np.zeros_like(G)
        A[0, 1] = A[1, 0] = 5
        for order in (v, v[::-1]):
            S, D = np.zeros_like(G), np.zeros_like(G)
            self.gj.apply_seams(S, D, A, G, away, order, np.array([2, 3, 10, 11]), np.full(4, 6.))
            np.testing.assert_array_equal(S, S.T)
            np.testing.assert_array_equal(D, D.T)
            self.assertEqual((S[0, 2], S[1, 4], S[0, 5], D[0, 5], S[0, 1]), (6, 6, 8, -8, -5))
        changed = v[0]._replace(part=np.array([0, 2]))
        history = []
        active = self.gj.update_seams(v, (np.isin(np.arange(6), [0, 2]), [changed], []),
                                      np.arange(6) == 1, history)
        self.assertEqual(active, [changed])
        self.assertEqual(history[0][2], "block changed")
        self.assertFalse(self.gj.supported(v[0], np.arange(6), np.ones(6)))

        # Both local endpoints follow the part but most of the target is elsewhere.
        sets = np.array([0, 1, 0, 0, 1, 1])
        self.assertFalse(self.gj.supported(v[0], sets, np.ones(6)))
        self.assertTrue(self.gj.supported(v[0], sets, np.array([1, 1, 2, 1, 1, 1])))

    def test_label_invariant_withdrawal(self):
        a = np.zeros((4, 4))
        a[:2, 2] = 1
        for sets in (np.array([0, 1, 0, 1]), np.array([1, 0, 1, 0])):
            for bp in (1, 2, 3):
                ln = np.array([bp, 2, 10, 10])
                self.assertEqual(self.gj.with_alleles(np.arange(2), sets, a, ln), bp > 2)
        self.assertIsNone(self.gj.majority(np.arange(3), np.arange(3), np.array([4, 3, 3])))

    def test_replay_when_last_mask_withdrawn(self):
        from unittest.mock import Mock
        proposal = self.gj.Fit(*([None]*len(self.gj.Fit._fields)))._replace(
            history=[("a", "b", "withdrawn")], pending=[], seams=[], group="masked", rejected=["c"])
        clean = proposal._replace(history=[], group="clean", rejected=[])
        run = Mock(side_effect=[proposal, clean])
        fit = self.gj.fit_with_replay(run, 2., None)
        self.assertEqual(fit.group, "clean")
        self.assertEqual(fit.history, proposal.history)
        self.assertEqual(fit.rejected, ["c"])
        self.assertEqual([v.args for v in run.call_args_list], [(2., None, True), (2., None, False)])
        # At the cap a new proposal has never been applied.
        pending = proposal._replace(pending=["candidate"], settled=False)
        self.assertIs(self.gj.fit_with_replay(Mock(return_value=pending), 0., None), pending)

    def test_stability_at_round_limit(self):
        from types import SimpleNamespace
        gj = self.gj

        def snapshot(c, h):
            return SimpleNamespace(c=list(c), h=list(h))

        def fit(model, settled):
            return SimpleNamespace(group=model, recent=[(gj.partition(model), False)]*3,
                                   settled=settled, pending=[], seams=[], history=[])

        model = snapshot("000111222", "001010012")
        relabelled = snapshot("777555333", "110101201")
        self.assertEqual(gj.partition(model), gj.partition(relabelled))
        primary, base = fit(model, True), fit(relabelled, False)
        self.assertEqual(gj.stable_core(primary, base), set(range(9)))
        # A transient change in phase invalidates the entire first chromosome.
        base.recent[1] = (gj.partition(snapshot("000111222", "011010012")), False)
        self.assertEqual(gj.stable_core(primary, base), set(range(3, 9)))
        # A late merge invalidates both remaining sets even with stable labels before pooling.
        base.group = snapshot("000111111", "001010012")
        self.assertEqual(gj.stable_core(primary, base), set())
        self.assertFalse(gj.stable_core(primary, None))
        primary, base = fit(model, False), fit(relabelled, True)
        primary.pending = [SimpleNamespace(part=[0], target=[3], alleles=[2], relatives=[4])]
        self.assertEqual(gj.stable_core(primary, base), {6, 7, 8})
        primary.recent[1] = (gj.partition(snapshot("000111222", "011010012")), False)
        self.assertFalse(gj.stable_core(primary, base))
        primary.recent[1] = (gj.partition(model), True)
        self.assertFalse(gj.stable_core(primary, base))
        primary.recent.pop(1)
        self.assertFalse(gj.stable_core(primary, base))

    def test_phase_queue_preserves_cases(self):
        from agentssembler.report import group_cases
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"10_groups"
            folder.mkdir()
            placements = {c: ("1", g) for c, g in zip("abcdefgh", "ABBAABAC")}
            audit = self.audit.GroupReview("abcdefgh", [10]*8, placements)
            for pair in ("ab", "cd", "ef", "gh"):
                audit.add("direct_phase", pair, "overlap")
            audit.add("crossing", "e", "inspect cut")
            self.assertEqual(audit.write(str(folder/"groups")), 4)
            queue = self.rb.rows(folder/"groups.queue.tsv")
            self.assertEqual(len(queue), 3)
            self.assertEqual(queue[0][0], "crossing")
            self.assertEqual(queue[1][1:5], ["1:A 1:B", "2", "4", "40"])
            self.assertEqual(sum(int(r[6]) for r in queue), 5)
            self.assertEqual(sorted(c for r in queue for c in r[-1].split(",")), ["R1", "R2", "R3", "R4"])
            self.assertIn("2 phase cases", " ".join(group_cases(d)[1]))
            (folder/"groups.queue.tsv").write_text("# incomplete\n")
            self.assertIn("Incomplete review queue", group_cases(d)[1][0])

    def test_limit_simulations(self):
        sys.path.insert(0, f"{R}/tests/grouping")
        import accepted
        # Comparison cap and a mask cycle each leave unrelated sets available.
        # A moving fit and a count mismatch still require global review.
        for case, alarm, local in [((2, 0, .02, 5), "base_limit", True), ((2, 0, .005, 1), "fit_limit", True),
                                   ((2, 1, .02, 1), "fit_limit", False), ((2, 0, .05, 4), "set_count", False)]:
            with self.subTest(case=case):
                row = accepted.one(case, workload=True)
                self.assertEqual(row[13], alarm)
                self.assertEqual(row[6] > 0, local)
                self.assertEqual(row[7:9], (0, 0))
                self.assertGreater(row[9], 0)

    def test_physical_cut(self):
        from review.crossing_chains import crossing
        a, b = (0, 4, "a", "x"), (7, 14, "b", "y")
        self.assertIsNone(crossing([a, a, b], 5, .9))
        self.assertIsNone(crossing([a, (2, 9, "b", "z"), b], 3, .9))
        self.assertEqual(crossing([b, a, a], 4, .9), (5, "a", 4, "b", 7, "x", "y", 4, 7))

    def test_bridge_cases_and_report(self):
        from agentssembler.report import group_cases
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"10_groups"
            folder.mkdir()
            path = folder/"links"
            path.write_text("a+ x- 0 NA 5000\nx+ b- 0 NA 5001\nb+ c+ 3 NA 0\n")
            a = self.audit.GroupReview("abcx", [10]*4, {"a": ("1", "A"), "b": ("2", "B"), "c": ("2", "B")})
            a.links(path, {"x"}, 5000)
            a.add("history", ["a"], "withdrawn", ["c"])
            self.assertEqual(a.write(str(folder/"groups")), 1)
            r = self.rb.rows(folder/"groups.decisions.tsv")
            self.assertEqual([x[4] for x in r], ["review", "review", "accepted", "unplaced"])
            self.assertEqual(r[0][5], r[1][5])
            self.assertIn("connector_set", " ".join(group_cases(d)[1]))
            with path.open("a") as f:
                f.write("a+ c- 0 NA 9999\n")
            self.assertFalse(any(k == "connector" for _, _, k, _ in self.audit.independent_links(path, {"x"}, 5000)))

            path.write_text("a+ x- 0 NA 6000\nx+ y+ 0 NA 7000\ny- b- 4 NA 0\nb- c- 3 NA 0\n")
            paths = [row for row in self.audit.independent_links(path, {"x"}, 5000, {"y"}) if row[2] == "path"]
            self.assertEqual(len(paths), 1)
            self.assertIn("via x-,y+", paths[0][-1])
            self.assertIn("competing", paths[0][-1])

    def test_order_decisions(self):
        from agentssembler.report import count_report
        from pathlib import Path
        runs = [[("a", "+"), ("b", "-")], [("c", "+")]]
        r = dict(order=[0, 1], flags=[], hand=set(), out=[], piled=set(), jl=[0, 575], ul=[[30], [30]], rest=["d"])
        def junction(g, x, y):
            return dict(link=x[0] == "a", against=False, blind=x[0] == "b", for_=False, seen=0, exp=1)
        def run():
            return list(self.oc.decisions("g", r, lambda g, v: runs[v[0]], junction, None, [], 5))
        self.assertEqual([x[1:5] for x in run()], [
            ("a+", "b+", "accepted", "."), ("b-", "c-", "review", "blind"),
            ("d", ".", "unplaced", "unplaced_in_group")])
        r.update(piled={"a"}, jl=[0, 4], ul=[[1], [30]])
        self.assertEqual([x[4] for x in run()][:2], ["pile_up", "blind,uncertain,uncertain_turn"])
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"12_shared"
            folder.mkdir()
            (folder/"order_decisions.tsv").write_text("".join("\t".join(v)+"\n" for v in run()))
            (folder/"order_flags.tsv").write_text("g\tuncertain\tb- c-\n")
            alarm = " ".join(count_report(d)[1])
            self.assertIn("a+|b+", alarm)
            self.assertIn("b- c-", alarm)

    def test_benchmark_integrity(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/"builds").write_text("test\t"+d+"\n")
            (p/"out").mkdir()
            (p/"out/groups.tsv").write_text("stale\n")
            r = subprocess.run([sys.executable, self.rb.__file__, p/"builds", p/"out"], capture_output=True, text=True)
            self.assertIn("fresh or empty", r.stderr)
            self.assertNotEqual(r.returncode, 0)
            with self.assertRaises(RuntimeError):
                self.rb.run(["-c", "raise SystemExit(1)"], d)
            (p/"15_final").mkdir()
            (p/"12_broken").mkdir()
            (p/"15_final/a.final.agp").write_text("s\t1\t10\t1\tW\tu\t1\t10\t-\n")
            (p/"12_broken/chains.agp").write_text("a\t1\t1\t1\tW\tu\t1\t1\t+\na\t2\t4\t2\tW\tu\t1\t3\t+\n")
            spans = self.rb.spans(d)
            self.assertEqual(spans, {"a": {"s": [(7, 10)]}})
            for a, b, status in [(8, 8, "point"), (7, 8, "partial"), (8, 10, "no comparator")]:
                hit, = self.rb.at_call(("t", "high", "s", a, b), spans, {"a": ("1", "A")}, set(), {})
                self.assertEqual((hit[-4], hit[-2]), (b-a, status))


if __name__ == "__main__": unittest.main(verbosity=1)
