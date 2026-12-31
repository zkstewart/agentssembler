#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""How two pieces are written where they overlap: no base lost or written twice, and short graph links between neighbours named. Run: python3 tests/test_joins.py"""
import os, random, sys, tempfile, unittest
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [R, f"{R}/scripts", f"{R}/tests"]
from test_doubled import fasta, get, put, rc, run, seq, table
def agp(n, v):
    """rows of one object from (unitig, start, end, strand), or a gap's length"""
    p = 0; o = []
    for i, x in enumerate(v, 1):
        m = x if isinstance(x, int) else x[2] - x[1] + 1; o.append("\t".join(map(str, (n, p + 1, p + m, i, *(("U", m, "scaffold", "yes", "na") if isinstance(x, int) else ("W", *x)))))); p += m
    return "\n".join(o) + "\n"
class T(unittest.TestCase):
    def ok(self, r): self.assertEqual(r.returncode, 0, r.stderr); return r.stdout
    def test_overlap_cut(self):
        from chainlib import overlap_cut, overlap_sides
        r = random.Random(1); s = seq(20000, r); on = seq(3000, r); gone = s[:9000] + s[9090:]                 # the side entered lacks 90 bp of the overlap
        self.assertEqual([overlap_cut(s, y + on, n) for y, n in ((s, 20000), (gone, 20000), (gone, 19910), (s, 19910), (s, 19999))], [20000, 19910, 19910, 20000, 20000])
        self.assertEqual(overlap_cut(s, s[:-40] + ("A" if s[-40] != "A" else "C") + s[-39:] + on, 20000), 20000)   # a difference near the end moves nothing
        self.assertEqual(overlap_cut(s, s[:-40] + ("A" if s[-40] != "A" else "C") + s[-39:] + on, 20003), 20000)
        self.assertEqual(overlap_cut(s, seq(23000, r), 20000), 20000); self.assertEqual(overlap_cut(s, s + on, 0), 0)      # no match anywhere, no overlap: as given
        for unit in ("A", "CAG", seq(170, r)):                                                       # repeats: every copy fits as well, so the graph's length stands, or the nearest place that fits
            t = unit * (6000 // len(unit)); n = 3000 // len(unit) * len(unit); self.assertEqual(overlap_cut(t[:n], t, n), n)
            if len(unit) > 1: self.assertEqual(overlap_cut(t[:n], t, n + 1), n)
        self.assertEqual([overlap_sides(c) for c in ("900M", "10M2D5M", "10M3I5M", "*", "7M\n")], [(900, 900), (17, 15), (15, 18), (0, 0), (7, 7)])
    def test_overlap_cut_near_the_tip(self):
        """an indel of over 20 bp within the last 1,000 bp, or a length too long for a short overlap: a shorter tip places the edge; not where the longer tip contradicts it"""
        from chainlib import cut_reach, overlap_cut
        r = random.Random(6); s = seq(8000, r); on = seq(3000, r)
        for k in (21, 40, 168, 290):
            for far in (110, 200, 350, 600):
                i = 8000 - far
                for right in (s[:i - k] + s[i:], s[:i] + seq(k, r) + s[i:]):
                    for n in (8000, len(right)): self.assertEqual(overlap_cut(s[-1000:], (right + on)[:n + cut_reach(n)], n, fit=True), (len(right), 0), (k, far, n))
        for n, more in ((600, 40), (150, 40), (150, 3), (600, 200)): self.assertEqual(overlap_cut(s, s[-n:] + on, n + more), n)
        far = seq(8100, r) + s[-300:] + on; self.assertEqual(overlap_cut(s, far, 8300, fit=True), (8300, None))   # only the last 300 bp are here, with other sequence before them: a repeat, not this overlap
        long = seq(90000, r); tail = "".join(c if r.random() > 0.1 else "ACGT"[("ACGT".index(c) + 1) % 4] for c in long[-320:])                       # a repeat of 320 bp: 10% off at the edge, exact again 450 to 850 bp on. So far a shift is no licence for a tip that differs all along
        for d in (450, 700, 850): self.assertEqual(overlap_cut(long, long[:-320] + tail + seq(d - 320, r) + long[-320:] + on, 90000), 90000, d)
        self.assertEqual(overlap_cut(s, s[-600:] + on, 900), 600)                                      # 300 bp of the tip lie before the start of the piece entered
        dirty = "".join(c if r.random() > 0.04 else "ACGT"[("ACGT".index(c) + 1) % 4] for c in s); self.assertEqual(overlap_cut(s, dirty + on, 8000), 8000)
        unit = seq(170, r); t = unit * 60; self.assertEqual(overlap_cut(t[:8160], t[:7600] + seq(30, r) + t[7600:], 8160), 8190)          # an array with 30 bp more on one side: the place where its units are in step
    def test_build_chains(self):
        """90 bp of the overlap are on one unitig only: with each line's own length, or by sequence, the chain is the sequence they were cut from, whichever way it runs"""
        r = random.Random(2); a, sh, b = seq(6000, r), seq(20000, r), seq(5000, r); short = sh[:9000] + sh[9090:]
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/k", "u\nv\n")
            for U, V, nu, nv in ((a + sh, short + b, 20000, 19910), (a + short, sh + b, 19910, 20000)):
                for turned in (False, True):
                    S = {"u": U, "v": rc(V) if turned else V}; fasta(f"{d}/u.fa", S); s, t = ("-", "+") if turned else ("+", "-")
                    there, back = f"L\tu\t+\tv\t{s}\t{{}}M\tL1:i:1\n", f"L\tv\t{t}\tu\t-\t{{}}M\tL1:i:1\n"
                    for lines, more in (((there.format(nu), back.format(nv)), ()), ((back.format(nv), there.format(nu)), ()), ((there.format(nu), back.format(nv), there.format(20005)), ()),
                                        ((there.format(nu),), ("--unitigs", f"{d}/u.fa")), ((there.format(20003),), ("--unitigs", f"{d}/u.fa"))):
                        put(f"{d}/g", "".join(lines)); self.ok(run("build_chains.py", "--keep", f"{d}/k", "--gfa", f"{d}/g", "--fai", f"{d}/u.fa.fai", "--out", f"{d}/c", *more))
                        self.ok(run("agp_to_fasta.py", f"{d}/c.agp", f"{d}/u.fa", f"{d}/c.fa")); got = "".join(get(f"{d}/c.fa").split("\n")[1:]); self.assertTrue(got in (U + b, rc(U + b)), (turned, lines))
        with open(f"{R}/stages/04_chains.sh") as f: self.assertEqual(sum("build_chains.py" in l and '--unitigs "$U"' in l for l in f), 3)
    def scaffold(self, d, order, links, choices="", more=()):
        put(f"{d}/o", "#h\n" + "".join(f"g1\t{i + 1}\t{c[0]}\t{c[1]}\t.\t.\t.\t0\n" for i, c in enumerate(order.split()))); put(f"{d}/l", "#h\n" + links); put(f"{d}/ch", "#h\n" + choices)
        o = self.ok(run("build_scaffolds.py", "--order", f"{d}/o", "--agp", f"{d}/c.agp", "--links", f"{d}/l", "--choices", f"{d}/ch", "--stats", f"{d}/s", "--names", f"{d}/n", "--unitigs", f"{d}/u.fa", "--out", f"{d}/b", *more))
        return get(f"{d}/b.fasta").split("\n")[1], o
    def test_build_scaffolds(self):
        """a graph link, a bridge and a tail whose overlap is 90 bp shorter on one side: nothing lost and nothing twice, in both directions; an even one as before"""
        r = random.Random(3); a, s1, m, s2, b = seq(6000, r), seq(9000, r), seq(5000, r), seq(8000, r), seq(7000, r); cut = lambda s: s[:4000] + s[4090:]; ov = ("A+\tM-\t0\tNA\t9000\n", "M+\tB-\t0\tNA\t8000\n")
        with tempfile.TemporaryDirectory() as d:
            put(f"{d}/n", "g1\tchr1\tkeep\n"); put(f"{d}/t", "#h\nA+\tg1\tM+\n")
            for p, q, moved in ((s1, s2, 0), (cut(s1), s2, 1), (cut(s1), cut(s2), 1)):
                M = p + m + q; S = {"A": a + s1, "M": M, "B": s2 + b}; fasta(f"{d}/u.fa", S); put(f"{d}/c.agp", "".join(agp(c, [(c, 1, len(x), "+")]) for c, x in S.items())); put(f"{d}/s", "".join(f"{c}\t9\t1000\n" for c in S))
                fwd = a + s1 + m + q + b; self.assertTrue(self.scaffold(d, "A+ M+ B+", "".join(ov))[0] == fwd); self.assertTrue(self.scaffold(d, "B- M- A-", "".join(ov))[0] == rc(a + p + m + s2 + b))   # what stands first is whole
                g, o = self.scaffold(d, "A+ B+", "".join(ov), "A+\tB-\tyes\tM+\t1\t1\t.\t.\t.\n"); self.assertTrue(g == fwd); self.assertIn(f"graph's length: {moved}", o)
                self.assertTrue(self.scaffold(d, "A+", "".join(ov), more=("--tails", f"{d}/t"))[0] == a + s1 + m + q)
    def test_join_bases(self):
        from agentssembler import report
        r = random.Random(4); a, sh, b = seq(6000, r), seq(20000, r), seq(5000, r); short = sh[:9000] + sh[9090:]; w = seq(3000, r)
        with tempfile.TemporaryDirectory() as d:
            fasta(f"{d}/u.fa", {"u": a + sh, "v": short + b, "w": w, "z": seq(9000, r)}); os.mkdir(f"{d}/16_validate"); n = len(short) + 5000; u = ("u", 1, 26000, "+")
            v = lambda k: ("v", k + 1, n, "+"); turned = lambda k: [("v", k + 1, n, "-"), ("u", 1, 26000, "-")]
            put(f"{d}/a", agp("ok", [u, v(19910), 100, *turned(19910)]) + agp("lost", [u, v(20000)]) + agp("lost2", turned(20000)) + agp("twice", [u, v(19900)]) + agp("cut", [("w", 1, 1500, "+"), ("w", 1501, 3000, "+")]) + agp("fill", [u, ("rf_1", 1, 50, "+"), v(19910)]) + agp("other", [u, ("z", 5001, 9000, "+")]))
            t = self.ok(run("validate/join_bases.py", f"{d}/a", f"{d}/u.fa")); self.assertEqual([x[0:1] + x[4:] for x in table(t)], [["lost", "lost", "90"], ["lost2", "lost", "90"], ["twice", "twice", "10"], ["other", "differs", "."]]); self.assertTrue(t.startswith("# 7 joins"), t)
            self.assertEqual(report.join_base_lines(d), ([], [])); put(f"{d}/16_validate/join_bases.tsv", t); o, al = report.join_base_lines(d); self.assertIn("missing at 2 of 7 joins without a gap (180 bp) and written twice at 1 (10 bp", al[0]); self.assertIn("at 1 the two sides differ", o[0])
            put(f"{d}/16_validate/join_bases.tsv", "# 5 joins looked at\n#h\n"); o, al = report.join_base_lines(d); self.assertEqual(al, []); self.assertIn("5, none with", o[0])
    def test_short_links(self):
        """neighbours with a graph link under 5 kb: a row for each that fits, what speaks for it and against; none for a bridge, for ends that differ, or for chains that are no neighbours"""
        from agentssembler import report
        r = random.Random(5); x, sh, y, q = seq(20000, r), seq(3000, r), seq(20000, r), seq(6000, r); bad = "".join(c if r.random() > 0.03 else "ACGT"[("ACGT".index(c) + 1) % 4] for c in sh)
        with tempfile.TemporaryDirectory() as d:
            os.mkdir(f"{d}/12_shared"); w = f"{d}/12_shared"; S = {"A": x + sh, "B": rc(sh + y), "C": bad + y[::-1], "T": x[-6000:] + sh + y[:6000], "Q": q + x[-7000:] + sh}; fasta(f"{d}/c.fa", S)
            put(f"{d}/e", "#h\nA+\tB+\t0\tNA\t3000\nA+\tT-\t0\tNA\t9000\nA+\tQ+\t0\tNA\t10000\nA+\tC-\t0\tNA\t3000\nA-\tC+\t1\t5\t0\n"); put(f"{d}/g", "#h\n" + "".join(f"{c}\t9\tg{'2' if c == 'Q' else '1'}\n" for c in S)); put(f"{d}/b", "#h\n"); put(f"{d}/k", "#h\n")
            def go(order, links="#h\n", more=()):
                put(f"{d}/o", "#\n" + "".join(f"g1\t{i + 1}\t{c[0]}\t{c[1]}\t1\n" for i, c in enumerate(order.split())) + "g2\t1\tQ\t+\t1\n"); put(f"{d}/n", links)
                self.ok(run("review/written_twice.py", f"{d}/o", f"{d}/n", f"{d}/e", f"{d}/c.fa.fai", "--groups", f"{d}/g", "--bridges", f"{d}/b", "--proposals", f"{w}/overlap_joins.edits.tsv", "--short", f"{w}/short_links.tsv", "--fasta", f"{d}/c.fa", *more))
                return table(get(f"{w}/short_links.tsv")), table(get(f"{w}/overlap_joins.edits.tsv"))
            for order, ends in (("A+ B-", ["A+", "B+"]), ("B+ A-", ["B+", "A+"])):
                s, p = go(order); self.assertEqual([z[1:6] for z in s], [ends + ["3000", "0", "0.00"]]); self.assertEqual([z[:3] for z in p], [ends + ["overlap:3000"]]); self.assertIn("FOR: T runs through this join. AGAINST: ", p[0][3]); self.assertIn("A+ also joins Q+ (10,000 bp; in g2)", p[0][3])
            al = report.short_link_alarm(d); self.assertEqual(len(al), 1); self.assertIn("1 pair of neighbours has a graph overlap under 5 kb", al[0]); self.assertIn("B+|A+ 3,000 bp (FOR: T runs", al[0])
            put(f"{d}/a", agp("A", [("a1", 1, 15000, "+"), ("a2", 1, 8000, "-")]) + agp("B", [("b1", 1, 9000, "-"), 100, ("b2", 1, 13900, "+")]) + agp("T", [("t", 1, 15000, "+")])); more = ("--agp", f"{d}/a", "--broken", f"{d}/br")
            for br, hit in (("b2+ a2-\n", 1), ("a2-  b2+\n", 1), ("a2+ b2+\na1- b2+\n", 0), ("", 0)):         # as 08_final_chains/breaks.txt names the ends: a2 is written backwards, so A+ is its start
                put(f"{d}/br", br); self.assertEqual("AGAINST: broken at stage 04 (D03)" in go("A+ B-", more=more)[1][0][3], bool(hit), br)
            self.assertIn("broken at stage 04", go("A+ B-", more=("--agp", f"{d}/a", "--broken", put(f"{d}/br", "a2- b2+\n") or f"{d}/br"))[1][0][3]); self.assertIn("broken at stage 04", report.short_link_alarm(d)[0]); s, p = go("B+ A-")
            self.assertNotIn(" read", p[0][3]); self.assertIn("means that they were not looked at", al[0]); e = get(f"{d}/e"); put(f"{d}/e", e.replace("A+\tB+\t0", "A+\tB+\t4"))      # the links' column counts few of the reads that cross: 0 is not said
            self.assertIn("by itself; 4 reads with 5 kb on each chain cross. FOR: T", go("A+ B-")[1][0][3]); self.assertIn("(4 reads with 5 kb", report.short_link_alarm(d)[0]); put(f"{d}/e", e)
            self.assertEqual(go("A+ B-", "A+\tB+\tbridge\n"), ([], [])); self.assertEqual(go("A+ B-", "B+\tA+\toverlap:3000\n"), ([], [])); self.assertEqual(report.short_link_alarm(d), []); self.assertEqual(len(go("A+ B-", "A+\tB+\tdirect\n")[0]), 1)
            self.assertEqual(go("A+ B+"), ([], [])); s, p = go("A+ C+"); self.assertEqual((len(s), p), (1, [])); self.assertIn("too many to join: no row", report.short_link_alarm(d)[0])
    def test_no_repeat_chains(self):
        """stage 10 on a genome where no chain was set aside as a repeat: an empty file, not a missing one; a failed step still stops it"""
        import subprocess
        with open(f"{R}/stages/10_arms_tails.sh") as f: line = next(l for l in f if "extract_repeat_chains.py" in l)
        with tempfile.TemporaryDirectory() as d:
            for x in ("07_chains2", "06_chains", "13_scaffold"): os.mkdir(f"{d}/{x}")
            fasta(f"{d}/06_chains/chains.fasta", {"c1": "ACGT", "c2": "GGCC"}); f = f"{d}/13_scaffold/repeat_chains.fasta"
            go = lambda: subprocess.run(["bash", "-c", f"source {R}/stages/lib.sh; T=13_scaffold\n{line}\necho ok"], capture_output=True, text=True, env=dict(os.environ, AS_WORK=d, AS_REPO=R, AS_MINIMAP2="/bin/true", AS_SAMTOOLS="/bin/true", AS_SEQKIT="/bin/true"))
            r = go(); self.assertNotEqual(r.returncode, 0); self.assertFalse(os.path.exists(f))                    # the list is not there
            put(f"{d}/07_chains2/repeat_chains.txt", ""); r = go(); self.assertEqual(r.stdout.strip()[-2:], "ok", r.stderr); self.assertEqual(get(f), "")
            os.remove(f); put(f"{d}/07_chains2/repeat_chains.txt", "c2\t4\tu+\n"); go(); self.assertEqual(get(f), ">repeat_c2\nGGCC\n")
    def test_old_mapping(self):
        """a mapping without a checksum, made before there were any: chains that have changed length since stop the stage, where they were passed without a word"""
        import gzip, subprocess
        with tempfile.TemporaryDirectory() as d:
            def go(fa, paf, name="m.paf.gz", fai=False):
                put(f"{d}/t.fa", fa); open(f"{d}/{name}", "wb").write(gzip.compress(paf.encode()))
                if fai: put(f"{d}/t.fa.fai", "a\t9\t0\t9\t10\n")
                return subprocess.run(["bash", "-c", f'source {R}/stages/lib.sh; check_target {name} t.fa; echo ok'], capture_output=True, text=True, env=dict(os.environ, AS_WORK=d, AS_REPO=R, AS_MINIMAP2="/bin/true", AS_SAMTOOLS="/bin/true", AS_SEQKIT="/bin/true"))
            row = lambda t, n: f"r\t9\t0\t9\t+\t{t}\t{n}\t0\t9\t9\t9\t60\n"; many = row("a", 8) * 300000                # many: awk stops long before gzip has written it all
            for fa, paf, ok in ((">a x\nACGT\nACGT\n>b\nAC\n", many, 1), (">a x\nACGT\nACGT\n", row("a", 8) + row("a", 9), 0), (">a\nACGTACGT\n", row("b", 8), 0), (">a\nACGTACGT\n", "", 1)):
                r = go(fa, paf); self.assertEqual((r.returncode, r.stdout.strip()), (0, "ok") if ok else (4, ""), r.stderr)
            self.assertIn("--remap", go(">a\nACGT\n", row("a", 8)).stderr); self.assertEqual(go(">a\nACGT\n", row("a", 8), "pairs.tsv.gz").returncode, 0); self.assertEqual(go(">a\nACGTACGTA\n", row("a", 9), fai=True).returncode, 0)
if __name__ == "__main__": unittest.main()
