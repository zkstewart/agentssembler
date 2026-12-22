"""Focused unit tests. Run with python3 test_round30.py in this directory."""
from pathlib import Path
import tempfile
import unittest
from focus import WIDTH, windows
from linkage import index, links, scan
from reach import bounds, extent
from score import Join, arm_markers, audit, blocks, spans, support
from targets import splice, orient


class Projection(unittest.TestCase):
    def test_window(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"test.fa"
            path.write_bytes(b">a\r\nAACG\r\nATCA\r\nGAAG\r\n")
            Path(str(path)+".fai").write_text("a 12 4 4 6\n")
            cuts = path.parent/"cuts"
            cuts.write_text("#chain\tcut_bp\treview\na\t6\tcheck_pair\n")
            self.assertEqual(dict(windows(path, cuts, width=5)), {"a": "ACGATCAGAA"})

    def test_overlapping_alignments(self):
        # Connector length six, so the two four-base overlaps intersect by two.
        versions = splice("AACCCG", "GGCTTT", "GCGCAT", 4, 4)
        self.assertEqual(versions["upstream"], "AACCCGATTT")
        self.assertEqual(versions["downstream"], "AAGCGGCTTT")
        self.assertEqual(versions["connector"], "AAGCGCATTT")
        with self.assertRaises(ValueError):
            splice("CC", "ACGT", "AAGC", 3, 1)

    def test_coordinates(self):
        j = Join("a_b", "a", "b", -3500, 3000, WIDTH-3500, WIDTH,
                 WIDTH-6000, WIDTH+2000)
        pos = {"a": [WIDTH-d for d in (6200, 6031, 6030, 3531, 3530)],
               "b": [WIDTH+d for d in (499, 500, 2499, 2500, 2650)]}
        self.assertEqual(arm_markers(j, "outer", 31, pos),
                         ([WIDTH-6200, WIDTH-6031], [WIDTH+2000, WIDTH+2150]))
        self.assertEqual(arm_markers(j, "inner", 31, pos)[1][0], WIDTH)
        self.assertEqual(bounds(j, "outer", {31: pos, 21: pos}), 12000)
        self.assertIsNone(bounds(j, "outer", {31: {}, 21: pos}))
        self.assertIsNone(extent([100, 199]))
        self.assertEqual(extent([500, 420, 400]), 400)


class Comparison(unittest.TestCase):
    def test_common_interval(self):
        from compare import profile, result
        paths = ["aa", "ab", "ba", "bb"]
        query = (20000, 0, 18000, "+")
        row = {p: [(query, n, 0)] for p, n in zip(paths, (19, 17, 23, 22))}
        other = dict(row, aa=[(query, 18, 0)])
        self.assertEqual(result(profile([row, other], paths), paths), ("ab", 1))
        for alt in ([], [(query, 20, 0)]*2, [((20000, 1, 18001, "+"), 20, 0)],
                    [((20000, 0, 18000, "-"), 20, 0)]):
            self.assertIsNone(profile([row, dict(row, aa=alt)], paths))
        tie = dict(row, aa=[(query, 17, 0)])
        self.assertEqual(result(profile([tie], paths), paths), ("tie", "."))
        self.assertEqual(result(profile([tie, row], paths), paths), ("changes", "."))
        gap = dict(row, ab=[(query, 17, 2000)])
        self.assertEqual(result(profile([gap], paths), paths), ("gapped_best", "."))


class Evidence(unittest.TestCase):
    def test_continuity(self):
        match, exact, gap = blocks("1000=1X999=2000D2000=", 100, 6100, 4000)
        self.assertEqual(gap, 2000)
        self.assertTrue(spans(match, 2100, 4100))
        self.assertFalse(spans(match, 2099, 4100))
        self.assertFalse(spans(match, 2100, 4101))
        self.assertEqual(support(exact, [1070], 31), 0)
        self.assertEqual(support(exact, [1069, 1168], 31), 1)
        self.assertEqual(support(exact, [1069, 1169], 31), 2)
        for cigar in ("4000M", "4000=1S", "3999=", "4001=", "0=4000="):
            with self.assertRaises(ValueError):
                blocks(cigar, 0, 4000, 4000)

    def test_reverse_hits(self):
        lookup = index({"a": "AACGTAGCTAGGG"}, {"a": [0, 8]}, 5)
        seq = "AACGTAGCTAGGG"
        self.assertEqual(scan(seq, lookup, 5)["a", 1], [(0, 0), (8, 8)])
        self.assertEqual(scan(orient(seq, "-"), lookup, 5)["a", -1], [(0, 0), (8, 8)])
        with self.assertRaises(ValueError):
            index({"a": "AACGTACGTT"}, {"a": [0, 5]}, 5)

    def test_order_and_spacing(self):
        a, b = [(10, 200), (110, 300)], [(500, 900), (600, 1000)]
        self.assertEqual(links(a, b, -210, 0), 2)
        self.assertEqual(links(a, b, 210, 10), 0)
        self.assertEqual(links(a, b[:1], -210), 1)
        self.assertEqual(links(b, a, 0), 0)
        self.assertEqual(links(a, [(500, 900), (599, 1000)], -210), 1)

    def test_no_pooled_reads(self):
        j = Join("a_b", "a", "b", -3000, 3000, WIDTH-3000, WIDTH, WIDTH-4000, WIDTH+1000)
        k_positions = {k: {"a": [WIDTH-4700, WIDTH-4600], "b": [WIDTH+1500, WIDTH+1600]} for k in (21, 31)}
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"test.paf"
            with path.open("w") as f:
                for name, q, tp, cigar in [("r", 20, "P", "11000="), ("s", 255, "P", "11000="),
                                            ("t", 30, "S", "11000="), ("u", 30, "P", "5000=2000D4000="),
                                            ("v", 20, "P", "1400=1X9599=")]:
                    n = 9000 if name == "u" else 11000
                    print(name, n, 0, n, "+", "a_b", j.size, WIDTH-7000, WIDTH+4000,
                          n, n, q, "tp:A:"+tp, "cg:Z:"+cigar, sep="\t", file=f)
            out = audit(path, {"a_b": j}, k_positions)["a_b", "outer"]
            self.assertEqual(out["aligned"], set("rstuv"))
            self.assertEqual(out["continuous"], set("rstv"))
            self.assertEqual(out["q20"], set("rv"))
            self.assertEqual(out["both"], set("rstv"))
            self.assertEqual(out["exclusive"], set("rv"))


if __name__ == "__main__":
    unittest.main()
