#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Unit tests of what readfill.py and gap_consensus.py say of a gap they leave open (gaplib.py). Made-up sequences only."""
import random, tempfile, unittest
from test_gapfill import MM, SK, Gap, gaplib, mutate, rc, seq
from test_gaplast import tile
from test_manual_fills import cons

class Words(unittest.TestCase):
    def test_lengths(self):
        self.assertEqual(gaplib.say_lengths([8275, 234, 8298]), "8275 (2), 234 (1)"); self.assertEqual(gaplib.say_lengths([-300, -310, 5]), "an overlap of 310 (2), 5 (1)")
        self.assertEqual(gaplib.say_lengths(range(0, 80000, 10000)), "0 (1), 10000 (1), 20000 (1), 30000 (1), 40000 (1), 50000 (1) and 2 more lengths"); self.assertEqual(gaplib.say_lengths([]), "")

@unittest.skipUnless(MM and SK, "needs minimap2 and seqkit")
class Notes(unittest.TestCase):
    def test_reads_of_several_lengths(self):
        # reads with one, two and three units between the flanks: the note gives each length, not only that they differ
        r = random.Random(41); u = seq(r, 4000); F1, F2 = seq(r, 20000), seq(r, 20000); rd = {}
        for n in (1, 2, 3):
            T = F1 + "".join(mutate(r, u, 0.01) for _ in range(n)) + F2; rd.update({f"n{n}_{i}": s if i else rc(s) for i, s in enumerate((T[8000:-7000], T[9000:-8000]))})
        with tempfile.TemporaryDirectory() as d: g = Gap(d, F1, F2, rd); x, _ = g.fill("--minMapq", 0); o, _ = cons(g, "corrected", "--minMapq", 0)
        self.assertEqual((x[4], x[5]), ("inconsistent", "no"), x)
        for t in ("4000 (2)", "8000 (2)", "12000 (2)"): self.assertIn(t, x[16]); self.assertIn(t, o)
    def test_place_away_from_the_join(self):
        # the join is right and the reads leave the right flank 15 kb on, where a piece is missing: the note says that this is not at the join. At the join it says so as before
        r = random.Random(42); F1, A, X, F2 = seq(r, 25000), seq(r, 15000), seq(r, 9000), seq(r, 25000); T = F1 + A + X + F2
        for L, R, away in ((F1, A + F2, True), (F1 + A, F2, False)):
            rd = tile(T, 18000, 2000) | ({} if away else {f"c{i}": (F1 + A + F2)[a:a + 20000] for i, a in enumerate((28000, 30000, 32000))})
            with tempfile.TemporaryDirectory() as d: g = Gap(d, L, R, rd); x, _ = g.fill("--minMapq", 0); o, _ = cons(g, "corrected", "--minMapq", 0)
            self.assertEqual((x[4], x[5]), ("ambiguous_repeat", "no"), x)
            for t in (x[16], o): self.assertEqual("15.0 kb after the join" in t and "That place is in a flank" in t, away, t); self.assertEqual("hold other sequence at the join" in t, not away, t)
    def test_short_array_with_right_flanks(self):
        # five like units closed as two, and nothing wrong with the flanks: the reads still leave a unit away from the join. The note may not clear the closure
        r = random.Random(43); u, F1, F2 = seq(r, 4000), seq(r, 25000), seq(r, 25000); new = F1 + 2 * u + F2; j = len(F1) + 4000
        with tempfile.TemporaryDirectory() as d: t = gaplib.unproved(new, j, j, [], {}, tile(F1 + 5 * u + F2, 18000, 2000), ("", ""), 3, MM, "lr:hq", d)
        self.assertRegex(t, r"4\.0 kb (before|after) the join"); self.assertNotIn("not made by the closure", t); self.assertIn("short by whole units", t)

if __name__ == "__main__": unittest.main()
