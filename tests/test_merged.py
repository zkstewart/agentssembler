#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""What two sets of fixes do together, where each was right alone."""
import subprocess, sys, tempfile, unittest
from pathlib import Path
S = Path(__file__).resolve().parents[1]/"scripts"
class WrittenTwice(unittest.TestCase):
    def test_unlinked_pair_with_a_chain_between(self):
        """an unlinked overlap is listed for neighbours only, in every group and not just the first"""
        with tempfile.TemporaryDirectory() as d:
            put = lambda n, *r: Path(d, n).write_text("".join("\t".join(map(str, x)) + "\n" for x in r))
            put("order", *((g, i, c, "+") for g, v in (("g1", "abc"), ("g2", "def"), ("g3", "gh")) for i, c in enumerate(v)))
            put("links"); put("ends"); put("fai", *((c, 1000000) for c in "abcdefgh"))
            put("unlinked", *((x + "+", y + "-", 50000, 31, 0) for x, y in ("ac", "df", "gh")))
            r = subprocess.run([sys.executable, S/"review/written_twice.py", *(f"{d}/{x}" for x in ("order", "links", "ends", "fai")), "--unlinked", f"{d}/unlinked", "--turns", f"{d}/turns"], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr); self.assertEqual([l.split("\t")[:3] for l in r.stdout.splitlines()[1:]], [["g3", "g+", "h+"]])
if __name__ == "__main__": unittest.main()
