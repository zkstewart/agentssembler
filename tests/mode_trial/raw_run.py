#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Level 1 of the mode trial (PROTOCOL.md): take a forked work directory from stage 06 to stage 11 with no curation at all.

Each decision on the way is recorded as "none taken", so that nobody later takes it for a judgement. Refuses a directory whose edits after stage
06 hold any row, or whose decisions up to D04 are not made: those belong to the shared start.
Usage: raw_run.py WORK [--code REPOSITORY]
'''
import argparse, re, subprocess, sys
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
SHARED = ("D01", "D03", "D04"); LATE = ("group_edits.tsv", "order_edits.tsv", "order_links.tsv", "accepted_tails.tsv", "names.tsv", "flip.txt")
WHY = "Mode trial, level 1 (raw): none taken. No report was read and no judgement made."


def rows(f): return [l for l in f.read_text().splitlines() if l.strip() and l[0] != "#"] if f.is_file() else []


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("work", type=Path); p.add_argument("--code", type=Path, default=REPO)
    a = p.parse_args(); w = a.work.resolve(); cli = [sys.executable, a.code/"bin/agentssembler"]
    held = [f for f in LATE if rows(w/"edits"/f)]
    if held: sys.exit(f"{w}/edits holds rows in {', '.join(held)}: not a raw run")
    if not (w/"state/06_evidence.done").exists(): sys.exit(f"{w}: stage 06 is not done. The shared start comes first")
    for _ in range(20):
        r = subprocess.run([*cli, "run", w, "--to", "11_build"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True); print(r.stdout, end="", flush=True)
        if r.returncode: sys.exit(r.returncode)
        m = re.search(r"^STOP: decision needed: (.*)$", r.stdout, re.M)
        if not m:
            if "Stopped after 11_build" in r.stdout: return
            sys.exit("the run ended without a stop this script knows")
        D = m[1].split(", ")
        if set(D) & set(SHARED): sys.exit(f"{', '.join(D)} belongs to the shared start")
        for d in D: subprocess.run([*cli, "decide", w, d, "--by", "raw_run.py", "--reason", WHY], check=True)
    sys.exit("more stops than there are decisions")


if __name__ == "__main__":
    main()
