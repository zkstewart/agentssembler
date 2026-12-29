#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Hi-C pairs from bwa's output in read order (samtools view HiC.bam, primary mapped pairs only: stage 05 writes it with -F 3340).
A pair is kept when both ends have MAPQ >= --minMapq and NM < --maxNM, and neither end lies on a decoy_* sequence; it is written as
read 1's chain, position, mate's chain and mate's position (1-based), as pairs.tsv.gz holds them. This is HapHiC's filter_bam
(MAPQ 1, --NM 3) and the read-1 extraction in one pass, without the filtered BAM in between, so the process needs no HapHiC.
Kept pairs of which an end's aligned part is one base repeated (chainlib.one_base) are counted as one_base; one_base_G are those
the machine read as G (C in the SAM of a reverse read), mostly reads without signal. one_base_top=CHAIN:POSITION:PAIRS:BASE is the 1 kb and
base with most of them. The G ones are the largest pile-up of most libraries, up to 63,000 pairs at one run of G, and say nothing. They are kept: without them grouping of 12 saved builds came out better on some, worse on others, as when as many pairs are
dropped at random.
A read with no mate next to it (not expected after -F 3340) is skipped and counted; a read with no NM tag fails the NM test.
Usage: samtools view HiC.bam | hic_pairs.py [--minMapq 1] [--maxNM 3] | gzip > pairs.tsv.gz'''
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chainlib import one_base
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--minMapq", type=int, default=1); p.add_argument("--maxNM", type=int, default=3); a = p.parse_args()
def nm(s):
    for t in s[11:]:
        if t.startswith("NM:i:"): return int(t[5:])
    return a.maxNM
n = dict(pairs=0, kept=0, mapq=0, nm=0, decoy=0, one_base=0, one_base_G=0, unpaired=0); out = sys.stdout.write; prev = None; top = collections.Counter()
for l in sys.stdin:
    if l[0] == "@": continue
    s = l.split("\t")
    if prev is None or prev[0] != s[0]:
        if prev is not None: n["unpaired"] += 1
        prev = s; continue
    x, y = prev, s; prev = None; n["pairs"] += 1
    if int(x[4]) < a.minMapq or int(y[4]) < a.minMapq: n["mapq"] += 1; continue
    if nm(x) >= a.maxNM or nm(y) >= a.maxNM: n["nm"] += 1; continue
    r1 = x if int(x[1]) & 64 else y
    if r1[2].startswith("decoy_") or r1[6].startswith("decoy_"): n["decoy"] += 1; continue
    b = {(z[2], int(z[3]) // 1000, "G" if k == "GC"[int(z[1]) >> 4 & 1] else k) for z in (x, y) for k in [one_base(z[5], z[9])] if k}
    if b: n["one_base"] += 1; n["one_base_G"] += any(k == "G" for *_, k in b); top.update(b)
    out(f"{r1[2]}\t{r1[3]}\t{r1[2] if r1[6] == '=' else r1[6]}\t{r1[7]}\n"); n["kept"] += 1
if prev is not None: n["unpaired"] += 1
for (c, k, b), v in top.most_common(1): n["one_base_top"] = f"{c}:{k * 1000}:{v}:{b}"
print(" ".join(f"{k}={v}" for k, v in n.items()), file=sys.stderr)
