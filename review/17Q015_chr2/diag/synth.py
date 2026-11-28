#!/usr/bin/env python3
"""Synthetic SV tests for hic_order stage 3 on a work directory's real stage 09 inputs (read only; writes OUT only).
  invert: the homolog's allele blocks of TARGET are strand-flipped, so the homolog says TARGET is inverted on this haplotype
          (a real inversion that Hi-C can see in TARGET's own pairs).
  eject:  TARGET's allele blocks are deleted, so it lifts nowhere (a haplotype-specific insertion); its neighbours still lift.
Measured pairs with an end within MASK bp of TARGET's ends or of its neighbours' facing ends are removed (breakpoints in satellite or
collapsed sequence, so the junctions are blind and only the veto can protect), and a fraction KEEP of TARGET's remaining pairs to other
chains is kept (power).
Usage: SYNTH_WORK=workdir SYNTH_CALIB=calibration.tsv [SYNTH_MINWITHIN=366] synth.py OUT MODE GROUP TARGET[,TARGET2..] MASK KEEP [extra hic_order args]
(the calibration is hic_calibrate.py's output for that work directory; SYNTH_MINWITHIN its min_within setting)"""
import sys, gzip, random, os, subprocess
OUT, MODE, G, TGT, MASK, KEEP = sys.argv[1:7]; extra = sys.argv[7:]
TGT = TGT.split(","); MASK = int(MASK); KEEP = float(KEEP)
W = os.environ.get("SYNTH_WORK") or sys.exit("set SYNTH_WORK to the work directory"); D = W + "/12_shared"
MINW = os.environ.get("SYNTH_MINWITHIN", "366")
CALIB = os.environ.get("SYNTH_CALIB") or sys.exit("set SYNTH_CALIB to a hic_calibrate.py output")
os.makedirs(OUT, exist_ok=True)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(D + "/chains.fasta.fai")}
O = [l.rstrip("\n").split("\t") for l in open(D + "/order.tsv") if l.split("\t")[0] == G and l.split("\t")[1] != "."]
names = [r[2] for r in O]; ori = {r[2]: r[3] for r in O}
i0, i1 = names.index(TGT[0]), names.index(TGT[-1])
assert names[i0:i1 + 1] == TGT, "targets must be consecutive in the order"
iv = {}
def add(c, lo, hi): iv.setdefault(c, []).append((max(0, lo), min(L[c], hi)))
def walk(idxs, side):
    """mask MASK bp of the order starting at the given chain indices, walking along them; side: which end of each chain faces the start"""
    rem = MASK
    for i in idxs:
        if rem <= 0: break
        c = names[i]; t = min(L[c], rem); atEnd = (ori[c] == "+") == (side == "end")
        add(c, L[c] - t, L[c]) if atEnd else add(c, 0, t); rem -= L[c] + 20000
walk(range(i0, i1 + 1), "start"); walk(range(i1, i0 - 1, -1), "end")
if i0 > 0: walk(range(i0 - 1, -1, -1), "end")
if i1 + 1 < len(names): walk(range(i1 + 1, len(names)), "start")
inm = lambda c, u: any(lo <= u < hi for lo, hi in iv.get(c, ()))
rng = random.Random(1); tg = set(TGT); nkept = ndrop = 0
with gzip.open(D + "/pairs.tsv.gz", "rt") as fh, gzip.open(OUT + "/pairs.tsv.gz", "wt", compresslevel=1) as o:
    for l in fh:
        x, u, y, v = l.split("\t")
        if (MASK and (inm(x, int(u)) or inm(y, int(v)))): ndrop += 1; continue
        if KEEP < 1 and x != y and (x in tg or y in tg) and not (x in tg and y in tg) and rng.random() > KEEP: ndrop += 1; continue
        o.write(l); nkept += 1
with open(W + "/10_groups/alleles.blocks.tsv") as fh, open(OUT + "/alleles.blocks.tsv", "w") as o:
    for l in fh:
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and (s[0] in tg or s[3] in tg):
            if MODE == "eject": continue
            if MODE == "invert":                 # TARGET's sequence reversed against its allele: mirror its coordinates, flip the strand
                if len(tg) != 1: sys.exit("invert takes one target")
                if s[0] in tg: s[1], s[2] = str(L[s[0]] - int(s[2])), str(L[s[0]] - int(s[1]))
                else: s[4], s[5] = str(L[s[3]] - int(s[5])), str(L[s[3]] - int(s[4]))
                s[7] = "-" if s[7] == "+" else "+"
        o.write("\t".join(s) + "\n")
grp = [l for l in open(D + "/by_chrom/" + next(f for f in os.listdir(D + "/by_chrom") if f.endswith(".groups.tsv") and any(l.split("\t")[2].strip() == G for l in open(D + "/by_chrom/" + f) if l[0] != "#")))]
open(OUT + "/groups.tsv", "w").writelines(grp)
cmd = ["python3", "/home/stewarz2/github/agentssembler_review/scripts/hic_order.py", OUT + "/groups.tsv", OUT + "/pairs.tsv.gz" + ("," + D + "/pairs.rescue_order.tsv.gz" if os.path.exists(D + "/pairs.rescue_order.tsv.gz") else ""),
       D + "/chains.fasta.fai", OUT + "/order.tsv", "--endLinks", D + "/order_links.tsv", "--linkBonus", "20000", "--telomeres", D + "/telomeres.tsv",
       "--stats", D + "/chain_stats.tsv", "--minWithin", MINW, "--decayIn", D + "/by_chrom/decay.tsv", "--decayNorm", "--alleleBlocks", OUT + "/alleles.blocks.tsv",
       "--repeat", W + "/10_groups/chain_repeat.tsv", "--calibration", CALIB, "--runsOut", OUT + "/runs.tsv", "--junctionsOut", OUT + "/junctions.tsv",
       "--proposalsOut", OUT + "/proposals.tsv"] + extra
with open(OUT + "/log", "w") as lg: subprocess.run(cmd, stderr=lg, check=True)
print(OUT, f"pairs kept {nkept} dropped {ndrop}")
