#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Which copy of a hand-made overlap the reads fit (D09, D10). Two chains joined by an `overlap:N` row both hold the N bp, and the builder writes the copy of the
row's first chain. The copies can differ (up to 0.2% is allowed), and then one of them can be another haplotype's, or a rare version. This table counts the corrected
reads for each. Turning the row round (the second end first) writes the other copy.
A read counts where it covers 3 or more of the single-base differences between the copies: for the copy whose bases it has at 80% of them or more, else as mixed.
Its place on the chains does not count, since what lies outside the overlap decides that.
Columns: first and second end of the row, overlap, differences between the copies (an indel counts once), places compared (single-base ones), reads_first, reads_second, mixed, call:
  same       under 3 single-base differences: no matter which is written
  written    at least as many reads fit the copy that is written
  second     more reads fit the other copy than chance gives (one-sided p of 0.01 or less at even odds): turn the row round
  unsure     more reads fit the other copy, but not by that much; both can be real (two haplotypes, two versions)
Usage: overlap_copies.py PREFIX.overlap_joins.tsv 12_broken/chains.fasta (with .fai) ont_vs_chains.paf.gz corrected_reads [--minimap2 M --seqkit S --preset P --threads T] > overlap_copies.tsv'''
import argparse, gzip, math, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gaplib import LOCAL, Fasta, rc, run_minimap2, snvs
SITES = 3; EVEN = 0.01
def sites(A, B, mm, tmp):
    '''(differences, {base of A: (base in A, base in B)} at the single-base ones) of two copies'''
    f, g = f"{tmp}/a.fa", f"{tmp}/b.fa"; open(f, "w").write(f">A\n{A}\n"); open(g, "w").write(f">B\n{B}\n")
    v = [x for x in run_minimap2(mm, "asm5", f, g, ("--eqx",)) if x.strand == "+"]
    if not v: return None, {}
    x = max(v, key=lambda x: x.te - x.ts); n = sum(k if op == "X" else 1 for k, op in x.cigar if op in "XID")
    return n, {t: (A[t], b) for t, b in snvs(x, 0, len(A), B)[2].items()}
def count(A, at, reads, mm, preset, tmp, threads):
    '''reads for the copy A, for the other, mixed'''
    f, g = f"{tmp}/a.fa", f"{tmp}/r.fa"; open(f, "w").write(f">A\n{A}\n"); open(g, "w").write("".join(f">{q}\n{s}\n" for q, s in reads.items())); best = {}; n = [0, 0, 0]
    for x in run_minimap2(mm, preset, f, g, ("--eqx", *LOCAL, "-t", str(threads))):
        if x.q not in best or x.te - x.ts > best[x.q].te - best[x.q].ts: best[x.q] = x
    for q, x in best.items():
        r = reads[q]
        if x.strand == "-": r = rc(r); x = x._replace(qs=len(r) - x.qe)     # as it runs along the copy
        s, e, d = snvs(x, 0, len(A), r); v = [(d.get(t, z[0]), *z) for t, z in at.items() if s <= t < e]; a_, b_ = (sum(y[0] == y[k] for y in v) for k in (1, 2))
        if len(v) >= SITES: n[0 if a_ >= 0.8 * len(v) else 1 if b_ >= 0.8 * len(v) else 2] += 1
    return n
def call(first, second):
    if second <= first: return "written"
    n = first + second; return "second" if sum(math.comb(n, k) for k in range(second, n + 1)) / 2 ** n <= EVEN else "unsure"
def fetch(names, reads, sk, tmp):
    open(f"{tmp}/ids", "w").write("\n".join(sorted(names)) + "\n"); out = {}; n = None
    with subprocess.Popen(f"'{sk}' grep --quiet -f '{tmp}/ids' '{reads}' | '{sk}' fq2fa | '{sk}' seq -w 0", shell=True, stdout=subprocess.PIPE, text=True) as p:
        for l in p.stdout:
            if l[0] == ">": n = l[1:].split()[0]
            else: out[n] = l.strip().upper()
    if p.returncode: sys.exit("the reads could not be read")
    return out
def on_chains(paf, regions, least=2000):
    '''{region: reads with that much of an alignment in it}; regions: (chain, start, end)'''
    by = {}; hit = {r: set() for r in regions}
    for r in regions: by.setdefault(r[0], []).append(r)
    with (gzip.open if paf.endswith(".gz") else open)(paf, "rt") as f:
        for l in f:
            s = l.split("\t", 9)
            for r in by.get(s[5], ()):
                if min(int(s[8]), r[2]) - max(int(s[7]), r[1]) >= least: hit[r].add(s[0])
    return hit
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("joins", "chains", "paf", "reads"): p.add_argument(x)
    p.add_argument("--minimap2", default="minimap2"); p.add_argument("--seqkit", default="seqkit"); p.add_argument("--preset", default="lr:hq"); p.add_argument("--threads", type=int, default=4); a = p.parse_args()
    F = Fasta(a.chains); R = []
    def end(e, n):
        '''(chain, start, end) of the n bases at a chain end'''
        c = e[:-1].split(".g")[0]; L = F.idx[c][0]; return (c, max(0, L - n), L) if e[-1] == "+" else (c, 0, min(n, L))
    for l in open(a.joins):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t"); x, y, n = s[1], s[2], int(s[3]); u, v = end(x, n), end(y, n); A, B = F.get(*u), F.get(*v); R.append((x, y, n, u, v, A if x[-1] == "+" else rc(A), rc(B) if y[-1] == "+" else B))
    print("#first_end\tsecond_end\toverlap\tdifferences\tcompared\treads_first\treads_second\tmixed\tcall")
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as tmp:
        S = [(r, *sites(r[5], r[6], a.minimap2, tmp)) for r in R]; use = [r for r, _, at in S if len(at) >= SITES]
        hit = on_chains(a.paf, {z for r in use for z in r[3:5]}) if use else {}; seqs = fetch(set().union(*hit.values()), a.reads, a.seqkit, tmp) if use else {}
        for r, d, at in S:
            if len(at) < SITES: print(*r[:3], "." if d is None else d, len(at), ".", ".", ".", "." if d is None else "same", sep="\t"); continue
            n = count(r[5], at, {q: seqs[q] for q in hit[r[3]] | hit[r[4]] if q in seqs}, a.minimap2, a.preset, tmp, a.threads); print(*r[:3], d, len(at), *n, call(*n[:2]), sep="\t")
if __name__ == "__main__": main()
