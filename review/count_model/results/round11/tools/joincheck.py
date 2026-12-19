#!/usr/bin/env python3
"""Round 11: sequences for checking the overlap:N rows of 12_shared/overlap_joins.edits.tsv (D10).

For each row (end_a, end_b, overlap:N) writes
  joined.fa  : the join as the builder would make it, F bp of end_a's chain up to and including the overlap, then F bp of
               end_b's chain after its first N bp. Name pair<i>; the overlap is at [ova, ovb) of that sequence.
  overlap.fa : the N bp of the overlap, from end_a's side.
  joined.tsv : pair, end_a, end_b, N, length, ova, ovb, bp of chain a, bp of chain b
Usage: joincheck.py rows.tsv chains.fasta samtools OUTDIR [flank]
"""
import subprocess, sys

rows_f, fasta, samtools, out = sys.argv[1:5]
F = int(sys.argv[5]) if len(sys.argv) > 5 else 150000
fl = {"+": "-", "-": "+"}
tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def seq(c):
    r = subprocess.run([samtools, "faidx", fasta, c], check=True, capture_output=True, text=True).stdout.split("\n", 1)[1]
    return r.replace("\n", "").upper()


def oriented(c, o):
    s = seq(c)
    return s if o == "+" else s.translate(tr)[::-1]


J = open(f"{out}/joined.fa", "w"); V = open(f"{out}/overlap.fa", "w"); T = open(f"{out}/joined.tsv", "w")
T.write("#pair\tend_a\tend_b\toverlap\tlength\tova\tovb\tlen_a\tlen_b\n")
i = 0
for l in open(rows_f):
    if l[0] == "#" or not l.strip():
        continue
    x, y, t = l.rstrip("\n").split("\t")[:3]
    n = int(t.split(":")[1]); i += 1
    a = oriented(x[:-1], x[-1]); b = oriented(y[:-1], fl[y[-1]])
    left = a[-(n + F):]; right = b[n:n + F]
    s = left + right; ova = len(left) - n; ovb = len(left)
    name = f"pair{i}"
    J.write(f">{name}\n{s}\n"); V.write(f">{name}_ov\n{a[-n:]}\n")
    T.write(f"{name}\t{x}\t{y}\t{n}\t{len(s)}\t{ova}\t{ovb}\t{len(a)}\t{len(b)}\n")
    # the first N bp of b should equal the last N bp of a (de 0 rows): report mismatches for the record
    d = sum(p != q for p, q in zip(a[-n:], b[:n]))
    print(name, x, y, n, "length", len(s), "plain mismatches a-end vs b-start:", d, file=sys.stderr)
