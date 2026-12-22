#!/usr/bin/env python3
"""Hi-C pairs between chains, counted by window along each chain: the table the "two places" trial reads.
Each chain is cut into windows of WIN bp from its start (the last is what is left). Pairs within one chain are left out.
Writes OUT.npz: M (windows x windows, symmetric counts), chain (window -> chain name), start, end.
usage: windows.py pairs.tsv.gz chains.fasta.fai OUT [WIN=500000]"""
import sys, gzip
import numpy as np
pairs, fai, out = sys.argv[1:4]; W = int(sys.argv[4]) if len(sys.argv) > 4 else 500000
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.strip()}
first = {}; chain = []; start = []; end = []
for c in sorted(L, key=lambda c: (-L[c], c)):
    first[c] = len(chain)
    for s in range(0, L[c], W): chain.append(c); start.append(s); end.append(min(s + W, L[c]))
N = len(chain); M = np.zeros((N, N), np.int32); n = 0; skipped = 0
with gzip.open(pairs, "rt") as f:
    for l in f:
        a, x, b, y = l.split("\t")
        if a == b: continue
        if a not in first or b not in first: skipped += 1; continue
        i = first[a] + min(int(x), L[a] - 1) // W; j = first[b] + min(int(y), L[b] - 1) // W; M[i, j] += 1; n += 1
M = M + M.T
np.savez_compressed(out, M=M, chain=np.array(chain), start=np.array(start), end=np.array(end), win=W)
print(f"{n} pairs between chains in {N} windows of {W} bp; {skipped} on sequences not in the index")
