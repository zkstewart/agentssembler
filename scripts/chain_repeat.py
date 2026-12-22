#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Repetitiveness of each chain from its own sequence: fraction of 31-mer positions whose k-mer occurs
at least twice in the same chain, and the top tandem period (most common distance between consecutive
occurrences of a repeated k-mer).
Usage: chain_repeat.py chains.fasta out.tsv [minLen]
'''
import sys, collections
import numpy as np
fa, out = sys.argv[1:3]; minLen = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
K = 31
def chains():
    n = None; b = []
    for l in open(fa):
        if l[0] == ">":
            if n: yield n, "".join(b)
            n = l[1:].split()[0]; b = []
        else: b.append(l.strip().upper())
    if n: yield n, "".join(b)
CODE = np.full(256, 255, np.uint8); CODE[np.frombuffer(b"ACGT", np.uint8)] = range(4)
def loop(s):
    '''(repeated positions, positions, Counter-like top distance and its count), one base at a time: for a chain holding other letters'''
    last = {}; rep = 0; d = collections.Counter(); tot = 0
    for i in range(0, len(s) - K, 1):
        k = hash(s[i:i+K]); tot += 1
        j = last.get(k)
        if j is not None:
            rep += 1; d[i - j] += 1
        last[k] = i
    return (rep, tot) + (d.most_common(1)[0] if d else (0, 0))
def arrays(s):
    '''the same by sorting the words, 2 bits a base. A tie for the top distance goes to the one met first, as in loop().'''
    c = CODE[np.frombuffer(s.encode(), np.uint8)]; tot = len(s) - K
    if tot <= 0: return 0, 0, 0, 0
    if (c == 255).any(): return loop(s)
    w = c.astype(np.uint64); n = 1
    # words of K bases by doubling: w holds words of n bases at every start
    done = np.zeros(tot, np.uint64); have = 0
    while True:
        if K & n: done = done << np.uint64(2 * n) | w[have:have + tot]; have += n
        if 2 * n > K: break
        w = w[:-n] << np.uint64(2 * n) | w[n:]; n *= 2
    order = np.argsort(done, kind="stable"); same = done[order[1:]] == done[order[:-1]]
    at = order[1:][same]; gap = at - order[:-1][same]
    if not len(at): return 0, tot, 0, 0
    v, first, count = np.unique(gap, return_index=True, return_counts=True); top = v[count == count.max()]
    if len(top) > 1: top = [min(top, key=lambda x: at[gap == x].min())]
    return len(at), tot, int(top[0]), int(count.max())
if __name__ == "__main__":
    with open(out, "w") as o:
        o.write("#chain\tlength\tfrac_repeated_31mers\ttop_period\ttop_period_share\n")
        for n, s in chains():
            if len(s) < minLen: continue
            rep, tot, top, share = arrays(s)
            o.write(f"{n}\t{len(s)}\t{rep/max(tot,1):.4f}\t{top}\t{share/max(rep,1):.3f}\n")
            o.flush()
