#!/usr/bin/env python3
'''How many Hi-C read ends of a real build are placed on the wrong copy of an allele pair?
The made-up genomes of rounds 15 to 20 put 10% or 20% of read ends on another haplotype's copy, and group_joint.py fails there. Whether
real builds have that much was not known. It can be read from the pairs themselves. Inside an aligned allele block (10_groups/
alleles.blocks.tsv: chain A from s to e is chain B from s' to e'), take the Hi-C pairs whose two ends are within DIST of each other:
  cis      both ends on A, or both on B: a pair as it should be;
  across   one end on A, the other on B at the place allelic to within DIST of the first: nearly all are pairs of one haplotype with
           one end placed on the other copy, since two homologs do not touch like 50 kb of one molecule.
If each end is misplaced with chance m, across / cis = 2m / (1 - m), so m = r / (2 + r). True contact between homologs adds to
"across", so m is an upper bound; it is given for two ranges of distance, and misplacing gives the same m in both where true contact
between homologs would give more in the wider. Only pairs.tsv.gz is read: the pairs that mapped uniquely, which are the ones grouping
uses. Ends that mapped to both copies alike are not in it (stage 09 sets them aside), so they cannot mislead grouping.

Usage: wrong_copy.py WORK [NAME]      WORK holds 12_broken/pairs.tsv.gz and 10_groups/alleles.blocks.tsv
Output: one summary line, then the allele pairs of chains with the highest m among those with 200 cis pairs or more.
'''
import bisect, collections, gzip, os, sys
w = sys.argv[1]; name = sys.argv[2] if len(sys.argv) > 2 else os.path.basename(os.path.dirname(os.path.abspath(w)) if os.path.basename(os.path.abspath(w)) == "adopted_build" else os.path.abspath(w))
NEAR, FAR = 50_000, 500_000
B = collections.defaultdict(list)                                                    # chain -> [(start, end, other chain, other start, other end, same strand)]
for l in open(f"{w}/10_groups/alleles.blocks.tsv"):
    if l[0] == "#" or not l.strip(): continue
    a, sa, ea, b, sb, eb, _, st = l.rstrip("\n").split("\t")[:8]; sa, ea, sb, eb = int(sa), int(ea), int(sb), int(eb)
    if a == b or ea - sa < 20000: continue
    B[a].append((sa, ea, b, sb, eb, st == "+")); B[b].append((sb, eb, a, sa, ea, st == "+"))
for c in B: B[c].sort()
S = {c: [x[0] for x in v] for c, v in B.items()}
def block(c, p, other=None):
    """the allele block of chain c that holds position p (to chain `other`, if given)"""
    v = B.get(c)
    if not v: return None
    i = bisect.bisect_right(S[c], p) - 1
    while i >= 0 and p - v[i][0] < 5_000_000:                                          # blocks overlap little; look back a few
        if v[i][1] > p and (other is None or v[i][2] == other): return v[i]
        i -= 1
    return None
cis = collections.Counter(); across = collections.Counter(); per = collections.defaultdict(lambda: [0, 0, 0, 0]); n = 0
with gzip.open(f"{w}/12_broken/pairs.tsv.gz", "rt") as f:
    for l in f:
        a, x, b, y = l.split("\t"); n += 1
        if a not in B or b not in B: continue
        x, y = int(x), int(y)
        if a == b:
            d = abs(x - y)
            if d > FAR: continue
            k = block(a, x)                                                            # as for "across": the first end in a block, the other wherever it is
            if k is None: continue
            r = d > NEAR; cis[r] += 1; per[tuple(sorted((a, k[2])))][r] += 1
        else:
            k = block(a, x, b)
            if k is None: continue
            t = k[3] + (x - k[0]) if k[5] else k[4] - (x - k[0]); d = abs(t - y)        # where x of chain a lies on chain b
            if d > FAR: continue
            r = d > NEAR; across[r] += 1; per[tuple(sorted((a, b)))][2 + r] += 1
m = lambda ac, ci: (ac / ci) / (2 + ac / ci) if ci else float("nan")
print(f"{name}\tpairs {n}\twithin {NEAR // 1000} kb: cis {cis[0]}, across {across[0]}, m {m(across[0], cis[0]):.4f}\t{NEAR // 1000}-{FAR // 1000} kb: cis {cis[1]}, across {across[1]}, m {m(across[1], cis[1]):.4f}")
top = sorted(((m(v[2] + v[3], v[0] + v[1]), k, v) for k, v in per.items() if v[0] + v[1] >= 200), reverse=True)
ms = sorted(x[0] for x in top)
if ms: print(f"#   {len(ms)} allele pairs of chains with 200 cis pairs or more: m median {ms[len(ms) // 2]:.4f}, 90th centile {ms[int(0.9 * (len(ms) - 1))]:.4f}, highest {ms[-1]:.4f}")
for mm, k, v in top[:5]: print(f"#   {k[0]} - {k[1]}: cis {v[0] + v[1]}, across {v[2] + v[3]}, m {mm:.4f}")
