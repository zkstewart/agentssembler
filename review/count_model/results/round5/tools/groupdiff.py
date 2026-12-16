#!/usr/bin/env python3
"""groupdiff.py FAI ADOPTED_FINAL_TSV TRIAL_GROUPS_TSV [MARGINS]: per chain, where adopted and trial groupings differ.
Trial groups are matched to adopted groups by shared bp. Prints chains placed differently, with length and margins."""
import sys, collections
fai, ad, tr = sys.argv[1:4]
mar = sys.argv[4] if len(sys.argv) > 4 else None
L = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
def groups(f):
    return {r[0]: r[2] for r in (l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#") if len(r) > 2}
A, T = groups(ad), groups(tr)
ov = collections.Counter()
for c, g in T.items():
    if g.startswith("g") and A.get(c, "").startswith("g"): ov[(g, A[c])] += L.get(c, 0)
best = {}
for (t, a), bp in sorted(ov.items(), key=lambda x: -x[1]):
    if t not in best and a not in best.values(): best[t] = a
print("# trial->adopted group map:", " ".join(f"{t}={a}" for t, a in sorted(best.items())))
M = {}
if mar:
    hdr = None
    for l in open(mar):
        r = l.rstrip("\n").split("\t")
        if l.startswith("#"): hdr = l[1:].rstrip("\n").split("\t"); continue
        if hdr: M[r[0]] = dict(zip(hdr, r))
rows = []
for c in set(A) | set(T):
    a, t = A.get(c, "-"), T.get(c, "-")
    tm = best.get(t, t) if t.startswith("g") else t
    if tm == a or (not a.startswith("g") and not t.startswith("g")): continue
    m = M.get(c, {})
    rows.append((L.get(c, 0), c, a, t, tm, m.get("set_margin", ""), m.get("haplotype_margin", ""), m.get("placed", ""), m.get("leans_to", "")))
print("#chain\tkb\tadopted\ttrial\ttrial_as_adopted\tset_margin\thap_margin\tplaced\tleans_to")
for r in sorted(rows, reverse=True):
    print(f"{r[1]}\t{r[0]/1000:.0f}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t{r[8]}")
