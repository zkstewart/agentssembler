#!/usr/bin/env python3
"""genetrace.py TRIAL_DIR ADOPTED_DIR CHAINS_AGP: duplicated compleasm genes in two builds, and the chains each copy of a
trial-only duplicated gene lies on.
Each DIR holds h1.full_table.tsv, h2.full_table.tsv (compleasm, on the final scaffolds) and final.agp (scaffolds in unitig
coordinates). CHAINS_AGP gives chains in unitig coordinates (12_broken/chains.agp; the same in both builds here).
Prints the counts, then one line per copy: build, gene, haplotype file, scaffold:start-end, chains (with the copy's place on each)."""
import sys, collections, bisect

def rows(f):
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"]

def genes(d):
    """{(hap, gene): [(scaffold, start, end)]} for Duplicated rows, and {hap: set of duplicated genes}"""
    loc = collections.defaultdict(list); dup = {}
    for h in ("h1", "h2"):
        dup[h] = set()
        for r in rows(f"{d}/{h}.full_table.tsv"):
            if r[0] == "Gene" or r[1] != "Duplicated": continue
            dup[h].add(r[0]); loc[(h, r[0])].append((r[2], int(r[3]), int(r[4])))
    return loc, dup

def agp(f):
    """{object: sorted [(start, end, component, cstart, cend, strand)]} for W rows"""
    m = collections.defaultdict(list)
    for r in rows(f):
        if r[4] == "W": m[r[0]].append((int(r[1]), int(r[2]), r[5], int(r[6]), int(r[7]), r[8]))
    for v in m.values(): v.sort()
    return m

CH = collections.defaultdict(list)                      # unitig -> [(ustart, uend, chain, chain_start, strand)]
for r in rows(sys.argv[3]):
    if r[4] == "W": CH[r[5]].append((int(r[6]), int(r[7]), r[0], int(r[1]), r[8]))

def chains_at(A, s, a, b):
    """chains under scaffold s from a to b, each as chain:approximate start-end on it"""
    out = []
    for x0, x1, u, c0, c1, st in A.get(s, []):
        if x1 < a or x0 > b: continue
        lo, hi = max(a, x0), min(b, x1)
        if st == "+": u0, u1 = c0 + lo - x0, c0 + hi - x0
        else: u0, u1 = c1 - (hi - x0), c1 - (lo - x0)
        hit = [f"{ch}:{cs + max(u0, us) - us}-{cs + min(u1, ue) - us}" if cst == "+" else f"{ch}:{cs + ue - min(u1, ue)}-{cs + ue - max(u0, us)}"
               for us, ue, ch, cs, cst in CH.get(u, []) if not (ue < u0 or us > u1)]
        out.append(f"{u}[{'/'.join(hit) or 'fill'}]")
    return out or ["gap or fill"]

T, A = sys.argv[1], sys.argv[2]
(lt, dt), (la, da) = genes(T), genes(A)
at, aa = agp(f"{T}/final.agp"), agp(f"{A}/final.agp")
for n, d in (("trial", dt), ("adopted", da)):
    print(f"# {n}: duplicated h1 {len(d['h1'])}, h2 {len(d['h2'])}, in all {len(d['h1']) + len(d['h2'])}; genes duplicated on either {len(d['h1'] | d['h2'])}")
only = sorted({(h, g) for h in dt for g in dt[h] if g not in da["h1"] | da["h2"]})
both_h = sorted({(h, g) for h in da for g in da[h] if g not in dt["h1"] | dt["h2"]})
print(f"# duplicated in the trial and in neither haplotype of the adopted build: {len(only)}; the reverse: {len(both_h)}")
for tag, sel, L, M in (("trial_only", only, lt, at), ("adopted_only", both_h, la, aa)):
    for h, g in sel:
        for s, a, b in sorted(L[(h, g)]):
            print(tag, g, h, f"{s}:{a}-{b}", " ".join(chains_at(M, s, a, b)), sep="\t")
