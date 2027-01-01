#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Unitigs that look like an organelle's genome (D13), among those that stage 04 set aside as repeats and that end in the unplaced file as repeat_CHAIN.
hifiasm writes an organelle many times over: dozens of unitigs, each a stretch of the same small genome. So the sequences are put together by the 31-mers they share, and each set is judged as a whole:
  distinct   the 31-mers of the set, each counted once: the size of the genome behind it, near enough (an inverted repeat counts once). Left out are those that under a tenth as many sequences hold as is usual in the set: errors
  own        distinct 31-mers of each sequence over its length: about 1 for a genome, 0.7 to 0.9 with an inverted repeat, near 0 for a satellite or another tandem array
  gc         of the set
  coverage   the reads of all its sequences, laid on one copy of it, in haplotypes
  outside    graph links from the set to unitigs that are not set aside
Column looks_like:
  plastid        distinct 100 to 220 kb, gc 0.34 to 0.41, own 0.6 or more, links outside from under a tenth of the sequences
  mitochondrion  distinct 180 kb to 3 Mb, gc 0.42 to 0.48, own 0.8 or more: a land plant's
  both only where the set is written twice over or more (set_bp over distinct) and its coverage is over --ploidy, more than one copy on every haplotype could read
  .              neither. Animal and fungal mitochondria, and what else has no such size, are not told from nuclear repeats this way
It is a likeness, not a proof: nothing here reads a gene. A bacterium or a plasmid of that size and gc looks the same, and so does a nuclear repeat of a hundred kb or more, or a family
of them that share sequence. Such a repeat has graph links to the sequence around it. But true sets have some too (0 to 52 on 15 builds, as many as they have sequences), so for a mitochondrion `outside` is told, not judged. Only --fasta names an organelle: with the genomes of a relative, `match` is the sequence there that
holds the most of the unitig's 31-mers and `share` how many (half or more: it is that organelle, or a piece of it that was copied into the nucleus; a relative's 31-mers are lost quickly in plastid spacers, so under half is no verdict against).
With --unplaced, the other sequences of the unplaced file that share half of their 31-mers or more with a set are listed under it too: the same genome, below the depth of a repeat.
Usage: organelles.py repeat_chains.txt chains.fasta (with .fai) depth.unitigs.tsv links.gfa --hap H --ploidy P [--unplaced unplaced.fasta (with .fai)] [--fasta organelles.fasta, gzipped or not] > organelles.tsv'''
import argparse, collections, gzip, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from kmerlib import Fasta, kmers
SAMPLE = 8; SHARED = 0.3
def some(s):
    '''distinct 31-mers of s, one in SAMPLE of them'''
    k, _, ok = kmers(s); k = k[ok]; return np.unique(k[k * np.uint64(0x9E3779B97F4A7C15) <= np.uint64(2 ** 64 // SAMPLE - 1)])
def sets_of(K):
    '''names, longest first, in sets that share 31-mers: [[names], 31-mers of the set]. A sequence joins the one set that holds most of it: plant mitochondria hold pieces of plastid,
    and a short unitig of such a piece would otherwise tie the two genomes together. Sets are then put together where they themselves share enough.'''
    S = []; share = lambda k, u: np.isin(k, u, assume_unique=True).sum() / max(1, min(len(k), len(u)))
    for c, k in K.items():
        n, i = max(((share(k, u), i) for i, (_, u) in enumerate(S)), default=(0, -1), key=lambda z: (z[0], -z[1]))
        if n >= 0.5: S[i] = [S[i][0] + [c], np.union1d(S[i][1], k)]
        else: S.append([[c], k])
    while True:
        two = next(((i, j) for i in range(len(S)) for j in range(i + 1, len(S)) if share(S[i][1], S[j][1]) >= SHARED and min(len(S[i][0]), len(S[j][0])) > 1), None)
        if not two: return S
        i, j = two; v = S.pop(j); S[i] = [S[i][0] + v[0], np.union1d(S[i][1], v[1])]
def looks_like(distinct, own, gc, cov, outside, n, bp, ploidy):
    if n < 2 or bp < 2 * distinct or cov <= ploidy: return "."
    if 100e3 <= distinct <= 220e3 and 0.34 <= gc <= 0.41 and own >= 0.6 and outside <= n / 10: return "plastid"
    if 180e3 <= distinct <= 3e6 and 0.42 <= gc <= 0.48 and own >= 0.8: return "mitochondrion"
    return "."
def genome(K, v):
    '''31-mers of the sequences v, but those that hardly any of them holds beside what is usual'''
    k, n = np.unique(np.concatenate([K[c] for c in v]), return_counts=True); return k[n >= np.median(np.repeat(n, n)) / 10] if len(k) else k
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("repeats", "chains", "depth", "gfa"): p.add_argument(x)
    p.add_argument("--hap", type=float, required=True); p.add_argument("--ploidy", type=int, required=True); p.add_argument("--fasta"); p.add_argument("--unplaced"); a = p.parse_args()
    F = Fasta(a.chains); R = sorted((l.split() for l in open(a.repeats) if l.strip() and l[0] != "#"), key=lambda r: (-int(r[1]), r[0])); U = {r[0]: [u.rstrip("+-") for u in r[2].split(",")] for r in R}
    D = {s[0]: float(s[2]) for s in (l.split("\t") for l in open(a.depth) if l[0] != "#")}; E = collections.defaultdict(set)
    for l in open(a.gfa):
        if l[0] == "L": s = l.split("\t", 4); E[s[1]].add(s[3]); E[s[3]].add(s[1])
    K = {}; gc = {}; L = {}
    for c, *_ in R: s = F.get(c, 0, F.size[c]); K[c] = some(s); gc[c] = s.count(b"G") + s.count(b"C"); L[c] = len(s)
    ref = {}
    if a.fasta:
        n = None; seq = collections.defaultdict(list)
        with open(a.fasta, "rb") as f: z = f.read(2) == b"\x1f\x8b"
        for l in (gzip.open if z else open)(a.fasta, "rb"):
            if l[:1] == b">": n = (l[1:].split() or [b"unnamed"])[0].decode()
            elif n: seq[n].append(l.strip().upper())
        ref = {n: k for n, v in seq.items() for k in [some(b"".join(v))] if len(k)}
        if not ref: sys.exit(f"no sequence in {a.fasta}: is it a FASTA, gzipped or not?")
    X = Fasta(a.unplaced) if a.unplaced else None; more = {c: some(X.get(c, 0, n)) for c, n in X.size.items() if not c.startswith("repeat_")} if X else {}
    away = {u for v in U.values() for u in v}
    print("#sequence\tlength\tset\tlooks_like\tset_sequences\tset_bp\tdistinct\town\tgc\tcoverage\toutside\tmatch\tshare")
    for i, (v, k) in enumerate(sorted(sets_of(K), key=lambda z: (-sum(L[c] for c in z[0]), z[0][0])), 1):
        k = genome(K, v); bp = sum(L[c] for c in v); d = len(k) * SAMPLE; own = sum(len(K[c]) for c in v) * SAMPLE / bp; g = sum(gc[c] for c in v) / bp; cov = sum(L[c] * float(np.mean([D.get(u, 0) for u in U[c]])) for c in v) / max(d, 1) / a.hap; out = len({x for c in v for u in U[c] for x in E[u]} - away)
        look = looks_like(d, own, g, cov, out, len(v), bp, a.ploidy)
        near = [c for c, x in more.items() if look != "." and len(x) and np.isin(x, k, assume_unique=True).mean() >= 0.5]
        for name, n_, x_ in [(f"repeat_{c}", L[c], K[c]) for c in v] + [(c, X.size[c], more[c]) for c in near]:
            m = max(((float(np.isin(x_, x, assume_unique=True).mean()), n) for n, x in ref.items()), default=None) if len(x_) else None
            print(name, n_, i, look, len(v), bp, d, f"{own:.2f}", f"{g:.3f}", f"{cov:.1f}", out, *((m[1], f"{m[0]:.2f}") if m and m[0] >= 0.05 else (".", ".")), sep="\t")
if __name__ == "__main__": main()
