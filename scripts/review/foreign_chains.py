#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 07, before grouping: chains that are probably another organism's (a fungus, a mite, bacteria in the sample). Read at D05.
Loose chains are those of --minLen or more, no satellite (repeat fraction up to --maxRepeat), that read under half of one haplotype and are tied
to no other chain but each other: no allele alignment (alleles.pairs.tsv), no graph end link (>= 5 kb or >= 3 reads), no dovetail. Under --minBp
of them in all is debris and nothing is said. Otherwise the verdict is
  foreign  their GC is another: the middle half of the loose chains (by number) lies wholly above or below the middle half of the others
  unclear  it is not
Why half a haplotype: every cell of the plant or animal holds a sequence of its own in one copy or more, so a Y, an X, a B chromosome or
an arm missing from the homolog reads at one haplotype's depth, however few alleles it has, and is never listed. Another organism's reads
at whatever share of the sample it had. What the rule cannot tell: foreign sequence that happens to read at half a haplotype or more (not
listed: a set with no alleles is then D05's), and a chromosome only part of the cells hold (listed; its GC is the genome's own, so unclear).
Only `foreign` chains are set aside: written to OUT with their verdict, and group_joint.py --setAside and rescue_groups.py --setAside leave
them out. group_edits.tsv can still place one.
Usage: foreign_chains.py chains.fasta chain_class.tsv chain_repeat.tsv alleles.pairs.tsv OUT --hap DEPTH [--endLinks T] [--dovetails T] [--cutLinks T]'''
import argparse, collections, sys
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "fasta classes repeat alleles out".split(): p.add_argument(x)
p.add_argument("--hap", type=float, required=True); p.add_argument("--endLinks"); p.add_argument("--dovetails"); p.add_argument("--cutLinks")
p.add_argument("--minLen", type=int, default=20000); p.add_argument("--maxRepeat", type=float, default=0.5); p.add_argument("--minBp", type=int, default=1000000)
a = p.parse_args()
def rows(f): return (l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()) if f else ()
D = {}; L = {}
for r in rows(a.classes): L[r[0]] = int(r[1]); D[r[0]] = float(r[2]) / a.hap
rep = {r[0]: float(r[2]) for r in rows(a.repeat)}
tied = collections.defaultdict(set)
def tie(x, y):
    if x != y: tied[x].add(y); tied[y].add(x)
for r in rows(a.alleles): tie(r[0], r[1])
for r in rows(a.dovetails): tie(r[0], r[3])
for r in rows(a.cutLinks): tie(r[0][:-1], r[1][:-1])
for r in rows(a.endLinks):
    if int(r[4]) >= 5000 or int(r[2]) >= 3: tie(r[0][:-1], r[1][:-1])
own = [c for c in L if rep.get(c, 0) <= a.maxRepeat]
F = {c for c in own if D[c] < 0.5}; todo = [c for c in L if c not in F]
while todo:   # a chain tied to one that is not loose is not loose either
    for y in tied[todo.pop()] & F: F.discard(y); todo.append(y)
F = {c for c in F if L[c] >= a.minLen}; bp = sum(L[c] for c in F)
if bp < a.minBp:
    open(a.out, "w").write("#chain\tlength\tgc\tdepth_over_hap\tverdict\n")
    sys.exit(print(f"Loose chains under half a haplotype's depth: {len(F)}, {bp / 1e6:.2f} Mb. Under {a.minBp / 1e6:g} Mb, so nothing to say of another organism."))
want = {c for c in own if L[c] >= a.minLen}; n = {}; c = None   # GC is read only when it is needed
for l in open(a.fasta, "rb", buffering=1 << 24):
    if l[:1] == b">": c = l[1:].split()[0].decode(); n[c] = [0, 0]
    elif c in want: u = l.upper(); s = u.count(b"G") + u.count(b"C"); n[c][0] += s; n[c][1] += s + u.count(b"A") + u.count(b"T")
gc = {c: n[c][0] / n[c][1] for c in want if c in n and n[c][1]}
def mid(v): v = sorted(v); return [v[int(q * (len(v) - 1))] for q in (0.25, 0.5, 0.75)] if v else None
f, o = mid(gc[c] for c in F if c in gc), mid(gc[c] for c in gc if c not in F)
verdict = "foreign" if f and o and (f[0] > o[2] or f[2] < o[0]) else "unclear"
with open(a.out, "w") as w:
    w.write("#chain\tlength\tgc\tdepth_over_hap\tverdict\n")
    for c in sorted(F, key=lambda c: (-L[c], c)): w.write(f"{c}\t{L[c]}\t{gc.get(c, 0):.3f}\t{D[c]:.2f}\t{verdict}\n")
d = mid(D[c] for c in F); g = lambda v: f"{v[1]:.3f} ({v[0]:.3f} to {v[2]:.3f})" if v else "none"
print(f"Loose chains under half a haplotype's depth: {len(F)}, {bp / 1e6:.1f} Mb, no allele or graph link to any other chain, median depth {d[1]:.2f} of a haplotype, GC {g(f)} (median and middle half of the chains) against {g(o)} in the others. Verdict: {verdict}.")
