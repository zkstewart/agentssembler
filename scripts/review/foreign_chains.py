#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 07, before grouping: chains that are probably another organism's (a fungus, a mite, bacteria in the sample). Read at D05. A report:
grouping and the rescue do not read it.
Loose chains are those of --minLen or more, no satellite (repeat fraction up to --maxRepeat), that read under half of one copy and are tied
to no other chain but each other: no allele alignment (alleles.pairs.tsv), no graph end link (>= 5 kb or >= 3 reads), no dovetail. Under --minBp
of them in all is debris and nothing is said. Verdict of a chain:
  foreign  there are --minChains or more, their GC is another (the middle half of the loose chains, by number, lies wholly above or below the
           middle half of the others), and the chain's own GC is nearer to theirs than to the others'
  unclear  any other
--minChains: an ordinary chain lies outside the genome's middle half up to half of the time, so the GC of one to three chains says little.
Taking a genome's own chains at random on 6 saved builds, the test failed in up to half of the draws of 1, 8 to 19% of 3, 0 to 1% of 8.
Why half a copy: every cell of the plant or animal holds a sequence of its own in one copy or more, so a Y, an X, a B chromosome or an arm
missing from the homolog reads at one copy's depth, however few alleles it has. One copy is --hap; at --ploidy 1 --hap is the depth of both
copies of an inbred or collapsed genome, and one copy is half of it. Another organism's chains read at whatever share of the sample it had.
What the rule cannot tell: foreign sequence that reads at half a copy or more (not listed), and a chromosome that only part of the cells
hold (listed; `foreign` if it is in many chains and its GC is unusual, as a B chromosome's can be).
Usage: foreign_chains.py chains.fasta chain_class.tsv chain_repeat.tsv alleles.pairs.tsv OUT --hap DEPTH [--ploidy N] [--endLinks T] [--dovetails T] [--cutLinks T]'''
import argparse, collections, sys
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "fasta classes repeat alleles out".split(): p.add_argument(x)
p.add_argument("--hap", type=float, required=True); p.add_argument("--ploidy", type=int, default=2); p.add_argument("--endLinks"); p.add_argument("--dovetails"); p.add_argument("--cutLinks")
p.add_argument("--minLen", type=int, default=20000); p.add_argument("--maxRepeat", type=float, default=0.5); p.add_argument("--minBp", type=int, default=1000000); p.add_argument("--minChains", type=int, default=8)
a = p.parse_args(); one = a.hap / 2 if a.ploidy == 1 else a.hap
def rows(f): return (l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()) if f else ()
D = {}; L = {}
for r in rows(a.classes): L[r[0]] = int(r[1]); D[r[0]] = float(r[2]) / one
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
    open(a.out, "w").write("#chain\tlength\tgc\tdepth_over_copy\tverdict\n")
    sys.exit(print(f"Loose chains under half of one copy's depth: {len(F)}, {bp / 1e6:.2f} Mb. Under {a.minBp / 1e6:g} Mb, so nothing to say of another organism."))
want = {c for c in own if L[c] >= a.minLen}; n = {}; c = None   # GC is read only when it is needed
for l in open(a.fasta, "rb", buffering=1 << 24):
    if l[:1] == b">": c = l[1:].split()[0].decode(); n[c] = [0, 0]
    elif c in want: u = l.upper(); s = u.count(b"G") + u.count(b"C"); n[c][0] += s; n[c][1] += s + u.count(b"A") + u.count(b"T")
gc = {c: n[c][0] / n[c][1] for c in want if c in n and n[c][1]}
def mid(v): v = sorted(v); return [v[int(q * (len(v) - 1))] for q in (0.25, 0.5, 0.75)] if v else None
f, o = mid(gc[c] for c in F if c in gc), mid(gc[c] for c in gc if c not in F)
other = len(F) >= a.minChains and f and o and (f[0] > o[2] or f[2] < o[0])
def verdict(c): return "foreign" if other and c in gc and abs(gc[c] - f[1]) < abs(gc[c] - o[1]) else "unclear"
with open(a.out, "w") as w:
    w.write("#chain\tlength\tgc\tdepth_over_copy\tverdict\n")
    for c in sorted(F, key=lambda c: (-L[c], c)): w.write(f"{c}\t{L[c]}\t{gc.get(c, 0):.3f}\t{D[c]:.2f}\t{verdict(c)}\n")
d = mid(D[c] for c in F); g = lambda v: f"{v[1]:.3f} ({v[0]:.3f} to {v[2]:.3f})" if v else "none"
print(f"Loose chains under half of one copy's depth: {len(F)}, {bp / 1e6:.1f} Mb, no allele or graph link to any other chain, median depth {d[1]:.2f} of one copy, GC {g(f)} (median and middle half of the chains) against {g(o)} in the others. Foreign by GC: {sum(verdict(c) == 'foreign' for c in F)}" + (f" (under {a.minChains} chains, GC is not judged)" if len(F) < a.minChains else "") + ".")
