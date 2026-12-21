#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Links that hic_order.py rewards: graph links with >= 5 kb overlap or >= 3 reads between chains of the same group, then
same-group bridges through short chains, and with --cutLinks the chain ends that meet at a unitig cut (cut_links.py), between
same-group chains or copies (chain.gNN) of them: those were one unitig, and need neither overlap nor reads. Hand-made links are added
afterwards, with a reason, not here.
Where a group lacks a piece of a cut unitig (a 1x piece between two cores sits in the other haplotype), the pieces on either side of it are
linked across it, type cut_skip: hifiasm's one unitig gives their order and direction, and Hi-C says little about pieces this short
(IrPhSD_3252: a 60 kb core written backwards in the haplotype without the 280 kb piece before it). The walk may also cross a core's edge between two
unitigs, by the graph link of neighbouring pieces of one broken chain, one of them shared, but takes at least one cut. A cut_skip link orders only: sequence is
missing there, so the builder leaves a gap, and hic_calibrate.py and written_twice.py do not take the two for joined. None is made when either
end has another link, or, with --alleles, when the group holds an allele of a piece skipped, which belongs between them.
Usage: make_order_links.py groups.tsv end_links.tsv graph.bridges.tsv out.tsv [--cutLinks cut_links.tsv [--alleles alleles.pairs.tsv]]
'''
import collections, re, sys
groups, ends, bridges, out = sys.argv[1:5]
val = lambda f: sys.argv[sys.argv.index(f) + 1] if f in sys.argv else None
cutf, alf = val("--cutLinks"), val("--alleles")
g = {}; L = {}
for l in open(groups):
    if l[0] != "#": r = l.rstrip().split("\t"); g[r[0]] = r[2]; L[r[0].split(".g")[0]] = int(r[1])
named = collections.defaultdict(list)                     # chain -> itself and its copies
for c in g: named[c.split(".g")[0]].append(c)
seen = set()
with open(out, "w") as o:
    if cutf:
        for l in open(cutf):
            if l[0] == "#" or not l.strip(): continue
            a, b = l.split("\t")[:2]
            for x in named.get(a[:-1], []):
                for y in named.get(b[:-1], []):
                    if g[x] == g[y] != "unassigned" and frozenset((x + a[-1], y + b[-1])) not in seen:
                        seen.add(frozenset((x + a[-1], y + b[-1]))); o.write(f"{x}{a[-1]}\t{y}{b[-1]}\tdirect\n")
    for l in open(ends):
        if l[0] == "#": continue
        a, b, r, q, ov = l.rstrip().split("\t")
        if (int(ov) >= 5000 or int(r) >= 3) and g[a[:-1]] == g[b[:-1]] != "unassigned" and frozenset((a, b)) not in seen:
            seen.add(frozenset((a, b))); o.write(f"{a}\t{b}\tdirect\n")
    for l in open(bridges):
        if l[0] == "#": continue
        a, b, s, *_ = l.rstrip().split("\t")
        if s == "yes" and frozenset((a, b)) not in seen:
            seen.add(frozenset((a, b))); o.write(f"{a}\t{b}\tbridge\n")
    if cutf:   # across the pieces a group lacks, last: only between ends nothing else links
        cut = {}; al = collections.defaultdict(set); far = {"+": "-", "-": "+"}
        for l in open(cutf):
            if l[0] != "#" and l.strip(): a, b = l.split("\t")[:2]; cut[a] = b.strip(); cut[b.strip()] = a
        for l in open(alf) if alf else ():
            if l[0] == "#" or not l.strip(): continue
            a, b, x, y = l.split("\t")[:4]; n = min(L.get(a, 0), L.get(b, 0))
            if min(int(x), int(y)) >= min(50000, 0.5 * n): al[a].add(b); al[b].add(a)
        sib = {}   # the same at a core's edge between two unitigs: neighbouring pieces of one broken chain (break_chain.py: x, xb, xc ...) with a graph link
        for l in open(ends):
            if l[0] == "#": continue
            a, b, r, q, ov = l.rstrip().split("\t")
            if int(ov) < 5000 and int(r) < 3: continue
            (x, a), (y, b) = sorted((e[:-1].split(".g")[0], e[-1]) for e in (a, b)); base = re.sub(r"(?<=\d)[b-z]$", "", x); k = lambda c: ord(c[-1]) - 97 if c != base else 0
            if re.fullmatch(re.escape(base) + "[b-z]", y) and k(y) == k(x) + 1 and (a, b) == ("+", "-") and any(".g" in m for c in (x, y) for m in named[c]): sib[x + a] = y + b; sib[y + b] = x + a
        held = {e for k in seen for e in k}; has = collections.defaultdict(set)
        for c, x in g.items(): has[x].add(c.split(".g")[0])
        here = lambda c, x: next(m for m in named[c] if g[m] == x)
        for c in sorted(g):
            for s in "+-":
                if g[c] == "unassigned" or c + s in held: continue
                f = c.split(".g")[0] + s; e = cut.get(f) or sib.get(f); skipped = []; ncut = f in cut
                while e and e[:-1] not in has[g[c]] and e[:-1] not in skipped: skipped.append(e[:-1]); f = e[:-1] + far[e[-1]]; e = cut.get(f) or sib.get(f); ncut += f in cut
                if not e or not skipped or not ncut or e[:-1] in skipped or any(al[p] & has[g[c]] for p in skipped): continue
                y = here(e[:-1], g[c]) + e[-1]
                if y in held or y[:-1] == c: continue
                held |= {c + s, y}; o.write(f"{c}{s}\t{y}\tcut_skip\n")
