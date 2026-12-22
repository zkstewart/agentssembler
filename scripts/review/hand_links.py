#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Hand-made links (edits/order_links.tsv) that may not mean what they say since D04 broke a chain. After a break the old name is the first
piece alone: its right end is a new edge, and the old right end is the last piece's. A core that became shared has copies (chain.gNN) and
its plain name is gone. The order step takes a hand link over any other, so a stale one displaces the true link without a word (292
inside-cuts trial: chain0097- to chain0076+, whose 85 kb overlap is now chain0076c+'s; the row outranked the cut link chain0076+|chain0076b-).

One row per doubtful end: check, end, other end, type, the end it may mean, the end across the unitig cut there. check:
  gone         no chain or copy of that name is in groups.tsv, so the link does nothing. The copies are listed, if it has any
  moved_end    the right end of a broken chain's first piece, where the graph link to the other end is at the last piece's right end
  against_cut  the end meets another at a unitig cut (--cutLinks) and that one is in the same group: the row outranks the cut link
  old_name     the right end of a broken chain's first piece, and no graph link tells which end was meant: right if written since the break
               (not given where the other end is a later piece of a broken chain, as such a row was)
The first check that applies is given. The table is for reading: nothing here changes a link.
Usage: hand_links.py order_links.tsv chains.agp groups.tsv end_links.tsv breaks.txt [--cutLinks cut_links.tsv]
chains.agp (12_broken) resolves utg: names; groups.tsv and end_links.tsv are those of 12_shared.
'''
import collections, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_cut_links, utg_resolver
a = sys.argv[1:]; cutf = None
if "--cutLinks" in a: i = a.index("--cutLinks"); cutf = a[i + 1]; del a[i:i + 2]
if len(a) != 5: sys.exit(__doc__)
hand, agp, groups, ends, breaks = a
rows = lambda p: (l.rstrip("\n").split("\t") for l in open(p) if l[0] != "#" and l.strip())
chain = lambda c: re.sub(r"\.g\d+$", "", c)             # a copy's chain
plain = lambda e: chain(e[:-1]) + e[-1]
g = {r[0]: r[2] for r in rows(groups)}; named = collections.defaultdict(list)
for c in g: named[chain(c)].append(c)
broken = {l.split()[0] for l in open(breaks) if l[0] != "#" and l.strip()}
def last(c):
    '''the last piece of a broken chain: break_chain.py names them c, cb, cc, ... from left to right'''
    p = [x for x in named if re.fullmatch(re.escape(c) + "[b-z]", x)]
    return max(p) if p else None
link = {frozenset((plain(r[0]), plain(r[1]))) for r in rows(ends) if int(r[4]) >= 5000 or int(r[2]) >= 3}
cut = {}
for p in read_cut_links(cutf):
    if len(p) == 2: x, y = p; cut[x] = y; cut[y] = x
res = utg_resolver(agp); out = []
for r in rows(hand):
    x, y = res(r[0]), res(r[1])
    for e, o in ((x, y), (y, x)):
        c, f, far = e[:-1], plain(e), plain(o); z = cut.get(f, "."); row = lambda check, meant=".": out.append((check, e, o, r[2] if len(r) > 2 else ".", meant, z))
        end = last(chain(c)) if chain(c) in broken and e[-1] == "+" else None
        if end and frozenset((end + "+", far)) in link and frozenset((f, far)) not in link: row("moved_end", end + "+")
        elif c not in g: row("gone", ",".join(sorted(k + e[-1] for k in named[c])) or "." if c in named else ".")
        elif z not in (".", far) and any(g[k] == g[c] != "unassigned" for k in named.get(z[:-1], ())): row("against_cut")
        elif end and z != far and frozenset((f, far)) not in link and not (far[:-1] not in broken and far[-2:-1].isalpha() and far[:-2] in broken): row("old_name", end + "+")
print("#check\tend\tother_end\ttype\tmay_mean\tacross_cut")
for r in out: print(*r, sep="\t")
