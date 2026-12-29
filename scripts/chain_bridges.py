#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Paths through short unassigned chains that connect the ends of two assigned chains, from chain-end links.
A path enters a short chain through one end and must leave through the other. Search up to --hops short chains.
Each bridge: end_a end_b same_group path(chain/orientation, read order) path_bp min_link_overlap.
Also writes tips: short chains linked to an assigned chain on one side only; and beyond: the pairs of ends that only a path of up to --beyond
more chains connects, with the shortest, and free_ends, how many of the two ends no link or bridge joins to a chain of their own group. No stage takes
those: the limit is a setting, and the report names what it hid. Paths multiply with their length, so this search alone stops after --most steps,
or a twentieth of them from one end (the finished builds took 60,000 at most, 1,000 from one end); a line '# not searched in full' then says from how many ends.
Usage: chain_bridges.py end_links.tsv groups.tsv out_prefix [--hops 3 --beyond 4 --most 3000000 --minOverlap 5000] [--cutLinks cut_links.tsv]
A chain-end pair in --cutLinks (cut_links.py: the two sides of a unitig cut) is a link whatever its reads.
'''
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chainlib import read_cut_links, is_cut
p = argparse.ArgumentParser(); p.add_argument("links"); p.add_argument("groups"); p.add_argument("out")
p.add_argument("--hops", type=int, default=3); p.add_argument("--minOverlap", type=int, default=5000); p.add_argument("--minReads", type=int, default=3); p.add_argument("--cutLinks"); p.add_argument("--beyond", type=int, default=4); p.add_argument("--most", type=int, default=3000000)
a = p.parse_args()
g = {}; L = {}
for l in open(a.groups):
    if l[0] != "#":
        c, n, x = l.rstrip().split("\t"); g[c] = x; L[c] = int(n)
adj = collections.defaultdict(list); CUT = read_cut_links(a.cutLinks)
for l in open(a.links):
    if l[0] == "#": continue
    x, y, r, q, ov = l.rstrip().split("\t"); r = int(r); ov = int(ov)
    if ov < a.minOverlap and r < a.minReads and not is_cut(x, y, CUT): continue
    e1 = (x[:-1], x[-1]); e2 = (y[:-1], y[-1])
    adj[e1].append((e2, ov, r)); adj[e2].append((e1, ov, r))
fl = {"+": "-", "-": "+"}
assigned = lambda c: g[c] != "unassigned"
ends = [e for e in list(adj) if assigned(e[0])]
def search(hops, most=None):
    br = {}; tips = collections.defaultdict(list); cut = 0; left = most
    for e in ends:
        n = 0; share = most and min(left, most // 20)
        # walk outward from an assigned chain's end
        st = [(e, [], 10**9)]
        while st:
            if most and n >= share: cut += 1; break
            cur, path, mo = st.pop(); n += len(adj[cur])
            for nx, ov, r in adj[cur]:
                c, en = nx
                if any(c == z[0] for z in path) or c == e[0]: continue
                m = min(mo, ov if ov > 0 else 10**9)
                if assigned(c):
                    if path:
                        k = (e, nx, tuple(path))
                        rk = (nx, e, tuple((z[0], fl[z[1]]) for z in reversed(path)))
                        if rk not in br: br[k] = m
                    continue
                ori = "+" if en == "-" else "-"    # entered through 5' means forward
                np = path + [(c, ori)]
                if len(np) <= hops:
                    st.append(((c, fl[en]), np, m))
                    if not any(o for o in adj[(c, fl[en])] if o[0][0] != e[0]): tips[e].append((tuple(np), m))
        if most: left -= min(n, left)
    return br, tips, cut
br, tips, _ = search(a.hops)
with open(a.out + ".bridges.tsv", "w") as o:
    o.write("#end_a\tend_b\tsame_group\tpath\tpath_bp\tmin_overlap\n")
    for (e, nx, path), m in sorted(br.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        bp = sum(L[c] for c, _ in path)
        o.write(f"{e[0]}{e[1]}\t{nx[0]}{nx[1]}\t{'yes' if g[e[0]] == g[nx[0]] else 'no'}\t{','.join(c + s for c, s in path)}\t{bp}\t{m}\n")
with open(a.out + ".tips.tsv", "w") as o:
    o.write("#end\tgroup\tpath\tbp\tmin_overlap\n")
    for e, v in sorted(tips.items()):
        for path, m in v:
            o.write(f"{e[0]}{e[1]}\t{g[e[0]]}\t{','.join(c + s for c, s in path)}\t{sum(L[c] for c, _ in path)}\t{m}\n")
near = {frozenset(k[:2]) for k in br}; far = {}; more, _, cut = search(a.hops + a.beyond, a.most) if a.beyond > 0 else ({}, 0, 0)
held = {e for k in br if g[k[0][0]] == g[k[1][0]] for e in k[:2]} | {e for e in ends for o in adj[e] if g[o[0][0]] == g[e[0]]}
for e, nx, path in more:
    k = frozenset((e, nx))
    if k not in near and (k not in far or (len(path), path) < (len(far[k][2]), far[k][2])): far[k] = (e, nx, path)
with open(a.out + ".beyond.tsv", "w") as o:
    o.write("#end_a\tend_b\tsame_group\tchains\tpath\tpath_bp\tfree_ends\n")
    if cut: o.write(f"# not searched in full from {cut} of {len(ends)} ends (--most {a.most})\n")
    for e, nx, path in sorted(far.values()):
        o.write(f"{e[0]}{e[1]}\t{nx[0]}{nx[1]}\t{'yes' if g[e[0]] == g[nx[0]] else 'no'}\t{len(path)}\t{','.join(c + s for c, s in path)}\t{sum(L[c] for c, _ in path)}\t{(e not in held) + (nx not in held)}\n")
print(f"{len(br)} bridges, same-group {sum(1 for (e, nx, _) in br if g[e[0]] == g[nx[0]])}; ends with tips {len(tips)}")
