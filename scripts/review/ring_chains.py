#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Chains that close on themselves: the graph links the chain's end to its own start (D09). build_chains.py cuts such a ring open where it happens to begin, so both ends hold the same stretch, and neither is an
end of anything: no graph link, no read and no Hi-C at its "ends" can say what stands beside it or which way it runs. It is a tandem repeat that the graph folded up, a piece of a chromosome whose way in and out
the graph lost, or a circle outside the chromosomes. Placed in a scaffold, it stands between two gaps with the shared stretch written twice.
Columns: chain, length, shared (bp of the link from its end to its start), ends_at (its last and first unitig), other_links (unitigs linked to its first or last unitig at those ends, beside itself),
group, where (place in the order, or not in the order), before, after (neighbours there), confidence (of its place in the order).
Usage: ring_chains.py chains.agp unitigs.gfa order.tsv [--left_out order.left_out.tsv] [--minLen 50000] > ring_chains.tsv'''
import argparse, collections
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("agp", "gfa", "order"): p.add_argument(x)
    p.add_argument("--left_out"); p.add_argument("--minLen", type=int, default=50000); a = p.parse_args(); fl = {"+": "-", "-": "+"}; C = collections.OrderedDict(); L = {}
    for l in open(a.agp):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and s[4] == "W": C.setdefault(s[0], []).append(s[5] + s[8]); L[s[0]] = max(L.get(s[0], 0), int(s[2]))
    turn = lambda u: u[:-1] + fl[u[-1]]; out = {v[-1] for v in C.values()} | {turn(v[0]) for v in C.values()}; G = collections.defaultdict(dict)      # unitig as it is left -> unitig as it is entered -> bp
    for l in open(a.gfa):
        if l[0] != "L": continue
        s = l.rstrip("\n").split("\t"); x, y = s[1] + s[2], s[3] + s[4]; n = int("".join(c if c.isdigit() else " " for c in s[5]).split()[0]) if s[5][:1].isdigit() else 0
        for u, v in ((x, y), (turn(y), turn(x))):
            if u in out: G[u].setdefault(v, n)
    gone = {l.split("\t")[0] for l in open(a.left_out) if l[0] != "#"} if a.left_out else set(); O = collections.defaultdict(list)
    for l in open(a.order):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#": O[s[0]].append(s)
    at = collections.defaultdict(list)
    for v in O.values():
        w = [s for s in v if s[1] != "."]
        for i, s in enumerate(w): at[s[2].split(".g")[0]].append((s[0], "left_out" if s[2] in gone else f"{s[1]} of {len(w)}", w[i - 1][2] + w[i - 1][3] if i else ".", w[i + 1][2] + w[i + 1][3] if i + 1 < len(w) else ".", s[7]))
        for s in v:
            if s[1] == ".": at[s[2].split(".g")[0]].append((s[0], "no_place", ".", ".", "."))
    print("#chain\tlength\tshared\tends_at\tother_links\tgroup\twhere\tbefore\tafter\tconfidence")
    for c, v in sorted(C.items(), key=lambda z: -L[z[0]]):
        end, start = v[-1], v[0]
        if L[c] < a.minLen or start not in G[end]: continue
        more = sorted({x[:-1] for x in G[end] if x != start} | {x[:-1] for x in G[turn(start)] if x != turn(end)})
        for z in at.get(c, [(".", "no_group", ".", ".", ".")]): print(c, L[c], G[end][start], f"{end},{start}", ",".join(more) or ".", *z, sep="\t")
if __name__ == "__main__": main()
