#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Ribosomal DNA beside the gaps. An array of 45S ribosomal genes is megabases of one repeat, which an assembly breaks off on both sides. The two
ends then share few Hi-C pairs, as the sequence between them is missing, so an order that charges for missing pairs (order_count.py) scores the true
join too low; and a read there fits any copy, so reads prove no join.
Each side of a gap is searched for a short motif of the 18S, the 5.8S and the 25S gene, on both strands, within --window bp. A side counts as
rDNA with --minGenes copies or more of one of them in one direction. THE MOTIFS ARE THOSE OF PLANTS, exact matches only: other organisms can give
nothing, as can an array the assembly left out whole, and 5S arrays are not looked for.
Rows: group, end_a, end_b, state, genes_a, genes_b (copies reading towards the gap / away from it), direction.
  joined  the two sides of one gap, both rDNA
  linked  the two sides of a junction that a link joins, both rDNA (order.tsv only). A link of reads alone (graph_overlap -1 in end_links.tsv) proves
          nothing there; stage 11 leaves a gap at such a link, and lists it as joined
  apart   two rDNA ends of one group that face something else, or nothing, and whose genes run in one direction if joined: could be the two sides of
          one array, with the order between them wrong
direction: one = the genes run the same way through the gap, as in one array; turned = they face each other, or away from each other.
With order.tsv the gaps are the junctions with no link (end_link not yes), and those with one are linked; with an AGP, its gaps. FASTA needs its .fai.
With stage 04's joins.verify.tsv the gaps are the joins inside chains, all of them, named by chain, position and the two unitigs; state is graph where the
assembly graph has the link and own where stage 04 made it from an alignment. In an array an alignment fits any copy, on any chromosome with an array, so an
own join there rests on nothing. Its rows end with the reads across the join, at any MAPQ and at 20 or more. Joins are overlaps of tens of kb: use --window 100000.
--ends: a table of chains in place of an order (its first column); prints each chain end that is rDNA, with its copies towards / away from it (order_count.py --rdnaEnds).
Usage: rdna_edges.py order.tsv|scaffolds.agp|joins.verify.tsv chains.fasta|scaffolds.fasta [--window 300000 --minGenes 2]
       rdna_edges.py --ends groups.tsv chains.fasta'''
import argparse, collections, itertools
MOTIF = {"18S": "GTAGTCATATGCTTGTCTC", "5.8S": "GAAGAACGTAGCGAAATGCGATAC", "25S": "GCATATCAATAAGCGGAGGA"}
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("layout"); p.add_argument("fasta"); p.add_argument("--window", type=int, default=300000); p.add_argument("--minGenes", type=int, default=2); p.add_argument("--ends", action="store_true"); a = p.parse_args()
FL = {"+": "-", "-": "+"}; rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
fai = {l.split("\t")[0]: tuple(map(int, l.split("\t")[1:5])) for l in open(a.fasta + ".fai")}; F = open(a.fasta, "rb")
def seq(c, x, y):
    n, off, lb, lw = fai[c]; x = max(0, x); y = min(n, y); at = lambda i: off + i // lb * lw + i % lb; F.seek(at(x))
    return F.read(at(y) - at(x)).replace(b"\n", b"").decode().upper()
def genes(c, x, y, right):
    """copies in c:x-y reading towards its right end if right, else its left, and away from it: the most of the three genes"""
    s = seq(c, x, y); f = max(s.count(m) for m in MOTIF.values()); r = max(s.count(rc(m)) for m in MOTIF.values()); return (f, r) if right else (r, f)
rdna = lambda g: max(g) >= a.minGenes; way = lambda g: g[0] >= g[1]            # way: reading towards the gap
show = lambda g: f"{g[0]}/{g[1]}"; put = lambda *x: print(*x, sep="\t"); facing = lambda x, y: "one" if way(x) != way(y) else "turned"
HEAD = "end_a", "end_b", "state", "genes_a", "genes_b", "direction"
# pieces of each scaffold between gaps: (name of the left end, name of the right end, genes at the left end, genes at the right end)
G = collections.OrderedDict(); K = collections.defaultdict(list); W = a.window
rows = [l.rstrip("\n").split("\t") for l in open(a.layout) if l[0] != "#" and l.strip()]
if open(a.layout).readline().startswith("#chain\tpos\tleft\tright\toverlap\tspan_any"):
    put("#chain", "pos", *HEAD, "span_any", "span_q20")
    for c, p, left, right, _, n, q, *r in rows:
        p = int(p); x, y = genes(c, p - W, p, True), genes(c, p, p + W, False)
        if rdna(x) and rdna(y): put(c, p, left, right, {"yes": "graph", "no": "own"}.get(r[-1], "."), show(x), show(y), facing(x, y), n, q)
    raise SystemExit
if a.ends:
    print("#end", "towards", "away", sep="\t")
    for c in dict.fromkeys(r[0].split(".g")[0] for r in rows):
        n = fai[c][0]
        for e, g in ((c + "-", genes(c, 0, min(W, n), False)), (c + "+", genes(c, max(0, n - W), n, True))):
            if max(g) >= a.minGenes: print(e, *g, sep="\t")
    raise SystemExit
if rows and len(rows[0]) > 6 and rows[0][4] in "WNUADFGOP":
    for s, R in itertools.groupby(rows, key=lambda r: r[0]):
        at = None
        for r in [*R, None]:
            if r and r[4] not in "NU": at = [int(r[1]) - 1 if at is None else at[0], int(r[2])]
            elif at: G.setdefault(s, []).append((f"{s}:{at[0] + 1}", f"{s}:{at[1]}", genes(s, at[0], min(at[0] + W, at[1]), False), genes(s, max(at[1] - W, at[0]), at[1], True))); at = None
else:
    for r in rows:
        if r[1] == ".": continue
        c = r[2].split(".g")[0]; n = fai[c][0]; o = r[3]; e = {"-": genes(c, 0, min(W, n), False), "+": genes(c, max(0, n - W), n, True)}
        v = G.setdefault(r[0], []); one = (r[2] + FL[o], r[2] + o, e[FL[o]], e[o])
        if v and len(r) > 8 and r[8] == "yes": K[r[0]].append((v[-1], one)); v[-1] = (v[-1][0], one[1], v[-1][2], one[3])
        else: v.append(one)
put("#group", *HEAD)
for g, v in G.items():
    met = set()
    for x, y, s in [*((x, y, "joined") for x, y in zip(v, v[1:])), *((x, y, "linked") for x, y in K[g])]:
        if rdna(x[3]) and rdna(y[2]): met |= {x[1], y[0]}; put(g, x[1], y[0], s, show(x[3]), show(y[2]), facing(x[3], y[2]))
    free = [(e, c, k) for k, x in enumerate(v) for e, c in ((x[0], x[2]), (x[1], x[3])) if rdna(c) and e not in met]
    for (e, c, i), (f, d, j) in itertools.combinations(free, 2):
        if i != j and way(c) != way(d): put(g, e, f, "apart", show(c), show(d), "one")
