#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 07: place chains that grouping left unassigned, by allele-rescued Hi-C (settings.hic_allele_rescue). Runs after hic_group.py.
Chromosome: links from rescued pairs (hic_rescue_pairs.py) to chains already in each chromosome's groups, per Mb of those chains; the
best chromosome needs >= --minLinks links and >= --ratio times the next, as hic_group.py's step 3. Rounds repeat with the chains placed
so far, so a block of chains can follow its anchored end inward.
An allele-ambiguous end lies on one of its two alleles by chance, so a pair between a chain and its own allele is mostly a pair within one
sequence: it says where the allele was put and nothing about the chromosome. The placement counts such pairs all the same (without them
it came out better on one genotype only, and a dozen background pairs could outvote hundreds). Column chrom_by says what the call rests
on, from the pairs with chains that are no partner (no row in alleles.pairs.tsv, no dovetail), read alone. A lead is one beyond counting
error (one-sided 5%):
  hic             those pairs pass both limits too, with a lead, for the same chromosome
  few             they do, without a lead: the next chromosome could be the right one
  hic_leads       they lead to the same chromosome, short of the limits
  hic_against     they pass both limits, with a lead, for ANOTHER chromosome
  allele_follows  they lead nowhere, or elsewhere short of that: the chain follows its allele, and is right if that is
  unit            no Hi-C: the unit of a broken chain (--breaks, below)
Column own_allele_links counts the pairs with partners among rescued_links; graph_to names the chromosomes that the chain's graph links
(>= 5 kb or >= 3 reads, or a dovetail) lead to, as grouping placed them, with ? for a linked chain that has none, and ?>c8 for one more step where that chain is a connector (--connectors) and
no link leads to a chromosome directly. No column moves a chain.
Haplotype, in this order: a group holding an allele of the chain is excluded (call allele). An allele is a block of >= --minConflict bp,
or of >= --alleleFrac of the shorter chain when that is less: with the fixed floor alone, a chain under 50 kb could never be an allele,
and two identical short copies could both land in one group (RECORD, 2026-12 rebuild: chain0563, 42 kb, de 0 to chain0421; chain0566, 30 kb,
to chain0518; each pair went to one group, and a trial with the fraction split both across the homologs and changed nothing else). A pair
admitted only by the fraction is not an allele when end_links.tsv links the two chains: the block is then the graph overlap of path neighbours,
which allele_table.py writes as a block once it covers --maxOverlapFrac of a chain (0.3.11 admitted 27 such pairs on one build, RECORD 2026-12); else unique Hi-C pairs to each group,
>= --ratio times the other (call hic); else, with --endLinks, the one group the chain has graph links to (>= 5 kb overlap or >= 3 reads,
as make_order_links.py; call graph: a tie-break only, since near-identical alleles can both link, which is why a link to every group
decides nothing and a confident Hi-C call is never overruled); else the group with less sequence placed by this script so far (call
arbitrary: the phase is not known, as with arbitrary arms at D15). Longer chains go first, so an allele pair is split between the groups.
That holds within a round only: a shorter chain can pass the chromosome test a round before its longer allele, take a group by a weak
call, and then exclude the longer one from it (RECORD, 2026-12, 0.3.11: chain0574, 30 kb, took g06 by a 12 kb link that it shares with
its 78 kb allele chain0526, whose own 36 kb link to that group was then never read, leaving a gap and 24 kb of both alleles on one
haplotype). So a chain whose own call, with its shorter rescued alleles set aside, is hic, bubble_arm or graph to a group one of them
holds, displaces that allele, provided it has another group free of its alleles: the displaced chain is placed again at once, and its
allele call sends it to the other group. Within a round the longer chain already goes first, so this acts only across rounds. Only this
script's calls short of hic are displaced, a chain is displaced or displaces at most once, and each displacement is printed.
Call only_group: the chromosome has one group, so there was no haplotype to choose. It says nothing about phase, and rests on the chromosome call alone.
Call allele_of_arbitrary: the excluding allele was itself placed arbitrarily by this script, so the call carries no phase evidence.
Call cut_arm_arbitrary: see --breaks below; it carries no phase evidence either. Copies (below) are tested again after the last round.
Call graph_of_arbitrary: a graph call whose links into the group are all to chains this script placed arbitrarily (arbitrary,
allele_of_arbitrary or graph_of_arbitrary). It is placed the same way, but it too carries no phase evidence, so an allele it excludes is
allele_of_arbitrary. Without this one coin flip read as evidence for the next (292 auto-D04 trial: hub core chain0115 placed arbitrarily
in g17, its arm chain0115b followed it by graph, and chain0175 was excluded from g18 by another arbitrary chain, which put both copies
of three genes in one haplotype; the hand-cut build had the same flip land the other way).
With --groupEdits, chains that edits/group_edits.tsv marks shared (shared or shared_in rows, D14) are not candidates: those rows are
applied after this script, so a haplotype call for them would be overwritten, and meanwhile it would steer the graph calls of their
neighbours (chain0115 above is such a core; D14 had marked it shared with:chain0010).
A chain with an allele in every group of its chromosome is reported once (allele_in_every_group) and left unassigned.
Two more calls leave a chain unassigned, tested before the haplotype, once its chromosome is known:
  collapsed  with --hubCores: a row breakable yes or share in review/hub_cores.py's table (a 2x unique-read core to break out, or a chain that is all hub).
             The chain holds both haplotypes there, so no haplotype call can be right: its unique Hi-C splits evenly and it fell to arbitrary
             (292: chain0115, chain0119). It needs a D06 break and a shared core, not a haplotype. A core inside one unitig is broken off by
             cutting the unitig (an inside break, split_unitigs.py); a core that is not breakable stays placed as before, on one
             haplotype, and stage 07's report lists it for D14.
  redundant  with --blocks: allele blocks of any length (alleles.blocks.tsv), merged, cover >= --redundant of the chain in every group of the
             chromosome: a near-copy of sequence both haplotypes already hold. The allele rule counts only alleles of >= --minConflict bp, so a short
             chain whose copies are each under that passed it (292: chain0288, 83 kb, covered 0.79 and 0.65 by blocks of 30-83 kb, dropped
             between a chain and its telomeric tip). Tested when the chain's chromosome is found, and again after the last round.
             A shared chain (group `shared`) is in every group, so interior blocks (not dovetails) at de <= --copyDe with one count
             as cover in every group. Without this, copies of shared sequence were placed (same build: chain0552 = shared chain0191,
             chain0507 = the end of shared chain0103, chain0474 a near-copy of shared chain0182; the trial found these three and one
             more, chain0482). Only near-identical interior blocks: counting all divergences made 64 chains redundant (6.8 Mb).
--dovetails (allele_table.py's dovetails.tsv): near-identical end overlaps where one chain runs on into the other. They are graph
links, added to --endLinks' for the graph call, never alleles. As with any link, a hub reaches both haplotypes, so a link to every
group decides nothing (a homozygous stretch: one chain's start overlaps chains of both haplotypes). With --dovetails, a chain whose
call would be arbitrary or allele_of_arbitrary while it links to every group of its chromosome is left unassigned (call fork): it sits
where the haplotypes meet, with nothing to say which it continues. Graph calls are tested again after the last round, since a shorter chain placed later can be the link to the
other group. Without the dovetails, the allele rule had excluded such chains by
mistake (allele_in_every_group or redundant), so this keeps them out on the right grounds. Its chromosome call stands for later rounds.
Dovetails still count towards redundant: a chain made of one group chain's end and the next one's start (a 160 kb chain identical to the two
flanks of a junction, in a trial) holds nothing that group lacks, and placing it as an allele duplicates both overlaps.
Two more, with --dovetails:
  bubble_arm  a dovetail into an end of chain x that a chain y of x's group already continues, where the candidate is also identical
              (de <= --copyDe) to part of y: the candidate is y's other-haplotype arm, rejoining the path y takes. It goes to the other
              group(s) of the chromosome. A dovetail into an end already taken in that group never votes for that group.
  copy        with --depthWindows and --hap: blocks at de <= --copyDe with one placed chain cover >= --copyFrac of the candidate, and the
              two read under --copyDepth x hap together over the shared stretch (median 10 kb window depth): one haplotype's sequence
              twice, not an allele. Left unassigned. Summed near 2x it is a homozygous stretch, and the allele call stands (in a trial,
              three such pairs summed 1.55-1.85x and one duplicate 0.79x).
--clipped (allele_table.py's clipped.tsv): alignments that end in a trimmed overlap, which --blocks leaves out. They are read for `arbitrary` calls only: where the
group that balance chose holds a near-copy of the chain already (one chain covers >= --copyFrac of it at de <= --copyDe, both files together) and another group of
the chromosome does not, the chain belongs in that one if the two read --copyDepth x hap or more together: prefix.near_copies.edits.tsv then has the row for
edits/group_edits.tsv, and the call stands. --moveCopies makes the move here (call allele). It is off because a move changes the balance and the order of what is
left: on one build of 11 the 153 kb chain went right, and count then put 3.2 Mb of its old group at the wrong end. Under --copyDepth the two are one haplotype's
sequence twice, for group_copies.py to list.
Pieces of a chain broken around a collapsed core (--breaks, stage 06's breaks.txt; pieces chainNNNN, chainNNNNb, ... in chain order, and the
two sides of a unitig cut): a unit is a core (a shared piece or a hub_cores.py core) with the pieces next to it (chainlib.core_units), never
a piece beyond a break that undid a misjoin. hifiasm walked them as one chain, so they share a chromosome, which a
cut link says more firmly than any Hi-C here. After the rounds, a unit whose pieces have one chromosome between them (a placed piece, a
chromosome-only call, or the shared core's call) passes it on: a shared core with none takes it (written to prefix.shared.tsv, the
original kept as prefix.shared.hic.tsv; stage 08 copies it into each haplotype), and each unassigned 1x piece takes it and a haplotype
by the calls above (allele, hic, bubble_arm, graph), else cut_arm_arbitrary: the group of a placed piece of the unit, as hifiasm's path
went, or the one with less placed. A unit with no chromosome takes the one its unplaced graph component touches (through unassigned and
shared chains, stopping at chains with a chromosome; a chain the D14 edits share `with:` another counts as that one's), when there is
exactly one, by >= --unitLinks contacts (call cut_unit_graph in the log for cores). High-repeat pieces are placed only this way: a
satellite arm left once its core is cut has no Hi-C signal of its own (IrPhSD_3252 trial: chain0035b 3.7 Mb, chain0046e 2.8 Mb,
chain0065b 1.6 Mb, 82-96% repeated 31-mers, all left unplaced, and their cores shared with no chromosome; chain0003b, chain0083 and
chain0094, cores beside placed arms, too). A break that undid a misjoin has no core, so its pieces form no unit.
The rounds then run again for chains still unassigned, and the unit pass once more after them: a piece placed here can be the only
grouped chain a candidate's Hi-C reaches (292 unit check: once chain0096b and chain0101c were placed, 8 chains of chr02 found their
chromosome, all as the reference has them; calls made before stand).
Shared and high-repeat chains are otherwise left alone. Rewrites prefix.tsv (the original is kept as prefix.hic.tsv) and writes prefix.rescued.tsv.
Usage: rescue_groups.py groups_prefix rescued_pairs.tsv.gz unique_pairs.tsv.gz alleles.pairs.tsv chain_repeat.tsv
       [--breaks breaks.txt] [--hubCores hub_cores.tsv] [--groupEdits group_edits.tsv] [--blocks alleles.blocks.tsv] [--endLinks end_links.tsv] [--cutLinks cut_links.tsv] [--dovetails alleles.dovetails.tsv] [--clipped alleles.clipped.tsv]
       [--connectors connector_chains.tsv]'''
import argparse, collections, gzip, math, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_cut_links, is_cut, core_units
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "prefix rescued unique alleles repeat".split(): p.add_argument(x)
p.add_argument("--minLinks", type=int, default=10); p.add_argument("--ratio", type=float, default=2.0); p.add_argument("--rounds", type=int, default=5)
p.add_argument("--minConflict", type=int, default=50000); p.add_argument("--alleleFrac", type=float, default=0.8); p.add_argument("--minConflictFrac", type=float, default=0.1); p.add_argument("--maxRepeat", type=float, default=0.5)
p.add_argument("--breaks"); p.add_argument("--unitLinks", type=int, default=1); p.add_argument("--coreEnd", type=int, default=20000, help="--breaks with --hubCores: a `yes` core within this many bp of its piece's end reaches that end")
p.add_argument("--hubCores"); p.add_argument("--groupEdits"); p.add_argument("--blocks"); p.add_argument("--endLinks"); p.add_argument("--cutLinks"); p.add_argument("--dovetails"); p.add_argument("--clipped"); p.add_argument("--moveCopies", action="store_true"); p.add_argument("--connectors"); p.add_argument("--redundant", type=float, default=0.5)
p.add_argument("--depthWindows"); p.add_argument("--hap", type=float); p.add_argument("--copyDe", type=float, default=0.002)
p.add_argument("--copyFrac", type=float, default=0.8); p.add_argument("--copyDepth", type=float, default=1.25)
a = p.parse_args()
rows = [l.rstrip("\n").split("\t") for l in open(a.prefix + ".tsv")]
hdr = [r for r in rows if r[0].startswith("#")]; rows = [r for r in rows if not r[0].startswith("#")]
L = {r[0]: int(r[1]) for r in rows}; grp = {r[0]: r[2] for r in rows}
chrom = dict(l.split()[:2] for l in open(a.prefix + ".chroms.tsv") if l[0] != "#")
groups_of = collections.defaultdict(list)
for g, c in chrom.items(): groups_of[c].append(g)
SHR = [l.rstrip("\n").split("\t") for l in open(a.prefix + ".shared.tsv")] if os.path.exists(a.prefix + ".shared.tsv") else []
SHC = {r[0]: r[2] for r in SHR if r[0][0] != "#" and r[2] in groups_of}   # shared chain -> its chromosome (hic_group.py)
rep = {}
for l in open(a.repeat):
    if l[0] != "#": s = l.split("\t"); rep[s[0]] = float(s[2])
linked = set()                                               # chain pairs with a graph end link of any length (end_links.tsv)
if a.endLinks:
    for l in open(a.endLinks):
        if l[0] != "#": s = l.split("\t"); linked.add(frozenset((s[0][:-1], s[1][:-1])))
allele = collections.defaultdict(set)
for l in open(a.alleles):
    if l[0] == "#": continue
    s = l.split("\t"); x, y, bx, by = s[0], s[1], int(s[2]), int(s[3])
    if x in L and y in L and min(bx, by) >= min(a.minConflict, a.alleleFrac * min(L[x], L[y])) and min(bx, by) >= a.minConflictFrac * min(L[x], L[y]) and max(rep.get(x, 0), rep.get(y, 0)) <= a.maxRepeat:
        if min(bx, by) < a.minConflict and frozenset((x, y)) in linked: continue   # the block is the graph overlap of path neighbours
        allele[x].add(y); allele[y].add(x)
cand = {c for c, g in grp.items() if g == "unassigned" and rep.get(c, 0) <= a.maxRepeat}
CUT = read_cut_links(a.cutLinks)
UNIT = {}                                                     # piece of a broken chain -> its unit (a core and the pieces next to it)
if a.breaks and os.path.exists(a.breaks):
    broken = {l.split()[0] for l in open(a.breaks) if l.strip() and l[0] != "#"}
    # cores: a shared piece, or one review/hub_cores.py calls breakable or share. Only the pieces next to a core join its unit (chainlib.core_units):
    # a break that undid a misjoin leaves pieces of two chromosomes, and the unit would carry one's chromosome to the other
    # A shared piece or a `share` row is a whole core: it joins the pieces on both sides. A `yes` row is a core still inside its piece, with
    # its arms: it joins a neighbour only on the side where its run reaches the piece's end (within --coreEnd), else a misjoin break beside
    # the piece would carry its chromosome across
    cores = {x: {"L", "R"} for x in L if grp.get(x) == "shared"}
    if a.hubCores:
        for l in open(a.hubCores):
            r = l.rstrip("\n").split("\t")
            if l[0] == "#" or r[0] not in L: continue
            if r[-1] == "share": cores[r[0]] = {"L", "R"}
            elif r[-1] == "yes":
                s = cores.setdefault(r[0], set())
                if int(r[4]) <= a.coreEnd: s.add("L")
                if int(r[5]) >= L[r[0]] - a.coreEnd: s.add("R")
    UNIT = core_units(L, broken, cores, CUT)
REPCUT = {c for c in UNIT if grp[c] == "unassigned" and rep.get(c, 0) > a.maxRepeat}   # placed only by the unit pass below
cand |= REPCUT
if a.groupEdits and os.path.exists(a.groupEdits):   # chains the D14 edits make shared: placed by those edits, not here
    for l in open(a.groupEdits):
        s = l.rstrip("\n").split("\t")
        if l[0] != "#" and len(s) > 1 and s[1] in ("shared", "shared_in"): cand.discard(s[0])
PARTNER = collections.defaultdict(set)                       # chain -> chains that hold some of its sequence, by any length: only for the column chrom_by
for f, k in ((a.alleles, 1), (a.dovetails, 3)):
    for l in open(f) if f else ():
        if l[0] != "#": s = l.split("\t"); PARTNER[s[0]].add(s[k]); PARTNER[s[k]].add(s[0])
R = collections.defaultdict(set)                       # chain -> every chain it aligns to in alleles.pairs.tsv: what an ambiguous end's other hit can be
for l in open(a.alleles):
    if l[0] != "#": s = l.split("\t"); PARTNER[s[0]].add(s[1]); PARTNER[s[1]].add(s[0])
R = collections.defaultdict(collections.Counter)            # candidate -> other chain -> rescued links
for l in gzip.open(a.rescued, "rt"):
    s = l.split("\t"); x, y = s[0], s[2]
    if x == y: continue
    if x in cand: R[x][y] += 1
    if y in cand: R[y][x] += 1
U = collections.defaultdict(collections.Counter)
for l in gzip.open(a.unique, "rt"):
    s = l.split("\t"); x, y = s[0], s[2]
    if x == y: continue
    if x in cand: U[x][y] += 1
    if y in cand: U[y][x] += 1
HUB = set()
if a.hubCores:
    for l in open(a.hubCores):
        if l[0] != "#" and l.rstrip("\n").split("\t")[-1] in ("yes", "share"): HUB.add(l.split("\t")[0])
GL = collections.defaultdict(set)                            # candidate -> chains it has a graph link to (end_links.tsv; unitig cuts too)
GA = collections.defaultdict(set)                            # any chain -> chains it has a graph link to, the same way (for the unit pass)
if a.endLinks:
    for l in open(a.endLinks):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t"); x, y = s[0][:-1], s[1][:-1]
        if x != y and (int(s[4]) >= 5000 or int(s[2]) >= 3 or is_cut(s[0], s[1], CUT)):
            if x in cand: GL[x].add(y)
            if y in cand: GL[y].add(x)
            GA[x].add(y); GA[y].add(x)
if a.dovetails:
    for l in open(a.dovetails):
        if l[0] == "#": continue
        s = l.split("\t"); x, y = s[0], s[3]
        if x != y:
            if x in cand: GL[x].add(y)
            if y in cand: GL[y].add(x)
            GA[x].add(y); GA[y].add(x)
for e in CUT:   # the two sides of a unitig cut (GL counts them only through end_links.tsv rows, as before)
    x, y = [z[:-1] for z in e]
    GA[x].add(y); GA[y].add(x)
BL = collections.defaultdict(list)                           # chain -> [(start, end, other chain)], allele blocks of any length
for f in (a.blocks, a.dovetails):   # a dovetail is no allele, but it is sequence a group already holds: it counts towards redundant
    if not f: continue
    for l in open(f):
        if l[0] == "#": continue
        s = l.split("\t")
        if s[0] in cand: BL[s[0]].append((int(s[1]), int(s[2]), s[3]))
        if s[3] in cand: BL[s[3]].append((int(s[4]), int(s[5]), s[0]))
SH = collections.defaultdict(list)                           # candidate -> [(start, end, shared chain)]: interior blocks at de <= copyDe
if a.blocks:
    for l in open(a.blocks):
        if l[0] == "#": continue
        s = l.split("\t"); x, y = s[0], s[3]
        if x == y or float(s[6]) > a.copyDe: continue
        if x in cand and grp.get(y) == "shared": SH[x].append((int(s[1]), int(s[2]), y))
        if y in cand and grp.get(x) == "shared": SH[y].append((int(s[4]), int(s[5]), x))
IB = collections.defaultdict(list)                           # chain -> [(start, end, other, other_start, other_end)], blocks at de <= copyDe
TAKE = collections.defaultdict(set)                         # (chain, end h/t) -> chains that dovetail into that end
for f in (a.blocks, a.dovetails):
    if not f: continue
    for l in open(f):
        if l[0] == "#": continue
        s = l.split("\t"); x, y = s[0], s[3]; xs, xe, ys, ye = int(s[1]), int(s[2]), int(s[4]), int(s[5])
        if x == y or float(s[6]) > a.copyDe: continue
        IB[x].append((xs, xe, y, ys, ye)); IB[y].append((ys, ye, x, xs, xe))
        if f == a.dovetails:
            for u, us, ue, v in ((x, xs, xe, y), (y, ys, ye, x)):
                if u in L: TAKE[(u, "h" if us <= 1000 else "t" if ue >= L[u] - 1000 else "m")].add(v)
NC = collections.defaultdict(lambda: collections.defaultdict(list))   # candidate -> other chain -> [(start, end, other_start, other_end)] at de <= copyDe, --blocks and --clipped
for f in (a.blocks, a.clipped) if a.clipped else ():
    for l in open(f) if f else ():
        s = l.split("\t")
        if l[0] == "#" or s[0] == s[3] or float(s[6]) > a.copyDe: continue
        x, y = (int(s[1]), int(s[2])), (int(s[4]), int(s[5]))
        if s[0] in cand: NC[s[0]][s[3]].append(x + y)
        if s[3] in cand: NC[s[3]][s[0]].append(y + x)
def taken(c, x):   # c dovetails into an end of x that another chain of x's group already continues: [those chains]
    return [y for e in "ht" if c in TAKE[(x, e)] for y in TAKE[(x, e)] if y != c and grp.get(y) == grp.get(x) and grp.get(x) != "unassigned"]
def bubble_arm(c):   # the group chain c is the other-haplotype arm of, or None
    for x in GL[c]:
        for y in taken(c, x):
            if any(o == y for _, _, o, _, _ in IB[c]): return y
    return None
WD = collections.defaultdict(list)
if a.depthWindows:
    for l in open(a.depthWindows):
        if l[0] == "#": continue
        s = l.split("\t")
        if s[0] in L: WD[s[0]].append((int(s[1]), int(s[2]), float(s[3])))
def wdepth(c, x, y):
    v = sorted(d for s, e, d in WD[c] if s < y and e > x)
    return v[len(v) // 2] if v else None
def near_copy(c, g):   # (chain of group g that holds nearly all of c, their depth together / hap), or None
    for o, bl in NC[c].items():
        if grp.get(o) != g: continue
        n = f = 0
        for s, e, _, _ in sorted(bl): s = max(s, f); n += max(e - s, 0); f = max(f, e)
        if n < a.copyFrac * L[c]: continue
        d = [wdepth(c, min(b[0] for b in bl), max(b[1] for b in bl)), wdepth(o, min(b[2] for b in bl), max(b[3] for b in bl))]
        return o, sum(d) / a.hap if a.hap and None not in d else 0
    return None
def copy_of(c):   # a placed chain c duplicates (one haplotype's sequence twice), or None
    if not (a.depthWindows and a.hap): return None
    by = collections.defaultdict(list)
    for s, e, o, os_, oe in IB[c]: by[o].append((s, e, os_, oe))
    for o, bl in by.items():
        if grp.get(o, "unassigned") == "unassigned": continue
        n = f = 0
        for s, e, _, _ in sorted(bl):
            s = max(s, f)
            if e > s: n += e - s; f = e
        if n < a.copyFrac * L[c]: continue
        dc = wdepth(c, min(b[0] for b in bl), max(b[1] for b in bl)); do = wdepth(o, min(b[2] for b in bl), max(b[3] for b in bl))
        if dc is not None and do is not None and dc + do < a.copyDepth * a.hap: return o
    return None
def covered(c, g):
    n = e = 0
    for x, y, o in sorted([b for b in BL[c] if b[2] != c and grp.get(b[2]) == g] + SH[c]):   # a shared chain is in every group
        x = max(x, e)
        if y > x: n += y - x; e = y
    return n / L[c]
ARB = ("arbitrary", "allele_of_arbitrary", "graph_of_arbitrary", "cut_arm_arbitrary")   # calls of this script that carry no phase evidence
def pick(c, gs):   # the call among two or more open groups: unique Hi-C, then bubble arm, then the one linked group, else balance
    u = sorted(((sum(m for o, m in U[c].items() if grp.get(o) == g), g) for g in gs), reverse=True)
    gl = [g for g in gs if any(grp.get(x) == g and not taken(c, x) for x in GL[c])]
    arm = bubble_arm(c) if a.dovetails else None
    ag = [g for g in gs if arm and g != grp[arm]]
    if u[0][0] >= a.minLinks and u[0][0] >= a.ratio * max(u[1][0], 1): return [u[0][1]], "hic"
    if len(ag) == 1: return ag, "bubble_arm"
    if len(gl) == 1:
        via = [x for x in GL[c] if grp.get(x) == gl[0] and not taken(c, x)]
        return gl, "graph_of_arbitrary" if all(how.get(x) in ARB for x in via) else "graph"
    return [min(gs, key=lambda g: (placed_bp[g], g))], "arbitrary"
WEAK = ("bubble_arm", "graph", "graph_of_arbitrary", "arbitrary", "allele_of_arbitrary", "cut_arm_arbitrary")   # calls of this script a longer allele may displace
def displace(c, ch):   # rescued alleles of c that c displaces (see the docstring): [chain], or []
    soft = [x for x in allele[c] if how.get(x) in WEAK and L[x] < L[c] and grp.get(x) in groups_of[ch] and x not in moved
            and any(g != grp[x] and not any(grp.get(z) == g for z in allele[x] if z != c) for g in groups_of[ch])]
    if not soft: return []
    old = {x: grp[x] for x in soft}
    for x in soft: grp[x] = "unassigned"
    gs = [g for g in groups_of[ch] if not any(grp.get(x) == g for x in allele[c])]
    g, call = pick(c, gs) if len(gs) > 1 else ([None], None)
    ok = call in ("hic", "bubble_arm", "graph") and not (BL and all(covered(c, h) >= a.redundant for h in groups_of[ch])) and not copy_of(c)
    grp.update(old)
    hit = [x for x in soft if ok and grp[x] == g[0]]
    return hit
placed_bp = collections.Counter(); out = []; blocked = set(); how = {}   # how: chain -> call, for chains placed here
moved = set()                                                 # chains in a displacement, either side: never displaced again, so it ends
on = {}                                                       # chain -> chromosome for collapsed and redundant chains: no haplotype, but their
                                                              # chromosome call stands, so later rounds may still anchor on them
def unit_pass(rnd):   # pieces of a broken chain (--breaks; see the docstring): one chromosome for the unit, then each 1x piece's haplotype
    if not UNIT: return
    units = collections.defaultdict(list)
    for x, u in UNIT.items(): units[u].append(x)
    edited = set(); SW = {}                                    # SW: chain -> the chain its D14 `shared with:` row names
    if a.groupEdits and os.path.exists(a.groupEdits):
        for l in open(a.groupEdits):
            r = l.rstrip("\n").split("\t")
            if l[0] == "#" or len(r) < 3: continue
            edited.add(r[0])
            if r[1] == "shared" and r[2].startswith("with:"): SW[r[0]] = r[2][5:]
    def chrom_of(x, d=0):   # a chain's chromosome as far as known: its group's, a call that kept the chromosome only, its shared call,
                            # or for a chain the D14 edits share with another chain, that chain's
        k = chrom.get(grp.get(x)) or on.get(x) or SHC.get(x)
        return k or (chrom_of(SW[x], d + 1) if x in SW and d < 3 else None)
    for it in range(5):
        changed = False
        for u, M in sorted(units.items()):
            K = {chrom_of(x) for x in M} - {None}
            how_ch = "cut_unit"
            if not K:   # nothing of the unit has a chromosome: the chromosomes its unplaced graph component touches, when they are one,
                        # by --unitLinks links or more (the tangle a satellite arm sits in: graph contacts, as unplaced_components.txt)
                seen = set(M); todo = list(M); hit = collections.Counter()
                while todo:
                    x = todo.pop()
                    for y in GA[x]:
                        if y in seen: continue
                        seen.add(y); k = chrom_of(y)
                        if k: hit[k] += 1
                        elif grp.get(y) in ("unassigned", "shared", None): todo.append(y)
                K = set(hit) if sum(hit.values()) >= a.unitLinks else set(); how_ch = "cut_unit_graph"
            if len(K) != 1: continue
            ch = K.pop()
            for x in sorted(M, key=lambda x: (-L[x], x)):
                if x in edited: continue
                if grp.get(x) == "shared" and x not in SHC and SHR:
                    SHC[x] = ch; changed = True; print(f"# rescue: shared core {x} ({L[x]} bp) takes chromosome {ch} ({how_ch})"); continue
                if grp.get(x) != "unassigned" or x not in cand or x in on or x in blocked: continue
                if x in HUB:
                    out.append((x, L[x], ch, "unassigned", "collapsed", 0, 0.0, rnd)); blocked.add(x); on[x] = ch; changed = True; continue
                if copy_of(x):
                    out.append((x, L[x], ch, "unassigned", "copy", 0, 0.0, rnd)); blocked.add(x); on[x] = ch; changed = True; continue
                gs = [g for g in groups_of[ch] if not any(grp.get(y) == g for y in allele[x])]
                if not gs: out.append((x, L[x], ch, "unassigned", "allele_in_every_group", 0, 0.0, rnd)); blocked.add(x); changed = True; continue
                ex = [y for y in allele[x] if grp.get(y) in groups_of[ch] and grp.get(y) not in gs]
                call = ("allele_of_arbitrary" if ex and all(how.get(y) in ARB for y in ex) else "allele") if len(gs) < len(groups_of[ch]) else "only_group"
                if len(gs) > 1:
                    gs0 = gs; gs, call = pick(x, gs)
                    if call == "arbitrary":   # no fork test: the unit says which chromosome, nothing says which haplotype. Follow a placed
                        call = "cut_arm_arbitrary"   # piece of the unit, as hifiasm's path did, rather than balance the groups
                        sib = [grp[y] for y in sorted(M, key=lambda y: (-L[y], y)) if y != x and grp.get(y) in gs0]
                        if sib: gs = [sib[0]]
                grp[x] = gs[0]; placed_bp[gs[0]] += L[x]; how[x] = call; changed = True
                out.append((x, L[x], ch, gs[0], call, 0, 0.0, rnd))
        if not changed: break
grouped = {**SHC, **{c: chrom[g] for c, g in grp.items() if g in chrom}}   # as grouping had them, before the rescue
chrom_by = {}                                                 # chain -> (what its chromosome rests on, pairs with its partners there)
def ranked(k, clen): return sorted(((n / (clen[ch] / 1e6), n, ch) for ch, n in k.items() if clen[ch]), reverse=True)
def passes(d):   # the best chromosome's ratio to the next, or None when it falls short
    if not d or d[0][1] < a.minLinks: return None
    r = d[0][0] / d[1][0] if len(d) > 1 and d[1][0] > 0 else float("inf")
    return r if r >= a.ratio else None
def leads(d):   # is the best beyond counting error of the next? With no next, half a pair stands for it: 6 pairs against none do
    if not d: return False
    n = d[1][1] if len(d) > 1 else 0.5; r = d[0][0] / d[1][0] if len(d) > 1 else d[0][1] / n
    return r >= math.exp(1.645 * math.sqrt(1 / d[0][1] + 1 / n))
def find_chrom(c, clen):   # (chromosome, links, ratio), or None; notes in chrom_by what the call rests on
    k = collections.Counter(); own = collections.Counter()
    for o, n in R[c].items():
        ch = chrom[grp[o]] if grp.get(o) in chrom else on.get(o)
        if ch: (own if o in PARTNER[c] else k)[ch] += n
    d = ranked(k + own, clen); r = passes(d)
    if not r: return None
    ch = d[0][2]; x = ranked(k, clen); same = bool(x) and x[0][2] == ch
    by = ("hic" if leads(x) else "few") if same and passes(x) else "hic_leads" if same and leads(x) else "hic_against" if passes(x) and leads(x) else "allele_follows"
    chrom_by[c] = (by, own[ch]); return ch, d[0][1], r
def run_rounds(first):   # rounds from `first` until one places nothing (at most --rounds); returns the last round that placed
    global out
    for rnd in range(first, first + a.rounds):
        clen = collections.Counter()
        for c, g in grp.items():
            if g in chrom: clen[chrom[g]] += L[c]
        for c, ch in on.items(): clen[ch] += L[c]
        new = []
        for c in sorted(cand, key=lambda c: -L[c]):
            if grp[c] != "unassigned" or c in blocked or c in REPCUT: continue
            f = find_chrom(c, clen)
            if f: new.append((c, *f, rnd))
        if not new: return rnd - 1
        while new:
            c, ch, n, r, rc = new.pop(0)                         # rc: the round a chain first passed (kept when it is placed again)
            hit = [] if c in HUB else displace(c, ch)
            if hit:   # unplace them; c is placed below, then each of them again at once
                back = [x for x in out if x[0] in hit]; out = [x for x in out if x[0] not in hit]; moved.update(hit + [c])
                for x in back:
                    placed_bp[x[3]] -= x[1]; grp[x[0]] = "unassigned"; del how[x[0]]
                    print(f"# rescue: {c} ({L[c]} bp) displaces {x[0]} ({x[1]} bp, {x[4]} in {x[3]}, round {x[7]}), which is placed again")
                new = [(x[0], x[2], x[5], x[6], x[7]) for x in back] + new
            if c in HUB:
                out.append((c, L[c], ch, "unassigned", "collapsed", n, r, rc)); blocked.add(c); on[c] = ch; continue
            if BL and all(covered(c, g) >= a.redundant for g in groups_of[ch]):
                out.append((c, L[c], ch, "unassigned", "redundant", n, r, rc)); blocked.add(c); on[c] = ch; continue
            if copy_of(c):
                out.append((c, L[c], ch, "unassigned", "copy", n, r, rc)); blocked.add(c); on[c] = ch; continue
            gs = [g for g in groups_of[ch] if not any(grp.get(x) == g for x in allele[c])]
            if not gs: out.append((c, L[c], ch, "unassigned", "allele_in_every_group", n, r, rc)); blocked.add(c); continue
            ex = [x for x in allele[c] if grp.get(x) in groups_of[ch] and grp.get(x) not in gs]
            call = "only_group"   # a chromosome of one group; pick() names the call where there are more
            if len(gs) < len(groups_of[ch]):   # allele exclusion; not independent when every excluding allele was itself placed arbitrarily here
                call = "allele_of_arbitrary" if ex and all(how.get(x) in ARB for x in ex) else "allele"
            open_ = gs
            if len(gs) > 1: gs, call = pick(c, gs)
            if a.dovetails and call in ("arbitrary", "allele_of_arbitrary") and all(any(grp.get(x) == g for x in GL[c]) for g in groups_of[ch]):
                out.append((c, L[c], ch, "unassigned", "fork", n, r, rc)); blocked.add(c); on[c] = ch; continue
            twin = near_copy(c, gs[0]) if call == "arbitrary" and NC else None
            free = [g for g in open_ if not near_copy(c, g)] if twin and twin[1] >= a.copyDepth else []
            if free:
                to = min(free, key=lambda g: (placed_bp[g], g)); t = f"balance chose {gs[0]}, where {twin[0]} holds the same sequence ({twin[1]:.2f} x hap together)"
                print(f"# rescue: {c} ({L[c]} bp): {t}: the other copy {'goes' if a.moveCopies else 'belongs'} to {to}")
                if a.moveCopies: gs = [to]; call = "allele_of_arbitrary" if how.get(twin[0]) in ARB else "allele"
                else: near.append((c, "group", "with:" + max((x for x in L if grp.get(x) == to), key=lambda x: L[x]), f"{t}, and {to} does not"))
            grp[c] = gs[0]; placed_bp[gs[0]] += L[c]; how[c] = call; out.append((c, L[c], ch, gs[0], call, n, r, rc))
    return first + a.rounds - 1
near = []; last = run_rounds(1)
if UNIT:   # the unit pass, then the rounds again for chains still unassigned: pieces it placed anchor their neighbours' calls (292:
           # chain0096b, chain0101c gave 7 chains a chromosome that the reference confirms); calls already made stand
    unit_pass(last + 1); last = run_rounds(last + 2)
unit_pass(last + 1)   # again once every round is done: the rounds give more pieces a chromosome
if a.dovetails:   # graph calls again once every round is done: chains go longest first, so a shorter chain placed later in the other group
                 # can link to the same chain (in a trial, a chain whose start both haplotypes run into). A graph call that now
                 # links to every group of its chromosome is a fork. Shortest first, as below.
    idx = {x[0]: i for i, x in enumerate(out)}
    for c in sorted((x[0] for x in out if x[4] in ("graph", "graph_of_arbitrary")), key=lambda c: (L[c], c)):
        x = out[idx[c]]
        if all(any(grp.get(y) == g for y in GL[c]) for g in groups_of[x[2]]):
            placed_bp[grp[c]] -= L[c]; grp[c] = "unassigned"; on[c] = x[2]
            out[idx[c]] = (c, x[1], x[2], "unassigned", "fork", x[5], x[6], x[7])
if BL:   # again once every round is done: a copy placed after the chain can make it redundant. Shortest first, and a chain unassigned here
         # stops covering others, so two copies of one sequence are not both dropped.
    idx = {x[0]: i for i, x in enumerate(out)}
    for c in sorted((x[0] for x in out if x[3] != "unassigned"), key=lambda c: (L[c], c)):
        x = out[idx[c]]
        if all(covered(c, g) >= a.redundant for g in groups_of[x[2]]):
            placed_bp[grp[c]] -= L[c]; grp[c] = "unassigned"; on[c] = x[2]
            out[idx[c]] = (c, x[1], x[2], "unassigned", "redundant", x[5], x[6], x[7])
# Copies again once every round is done: the copy test reads only chains placed so far, and a chain's longer copy can pass the chromosome
# test a round later (292: chain0252, 131 kb, placed arbitrarily in round 2; chain0175, 118 kb of it at de 0, in round 3; a displacement
# had hidden this on main). Weak calls only, shortest first, and a chain unassigned here stops counting as placed, so of two copies of one
# sequence one stays.
idx = {x[0]: i for i, x in enumerate(out)}
for c in sorted((x[0] for x in out if x[3] != "unassigned" and x[4] in WEAK), key=lambda c: (L[c], c)):
    x = out[idx[c]]
    if copy_of(c):
        placed_bp[grp[c]] -= L[c]; grp[c] = "unassigned"; on[c] = x[2]
        out[idx[c]] = (c, x[1], x[2], "unassigned", "copy", x[5], x[6], x[7])
shutil.copyfile(a.prefix + ".tsv", a.prefix + ".hic.tsv")
if SHR and any(r[0] in SHC and r[2] != SHC[r[0]] for r in SHR if r[0][0] != "#"):   # shared cores given their unit's chromosome
    shutil.copyfile(a.prefix + ".shared.tsv", a.prefix + ".shared.hic.tsv")
    with open(a.prefix + ".shared.tsv", "w") as o:
        for r in SHR:
            if r[0][0] != "#" and r[0] in SHC and r[2] != SHC[r[0]]: r = [r[0], r[1], SHC[r[0]], r[3], ",".join(sorted(groups_of[SHC[r[0]]])), r[5] if len(r) > 5 else "."]
            o.write("\t".join(r) + "\n")
with open(a.prefix + ".tsv", "w") as o:
    for h in hdr: o.write("\t".join(h) + "\n")
    for r in rows: o.write("\t".join([r[0], r[1], grp[r[0]]] + r[3:]) + "\n")
CON = {l.split()[0] for l in open(a.connectors) if l.strip() and l[0] != "#"} if a.connectors else set()
def graph_to(c):
    near = {grouped.get(y, "?") for y in GL[c]}
    if near == {"?"}: near |= {"?>" + grouped[z] for y in GL[c] & CON for z in GA[y] if z != c and z in grouped}
    return ",".join(sorted(near, key=lambda k: (k[0] == "?", k))) or "."
with open(a.prefix + ".near_copies.edits.tsv", "w") as o: o.write("#chain\taction\tvalue\treason\n" + "".join("\t".join(v) + "\n" for v in near))
with open(a.prefix + ".rescued.tsv", "w") as o:
    o.write("#chain\tlength\tchrom\tgroup\tcall\trescued_links\tratio_to_next\tround\tchrom_by\town_allele_links\tgraph_to\n")
    for c, n, ch, g, call, k, r, rnd in out:
        by, own = chrom_by.get(c, ("unit", 0))
        o.write(f"{c}\t{n}\t{ch}\t{g}\t{call}\t{k}\t{r:.2f}\t{rnd}\t{by}\t{own}\t{graph_to(c)}\n")
done = [x for x in out if x[3] != "unassigned"]
left = collections.Counter(x[4] for x in out if x[3] == "unassigned")
by = collections.Counter(chrom_by.get(x[0], ("unit", 0))[0] for x in done)
print(f"# rescue: {len(done)} chains, {sum(x[1] for x in done)/1e6:.1f} Mb placed in {last} rounds; calls {dict(collections.Counter(x[4] for x in done))}; chromosome by {dict(by)}; left unassigned {dict(left) or 0}")
