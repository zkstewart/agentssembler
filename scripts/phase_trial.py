#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Which joins that the graph left open change haplotype? A trial grouping, before D04.

join_phase.py names the joins whose overlap does not tell the haplotypes apart. Here every one of them is broken on a scratch layout, the
Hi-C is lifted onto the pieces, and group_joint.py groups them. The graph link across a tested join is withheld, since that link is what
is in question. Two pieces of a chain that go to different haplotypes of one chromosome show where the chain changes haplotype, and only
that join is proposed as a break. Pieces that go back together, or that Hi-C cannot place, give no reason to break.

The trial grouping is thrown away. Nothing here changes a chain: the proposals are lines for edits/chain_breaks.txt, for D04.

out.tsv has one row per open join of chains.agp: its verdict and read votes; the length, group and haplotype margin of the piece on each
side; left_hic and right_hic, the Hi-C pairs from that piece to the other chains of left_group / of right_group, its own alleles and the rest
of its chain left out; and the call:
  break      the nearest placed pieces are on two haplotypes of one chromosome, both of --minSide or more, both with --minMargin or more,
             and the Hi-C of each side prefers its own haplotype to the other's by that much too, with its busiest partner left out
             (phase_switch.py's test); or the reads show the change themselves (reads_switch, unless --keep holds the join)
  lean       the same, but the Hi-C of a side prefers its own haplotype by less than that: worth a look, not a proposal
  same       they are in one group
  thin       two haplotypes, but another of those tests fails: often a short piece placed by an allele or two, not by Hi-C
  other_set  two chromosomes: read the chimera table (10_groups/chain_breaks.tsv) before anything else
  no_call    a side has no placed piece
  between    an unplaced piece lies between two that differ, and another join there is the likelier one
out.txt has the breaks alone, as lines for edits/chain_breaks.txt.
Usage: phase_trial.py joins.phase.tsv chains.agp pairs.tsv.gz unitigs_self.paf.gz unitigs.fasta unitigs.gfa out --chroms N --ploidy P
       [--repeat chain_repeat.tsv] [--depth depth.windows.tsv --sharedLo A --sharedHi B] [--minMargin 3] [--minSide 100000] [--keep join_breaks.txt]
unitigs.fasta needs only its .fai. --repeat is chain_repeat.py on the same chains. --depth (stage 03's windows on the unitigs), for
collapsed samples, takes pieces whose median depth clear of the graph overlaps is in [A, B) as shared by both haplotypes, so they are placed in neither.
'''
import argparse, collections, os, subprocess, sys, tempfile
from chainlib import end_overlaps, gfa_overlap
from phase_breaks import boundaries, flip, rows
from phase_switch import strength

OPEN = ("reads_switch", "unphased", "no_allele", "weak", "kept")        # the likeliest to be wrong first
SUFFIX = "bcdefghijklmnopqrstuvwxyz"
HERE = os.path.dirname(os.path.abspath(__file__))
Join = collections.namedtuple("Join", "chain pos left right overlap verdict keep switch")


def open_joins(table, agp, keep=None):
    '''The joins of the layout that the overlap and the reads leave open. Found by their unitig ends, so chain names may differ. keep: edits/join_breaks.txt,
    whose `keep` rows (D03) hold joins against their reads: tested like the others, as `kept`.'''
    known = {}; held = set()
    if keep:
        with open(keep) as f: held = {frozenset(r[1:3]) for r in map(str.split, f) if r and r[0].lower() == "keep"}
    for r in rows(table):
        votes = tuple(int(x) if x != "." else 0 for x in r[13:15])
        for left, right in ((r[2], r[3]), (flip(r[3]), flip(r[2]))): known[left, right] = (int(r[4]), r[5], *votes)
    for (c, p), (left, right, *_) in boundaries(agp):
        j = known.get((left, flip(right)))
        if j and j[1] == "reads_switch" and frozenset((left, right)) in held: j = (j[0], "kept", *j[2:])
        if j and j[1] in OPEN: yield Join(c, p, left, flip(right), *j)


def thin_out(joins, length, most=len(SUFFIX)):
    '''break_chain.py names at most 25 new pieces of a chain. Leave out the joins beside its shortest pieces.'''
    joins = sorted(joins, key=lambda j: j.pos)
    while len(joins) > most:
        ends = [0] + [j.pos for j in joins] + [length]
        joins.pop(min(range(len(joins)), key=lambda i: min(ends[i + 1] - ends[i], ends[i + 2] - ends[i + 1])))
    return joins


def end_links(gfa, agp, withheld):
    '''Graph links between the ends of chains: (end, end) -> overlap'''
    parts = collections.defaultdict(list); out = {}; links = {}
    for r in rows(agp):
        if r[4] == "W": parts[r[0]].append(r[5] + r[8])
    for c, v in parts.items(): out[v[-1]] = c + "+"; out[flip(v[0])] = c + "-"
    with open(gfa) as f:
        for l in f:
            if l[0] != "L": continue
            s = l.rstrip("\n").split("\t"); a, b = out.get(s[1] + s[2]), out.get(flip(s[3] + s[4]))
            if not a or not b or a[:-1] == b[:-1] or (s[1] + s[2], s[3] + s[4]) in withheld: continue
            k = tuple(sorted((a, b))); links[k] = max(links.get(k, 0), gfa_overlap(s[5]))
    return links


def shared_pieces(agp, depth, lo, hi, gfa):
    '''Pieces with the depth of two haplotypes: the median of their 10 kb windows clear of the graph overlaps at their unitigs' ends, where reads are
    split with the neighbour. A piece without such a window goes by all its windows.'''
    ov = end_overlaps(gfa); size = collections.Counter(); W = collections.defaultdict(list); by = collections.defaultdict(list); every = collections.defaultdict(list)
    for r in rows(depth): W[r[0]].append((int(r[1]), int(r[2]), float(r[3]))); size[r[0]] = max(size[r[0]], int(r[2]))
    for r in rows(agp):
        if r[4] != "W": continue
        for s, e, x in W.get(r[5], ()):
            n = min(e, int(r[7])) - max(s, int(r[6]) - 1)
            if n <= 0: continue
            every[r[0]].append((x, n))
            if s >= ov[(r[5], "-")] and e <= size[r[5]] - ov[(r[5], "+")]: by[r[0]].append((x, n))
    for c in every: by[c] = by.get(c) or every[c]
    for c, v in by.items():
        half, n = sum(x for _, x in v) / 2, 0
        for x, bp in sorted(v):
            n += bp
            if n >= half: break
        if lo <= x < hi: yield c


def contacts(links, alleles, group, whole):
    '''piece -> group -> partner -> Hi-C pairs, without the pieces of its own chain (whole: piece -> chain) and its alleles'''
    skip = {frozenset(r[:2]) for r in rows(alleles)}; n = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for x, y, k, *_ in rows(links):
        if y == "." or whole.get(x, x) == whole.get(y, y) or frozenset((x, y)) in skip: continue
        for q, w in ((x, y), (y, x)):
            if w in group: n[q][group[w]][w] += int(k)
    return n


def call(joins, pieces, size, group, chrom, margin, hic, least, short):
    '''One row per join of a chain. Pieces are its parts from left to right, one more than the joins.'''
    placed = [i for i, q in enumerate(pieces) if q in group]; calls = {}
    for a, b in zip(placed, placed[1:]):
        x, y = pieces[a], pieces[b]; g, h = group[x], group[y]
        placed_well = min(margin[x], margin[y]) >= least and min(size[x], size[y]) >= short
        prefers = all(sum(hic[q][own].values()) > sum(hic[q][other].values()) for q, own, other in ((x, g, h), (y, h, g)))
        firm = min(strength(hic[x][g], hic[x][h]), strength(hic[y][h], hic[y][g])) >= least
        k = "same" if g == h else "other_set" if chrom[g] != chrom[h] else "thin" if not (placed_well and prefers) else "break" if firm else "lean"
        # with unplaced pieces between, the likeliest join is the one with the worst verdict, then the one with most reads against it
        best = min(range(a, b), key=lambda i: (OPEN.index(joins[i].verdict), joins[i].keep - joins[i].switch, -i))
        for i in range(a, b): calls[i] = (k if i == best or k == "same" else "between", x, y)
    for i, j in enumerate(joins):
        k, x, y = calls.get(i, ("no_call", None, None))
        x, y = x or pieces[i], y or pieces[i + 1]
        if j.verdict == "reads_switch": k = "break"
        g, h = group.get(x, "."), group.get(y, ".")
        yield (*j, size[x], size[y], g, h, *(f"{margin[q]:.1f}" if q in group else "." for q in (x, y)),
               *("/".join(str(sum(hic[q][z].values())) for z in (g, h)) for q in (x, y)), k)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    [p.add_argument(x) for x in "table agp pairs paf unitigs gfa out".split()]
    p.add_argument("--chroms", type=int, required=True); p.add_argument("--ploidy", type=int, required=True)
    p.add_argument("--repeat"); p.add_argument("--depth"); p.add_argument("--sharedLo", type=float); p.add_argument("--sharedHi", type=float)
    p.add_argument("--minMargin", type=float, default=3.); p.add_argument("--minSide", type=int, default=100000)
    p.add_argument("--keep", help="edits/join_breaks.txt: joins that D03 holds against their reads")
    p.add_argument("--clip", action="store_true", help="as allele_table.py --clip"); a = p.parse_args()
    if a.ploidy < 2: p.error("there is one haplotype at ploidy 1: nothing to test")
    if a.depth and (a.sharedLo is None or a.sharedHi is None): p.error("--depth needs --sharedLo and --sharedHi")
    length = {}; by = collections.defaultdict(list); table = []
    for r in rows(a.agp): length[r[0]] = int(r[2])
    for j in open_joins(a.table, a.agp, a.keep): by[j.chain].append(j)
    found = sum(map(len, by.values())); by = {c: thin_out(v, length[c]) for c, v in by.items()}
    if by:
        with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as d:
            def run(script, *args, log=subprocess.DEVNULL):
                subprocess.run([sys.executable, f"{HERE}/{script}", *map(str, args)], check=True, stdout=log)
            with open(f"{d}/cuts", "w") as f: f.writelines(f"{j.chain}\t{j.pos}\n" for v in by.values() for j in v)
            L = f"{d}/layout"
            run("break_chain.py", f"{d}/cuts", a.agp, a.pairs, L, a.unitigs, "--layoutOnly")
            run("allele_table.py", f"{L}/chains.agp", a.paf, f"{L}/alleles", *(["--clip"] if a.clip else []))
            size = {r[0]: int(r[1]) for r in rows(f"{L}/chains.lengths.tsv")}
            pieces = {c: [c] + [c + x for x in SUFFIX[:len(v)]] for c, v in by.items()}
            tested = {e for v in by.values() for j in v for e in ((j.left, j.right), (flip(j.right), flip(j.left)))}
            with open(f"{L}/end_links.tsv", "w") as f:
                f.writelines(f"{x}\t{y}\t0\tNA\t{o}\n" for (x, y), o in sorted(end_links(a.gfa, f"{L}/chains.agp", tested).items()))
            args = [f"{L}/links.tsv", f"{L}/alleles.pairs.tsv", f"{L}/chains.lengths.tsv", f"{d}/trial", "--chroms", a.chroms, "--ploidy", a.ploidy,
                    "--endLinks", f"{L}/end_links.tsv", "--alleleBlocks", f"{L}/alleles.blocks.tsv", "--minMargin", a.minMargin]
            if a.repeat:
                with open(f"{L}/repeat.tsv", "w") as f:
                    for c, _, *x in rows(a.repeat): f.writelines("\t".join((q, str(size[q]), *x)) + "\n" for q in pieces.get(c, [c]) if q in size)
                args += ["--repeat", f"{L}/repeat.tsv"]
            if a.depth:
                shared = sorted(shared_pieces(f"{L}/chains.agp", a.depth, a.sharedLo, a.sharedHi, a.gfa))
                with open(f"{L}/shared.txt", "w") as f: f.writelines(c + "\n" for c in shared)
                if shared: args += ["--shared", f"{L}/shared.txt"]
            with open(a.out + ".log", "w") as log: run("group_joint.py", *args, log=log)
            chrom = {r[0]: r[1] for r in rows(f"{d}/trial.chroms.tsv")}
            group = {r[0]: r[2] for r in rows(f"{d}/trial.tsv") if r[2] in chrom}
            hic = contacts(f"{L}/links.tsv", f"{L}/alleles.pairs.tsv", group, {q: c for c, v in pieces.items() for q in v})
            margin = collections.defaultdict(float)
            for r in rows(f"{d}/trial.margins.tsv"):
                try: margin[r[0]] = float(r[5])
                except ValueError: pass                 # a set with one haplotype has no margin
        for c in sorted(by): table += call(by[c], pieces[c], size, group, chrom, margin, hic, a.minMargin, a.minSide)
    with open(a.out + ".tsv", "w") as o:
        o.write("#chain\tpos\tleft\tright\toverlap\tverdict\tkeep\tswitch\tleft_bp\tright_bp\tleft_group\tright_group\tleft_margin\tright_margin\tleft_hic\tright_hic\tcall\n")
        for r in table: print(*r, sep="\t", file=o)
    with open(a.out + ".txt", "w") as o:
        for r in table:
            if r[-1] == "break":
                print(r[0], r[1], f"D04 phase: {r[2]} to {r[3]} is {r[5]}, reads keep/switch {r[6]}/{r[7]}, trial groups {r[10]}/{r[11]}, "
                      f"margins {r[12]}/{r[13]}, Hi-C {r[14]} and {r[15]}", file=o)
    n = collections.Counter(r[-1] for r in table)
    print(f"{found} open joins, {len(table)} tested: " + (", ".join(f"{v} {k}" for k, v in n.most_common()) or "nothing to test"))


if __name__ == "__main__": main()
