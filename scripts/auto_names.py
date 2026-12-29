#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Names for groups: <chrom>_h<k>. Names are conventions and change no layout. With a reference, <chrom> is the reference sequence that most of the chromosome's
aligned sequence hits, and a scaffold is flagged to be written in the reference's direction. Without one, chromosomes are named chr1.. by size. Haplotype numbers
are arbitrary and mean nothing across chromosomes. Check for duplicates in the output: a reference name claimed by two chromosomes is an alarm, not a choice.
`flip` turns the scaffold against the way the order is written, and stage 09 can write the same order from its other end. So column 4, `chains`, keeps up to three of
the group's longest chains (none that another group holds too) as the order has them, and column 5, `ref`, what the reference gives for that order (flip, keep, or . if
it does not say), which stays when flip is set by hand. With --pinned (edits/names.tsv), those rows are the names, and where most of the bases of their column 4 now
lie the other way in the order, flip is turned, so that the scaffold keeps its direction. --check gets a row per pinned name:
  ok      as in the file
  turned  flip was changed, since the order is written from its other end
  moved   most of the bases of column 4 are in another group now (`now`): the name may be on the wrong scaffold. Nothing is changed
  unclear the chains of column 4 lie the other way, but the reference gives the same direction as in column 5: long chains turned round inside the order look like
          this. Without column 5, the same where the reference is with flip as the file has it, which a flip set against the reference does too. Nothing is changed
  gone    none of the chains of column 4 is in the group or alone in another, and the reference does not show that the direction is the same. Nothing is changed
  against no column 4 (a file from before it), and flip is not what the reference gives for this order
Usage: auto_names.py --groups groups.tsv --chroms groups.chroms.tsv --out names.tsv [--order order.tsv --agp chains.agp --paf unitigs_vs_ref.paf.gz --prefix chr] [--pinned edits/names.tsv --check names.check.tsv]
'''
import argparse, collections, gzip, re
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("groups", "chroms", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--order"); ap.add_argument("--agp"); ap.add_argument("--paf"); ap.add_argument("--prefix", default="chr"); ap.add_argument("--pinned"); ap.add_argument("--check")
a = ap.parse_args()
size = collections.Counter(); members = collections.defaultdict(list)
for l in open(a.groups):
    if l[0] == "#": continue
    s = l.rstrip("\n").split("\t")
    if re.match(r"g\d+$", s[2]): size[s[2]] += int(s[1]); members[s[2]].append(s[0])
chromOf = {l.split("\t")[0]: l.split("\t")[1].strip() for l in open(a.chroms) if l[0] != "#"}
byChrom = collections.defaultdict(list)
for g in size: byChrom[chromOf[g]].append(g)
refOf = {}; hits = collections.defaultdict(list)
if a.paf and a.agp:
    comp = collections.defaultdict(set); place = {}
    for l in open(a.agp):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t")
        if s[4] == "W": comp[s[5]].add(s[0].split(".")[0]); place.setdefault((s[5], s[0].split(".")[0]), (int(s[1]), int(s[2]), int(s[6]), int(s[7]), s[8]))
    gOf = {c.split(".")[0]: g for g, cs in members.items() for c in cs}
    chromHits = collections.defaultdict(collections.Counter)
    with gzip.open(a.paf, "rt") as fh:
        for l in fh:
            s = l.split("\t", 12)
            if "tp:A:P" not in s[12] or int(s[11]) < 20: continue
            for c in comp.get(s[0], ()):
                g = gOf.get(c)
                if not g: continue
                q = (int(s[2]) + int(s[3])) // 2; cs, ce, us, ue, o = place[(s[0], c)]
                cp = cs + (q - us) if o == "+" else ce - (q - us)   # midpoint on the chain
                chromHits[chromOf[g]][s[5]] += int(s[3]) - int(s[2]); hits[c].append((s[5], (int(s[7]) + int(s[8])) // 2, cp, int(s[3]) - int(s[2])))
    for k, c in chromHits.items(): refOf[k] = c.most_common(1)[0][0]
flip = {}; sure = set(); O = collections.defaultdict(list)   # sure: groups whose direction the reference shows
if a.order:
    for l in open(a.order):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t"); O[s[0]].append(s)
LEN = {c: 0 for v in members.values() for c in v}
for l in open(a.groups):
    s = l.split("\t")
    if s[0] in LEN: LEN[s[0]] = int(s[1])
stem = lambda c: c.split(".")[0]
way = {(g, stem(s[2])): s[3] for g, v in O.items() for s in v if s[1] != "."}; nIn = collections.Counter(c for _, c in way)
size1 = {stem(c): n for c, n in LEN.items()}
keep = {g: ",".join(c + way[g, c] for c in sorted((c for h, c in way if h == g and nIn[c] == 1), key=lambda c: (-size1.get(c, 0), c))[:3]) or "." for g in O}
if a.order and refOf:
    # Direction by bases: each chain's own run against the reference (sign of the covariance of chain and reference positions of its
    # alignments, turned by its orientation in the order), weighted by its aligned bp. Counting the steps between chain medians gave
    # every chain one vote: on 17Q015 chr2_h2, 31 small chains in a disordered 9 Mb end outvoted one 26 Mb chain running forward.
    # The step count is kept only where no chain has three alignments.
    for g, v in O.items():
        main = refOf.get(chromOf.get(g)); pos = []; fwd = rev = 0
        for s in v:
            if s[1] == ".": continue   # unplaced_in_group
            h = sorted((p, cp, w) for r, p, cp, w in hits.get(s[2].split(".")[0], ()) if r == main)
            if not h: continue
            pos.append(h[len(h) // 2][0])
            if len(h) >= 3:
                mx = sum(x[1] for x in h) / len(h); my = sum(x[0] for x in h) / len(h)
                cov = sum((x[1] - mx) * (x[0] - my) for x in h); w = sum(x[2] for x in h)
                if cov != 0:
                    if (cov > 0) == (s[3] == "+"): fwd += w
                    else: rev += w
        if not (fwd or rev): fwd = sum(y > x for x, y in zip(pos, pos[1:])); rev = len(pos) - 1 - fwd if pos else 0
        flip[g] = rev > fwd
        if fwd != rev: sure.add(g)
said = lambda g: "." if g not in sure else "flip" if flip[g] else "keep"
ranks = sorted(byChrom, key=lambda k: -sum(size[g] for g in byChrom[k]))
seen = collections.Counter()
with open(a.out, "w") as o:
    o.write("#group\tname\tflip\tchains\tref\n")
    for i, k in enumerate(ranks, 1):
        base = refOf.get(k, f"{a.prefix}{i}")
        seen[base] += 1
        if seen[base] > 1: print(f"ALARM: {base} claimed by more than one chromosome ({k})")
        tag = base if seen[base] == 1 else f"{base}.{seen[base]}"
        for h, g in enumerate(sorted(byChrom[k], key=lambda g: -size[g]), 1):
            o.write(f"{g}\t{tag}_h{h}\t{'flip' if flip.get(g) else '.'}\t{keep.get(g, '.')}\t{said(g)}\n")
if a.pinned:
    home = {c: g for g, c in way if nIn[c] == 1}; K = []
    with open(a.out, "w") as o:
        o.write("#group\tname\tflip\tchains\tref\n")
        for l in open(a.pinned):
            if l[0] == "#" or not l.strip(): continue
            r = (l.rstrip("\n").split("\t") + [".", ".", "."])[:5]; g, name, f, ch, ref = r; new = said(g); f = f if f == "flip" else "."; was = f; say = "ok"; now = "."; bp = collections.Counter(); at = collections.Counter()
            as_ref = new == ("flip" if f == "flip" else "keep"); same = new == ref if "." not in (new, ref) else None   # same: the reference gives the direction it gave then
            for x in ch.split(",") if ch not in (".", "") else ():
                c, st = x[:-1], x[-1]
                if c in home: at[home[c]] += size1.get(c, 0)
                if (g, c) in way: bp[way[g, c] == st] += size1.get(c, 0)
            if at and at.most_common(1)[0][0] != g and at[g] < sum(at.values()) / 2: say = "moved"; now = at.most_common(1)[0][0]
            elif bp[False] > bp[True] and (as_ref if same is None else same): say = "unclear"
            elif bp[False] > bp[True]: say = "turned"; f = "." if f == "flip" else "flip"
            elif not bp and ch not in (".", ""): say = "ok" if same else "gone"
            elif not bp and new != "." and not as_ref: say = "against"
            # the row as it holds for this order: the copy in 13_scaffold can be pinned again
            o.write(f"{g}\t{name}\t{f}\t" + (f"{keep.get(g, '.')}\t{new}\n" if say not in ("moved", "unclear", "gone") else f"{ch}\t{ref}\n")); K.append((g, name, was, f, say, now))
    if a.check:
        with open(a.check, "w") as o:
            o.write("#group\tname\tflip_in_file\tflip_used\tcall\tnow\n"); o.writelines("\t".join(k) + "\n" for k in K)
    for k in K:
        if k[4] != "ok": print(f"names: {k[1]} ({k[0]}): {k[4]}" + (f", its chains are in {k[5]}" if k[4] == "moved" else ""))
