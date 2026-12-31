#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Apply the hand edits of decisions D05, D06, D07 and D14 to a grouping. Every row needs a reason.
edits.tsv columns: chain, action, value, reason. Actions:
  group <gNN>       the chain joins that group
  unassigned .      the chain leaves any group, or stops being shared. It can still be the path between two placed chains (stage 08)
  drop .            the same, and stage 08 takes its graph links out, so that it is no path, tip or tail either: the chain itself is wrong (listed in out_prefix.dropped.txt)
  shared <cN>       the chain is collapsed sequence of chromosome cN, copied into all its haplotypes
  shared_in <gNN,gNN>  the chain is collapsed sequence carried by these haplotype groups only. For a polyploid, where a chain at
                    2x of 4 belongs to two haplotypes; or across a translocation, where the homolog of a segment lies in a group
                    of another chromosome (its chromosome is then written c0+c8). Each entry is gNN or with:<chain>. Written to
                    out_prefix.dosage.tsv, which also carries over the dosage calls of hic_group.py for chains with no edit
  pair <cN>         the group holding this chain, after all group edits, becomes a haplotype of chromosome cN. Use it when
                    edits move a haplotype between groups, since group-to-chromosome pairing is otherwise copied unchanged.
                    Here with:<chain> means that chain's chromosome after the edits. Applied after every other row.
A chain can be named utg:<unitig>, the chain holding that unitig in chains.agp, anywhere a chain name goes (TRAPS T16).
In place of gNN or cN, with:<chain> means that chain's group or chromosome in the input grouping (except for pair, above). Prefer it:
labels are numbered by size, so any change upstream can renumber them, and an old label would then silently point at another chromosome.
But when other rows move the named chain, or a pair row changes its group's chromosome, the input value is not where that chain ends up:
on a collapsed build (RECORD) a `shared with:` row gave two chains to the wrong chromosome, because the named chain had sat in a
mixed group at stage 07 that the edits split.
Each such row is written to out_prefix.with_moved.tsv (row, named chain, value used, where the named chain ends up) with a warning. It is
a check, not an error: naming a chain to reach a group that another row then empties of it can be meant (the same build moved two chains
into a group "freed when" its chain moved, and was flagged for it). If it was not meant, name a chain that stays put.
With --alleles alleles.pairs.tsv, every chain a group row moves is checked against the other members of its new group: a member that is its
allele by hic_group.py's conflict rule (>= --minConflict bp and >= --minConflictFrac of the shorter, chains over --maxRepeat in --repeat ignored)
is written to out_prefix.edit_conflicts.tsv, with --depth (alleles.blocks.tsv, depth.windows.tsv) and the median depth of each over the aligned blocks. Hi-C grouping never puts such a pair in one group, so an edit that does is overriding the alleles: on
17Q015 a D05 edit put chain0013 with its 0.7 Mb allele chain0030, and the true fix was to move two other chains. A row is an alarm, not a refusal.
Collapsed cores are checked too, in out_prefix.edit_cores.tsv, again an alarm and not a refusal:
  unshared   a group or unassigned row takes a chain out of shared, so one haplotype loses its copy. Right when the shared call was wrong. But a
             row written before D04 broke the chain now names its first piece alone, which can be the core (IrPhSD_3252: a row for a 3.16 Mb arm
             held its 840 kb core on one haplotype). The pieces column counts the pieces the chain is in now
  cut_apart  with --cutLinks: the two sides of a unitig cut were in a group together before the edits, and after them are in none
Usage: apply_group_edits.py in_prefix edits.tsv out_prefix [chains.agp] [--alleles alleles.pairs.tsv [--repeat chain_repeat.tsv] [--depth alleles.blocks.tsv depth.windows.tsv]] [--cutLinks cut_links.tsv]
       (reads and writes prefix.tsv, prefix.shared.tsv, prefix.chroms.tsv)
'''
import re, statistics, sys, os, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chainlib import utg_resolver, read_cut_links
opt = {}; argv = []; it = iter(sys.argv[1:])
for x in it:
    if x in ("--alleles", "--repeat", "--minConflict", "--minConflictFrac", "--maxRepeat", "--cutLinks"): opt[x[2:]] = next(it)
    elif x == "--depth": opt["depth"] = (next(it), next(it))
    else: argv.append(x)
pre, ed, out = argv[:3]
U = utg_resolver(argv[3]) if len(argv) > 3 else (lambda t: t)
G = [l.rstrip("\n").split("\t") for l in open(pre + ".tsv")]
hdrG = [r for r in G if r[0].startswith("#")]; G = [r for r in G if not r[0].startswith("#")]
S = []; hdrS = ["#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio"]
if os.path.exists(pre + ".shared.tsv"):
    S = [l.rstrip("\n").split("\t") for l in open(pre + ".shared.tsv")]
    hdrS = ["\t".join(r) for r in S if r[0].startswith("#")] or hdrS; S = [r for r in S if not r[0].startswith("#")]
L = {r[0]: r[1] for r in G + S}
Grow = {r[0]: r for r in G}; Srow = {r[0]: r for r in S}
base = {r[0]: r[2] for r in G}; chrom = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(pre + ".chroms.tsv") if l[0] != "#"} if os.path.exists(pre + ".chroms.tsv") else {}
D = {}; hdrD = "#chain\tlength\tchrom\tmedian_depth\tdosage\tgroups\tleft_out\thic_ratio\tcall"
if os.path.exists(pre + ".dosage.tsv"):
    D = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(pre + ".dosage.tsv") if l[0] != "#" and l.strip()}
def where(c):
    '''the groups holding chain c now (a shared chain: every group of its chromosome, or the ones its dosage names); empty when none is known'''
    g = Grow[c][2] if c in Grow else "unassigned"
    if g != "shared": return {g} if g.startswith("g") else set()
    if c in D: return set(D[c][5].split(",")) - {"."}
    return {x for x, k in chrom.items() if c in Srow and k in Srow[c][2].split("+")}
WERE = {c: where(c) for c in L}; WAS = {c for c, r in Grow.items() if r[2] == "shared"}   # before any edit
WITH = []   # (chain, action, named chain, value used) for each with: in a group, shared or shared_in row
def resolve(val, act, c):
    if not val.startswith("with:"): return val
    m = U(val[5:]); g = base.get(m)
    if g is None or not g.startswith("g"): sys.exit(f"edit for {c}: {m} is not in a group")
    v = g if act == "group" else chrom[g]; WITH.append((c, act, m, v)); return v
pairs = []; moved = []; dropped = {}
for l in open(ed):
    if l[0] == "#" or not l.strip(): continue
    c, act, val, *why = l.rstrip("\n").split("\t"); c = U(c)
    if not why or not why[0].strip(): sys.exit(f"edit for {c} has no reason")
    if c not in L: sys.exit(f"unknown chain {c}")
    if act == "pair": pairs.append((c, val)); continue
    D.pop(c, None); dropped.pop(c, None)
    if act == "drop": dropped[c] = 1; act = "unassigned"
    if act == "shared_in":
        gs = [resolve(v, "group", c) for v in val.split(",") if v]
        if not gs or any(g not in chrom for g in gs) or len(set(gs)) != len(gs): sys.exit(f"shared_in for {c}: {val} must name distinct groups")
        ks = sorted({chrom[g] for g in gs}); act, val = "shared", "+".join(ks)
        D[c] = [c, L[c], val, ".", str(len(gs)), ",".join(gs), ",".join(g for g in chrom if chrom[g] in ks and g not in gs) or ".", ".", "edit"]
    else: val = resolve(val, act, c)
    if act == "group":
        Srow.pop(c, None); Grow[c] = [c, L[c], val]; moved.append(c)
    elif act == "unassigned":
        Srow.pop(c, None); Grow[c] = [c, L[c], "unassigned"]
    elif act == "shared":
        Grow.pop(c, None); Srow[c] = Srow.get(c, [c, L[c], val, "0", ".", "0"]); Srow[c][2] = val
        if c not in {r[0] for r in G if r[2] == "shared"}: Grow[c] = [c, L[c], "shared"]
    else: sys.exit(f"unknown action {act}")
    if act == "shared": Grow[c] = [c, L[c], "shared"]
with open(out + ".tsv", "w") as o:
    for h in hdrG: o.write("\t".join(h) + "\n")
    seen = set()
    for r in G:
        o.write("\t".join(Grow.get(r[0], r)) + "\n"); seen.add(r[0])
    for c, r in Grow.items():
        if c not in seen: o.write("\t".join(r) + "\n")
with open(out + ".shared.tsv", "w") as o:
    o.write("\n".join(hdrS) + "\n")
    for c, r in Srow.items(): o.write("\t".join(r) + "\n")
if D or os.path.exists(out + ".dosage.tsv"):
    with open(out + ".dosage.tsv", "w") as o:
        o.write(hdrD + "\n")
        for r in D.values(): o.write("\t".join(r) + "\n")
with open(out + ".dropped.txt", "w") as o: o.writelines(c + "\n" for c in dropped)
def depths(c, m):
    '''median depth of chains c and m over the blocks aligned between them'''
    blocks, windows = opt["depth"]; at = {c: [], m: []}; d = {c: [], m: []}
    for l in open(blocks):
        r = l.split("\t")
        if l[0] != "#" and {r[0], r[3]} == {c, m}: at[r[0]].append((int(r[1]), int(r[2]))); at[r[3]].append((int(r[4]), int(r[5])))
    for l in open(windows):
        r = l.split("\t")
        if r[0] in d and any(int(r[1]) < e and int(r[2]) > s for s, e in at[r[0]]): d[r[0]].append(float(r[3]))
    return [f"{statistics.median(d[x]):.0f}" if d[x] else "." for x in (c, m)]
if "alleles" in opt:
    sat = set()
    if "repeat" in opt:
        sat = {l.split("\t")[0] for l in open(opt["repeat"]) if l[0] != "#" and float(l.split("\t")[2]) > float(opt.get("maxRepeat", 0.5))}
    mc, mf = int(opt.get("minConflict", 50000)), float(opt.get("minConflictFrac", 0.1))
    fin = {c: r[2] for c, r in Grow.items()}; A = {}
    for l in open(opt["alleles"]):
        if l[0] == "#": continue
        r = l.rstrip("\n").split("\t"); x, y, bx, by = r[0], r[1], int(r[2]), int(r[3])
        if x in sat or y in sat or x not in L or y not in L: continue
        if min(bx, by) >= mc and min(bx, by) >= mf * min(int(L[x]), int(L[y])): A[frozenset((x, y))] = (x, y, bx, by, r[4])
    with open(out + ".edit_conflicts.tsv", "w") as o:
        o.write("#moved_chain\tgroup\tallele_in_group\tbp_moved\tbp_allele\tmedian_de\tdepth_moved\tdepth_allele\n")
        for c in dict.fromkeys(moved):
            g = fin.get(c)
            if not g or not g.startswith("g"): continue
            for m, gm in fin.items():
                k = frozenset((c, m))
                if m != c and gm == g and k in A:
                    x, y, bx, by, de = A[k]; bc, bm = (bx, by) if x == c else (by, bx)
                    o.write("\t".join(map(str, (c, g, m, bc, bm, de, *(depths(c, m) if "depth" in opt else (".", "."))))) + "\n"); print(f"WARNING: edit puts {c} in {g} with its allele {m} ({bc} bp, de {de})", file=sys.stderr)
if not pairs:
    if os.path.abspath(pre) != os.path.abspath(out): shutil.copyfile(pre + ".chroms.tsv", out + ".chroms.tsv")
else:
    fin = {c: r[2] for c, r in Grow.items()}
    order = [l.split("\t")[0] for l in open(pre + ".chroms.tsv") if l[0] != "#" and l.strip()]
    for c, val in pairs:
        g = fin.get(c)
        if g is None or not g.startswith("g"): sys.exit(f"pair for {c}: the chain is not in a group after the edits")
        if val.startswith("with:"):
            m = U(val[5:]); gm = fin.get(m)
            if gm is None or gm not in chrom: sys.exit(f"pair for {c}: {m} is not in a paired group after the edits")
            val = chrom[gm]
        print(f"pair: {g} (holding {c}) {chrom.get(g, '-')} -> {val}", file=sys.stderr)
        chrom[g] = val
        if g not in order: order.append(g)
    n = {}
    for g in order: n[chrom[g]] = n.get(chrom[g], 0) + (1 if any(x == g for x in fin.values()) else 0)
    for k, v in sorted(n.items()): print(f"chromosome {k}: {v} non-empty group(s)", file=sys.stderr)
    with open(out + ".chroms.tsv", "w") as o:
        for g in order: o.write(f"{g}\t{chrom[g]}\n")
# with:<chain> is resolved on the input grouping. When the named chain ends up elsewhere (moved by a row, or its group re-paired), say so.
fin = {c: r[2] for c, r in Grow.items()}; bad = []
for c, act, m, v in WITH:
    gm = fin.get(m); now = gm if act in ("group", "shared_in") else (chrom.get(gm) if gm and gm.startswith("g") else Srow[m][2] if m in Srow else None)
    if now != v: bad.append((c, act, m, v, now or "."))
with open(out + ".with_moved.tsv", "w") as o:
    o.write("#chain\taction\twith_chain\tvalue_used\twith_chain_now\n")
    for r in bad:
        o.write("\t".join(r) + "\n")
        print(f"WARNING: {r[0]} {r[1]} with:{r[2]} used {r[3]}, {r[2]}'s {'group' if r[1] != 'shared' else 'chromosome'} at stage 07; after the edits {r[2]} is in {r[4]}. If that was not meant, name a chain that stays put", file=sys.stderr)
whole = lambda c: re.sub(r"(?<=\d)[b-z]$", "", c); n_pieces = {}   # chain0047b, a piece of the broken chain0047 (break_chain.py)
for c in L: n_pieces[whole(c)] = n_pieces.get(whole(c), 0) + 1
show = lambda s: ",".join(sorted(s)) or "."
with open(out + ".edit_cores.tsv", "w") as o:
    o.write("#check\tchain\tother\tgroups_before\tgroups_after\tother_groups_after\tlength\tpieces\n")
    for c in sorted(WAS):
        if Grow[c][2] == "shared": continue
        n = n_pieces[whole(c)]; o.write(f"unshared\t{c}\t.\t{show(WERE[c])}\t{show(where(c))}\t.\t{L[c]}\t{n}\n")
        print(f"WARNING: edit takes {c} ({L[c]} bp) out of shared, into {show(where(c)) if where(c) else 'no group'}" + (f"; it is one of {n} pieces of a broken chain: was the row written for the whole chain?" if n > 1 else ""), file=sys.stderr)
    for x, y in sorted(tuple(sorted(e)) for e in read_cut_links(opt.get("cutLinks"))):
        a, b = x[:-1], y[:-1]
        if a not in L or b not in L or not WERE[a] & WERE[b] or where(a) & where(b): continue
        o.write(f"cut_apart\t{x}\t{y}\t{show(WERE[a] & WERE[b])}\t{show(where(a))}\t{show(where(b))}\t{L[a]}\t{n_pieces[whole(a)]}\n")
        print(f"WARNING: edits part {x} and {y}, the two sides of a unitig cut: {show(where(a))} and {show(where(b))}", file=sys.stderr)
