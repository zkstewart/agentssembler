#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 07, after grouping by either method and after the Hi-C allele rescue: the short hubs of shared.core.tsv (chain_class.py: one copy by the median of all
windows, two between the graph overlaps) that ended in no group become shared chains, so that both haplotypes get them. Ploidy 2 only.
With --propose (stage 07 unless settings.place_cores is all) those calls are made, but no group changes.
With --forks (stage 07 unless settings.place_cores is off) the chains at a fork of the graph are shared, whether they were in no group or on one haplotype. Each has a ready
row (below), and
  fork   at one and the same end it overlaps (--minOverlap) chains of both haplotypes of the row's chromosome, which has exactly two groups, and at neither end a chain of
         another chromosome, nor has it a link of --minReads reads or a unitig cut to one. Only chains in a group count, by the groups as they stood before this step: a shared chain cannot tell haplotypes apart
  and it is not over --maxRepeat repeated: corrected reads do not count the copies of such a chain (D14)
  and, for a chain that was in no group, so that nothing else has said where it belongs: Hi-C leans to the same chromosome, and its other end has a link too (--minOverlap or --minReads reads)
A chain with a row in --edits, or named in one, is left to it. So is one that --orderEdits, --orderLinks or --tails name without the suffix of a copy (chain, not chain.gNN), and one whose
chromosome has a group with an `order` row that names no copy of it: such rows were written with the chain as it stood, and stage 09 would stop at them if it were shared. Each chain is judged against the finished groups and shared chains, never against another short hub, so no call made before can move and their order does not matter.
The rules are those of hic_group.py for shared chains:
  graph  every grouped or shared chain at the nearest hop, up to --graphHops, is on one chromosome (overlaps of --minOverlap or more, or a unitig cut)
  hic    --minLinks links or more to a chromosome, and --ratio times the next by links per read end
One that names a chromosome is enough, unless the other names a different one. Written to PREFIX.cores.tsv, a row for every short hub:
  placed     now shared, in PREFIX.tsv and PREFIX.shared.tsv; by: graph, hic or both, or fork
  proposed   with --propose, in place of placed: still in no group. PREFIX.cores.edits.tsv has a ready row that shares it
  none       neither names a chromosome: left in no group
  conflict   they name different ones: left in no group
  satellite  over --maxRepeat repeated, where corrected reads do not count copies (D14): left in no group
  one        grouping, or the rescue, put it on one haplotype, and it stays there: the other probably lacks it. PREFIX.cores.edits.tsv has a ready row
             for edits/group_edits.tsv that shares it (D14), unless Hi-C is clear for its own group: own_lead, links per read end to its group over
             those to the best other group of the chromosome, at --ratio or more with --minLinks links. In a chromosome with more than two groups
             the row is shared_in: its own group and the best of the others, by the ranking below
  shared     shared before this step
A chromosome with more than two groups (D05) still has two haplotypes. There the chain goes to two of the groups, chosen as hic_group.py chooses for shared
chains: groups with a graph link to it first (a linked shared chain counts for the groups that its row in PREFIX.dosage.tsv names), then those without an allele of it (--alleles), then by Hi-C. Such chains are added to PREFIX.dosage.tsv.
links, lead: to the chromosome with most Hi-C links per read end, and over the next; leans: that chromosome, given --minLinks. A chain placed by the graph alone whose
Hi-C leans elsewhere follows its neighbours, and is right if grouping has those right.
fork: for a chain that --forks shared, or would, the end and the chains it overlaps there, as in +:chain0004,chain0010. For any other with a ready row, what is missing: no_fork, other_chrom
(an overlap, a read link or a unitig cut to a chain of another chromosome), repeat, lean, open_end, groups (the chromosome has not two), edit. was: the group that a chain now shared was in.
Usage: place_cores.py PREFIX links.tsv end_links.tsv shared.core.tsv chain_repeat.tsv [--alleles alleles.pairs.tsv] [--cutLinks cut_links.tsv] [--propose] [--forks [--edits group_edits.tsv] [--orderEdits order_edits.tsv] [--orderLinks order_links.tsv] [--tails accepted_tails.tsv] [--agp chains.agp]]'''
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chainlib import read_cut_links, utg_resolver
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "prefix links endLinks cores repeat".split(): p.add_argument(x)
p.add_argument("--alleles"); p.add_argument("--propose", action="store_true", help="change no group: write the placements as edit rows"); p.add_argument("--cutLinks"); p.add_argument("--minLinks", type=int, default=10); p.add_argument("--ratio", type=float, default=2.0)
p.add_argument("--graphHops", type=int, default=3); p.add_argument("--minOverlap", type=int, default=5000); p.add_argument("--maxRepeat", type=float, default=0.5)
p.add_argument("--forks", action="store_true", help="share the chains at a fork of the graph"); p.add_argument("--edits", help="group_edits.tsv: a chain that it names is not shared by --forks"); p.add_argument("--agp", help="for the utg: names in the edits")
p.add_argument("--orderEdits", help="order_edits.tsv"); p.add_argument("--orderLinks", help="order_links.tsv"); p.add_argument("--tails", help="accepted_tails.tsv"); p.add_argument("--minReads", type=int, default=3)
p.add_argument("--minConflict", type=int, default=50000); p.add_argument("--minConflictFrac", type=float, default=0.1)
a = p.parse_args()
def rows(f): return [l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()]
def some(f): return rows(f) if f and os.path.exists(f) else []   # a table that may be absent: no links, alleles or repeats known
SH = a.prefix + ".shared.tsv"; old = open(SH).read() if os.path.exists(SH) else "#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n"   # none when nothing was shared before
def save(f, text):
    with open(f + ".part", "w") as o: o.write(text)
    os.replace(f + ".part", f)
grp = {r[0]: r[2] for r in rows(a.prefix + ".tsv")}; chrom = dict(r[:2] for r in rows(a.prefix + ".chroms.tsv"))
haps = collections.defaultdict(list)
for g, k in chrom.items(): haps[k].append(g)
where = {c: chrom[g] for c, g in grp.items() if g in chrom}
where.update((r[0], r[2]) for r in (l.split("\t") for l in old.splitlines()) if grp.get(r[0]) == "shared" and r[2] in haps)
lk = collections.defaultdict(collections.Counter); ends = collections.Counter()   # chain -> chromosome or group -> links; the same -> read ends
def at(x): return ([where[x]] if x in where else []) + ([grp[x]] if grp.get(x) in chrom else [])
for x, y, n in rows(a.links):
    if y == ".":
        for k in at(x): ends[k] += int(n)
        continue
    for u, v in ((x, y), (y, x)):
        for k in at(v): lk[u][k] += int(n)
nbr = collections.defaultdict(set); over = collections.defaultdict(dict); tied = set(); near = collections.defaultdict(set)   # near: chain -> groups of the grouped chains that an overlap, reads or a unitig cut tie to either end; over: chain end -> the grouped chains it overlaps there, and their groups; tied: ends with any link
for x, y, n, _, bp in (r[:5] for r in some(a.endLinks)):
    if x[:-1] == y[:-1]: continue
    if int(bp) >= a.minOverlap or int(n) >= a.minReads: tied |= {x, y}; near[x[:-1]].add(grp.get(y[:-1])); near[y[:-1]].add(grp.get(x[:-1]))
    if int(bp) >= a.minOverlap:
        for u, v in ((x, y), (y, x)):
            if grp.get(v[:-1]) in chrom: over[u][v[:-1]] = grp[v[:-1]]
for x, y in [r[:2] for r in some(a.endLinks) if int(r[4]) >= a.minOverlap] + [tuple(e) for e in read_cut_links(a.cutLinks) if len(e) == 2]:
    if x[:-1] != y[:-1]: nbr[x[:-1]].add(y[:-1]); nbr[y[:-1]].add(x[:-1])
for x, y in (tuple(e) for e in read_cut_links(a.cutLinks) if len(e) == 2): near[x[:-1]].add(grp.get(y[:-1])); near[y[:-1]].add(grp.get(x[:-1]))
def by_graph(c):
    seen = front = {c}
    for _ in range(a.graphHops):
        front = {y for x in front for y in nbr[x]} - seen; seen = seen | front; ks = {where[y] for y in front if y in where}
        if ks: return ks.pop() if len(ks) == 1 else None
    return None
def by_hic(c):
    """best chromosome if it passes, its links, its lead over the next, and the best whether or not it passes"""
    s = sorted(((lk[c][k] / max(ends[k], 1), lk[c][k], k) for k in haps), reverse=True); r = s[0][0] / max(s[1][0], 1e-12) if len(s) > 1 else 999.0
    return (s[0][2] if s[0][1] >= a.minLinks and r >= a.ratio else None), s[0][1], min(r, 999.0), s[0][2]
def own_lead(c, g):
    """how far Hi-C prefers chain c's own group g to the homolog, and the links to the chromosome"""
    o = max((lk[c][h] / max(ends[h], 1) for h in haps[chrom[g]] if h != g), default=0); n = sum(lk[c][h] for h in haps[chrom[g]])
    return min(lk[c][g] / max(ends[g], 1) / o, 999.0) if o else 999.0 if n else 0.0, n
mine = set()                                           # chains that the user's edits name
U = utg_resolver(a.agp) if a.agp else str
for r in some(a.edits):
    mine |= {U(r[0]), *(U(v[5:]) for v in r[2].split(",") if v[:5] == "with:")}
copied = set(); whole = {}                             # chains that they name as copies (chain.gNN); group -> the names in its `order` row
for f, cols in ((a.orderEdits, (0, 3)), (a.orderLinks, (0, 1)), (a.tails, (0, 2))):
    for r in some(f):
        v = {U(x).rstrip("+-") for i in cols if i < len(r) for x in r[i].split(",")}
        mine |= v; copied |= {x.rsplit(".g", 1)[0] for x in v if ".g" in x}
        if f == a.orderEdits and r[1] == "order": whole[r[2]] = v
def fork(c, k, best):
    """(True, the end and its neighbours) if chain c is shared by the graph on chromosome k, or (False, what is missing); best: where Hi-C leans, or None"""
    L, R = over[c + "-"], over[c + "+"]; two = set(haps[k])
    if len(two) != 2: return False, "groups"
    if rep.get(c, 0) > a.maxRepeat: return False, "repeat"
    if near[c] & set(chrom) - two: return False, "other_chrom"
    at = [s for s, v in (("-", L), ("+", R)) if set(v.values()) == two]
    if not at: return False, "no_fork"
    if grp[c] == "unassigned" and best != k: return False, "lean"
    if grp[c] == "unassigned" and not {c + "-", c + "+"} <= tied: return False, "open_end"
    if c in mine or c not in copied and two & set(whole): return False, "edit"   # last: only where the rule would have shared it
    return True, ";".join(f"{s}:{','.join(sorted(over[c + s]))}" for s in at)
MISS = dict(no_fork="at neither end does it overlap chains of both haplotypes", other_chrom="an overlap, reads or a unitig cut tie it to a chain of another chromosome", repeat="it is mostly repeat, where corrected reads do not count copies", lean="it was in no group, and Hi-C does not lean to this chromosome", open_end="it was in no group, and one end has no link",
            groups="its chromosome has not two groups", edit="your edits name it, or set the whole order of a group that would get a copy")
size = {r[0]: int(r[1]) for r in rows(a.prefix + ".tsv")}; prop = []
rep = {r[0]: float(r[2]) for r in some(a.repeat)}; new = {}; out = []; dos = []
held = collections.defaultdict(set)                    # chain -> groups that hold an allele of it
for r in some(a.alleles):
    x, y, bp = r[0], r[1], min(int(r[2]), int(r[3]))
    if x in size and y in size and bp >= max(a.minConflict, a.minConflictFrac * min(size[x], size[y])) and max(rep.get(x, 0), rep.get(y, 0)) <= a.maxRepeat: held[x].add(grp[y]); held[y].add(grp[x])
dosed = {r[0]: r[5].split(",") for r in rows(a.prefix + ".dosage.tsv") if grp.get(r[0]) == "shared"} if os.path.exists(a.prefix + ".dosage.tsv") else {}
def rank(c, gs):
    """groups gs, best first, each as (graph link, no allele there, Hi-C links per read end, group)"""
    return sorted(((any(grp.get(y) == g or g in dosed.get(y, ()) for y in nbr[c]), g not in held[c], lk[c][g] / max(ends[g], 1), g) for g in gs), key=lambda v: v[:3], reverse=True)
def settled(In, Out):
    """what puts groups In before groups Out"""
    q = min(v[2] for v in In) / max(max(v[2] for v in Out), 1e-12)
    return q, next((n for i, n in enumerate(("graph", "alleles")) if all(v[i] for v in In) and not any(v[i] for v in Out)), "hic" if q >= a.ratio else "arbitrary")
def carriers(c, k):
    """the groups that get a copy: all, or two where the chromosome has more; with those left out, the ratio and what settled it"""
    if len(haps[k]) < 3: return haps[k], [], 0, None
    R = rank(c, haps[k]); g = {v[3] for v in R[:2]}; return [x for x in haps[k] if x in g], [v[3] for v in R[2:]], *settled(R[:2], R[2:])
def member(g, c):
    """with: and the longest chain of group g besides c, for an edit row; the label where there is none"""
    m = [x for x in grp if grp[x] == g and x != c and x not in split]; return "with:" + max(m, key=lambda x: (size[x], x)) if m else g
def ready(c):
    """the chromosome that a ready row for chain c names, or None where it gets no row"""
    gk, (hk, *_) = by_graph(c), by_hic(c)
    if grp[c] in chrom: v, m = own_lead(c, grp[c]); return chrom[grp[c]] if m < a.minLinks or v < a.ratio else None
    return None if grp[c] == "shared" or rep.get(c, 0) > a.maxRepeat or gk and hk and gk != hk else gk or hk
F = {}                                                 # chain with a ready row -> fork()
for r in rows(a.cores):
    c = r[0]; k = ready(c) if c in grp else None; h = by_hic(c)
    if k: F[c] = fork(c, k, h[3] if h[1] >= a.minLinks else None)
split = {c for c, (ok, _) in F.items() if ok and a.forks}   # those shared for it; no ready row names one, since it is in no group now
for r in rows(a.cores):
    c = r[0]
    if c not in grp: continue
    gk, (hk, n, lead, best) = by_graph(c), by_hic(c); by = "+".join(t for t, k in (("graph", gk), ("hic", hk)) if k) or "."
    why_not = f"; not shared by itself: {MISS[F[c][1]]}" if a.forks and c in F and c not in split else ""
    if c in split:
        call, k, by = "placed", ready(c), "fork"; new[c] = [c, r[1], k, str(lk[c][k]), ",".join(haps[k]), f"{lead:.2f}"]
    elif grp[c] != "unassigned": call, k = ("shared", where.get(c)) if grp[c] == "shared" else ("one", grp[c])
    elif rep.get(c, 0) > a.maxRepeat: call, k = "satellite", None
    elif gk and hk and gk != hk: call, k = "conflict", f"{gk},{hk}"
    elif gk or hk:
        call, k = "proposed" if a.propose else "placed", gk or hk; g, no, q, how = carriers(c, k)
        if not a.propose:
            new[c] = [c, r[1], k, str(lk[c][k]), ",".join(g), f"{lead:.2f}"]
            if no: dos.append([c, r[1], k, r[4], "2", ",".join(g), ",".join(no), f"{min(q, 999):.2f}", how])
        else:
            m = [member(x, c) for x in g]; act = ("shared_in", ",".join(m)) if no else ("shared", next((x for x in m if x[:5] == "with:"), k))
            prop.append((c, *act, f"D14: core of {r[3]} kb at {r[4]}x between the graph overlaps, two copies, in no group; on {k} by {by}" + (f", though Hi-C leans to {best}" if not hk and n >= a.minLinks and best != k else "")
                         + (f"; its chromosome has {len(g + no)} groups, and {' and '.join(g)} were chosen over {','.join(no)} by: {how}" if no else "") + (f"; {r[6]} kb of the core under 2x: look whether to break it off first (D04)" if int(r[6]) >= 50 else "") + why_not))
    else: call, k = "none", None
    ol = "."
    if call == "one":
        v, m = own_lead(c, k); ol = f"{v:.2f}"
        if m < a.minLinks or v < a.ratio:
            why = f"D14: core of {r[3]} kb at {r[4]}x between the graph overlaps, two copies, but in {k} only; Hi-C to that group over the homolog {v:.2f} ({m} links)" + why_not
            own = "with:" + c if member(k, c) == k else member(k, c); R = rank(c, [g for g in haps[chrom[k]] if g != k])
            if len(R) < 2: prop.append((c, "shared", own, why))
            else: prop.append((c, "shared_in", own + "," + member(R[0][3], c), why + f"; its chromosome has {len(R) + 1} groups, and {R[0][3]} was chosen over {','.join(v[3] for v in R[1:])} by: {settled(R[:1], R[1:])[1]}"))
    out.append([*r[:2], *r[3:7], call, k or ".", by, str(n), f"{lead:.2f}", best if n >= a.minLinks else ".", ol, F[c][1] if c in F else ".", grp[c] if c in new and grp[c] in chrom else "."])
if dos:
    D = a.prefix + ".dosage.tsv"; was = open(D).read() if os.path.exists(D) else "#chain\tlength\tchrom\tmedian_depth\tdosage\tgroups\tleft_out\thic_ratio\tcall\n"
    had = {l.split("\t")[0] for l in was.splitlines()}; save(D, was + "".join("\t".join(v) + "\n" for v in dos if v[0] not in had))   # its depth is the core's
if new:   # the shared table first: a row there means nothing until PREFIX.tsv says shared too
    had = {l.split("\t")[0] for l in old.splitlines()}
    save(SH, old + "".join("\t".join(v) + "\n" for c, v in new.items() if c not in had))
    save(a.prefix + ".tsv", "".join("\t".join([*l.split("\t")[:2], "shared"]) + "\n" if l.split("\t")[0] in new else l for l in open(a.prefix + ".tsv")))
save(a.prefix + ".cores.edits.tsv", "#chain\taction\tvalue\treason\n" + "".join("\t".join(v) + "\n" for v in prop))
save(a.prefix + ".cores.tsv", "#chain\tlength\tcore_kb\tcore_depth\tcore_windows\tcore_under_2x_kb\tcall\tchrom_or_group\tby\tlinks\tlead\tleans\town_lead\tfork\twas\n" + "".join("\t".join(v) + "\n" for v in out))
T = collections.Counter(v[6] for v in out)
print(f"# short hubs placed as shared after grouping: {len(new)} of {len(out)}, {sum(int(v[1]) for v in new.values()) / 1e6:.1f} Mb" + (f", {len(split)} of them at a fork of the graph" if split else "") + "".join(f"; {k} {T[k]}" for k in ("proposed", "none", "conflict", "satellite", "one", "shared") if T[k]))
