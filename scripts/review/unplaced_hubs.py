#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Stage 07, for D14: unplaced parts of the graph that hang on two-copy chains. Where both haplotypes are collapsed or nearly identical, the hubs (shared chains with
no chromosome, and short hubs of shared.core.tsv in no group) and the arms between them stay out together, and with them their genes: an arm reaches a scaffold
only as a path between placed chains, and these paths begin and end at the hubs. So a component is named here with what it carries, while a group edit costs little.
A component is every chain in no group and on no chromosome that graph overlaps (--minOverlap or more, or a unitig cut) connect, connectors included as links but not
counted. One with a hub, and with --minBp or --minGenes missing gene copies or more, has a row in PREFIX.unplaced_hubs.tsv:
  copies    gene copies missing from the groups that the component holds, at most as many as are missing (--genes, --agp). A hub holds one per haplotype
  hic       the chromosome with most Hi-C links per read end from the hubs together, satellites (over --maxRepeat) left out; links; lead over the next
  graph     links from the component to chains on each chromosome
  call      both      Hi-C's chromosome (--minLinks or more) is one that the graph reaches. PREFIX.unplaced_hubs.edits.tsv then has a row for edits/group_edits.tsv for
                      each hub that groups.cores.edits.tsv has none for, or has on another chromosome (the reason says so). Ploidy 2 only: above it nothing says how many haplotypes hold a hub
            thin      the same, but the lead over the next chromosome is within counting error (one-sided 5%, as in rescue_groups.py). The rows are written, and say so
            disagree  the graph reaches other chromosomes only
            hic_only, graph_only, none    one of the two says nothing, or both
No group is changed.
Usage: unplaced_hubs.py PREFIX end_links.tsv links.tsv shared.core.tsv chain_repeat.tsv --ploidy N [--connectors connector_chains.tsv] [--cutLinks cut_links.tsv]
       [--genes full_table_busco_format.tsv --agp chains.agp]'''
import argparse, collections, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from chainlib import read_agp, read_cut_links, gene_hits
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "prefix endLinks links cores repeat".split(): p.add_argument(x)
p.add_argument("--ploidy", type=int, required=True)
for x in "connectors cutLinks genes agp".split(): p.add_argument("--" + x)
p.add_argument("--minBp", type=int, default=1000000); p.add_argument("--minGenes", type=int, default=10); p.add_argument("--minLinks", type=int, default=10)
p.add_argument("--minOverlap", type=int, default=5000); p.add_argument("--maxRepeat", type=float, default=0.5); a = p.parse_args()
def rows(f): return [l.rstrip("\n").split("\t") for l in open(f) if l[0] != "#" and l.strip()] if f and os.path.exists(f) else []
G = rows(a.prefix + ".tsv"); grp = {r[0]: r[2] for r in G}; L = {r[0]: int(r[1]) for r in G}; chrom = dict(r[:2] for r in rows(a.prefix + ".chroms.tsv"))
on = {c: chrom[g] for c, g in grp.items() if g in chrom}; on.update((r[0], r[2]) for r in rows(a.prefix + ".shared.tsv") if grp.get(r[0]) == "shared" and r[2] in chrom.values())
out = {c for c in grp if c not in on}; conn = {r[0] for r in rows(a.connectors)}; rep = {r[0]: float(r[2]) for r in rows(a.repeat)}
hubs = ({c for c in out if grp[c] == "shared"} | {r[0] for r in rows(a.cores) if r[0] in out}) - conn
nbr = collections.defaultdict(set)
for x, y in [r[:2] for r in rows(a.endLinks) if int(r[4]) >= a.minOverlap] + [tuple(e) for e in read_cut_links(a.cutLinks) if len(e) == 2]: nbr[x[:-1]].add(y[:-1]); nbr[y[:-1]].add(x[:-1])
lk = collections.defaultdict(collections.Counter); ends = collections.Counter()
for x, y, n in rows(a.links):
    if y == ".": ends[on.get(x)] += int(n); continue
    for u, v in ((x, y), (y, x)):
        if u in hubs and v in on: lk[u][on[v]] += int(n)
have = collections.Counter(); held = collections.defaultdict(collections.Counter)   # gene -> copies in the groups; gene -> chain in no group -> copies
if a.genes:
    for g, st, c, x in gene_hits(a.genes, read_agp(a.agp)[0]):
        if st == "Fragmented": continue
        n = a.ploidy if grp.get(c) == "shared" or c in hubs else 1; have[g] += n if c in on else 0
        if c in out: held[g][c] += n
short = {g: a.ploidy - n for g, n in have.items() if n < a.ploidy}; carried = collections.defaultdict(set)
for g in held:
    for c in held[g] if g in short else (): carried[c].add(g)
seen = set(); T = []; E = []; ready = {r[0]: on.get(r[2].split(",")[0][5:], r[2]) for r in rows(a.prefix + ".cores.edits.tsv")}   # hub -> the chromosome that its own row in groups.cores.edits.tsv names
for h in sorted(hubs, key=lambda c: (-L[c], c)):
    if h in seen: continue
    S = {h}; todo = [h]
    while todo:
        for y in nbr[todo.pop()] & out - S: S.add(y); todo.append(y)
    seen |= S; M = S - conn; H = sorted(S & hubs, key=lambda c: (-L[c], c)); bp = sum(L[c] for c in M)
    cp = sum(min(short[g], sum(held[g][c] for c in M)) for g in {g for c in M for g in carried[c]})
    if bp < a.minBp and cp < a.minGenes: continue
    n = collections.Counter()
    for c in H:
        if rep.get(c, 0) <= a.maxRepeat: n.update(lk[c])
    r = sorted(((n[k] / max(ends[k], 1), n[k], k) for k in set(chrom.values())), reverse=True); lead = min(r[0][0] / max(r[1][0], 1e-12), 999) if len(r) > 1 and r[0][1] else 999 if r and r[0][1] else 0
    k = r[0][2] if r and r[0][1] >= a.minLinks else None; gr = collections.Counter(on[y] for x in S for y in nbr[x] if y in on)
    sure = len(r) < 2 or not r[1][1] or k and lead >= math.exp(1.645 * math.sqrt(1 / r[0][1] + 1 / r[1][1]))
    call = ("both" if sure else "thin") if k in gr else "disagree" if k and gr else "hic_only" if k else "graph_only" if gr else "none"
    T.append((bp, [str(len(M)), str(bp), str(cp) if a.genes else ".", str(sum(short.values())) if a.genes else ".", ",".join(H), str(sum(L[c] for c in H)), k or ".", str(r[0][1]) if r else "0", f"{lead:.2f}",
                   ",".join(f"{q}:{v}" for q, v in sorted(gr.items(), key=lambda t: (-t[1], t[0]))) or ".", call, ",".join(sorted(M - set(H), key=lambda c: (-L[c], c))) or "."]))
    if call in ("both", "thin") and a.ploidy == 2:
        m = max((c for c in on if on[c] == k and grp[c] in chrom), key=lambda c: (L[c], c), default=None)
        E += [(c, "shared", "with:" + m if m else k, f"D14: two copies, in no group; hub of {len(M)} unplaced chains, {bp / 1e6:.1f} Mb" + (f", with {cp} gene copies the groups lack" if a.genes else "")
               + f"; {k} by the graph ({gr[k]} of {sum(gr.values())} links out) and the Hi-C of its hubs ({r[0][1]} links, {lead:.2f} over the next{'' if sure else ', within counting error: check the graph and the genes first'})" + (f". BUT groups.cores.edits.tsv has a row that puts it on {ready[c]}: take one of the two" if c in ready else "")) for c in H if ready.get(c) != k and rep.get(c, 0) <= a.maxRepeat]
T.sort(key=lambda t: (-t[0], t[1]))
with open(a.prefix + ".unplaced_hubs.edits.tsv", "w") as o: o.write("#chain\taction\tvalue\treason\n" + "".join("\t".join(v) + "\n" for v in E))
with open(a.prefix + ".unplaced_hubs.tsv", "w") as o: o.write("#chains\tbp\tcopies\tcopies_short\thubs\thub_bp\thic\tlinks\tlead\tgraph\tcall\tother_chains\n" + "".join("\t".join(v) + "\n" for _, v in T))
print(f"# unplaced components on two-copy chains: {len(T)}, {sum(t[0] for t in T) / 1e6:.1f} Mb; ready rows {len(E)}")
