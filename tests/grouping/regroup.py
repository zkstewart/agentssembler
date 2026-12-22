#!/usr/bin/env python3
"""Break a saved build's stage 06 layout at a set of joins and regroup. regroup.py WORK joins.phase.tsv OUT MODE joint,cluster [withhold | force]
MODE: none | comma list of verdicts | control:N (N phased joins at random) | file:CUTS (chain and position on 12_broken).
withhold takes the graph link across each break out of the evidence. force puts one in for every break, with reads, as stage 06 would find them.
OUT/layout/pairs.tsv.gz is large: delete it once the groups are scored."""
import sys, subprocess, random, collections, shlex
from pathlib import Path
R = Path(__file__).resolve().parents[2]; S = R/"scripts"; sys.path.insert(0, str(S))
from phase_breaks import boundaries, flip, rows
from chainlib import gfa_overlap
W, table, out, mode = Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve(), sys.argv[4]
methods = sys.argv[5].split(",")
import re
env = dict(re.findall(r'export (AS_\w+)="(.*)"', subprocess.run([sys.executable, R/"bin/agentssembler", "env", W], capture_output=True, text=True).stdout))
chroms, ploidy = env["AS_CHROMS"], env["AS_PLOIDY"]; collapsed = env["AS_COLLAPSED"] == "true"
V = {}
for r in rows(table): V[r[2], r[3]] = r[5]; V[flip(r[3]), flip(r[2])] = r[5]
here = [(c, p, V.get((l, flip(r)))) for (c, p), (l, r, *_) in boundaries(W/"12_broken/chains.agp")]
if mode == "none": cut = []
elif mode.startswith("file:"):
    want = {(r[0], int(r[1])) for r in rows(mode[5:])}; cut = [x for x in here if x[:2] in want]
elif mode.startswith("control:"):
    random.seed(7); cut = random.sample([x for x in here if x[2] == "phased"], int(mode[8:]))
else: cut = [x for x in here if x[2] in mode.split(",")]
have_piece = {c for c, _, _ in here} | {r[0] for r in rows(W/"12_broken/chains.agp")}
cut = [x for x in cut if x[0]+"b" not in have_piece and x[0][-1].isdigit()]      # chains the build already broke keep their pieces
out.mkdir(parents=True)
(out/"cuts.txt").write_text("".join(f"{c} {p}\n" for c, p, _ in cut) or "#none\n")
L = out/"layout"
subprocess.run([sys.executable, S/"break_chain.py", out/"cuts.txt", W/"12_broken/chains.agp", W/"12_broken/pairs.tsv.gz", L, W/"00_inputs/unitigs.fasta", "--layoutOnly"], check=True, stdout=subprocess.DEVNULL)
subprocess.run([sys.executable, S/"allele_table.py", L/"chains.agp", W/"03_unitig_align/unitigs_self.paf.gz", L/"alleles"], check=True, stdout=subprocess.DEVNULL)
n = collections.Counter(c for c, *_ in cut); SUF = "bcdefghijklmnopqrstuvwxyz"
pieces = {c: [c]+[c+x for x in SUF[:k]] for c, k in n.items()}
size = {r[0]: r[1] for r in rows(L/"chains.lengths.tsv")}
comp = collections.defaultdict(list)
for r in rows(L/"chains.agp"): comp[r[0]].append((r[5], r[8]))
term = {}
for c, v in comp.items():
    term[v[0][0], v[0][1] == "-"] = c+"-"; term[v[-1][0], v[-1][1] == "+"] = c+"+"
lift = lambda e: pieces[e[:-1]][-1]+"+" if e[-1] == "+" and e[:-1] in pieces else e
ev = {}
for a, b, *x in rows(W/"10_groups/end_links.tsv"): ev[tuple(sorted((lift(a), lift(b))))] = (x[0], x[1], int(x[2]))
exposed = {e for c, v in pieces.items() for i, q in enumerate(v) for e in ([q+"+"] if i < len(v)-1 else [])+([q+"-"] if i else [])}
g = W/"07_chains2"; links, dov = (g/"links.gfa").read_bytes(), (g/"dovetails.gfa").read_bytes(); assert links.endswith(dov)
for l in links[:len(links)-len(dov)].decode().splitlines():
    _, u, s, v, t, cg, *_ = l.split(); a, b = term.get((u, s == "+")), term.get((v, t == "-"))
    if not a or not b or a[:-1] == b[:-1] or not exposed & {a, b}: continue
    k = tuple(sorted((a, b))); o = ev.get(k, (0, "NA", -1)); ev[k] = o[0], o[1], max(o[2], gfa_overlap(cg))
if len(sys.argv) > 6 and sys.argv[6] == "withhold":
    own = {tuple(sorted((x+"+", y+"-"))) for v in pieces.values() for x, y in zip(v, v[1:])}; ev = {k: v for k, v in ev.items() if k not in own}
if len(sys.argv) > 6 and sys.argv[6] == "force":        # as stage 06 would see them: every broken join keeps its graph overlap, and reads cross it
    end = {}; J = {(r[2], r[3]): int(r[4]) for r in rows(table)}; J.update({(flip(b), flip(a)): o for (a, b), o in list(J.items())})
    for c, v in comp.items(): end[c+"+"] = v[-1][0]+v[-1][1]; end[c+"-"] = v[0][0]+v[0][1]
    for v in pieces.values():
        for x, y in zip(v, v[1:]): k = tuple(sorted((x+"+", y+"-"))); ev[k] = (9, "NA", max(ev.get(k, (0, 0, -1))[2], J.get((end[x+"+"], end[y+"-"]), -1)))
with open(L/"edges.tsv", "w") as f:
    for k in sorted(ev): print(*k, *ev[k], sep="\t", file=f)
def expand(src, dst, sizecol=False):
    with open(dst, "w") as f:
        for r in rows(src):
            for q in pieces.get(r[0], [r[0]]): print(q, *([size[q]]+r[2:] if sizecol else r[1:]), sep="\t", file=f)
expand(W/"10_groups/chain_repeat.tsv", L/"repeat.tsv", True)
shared = W/"10_groups/shared.txt"; have = collapsed and shared.exists() and shared.stat().st_size > 0
if have:
    with open(L/"shared.txt", "w") as f:
        for l in open(shared):
            if l.strip() and l[0] != "#":
                for q in pieces.get(l.split()[0], [l.split()[0]]): print(q, file=f)
con = W/"12_broken/connector_chains.tsv"
base = [L/"links.tsv", L/"alleles.pairs.tsv", L/"chains.lengths.tsv"]
for m in methods:
    pre = out/m
    if m == "joint":
        cmd = [S/"group_joint.py", *base, pre, "--chroms", chroms, "--ploidy", ploidy, "--endLinks", L/"edges.tsv", "--repeat", L/"repeat.tsv", "--alleleBlocks", L/"alleles.blocks.tsv", "--phaseJoins", L/"chains.agp", L/"pairs.tsv.gz"]
        if have: cmd += ["--shared", L/"shared.txt"]
        if con.exists(): cmd += ["--connectors", con]
    else:
        subprocess.run([sys.executable, S/"chain_stats.py", L/"pairs.tsv.gz", L/"chains.lengths.tsv", L/"alleles.pairs.tsv", "-", L/"stats.tsv"], check=True, stdout=subprocess.DEVNULL)
        cmd = [S/"hic_group.py", *base, pre, "--chroms", chroms, "--ploidy", ploidy, "--seedLen", env["AS_SEED_LEN"], "--minWithin", env["AS_MIN_WITHIN"], "--stats", L/"stats.tsv", "--repeat", L/"repeat.tsv", "--hemiDensity", env.get("AS_HEMI_DENSITY", "5"), "--flatGate", env.get("AS_FLAT_GATE", "1.7")]
        if env["AS_HAP_FIRST"] == "true": cmd += ["--hapFirst"]
        if have: cmd += ["--shared", L/"shared.txt", "--endLinks", L/"edges.tsv", "--foundSets"]
    with open(out/(m+".log"), "w") as f: r = subprocess.run([sys.executable, *map(str, cmd)], stdout=f, stderr=subprocess.STDOUT)
    print(out.name, m, len(cut), "cuts", "exit", r.returncode, flush=True)
