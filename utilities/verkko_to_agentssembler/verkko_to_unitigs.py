#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Turn a Verkko assembly (contigs + homopolymer-compressed utig4 graph + Rukki paths + scfmap) into
agentssembler "unitig" inputs:

  pieces.fasta   contigs split at the scfmap's [N..N] gaps (gap-free pieces; a contig with one piece keeps its name,
                 otherwise <contig>_p<k>)
  pieces.gfa     one S line per piece (LN only) and L lines between piece ends wherever the utig4 graph links the
                 piece's terminal node to another piece's terminal node (or both pieces end in the same node).
                 Overlaps are measured in base space: the HPC overlap k is converted by counting k homopolymer runs
                 into the entered piece, and the link is kept only when the k-run HPC strings of both ends agree.
                 Both directions of every link are written, as hifiasm does.
  pieces_map.tsv piece -> contig, index, length, Rukki path name, trio assignment, first and last oriented node
  links_report.tsv every candidate link with its HPC and base overlaps and the agreement test
  ends_report.tsv for every piece end: number of graph successors, how many lead to a piece start, a piece interior
                 (another contig passes through), or nodes in no piece

Usage: verkko_to_unitigs.py FASTA SCFMAP PATHS_TSV HPC_GFA OUTDIR
'''
import sys, os, re, collections

fa, scfmap, paths_tsv, gfa, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
FLIP = {"+": "-", "-": "+"}
GAP = re.compile(r"^\[N(\d+)N(:[a-z]+)?\]$")

# ---- scfmap: contig -> (rukki name, [piece or gap tokens])
scf = {}; cur = None
for l in open(scfmap):
    t = l.split()
    if not t: continue
    if t[0] == "path": cur = t[1]; scf[cur] = [t[2], []]
    elif t[0] == "end": cur = None
    else: scf[cur][1].append(t[0])
print(f"scfmap contigs {len(scf)}", file=sys.stderr)

# ---- Rukki paths: name -> list of segments (each a list of oriented nodes), split at gap tokens
rk = {}; assign = {}
for l in open(paths_tsv):
    s = l.rstrip("\n").split("\t")
    if s[0] == "name": continue
    segs = [[]]
    for tok in s[1].split(","):
        if tok.startswith("["): segs.append([])
        else: segs[-1].append((tok[:-1], tok[-1]))
    rk[s[0]] = [x for x in segs if x]; assign[s[0]] = s[2]
missing = [c for c, (r, _) in scf.items() if r not in rk]
print(f"Rukki paths {len(rk)}; scfmap paths missing from them {len(missing)}", file=sys.stderr)
if missing: raise SystemExit(f"scfmap names not in paths: {missing[:5]}")

# ---- split FASTA at N runs, check against the scfmap's piece/gap structure; keep piece ends for overlap tests
ENDLEN = 2_000_000
pieces = {}   # piece -> dict(contig, idx, len, nodes, head, tail)
order = []
def flush(name, seq, fo):
    rname, toks = scf[name]
    npieces = sum(1 for t in toks if not GAP.match(t)); gaps = [int(GAP.match(t).group(1)) for t in toks if GAP.match(t)]
    runs = [(m.start(), m.end()) for m in re.finditer(r"[Nn]+", seq)]
    if len(runs) != len(gaps):
        raise SystemExit(f"{name}: {len(runs)} N runs in sequence, {len(gaps)} gaps in scfmap")
    bad = [(e - s, g) for (s, e), g in zip(runs, gaps) if e - s != g]
    if bad: print(f"WARN {name}: N-run lengths differ from scfmap gaps {bad}", file=sys.stderr)
    cuts = [0] + [x for r in runs for x in r] + [len(seq)]
    segs = rk[rname]
    if len(segs) != npieces: raise SystemExit(f"{name}: {npieces} pieces in scfmap, {len(segs)} node segments in its Rukki path")
    for k in range(npieces):
        s = seq[cuts[2 * k]:cuts[2 * k + 1]]
        pn = name if npieces == 1 else f"{name}_p{k + 1}"
        pieces[pn] = dict(contig=name, idx=k + 1, n=npieces, len=len(s), nodes=segs[k], rk=rname, asg=assign[rname],
                          head=s[:ENDLEN], tail=s[-ENDLEN:])
        order.append(pn)
        fo.write(f">{pn}\n")
        for i in range(0, len(s), 80): fo.write(s[i:i + 80] + "\n")
with open(f"{out}/pieces.fasta.tmp", "w") as fo:
    name = None; buf = []
    for l in open(fa):
        if l[0] == ">":
            if name: flush(name, "".join(buf), fo)
            name = l[1:].split()[0]; buf = []
            if name not in scf: raise SystemExit(f"FASTA record {name} not in scfmap")
        else: buf.append(l.strip())
    if name: flush(name, "".join(buf), fo)
os.replace(f"{out}/pieces.fasta.tmp", f"{out}/pieces.fasta")
print(f"pieces {len(pieces)} from {len(set(p['contig'] for p in pieces.values()))} contigs", file=sys.stderr)

# ---- oriented terminal nodes
def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
ends_out = collections.defaultdict(list)   # oriented node -> (piece, orient) whose oriented sequence ENDS with it
ends_in = collections.defaultdict(list)    # oriented node -> (piece, orient) whose oriented sequence STARTS with it
interior = collections.defaultdict(set)    # node -> pieces using it not at an end
for pn, p in pieces.items():
    nd = p["nodes"]; (fn, fo_), (ln, lo) = nd[0], nd[-1]
    ends_out[(ln, lo)].append((pn, "+")); ends_out[(fn, FLIP[fo_])].append((pn, "-"))
    ends_in[(fn, fo_)].append((pn, "+")); ends_in[(ln, FLIP[lo])].append((pn, "-"))
    for n, _ in nd[1:-1]: interior[n].add(pn)
term_nodes = {n for (n, _) in list(ends_out) + list(ends_in)}

# ---- GFA: links and HPC lengths of terminal nodes (sequence lengths read only for them)
hlen = {}; L = []
with open(gfa) as g:
    for l in g:
        if l[0] == "S":
            t = l.split("\t", 3)
            if t[1] in term_nodes: hlen[t[1]] = len(t[2]) if t[2] != "*" else int(re.search(r"LN:i:(\d+)", l).group(1))
        elif l[0] == "L":
            t = l.rstrip("\n").split("\t")
            k = sum(int(n) for n, op in re.findall(r"(\d+)([MIS=X])", t[5]))
            L.append((t[1], t[2], t[3], t[4], k))
succ = collections.defaultdict(list)
for x, ox, y, oy, k in L:
    succ[(x, ox)].append(((y, oy), k)); succ[(y, FLIP[oy])].append(((x, FLIP[ox]), k))
print(f"GFA links {len(L)}", file=sys.stderr)

def oseq_end(pn, o):   # oriented piece: its 3' end bases (up to ENDLEN)
    p = pieces[pn]; return p["tail"] if o == "+" else rc(p["head"])
def oseq_start(pn, o):
    p = pieces[pn]; return p["head"] if o == "+" else rc(p["tail"])
RUN = re.compile(r"(.)\1*")
def runs_head(s, k):   # base length of the first k homopolymer runs, and their HPC string
    n = 0; h = []
    for m in RUN.finditer(s):
        h.append(m.group(1)); n = m.end()
        if len(h) == k: return n, "".join(h)
    return None, None
def runs_tail(s, k):
    n, h = runs_head(s[::-1], k)
    return (n, h[::-1]) if n else (None, None)

cand = {}
for (pn, po) in [(p, o) for p in pieces for o in "+-"]:
    last = pieces[pn]["nodes"][-1] if po == "+" else (pieces[pn]["nodes"][0][0], FLIP[pieces[pn]["nodes"][0][1]])
    for (nx, k) in succ.get(last, []):
        for (qn, qo) in ends_in.get(nx, []):
            cand[(pn, po, qn, qo)] = ("adjacent", k)
    for (qn, qo) in ends_in.get(last, []):      # both pieces carry the same terminal node: overlap is the node
        if (qn, qo) != (pn, po) and last[0] in hlen:
            cand.setdefault((pn, po, qn, qo), ("shared_node", hlen[last[0]]))

kept = []
with open(f"{out}/links_report.tsv", "w") as r:
    r.write("from\tfrom_o\tto\tto_o\tkind\thpc_overlap\tbase_from\tbase_to\thpc_agree\texact_agree\tkept\tbase_overlap\n")
    for (pn, po, qn, qo), (kind, k) in sorted(cand.items()):
        a = oseq_end(pn, po); b = oseq_start(qn, qo)
        if k == 0:
            la = lb = ov = 0; agree = exact = True
        else:
            la, ha = runs_tail(a, k); lb, hb = runs_head(b, k)
            agree = bool(la and lb and ha == hb)
            exact = False; ov = lb
            if agree:   # homopolymers at the overlap's edges blur its base length by a few bases: take the exact match nearest the estimate
                mid = (la + lb) / 2
                for L in sorted(range(max(1, min(la, lb) - 30), max(la, lb) + 31), key=lambda x: abs(x - mid)):
                    if L <= len(a) and L <= len(b) and a[-L:] == b[:L]: ov = L; exact = True; break
        keep = agree and pn != qn
        r.write(f"{pn}\t{po}\t{qn}\t{qo}\t{kind}\t{k}\t{la if la is not None else 'NA'}\t{lb if lb is not None else 'NA'}\t{int(agree)}\t{int(exact)}\t{int(keep)}\t{ov}\n")
        if keep: kept.append((pn, po, qn, qo, ov))

# both directions, deduplicated
Lout = set(); seen = set()
for pn, po, qn, qo, ov in kept:
    key = min((pn, po, qn, qo), (qn, FLIP[qo], pn, FLIP[po]))
    if key in seen: continue
    seen.add(key)
    Lout.add((pn, po, qn, qo, ov)); Lout.add((qn, FLIP[qo], pn, FLIP[po], ov))
with open(f"{out}/pieces.gfa", "w") as o:
    o.write("H\tVN:Z:1.0\n")
    for pn in order: o.write(f"S\t{pn}\t*\tLN:i:{pieces[pn]['len']}\n")
    for pn, po, qn, qo, ov in sorted(Lout): o.write(f"L\t{pn}\t{po}\t{qn}\t{qo}\t{ov}M\n")

with open(f"{out}/pieces_map.tsv", "w") as o:
    o.write("piece\tcontig\tindex\tof\tlength\trukki_path\tassignment\tfirst_node\tlast_node\tnodes\n")
    for pn in order:
        p = pieces[pn]; nd = p["nodes"]
        o.write(f"{pn}\t{p['contig']}\t{p['idx']}\t{p['n']}\t{p['len']}\t{p['rk']}\t{p['asg']}\t{''.join(nd[0])}\t{''.join(nd[-1])}\t{len(nd)}\n")

with open(f"{out}/ends_report.tsv", "w") as o:
    o.write("piece\tend\tsuccessors\tto_piece_start\tto_piece_interior\tto_unused_node\tlinks_kept\n")
    used = {n for p in pieces.values() for n, _ in p["nodes"]}
    deg = collections.Counter((pn, po) for pn, po, *_ in Lout)
    for pn in order:
        for po in "+-":
            last = pieces[pn]["nodes"][-1] if po == "+" else (pieces[pn]["nodes"][0][0], FLIP[pieces[pn]["nodes"][0][1]])
            sc = succ.get(last, [])
            st = sum(1 for nx, _ in sc if ends_in.get(nx)); it = sum(1 for nx, _ in sc if not ends_in.get(nx) and nx[0] in interior)
            un = sum(1 for nx, _ in sc if nx[0] not in used)
            o.write(f"{pn}\t{po}\t{len(sc)}\t{st}\t{it}\t{un}\t{deg[(pn, po)]}\n")

nk = len(kept); nc = len(cand)
print(f"candidate piece-end links {nc}; kept (HPC ends agree) {nk}; GFA L lines {len(Lout)} (both directions)", file=sys.stderr)
