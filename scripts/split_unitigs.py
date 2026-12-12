#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Cut unitigs at D04 breaks marked inside (edits/chain_breaks.txt: chain position inside), so that a 2x core hifiasm collapsed
inside one unitig can be broken out as its own chain. break_chain.py breaks chains only between unitigs: after this script each
such position is a junction between two pieces of the unitig, and break_chain.py runs unchanged.

Pieces are named <unitig>a, <unitig>b, ... in the unitig's + direction and joined by 0M links (both directions), as in the
trial that split unitigs in the inputs (examples/README.md, D13 proposal 4.4). Links on the unitig's 5' end move to the first piece, on its 3' end to the last.
Every unitig-level file a later stage reads by unitig name is written again with the pieces in place of the unitig, so the
pieces behave as unitigs everywhere after D04:
  out/unitigs.fasta (+ .fai)     sequence
  out/unitigs.gfa                graph, with the 0M piece links
  out/unitigs_self.paf.gz        03_unitig_align/unitigs_self.paf.gz, alignments cut at the pieces with their cg CIGAR
  out/unitigs_vs_ref.paf.gz      03_unitig_align/unitigs_vs_ref.paf.gz, the same (when given)
  out/copy_number.tsv            04_copynumber/copy_number.tsv, piece depths from 04_copynumber/depth.windows.tsv
  out/depth.unitigs.tsv          04_copynumber/depth.unitigs.tsv, the same
  out/genes.tsv                  compleasm full_table_busco_format.tsv, each gene on the piece holding its midpoint (when given)
and, beside out/:
  cuts                           unitig, piece, start, end (0-based, half-open on the unitig), chain, chain position
  chains.agp                     the input AGP with pieces in place of cut unitigs (chain coordinates unchanged)
  breaks.txt                     the breaks, all at junctions now (the word inside dropped)
A position at a unitig end is already a junction and cuts nothing. With no inside rows the script writes nothing.
The CIGAR cut is exact in coordinates; the matching-base count of each cut alignment is scaled from the whole alignment,
and tags other than tp, de and cg are dropped.

Usage: split_unitigs.py breaks.txt chains.agp unitigs.fasta unitigs.gfa self.paf.gz copy_number.tsv depth.unitigs.tsv
         depth.windows.tsv out_dir cuts.tsv out_chains.agp out_breaks.txt --hap H [--refPaf F] [--genes F]
'''
import argparse, shutil, bisect, collections, gzip, os, re, sys
SUF = "abcdefghijklmnopqrstuvwxyz"

def read_breaks(path):
    '''(chain, position, inside) for every row, in file order'''
    out = []
    for l in open(path):
        if l[0] == "#" or not l.strip(): continue
        w = l.split(); out.append((w[0], int(w[1]), len(w) > 2 and w[2] == "inside", l.rstrip("\n")))
    return out

def read_agp(path):
    rows = collections.defaultdict(list); order = []
    for l in open(path):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t")
        if s[0] not in rows: order.append(s[0])
        rows[s[0]].append(s)
    return rows, order

def unitig_cut(rows, c, p):
    '''0-based boundary on the unitig under chain position p (1-based last base of the left part), or None at a junction'''
    for s in rows:
        if s[4] in "NU": continue
        a, b = int(s[1]), int(s[2])
        if a <= p < b:
            u1, u2 = int(s[6]), int(s[7]); k = p - a + 1     # bases of the row left of the cut
            return s[5], (u1 - 1 + k if s[8] == "+" else u2 - k)
        if p == b: return None
    sys.exit(f"{c}: position {p} is outside the chain")

def pieces(cuts, n, u):
    b = [0] + cuts + [n]
    if len(b) - 1 > len(SUF): sys.exit(f"{u}: more than {len(SUF)} pieces")
    return [(u + SUF[i], b[i], b[i + 1]) for i in range(len(b) - 1)]

def split_row(s, P):
    '''AGP W row s over a cut unitig with pieces P: rows over the pieces, in chain order'''
    u1, u2 = int(s[6]) - 1, int(s[7]); out = []
    for pn, a, b in P:
        x, y = max(u1, a), min(u2, b)
        if x < y: out.append((pn, x - a + 1, y - a, y - x))
    if s[8] == "-": out.reverse()
    res = []; pos = int(s[1])
    for pn, ps, pe, m in out:
        res.append([s[0], str(pos), str(pos + m - 1), "0", "W", pn, str(ps), str(pe), s[8]]); pos += m
    return res

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
def cut_paf(s, P):
    '''one PAF record (list of fields) cut where its query or target crosses a piece boundary; names and coordinates on the pieces'''
    q, ql, qs, qe, st, t, tl, ts, te = s[0], int(s[1]), int(s[2]), int(s[3]), s[4], s[5], int(s[6]), int(s[7]), int(s[8])
    if q not in P and t not in P: return [s]
    tags = {x[:2]: x for x in s[12:]}; cg = tags.get("cg")
    if cg is None: sys.exit(f"PAF record without cg: {q} {t}: cannot cut it exactly")
    qb = [b for _, _, b in P[q][:-1]] if q in P else []; tb = [b for _, _, b in P[t][:-1]] if t in P else []
    ops = [(int(n), o) for n, o in CIG.findall(cg[5:])]
    mtot = sum(n for n, o in ops if o in "M=X") or 1; ratio = int(s[9]) / mtot
    segs = []; cur = []
    qp = qs if st == "+" else qe; tp = ts                    # query position moves down on the - strand
    seg = [qp, tp]
    def qnext(x):                                            # distance along the query to the next boundary
        if not qb: return None
        if st == "+":
            i = bisect.bisect_right(qb, x); return qb[i] - x if i < len(qb) else None
        i = bisect.bisect_left(qb, x) - 1; return x - qb[i] if i >= 0 else None
    def tnext(x):
        if not tb: return None
        i = bisect.bisect_right(tb, x); return tb[i] - x if i < len(tb) else None
    def close():
        nonlocal cur, seg
        if cur: segs.append((seg[0], qp, seg[1], tp, cur))
        cur = []; seg = [qp, tp]
    for n, o in ops:
        while n:
            dq = qnext(qp) if o in "MI=X" else None; dt = tnext(tp) if o in "MD=X" else None
            room = min([d for d in (dq, dt) if d is not None] + [n])
            if room == 0: close(); continue
            cur.append((room, o)); n -= room
            if o in "MI=X": qp += room if st == "+" else -room
            if o in "MD=X": tp += room
            if (dq is not None and room == dq) or (dt is not None and room == dt): close()
    close()
    def place(name, a, b):
        if name not in P: return name, a, b, None
        for pn, x, y in P[name]:
            if x <= a and b <= y: return pn, a - x, b - x, y - x
        sys.exit(f"cut_paf: {name}:{a}-{b} crosses a piece boundary")
    out = []
    for q0, q1, t0, t1, c in segs:
        a, b = (q0, q1) if st == "+" else (q1, q0)
        qn, qa, qb_, qlen = place(q, a, b); tn, ta, tb_, tlen = place(t, t0, t1)
        blk = sum(n for n, _ in c); m = sum(n for n, o in c if o in "M=X")
        if not blk or not m: continue
        cs = "".join(f"{n}{o}" for n, o in c)
        out.append([qn, str(qlen if qlen is not None else ql), str(qa), str(qb_), st, tn, str(tlen if tlen is not None else tl),
                    str(ta), str(tb_), str(round(m * ratio)), str(blk), s[11]] + [tags[k] for k in ("tp", "de") if k in tags] + ["cg:Z:" + cs])
    return out

def lift_paf(src, dst, P):
    n = collections.Counter()
    with gzip.open(src, "rt") as fh, gzip.open(dst, "wt", compresslevel=1) as o:
        for l in fh:
            s = l.rstrip("\n").split("\t")
            r = cut_paf(s, P); n["in"] += 1; n["out"] += len(r); n["cut"] += r != [s]
            for x in r: o.write("\t".join(x) + "\n")
    return dict(n)

def end_piece(P, u, o, leaving):
    """the piece of unitig u at the end a GFA link uses (leaving u in orientation o, or entering it)"""
    if u not in P: return u
    first, last = P[u][0][0], P[u][-1][0]
    if leaving: return last if o == "+" else first
    return first if o == "+" else last

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "breaks agp fasta gfa selfPaf copyNumber depthUnitigs depthWindows outDir cuts outAgp outBreaks".split(): p.add_argument(x)
    p.add_argument("--hap", type=float, required=True); p.add_argument("--refPaf"); p.add_argument("--genes")
    p.add_argument("--minPiece", type=int, default=5000, help="shortest piece allowed (bp)"); a = p.parse_args()
    B = read_breaks(a.breaks); A, order = read_agp(a.agp)
    CUT = collections.defaultdict(set); where = []
    for c, pos, inside, line in B:
        if not inside: continue
        if c not in A: sys.exit(f"{c}: not in {a.agp}")
        r = unitig_cut(A[c], c, pos)
        if r is None: print(f"{c} {pos}: already a junction, nothing to cut"); continue
        CUT[r[0]].add(r[1]); where.append((r[0], r[1], c, pos))
    if not CUT: print("no inside breaks"); return
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fasta + ".fai")}
    P = {}
    for u, cs in CUT.items():
        bad = [x for x in cs if not 0 < x < L[u]]
        if bad: sys.exit(f"{u}: cut {bad} at or beyond an end")
        P[u] = pieces(sorted(cs), L[u], u)
    # refuse before writing anything: a piece name already taken, a piece too short, or a cut inside a graph overlap
    taken = sorted(pn for ps in P.values() for pn, _, _ in ps if pn in L)
    if taken: sys.exit(f"ERROR: piece names already used by unitigs: {' '.join(taken)}")
    short = [f"{pn} ({y - x} bp)" for ps in P.values() for pn, x, y in ps if y - x < a.minPiece]
    if short: sys.exit(f"ERROR: pieces under --minPiece {a.minPiece} bp: {', '.join(short)}. Move or remove the inside breaks that make them.")
    size = {pn: y - x for ps in P.values() for pn, x, y in ps}
    lost = []
    for l in open(a.gfa):
        if l[0] != "L": continue
        t = l.rstrip("\n").split("\t")
        if not (t[1] in P or t[3] in P) or not t[5][:-1].isdigit(): continue
        e1, e2 = end_piece(P, t[1], t[2], True), end_piece(P, t[3], t[4], False)
        if any(u in size and size[u] <= int(t[5][:-1]) for u in (e1, e2)): lost.append(f"{t[1]}{t[2]} {t[3]}{t[4]} {t[5]}")
    if lost:
        sys.exit("ERROR: these cuts lie inside graph overlaps: the piece at that end is no longer than the overlap, so the link would be lost: "
                 + "; ".join(sorted(set(lost))) + ". An overlap belongs to both haplotypes' unitigs: keep it with the core (hub_cores.py, kind "
                 "overlap) and take the cut out of chain_breaks.txt, or move it.")
    # written to .partial names and renamed at the end, the cut table last: it is what stage 06 checks before splitting again
    out_dir, cuts_f, agp_f, brk_f = a.outDir, a.cuts, a.outAgp, a.outBreaks
    a.outDir, a.cuts, a.outAgp, a.outBreaks = out_dir + ".partial", cuts_f + ".partial", agp_f + ".partial", brk_f + ".partial"
    shutil.rmtree(a.outDir, ignore_errors=True); os.makedirs(a.outDir)
    with open(a.cuts, "w") as o:                                    # one row per piece; chain and position for the cut on its right
        o.write("#unitig\tpiece\tstart\tend\tchain\tchain_position\n")
        at = {(u, x): (c, pos) for u, x, c, pos in where}
        for u, ps in P.items():
            for pn, s, e in ps:
                c, pos = at.get((u, e), (".", "."))
                o.write(f"{u}\t{pn}\t{s}\t{e}\t{c}\t{pos}\n")
    with open(a.outAgp, "w") as o:
        o.write("##agp-version 2.1\n")
        for c in order:
            k = 0
            for s in A[c]:
                for r in (split_row(s, P[s[5]]) if s[4] not in "NU" and s[5] in P else [s[:]]):
                    k += 1; r[3] = str(k); o.write("\t".join(r) + "\n")
    with open(a.outBreaks, "w") as o:
        for c, pos, inside, line in B:
            o.write(f"{c}\t{pos}\n" if inside else line + "\n")
    seq = {}; name = None
    with open(f"{a.outDir}/unitigs.fasta", "w") as o, open(f"{a.outDir}/unitigs.fasta.fai", "w") as fai:
        off = 0
        def emit(n, s):
            nonlocal off
            h = f">{n}\n"; o.write(h + s + "\n"); fai.write(f"{n}\t{len(s)}\t{off + len(h)}\t{max(len(s), 1)}\t{max(len(s), 1) + 1}\n")
            off += len(h) + len(s) + 1
        def flush():
            if name is None: return
            s = "".join(buf)
            if name in P:
                for pn, x, y in P[name]: emit(pn, s[x:y])
            else: emit(name, s)
        buf = []
        for l in open(a.fasta):
            if l[0] == ">": flush(); name = l[1:].split()[0]; buf = []
            else: buf.append(l.strip())
        flush()
    with open(f"{a.outDir}/unitigs.gfa", "w") as o:
        for l in open(a.gfa):
            s = l.rstrip("\n").split("\t")
            if s[0] == "S" and s[1] in P:
                full = s[2]
                for pn, x, y in P[s[1]]:
                    o.write("\t".join(["S", pn, full[x:y] if full != "*" else "*", f"LN:i:{y - x}"] + [t for t in s[3:] if not t.startswith("LN:i:")]) + "\n")
                for (x, _, _), (y, _, _) in zip(P[s[1]], P[s[1]][1:]):
                    o.write(f"L\t{x}\t+\t{y}\t+\t0M\nL\t{y}\t-\t{x}\t-\t0M\n")
            elif s[0] == "L" and (s[1] in P or s[3] in P):
                s[1] = end_piece(P, s[1], s[2], True); s[3] = end_piece(P, s[3], s[4], False)   # links within an overlap were refused above
                o.write("\t".join(s) + "\n")
            elif s[0] == "A" and s[1] in P:
                x = int(s[2])
                for pn, b0, b1 in P[s[1]]:
                    if b0 <= x < b1: s[1] = pn; s[2] = str(x - b0); break
                o.write("\t".join(s) + "\n")
            else: o.write(l)
    print("self alignments", lift_paf(a.selfPaf, f"{a.outDir}/unitigs_self.paf.gz", P))
    if a.refPaf and os.path.exists(a.refPaf): print("reference alignments", lift_paf(a.refPaf, f"{a.outDir}/unitigs_vs_ref.paf.gz", P))
    W = collections.defaultdict(list)                               # depth windows of the cut unitigs
    for l in open(a.depthWindows):
        s = l.split("\t")
        if l[0] != "#" and s[0] in P: W[s[0]].append((int(s[1]), int(s[2]), float(s[3]), float(s[4]), float(s[5])))
    def depth(u, x, y):
        '''length-weighted mean total, unique, secondary depth of unitig u over [x, y), and p10, p90 of total'''
        acc = [0.0, 0.0, 0.0]; n = 0; v = []
        for s, e, t, q, sec in W[u]:
            o = min(e, y) - max(s, x)
            if o > 0: acc[0] += t * o; acc[1] += q * o; acc[2] += sec * o; n += o; v.append(t)
        v.sort(); n = n or 1
        return [z / n for z in acc] + ([v[len(v) // 10], v[(9 * len(v)) // 10]] if v else [0.0, 0.0])
    for src, dst, kind in ((a.copyNumber, "copy_number.tsv", "cn"), (a.depthUnitigs, "depth.unitigs.tsv", "du")):
        with open(f"{a.outDir}/{dst}", "w") as o:
            for l in open(src):
                s = l.rstrip("\n").split("\t")
                if l[0] == "#" or s[0] not in P: o.write(l); continue
                for pn, x, y in P[s[0]]:
                    t, q, sec, p10, p90 = depth(s[0], x, y); r = s[:]; r[0] = pn; r[1] = str(y - x)
                    if kind == "cn": r[2], r[3], r[4], r[5] = f"{t:.1f}", f"{q:.1f}", f"{sec:.1f}", f"{t:.1f}"; r[6] = str(max(1, round(t / a.hap)))
                    else: r[2], r[3], r[4], r[5], r[6] = f"{t:.1f}", f"{q:.1f}", f"{sec:.1f}", f"{p10:.1f}", f"{p90:.1f}"
                    o.write("\t".join(r) + "\n")
    if a.genes and os.path.exists(a.genes):
        with open(f"{a.outDir}/genes.tsv", "w") as o:
            for l in open(a.genes):
                s = l.rstrip("\n").split("\t")
                if l[0] == "#" or len(s) < 5 or s[2] not in P: o.write(l); continue
                mid = (int(s[3]) + int(s[4])) // 2
                for pn, x, y in P[s[2]]:
                    if x <= mid < y: s[2] = pn; s[3] = str(max(1, int(s[3]) - x)); s[4] = str(min(y - x, int(s[4]) - x)); break
                o.write("\t".join(s) + "\n")
    shutil.rmtree(out_dir, ignore_errors=True); os.replace(a.outDir, out_dir)
    os.replace(a.outAgp, agp_f); os.replace(a.outBreaks, brk_f); os.replace(a.cuts, cuts_f)
    print("cut", {u: [(pn, y - x) for pn, x, y in ps] for u, ps in P.items()})

if __name__ == "__main__": main()
