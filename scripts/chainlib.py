# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Shared helpers: lift unitig coordinates through a chain AGP; sort keys for chains that survive renumbering.'''
import collections, gzip, os, re
def read_agp(path):
    '''unitig -> list of (chain, chain_start0, comp_start0, comp_end0_exclusive, strand)'''
    P = collections.defaultdict(list); L = {}
    for l in open(path):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t")
        L[s[0]] = max(L.get(s[0], 0), int(s[2]))
        if s[4] in ("U", "N"): continue
        P[s[5]].append((s[0], int(s[1]) - 1, int(s[6]) - 1, int(s[7]), s[8]))
    return P, L
def lift(P, u, x):
    '''unitig 0-based position -> (chain, position), or (None, None) outside the kept range'''
    for c, cs, a, b, st in P.get(u, ()):
        if a <= x < b: return c, (cs + x - a if st == "+" else cs + b - 1 - x)
    return None, None
def lift_strand(P, u, x):
    '''as lift, plus the unitig's strand in that chain: (chain, position, strand), or (None, None, None)'''
    for c, cs, a, b, st in P.get(u, ()):
        if a <= x < b: return c, (cs + x - a if st == "+" else cs + b - 1 - x), st
    return None, None, None
SC = re.compile(r"\d+S")
def one_base(cigar, seq):
    '''The base that is 9/10 or more of the aligned part of this read (SAM fields 6 and 10), or ''. Two-colour Illumina machines call a cluster without signal
    as G, and bwa lays such reads on the genome's few long runs of G, at MAPQ up to 5 where one run is the longest: thousands of Hi-C pairs
    in one place that join it to everything.'''
    if "S" in cigar:
        m = SC.match(cigar)
        if m: seq = seq[int(m.group()[:-1]):]
        if cigar[-1] == "S": seq = seq[:-int(re.split("[A-Z=]", cigar)[-2])]
    b = max("GCAT", key=seq.count)
    return b if seq and seq.count(b) >= 0.9 * len(seq) else ""
CG = re.compile(r"(\d+)([MIDNSHP=X])")
def clip_blocks(P, s):
    '''A unitig alignment (PAF fields, with cg:Z:) cut to the kept ranges of both unitigs, by walking its CIGAR, and lifted: one tuple per pair of
    placements it touches, (chain_a, start_a, end_a, chain_b, start_b, end_b, strand between the chains, placement index a, index b).
    Without a CIGAR nothing is cut: only an alignment inside both kept ranges is returned.'''
    q, qs, qe, sd, t, ts, te = s[0], int(s[2]), int(s[3]), s[4], s[5], int(s[7]), int(s[8]); cg = None; out = []
    for i, (c, cs, a, b, o1) in enumerate(P.get(q, ())):
        for j, (d, ds, u, v, o2) in enumerate(P.get(t, ())):
            if qs >= b or qe <= a or ts >= v or te <= u: continue
            if a <= qs and qe <= b and u <= ts and te <= v: x0, x1, y0, y1 = qs, qe, ts, te
            else:
                if cg is None: cg = [(int(n), op) for n, op in CG.findall(next((x[5:] for x in s[12:] if x.startswith("cg:Z:")), ""))]
                x0 = y0 = None; x1 = y1 = 0; x = qs if sd == "+" else qe; y = ts
                for n, op in cg:
                    if op in "M=X":
                        # offsets k in [0, n) whose query and target bases both lie in the kept ranges
                        lo, hi = (a - x, b - x) if sd == "+" else (x - b, x - a)
                        lo, hi = max(0, lo, u - y), min(n, hi, v - y)
                        if hi > lo:
                            q0, q1 = (x + lo, x + hi) if sd == "+" else (x - hi, x - lo)
                            if x0 is None: x0, x1, y0, y1 = q0, q1, y + lo, y + hi
                            else: x0, x1, y1 = min(x0, q0), max(x1, q1), y + hi
                    if op in "M=XI": x += n if sd == "+" else -n
                    if op in "M=XDN": y += n
                if x0 is None: continue
            A = (cs + x0 - a, cs + x1 - a) if o1 == "+" else (cs + b - x1, cs + b - x0)
            B = (ds + y0 - u, ds + y1 - u) if o2 == "+" else (ds + v - y1, ds + v - y0)
            out.append((c, *A, d, *B, sd if o1 == o2 else ("-" if sd == "+" else "+"), i, j))
    return out
class ChainDepth:
    '''Depth of the reads on the chains (stage 06, unitig_depth.py's windows), where each read lies once, asked for by unitig interval.'''
    def __init__(self, agp, windows):
        self.C, _ = read_agp(agp); self.W = collections.defaultdict(list)
        for l in open(windows):
            if l[0] != "#": s = l.split("\t"); self.W[s[0]].append((int(s[1]), int(s[2]), float(s[3])))
    def over(self, u, p0, p1):
        """(bp with a depth, their depths summed, {chain: bp}) over bases p0 to p1 of unitig u"""
        n = d = 0; ch = collections.Counter()
        for k, cs, g, h, o in self.C.get(u, ()):
            i, j = max(p0, g), min(p1, h)
            if i >= j: continue
            q0, q1 = (cs + i - g, cs + j - g) if o == "+" else (cs + h - j, cs + h - i); ch[k] += j - i
            for ws, we, w in self.W.get(k, ()):
                m = min(q1, we) - max(q0, ws)
                if m > 0: n += m; d += m * w
        return n, d, ch
def stable_key(parts, c):
    '''A sort key for chain c that renumbering chains does not change: its unitig names, sorted, then any copy suffix (.gNN).
    parts: base chain -> [(unitig, strand), ...] from the chain AGP. Ties broken by this key give the same choice when a re-run
    renumbers chains (connectors after a reset, say), which chain names would not.'''
    b, _, suf = c.partition(".g")
    return (tuple(sorted(u for u, _ in parts.get(b, ()))) or (b,), suf)
def stable_end(parts, e): return (stable_key(parts, e[:-1]), e[-1])
def stable_path(parts, p): return tuple(stable_end(parts, z) for z in p)
def gene_hits(table, P):
    '''compleasm full_table_busco_format.tsv on the unitigs -> [(gene, status, chain or None, chain position)], one row per copy
    (Single, Duplicated, Fragmented), each copy placed by its midpoint. P from read_agp. A copy on a unitig no chain kept
    (redundant or repeat) gets chain None.'''
    out = []
    for l in open(table):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t")
        if len(s) < 5 or s[1] not in ("Single", "Complete", "Duplicated", "Fragmented"): continue
        c, x = lift(P, s[2], (int(s[3]) + int(s[4])) // 2)
        out.append((s[0], s[1], c, x))
    return out
def read_windows(path):
    '''unitig_depth.py windows file -> chain -> [(start, end, total, unique)], sorted'''
    W = collections.defaultdict(list)
    for l in open(path):
        if l[0] == "#": continue
        s = l.split("\t"); W[s[0]].append((int(s[1]), int(s[2]), float(s[3]), float(s[4])))
    for v in W.values(): v.sort()
    return W
def read_cut_links(path):
    '''cut_links.py output -> set of frozenset((end, end)) by chain name: chain ends that meet at a unitig cut (an inside break). They join
    with nothing trimmed and carry no graph overlap, and reads across a flush cut are few, so a reader that wants graph links tests these too.'''
    S = set()
    if path:
        for l in open(path):
            if l[0] != "#" and l.strip(): S.add(frozenset(l.split("\t")[:2]))
    return S
def is_cut(x, y, cut):
    '''ends x, y (chain or shared copy chain.gNN, with orientation) meet at a unitig cut'''
    b = lambda e: e[:-1].split(".g")[0] + e[-1]
    return bool(cut) and frozenset((b(x), b(y))) in cut
class UnitigCuts:
    '''12_broken/unitig_cuts.tsv (split_unitigs.py): from a unitig to the pieces D04 cut it into, and back. The files of stages 02-05 name the
    unitig, those of stage 06 and later its pieces. Without the file nothing was cut, and every name stands for itself.
    An end is a name and a strand, "u+" the 3' end and "u-" the 5' end.'''
    def __init__(self, path):
        self.size = {}; self.of = {}; self.outer = {}                # piece -> length; piece -> (unitig, start); unitig end -> piece end
        rows = collections.defaultdict(list)
        if os.path.exists(path):
            for l in open(path):
                if l[0] != "#" and l.strip(): u, piece, s, e = l.split("\t")[:4]; rows[u].append((int(s), int(e), piece))
        for u, v in rows.items():
            v.sort(); self.outer[u + "-"] = v[0][2] + "-"; self.outer[u + "+"] = v[-1][2] + "+"
            for s, e, piece in v: self.size[piece] = e - s; self.of[piece] = (u, s)
        self.whole = {p: u for u, p in self.outer.items()}           # an end at a cut is no unitig's end, so it stays the piece's
    def to_piece(self, end): return self.outer.get(end, end)
    def to_unitig(self, end): return self.whole.get(end, end)
    def position(self, name, x):
        '''base x of a piece, as a base of its unitig'''
        return x + self.of[name][1] if name in self.of else x
def core_units(names, broken, cores, cut=()):
    '''Units of pieces of chains broken around collapsed cores: each core piece with the pieces next to it, by piece order (break_chain.py
    names the pieces of chainNNNN chainNNNN, chainNNNNb, chainNNNNc, ... along the chain) or across a unitig cut (cut: read_cut_links).
    A piece reaches a unit only through a core's edge: in x1 | x1b (core) | x1c | misjoin | x1d, x1d is in no unit, since the break
    before it undid a misjoin and x1d may be another chromosome. Two cores share a unit when one piece lies between them. A core with
    no piece next to it (a chain shared whole, never broken) is in no unit.
    names: piece names (the chain lengths' keys); broken: chains named in breaks.txt; cores: the core pieces, as a set (a whole core:
    either end) or a dict piece -> the ends, "L" and/or "R" in the piece's + direction, where its core reaches the piece's end (a core
    still inside a piece with its arms joins a neighbour only on that side: in x1 (core at its left end) | misjoin | x1b, x1b is in no unit).
    -> {piece: unit}, a unit named by one of its pieces; pieces in no unit are left out.'''
    SUF = "bcdefghijklmnopqrstuvwxyz"
    names = set(names); edges = []   # (piece, its end, piece, its end): the two ends that meet
    side = cores if isinstance(cores, dict) else {x: {"L", "R"} for x in cores}
    by = collections.defaultdict(list)
    for x in names:
        b = x.rstrip(SUF)
        if b in broken and len(x) - len(b) <= 1: by[b].append((SUF.index(x[-1]) + 1 if x != b else 0, x))
    for ps in by.values():
        ps.sort(); edges += [(x, "R", y, "L") for (i, x), (j, y) in zip(ps, ps[1:]) if j == i + 1]
    for e in cut:
        (x, ex), (y, ey) = [(z[:-1], "R" if z[-1] == "+" else "L") for z in sorted(e)]
        if x in names and y in names: edges.append((x, ex, y, ey))
    par = {}
    def root(x):
        while par.get(x, x) != x: x = par[x]
        return x
    for x, ex, y, ey in edges:
        if ex in side.get(x, ()) or ey in side.get(y, ()):
            par.setdefault(x, x); par.setdefault(y, y); par[root(x)] = root(y)
    return {x: root(x) for x in par}
def core_runs(wins, lo, minRun, gap=2, dip=0.85):
    '''Runs of adjacent windows whose unique-read depth (MAPQ >= 20 reads) is >= lo, at least minRun bp long:
    the core of a collapsed hub, where both haplotypes' reads land and all of them are unique. -> [(start, end, median unique, median total)].
    Up to gap windows in a row inside a run may dip to dip x lo (1.31 x haploid, still nearer 2x than 1x): one such window cut 292's chain0012 hub into
    three cores with breaks between them. A dip never starts or ends a run.
    Total depth alone misses these: the hub's arms read 1x with reads that are MAPQ 0, which pulls the chain's median below the shared class.'''
    runs, cur, low = [], None, []
    for a, b, t, u in wins:
        if cur and a != (low[-1][1] if low else cur[1]): cur, low = None, []
        if u >= lo and cur: cur[1] = b; cur[2] += [w[2] for w in low] + [u]; cur[3] += [w[3] for w in low] + [t]; low = []
        elif u >= lo: cur = [a, b, [u], [t]]; runs.append(cur)
        elif cur and len(low) < gap and u >= dip * lo: low.append((a, b, u, t))
        else: cur, low = None, []
    med = lambda v: sorted(v)[len(v) // 2]
    return [(a, b, med(us), med(ts)) for a, b, us, ts in runs if b - a >= minRun]
def first_undecided(tops, decided):
    '''tops: [((reads, hic), solution), ...] in preference order. The first solution that no other decides against, where reads the same
    on both sides cancel (the comparison is then on Hi-C alone) and otherwise reads + Hi-C are compared. Against one with the same reads only
    the most Hi-C matters; against the rest only the most reads + Hi-C. The solution with the most reads + Hi-C is never decided against.'''
    mh, mt = {}, {}
    for (r, h), _ in tops: mh[r] = max(mh.get(r, h), h); mt[r] = max(mt.get(r, r + h), r + h)
    def beaten(r, h): return decided(mh[r], h) or any(decided(v, r + h) for r2, v in mt.items() if r2 != r)
    return next(t for (r, h), t in tops if not beaten(r, h))
def gfa_overlap(cig):
    '''GFA L-line overlap CIGAR -> bp of the link's overlap on the segment entered: M, I, S, = and X consume it. hifiasm writes one op
    ("12345M"); other assemblers can write several ("10M1I5M"), which int(cig[:-1]) misreads. "*" (no overlap given) -> 0.'''
    cig = cig.strip()
    if cig in ("*", ""): return 0
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cig) if op in "MIS=X")
FLIP = {"+": "-", "-": "+"}
def overlap_sides(cig):
    '''GFA L-line overlap CIGAR -> bp of the overlap on the segment left, and on the one entered. hifiasm writes one number, measured on the
    segment left, and a second line for the way back with the other segment's: the two differ where one side has an indel in the overlap.'''
    n = gfa_overlap(cig); return (sum(int(k) for k, op in re.findall(r"(\d+)([MIDNSHP=X])", cig) if op in "MDN=X") if n else 0), n
TIP = 1000
def cut_reach(n): return max(300, n // 100)                          # bp that an overlap's length may be off
def overlap_cut(tip, y, n, fit=False):
    '''How many bases to take off the start of y, which follows a piece ending in tip and overlaps it by about n bp: up to the base where tip
    (its last TIP bp) ends in y with the fewest differences, so that y goes on with the very next base. The graph's length n stands if the tip ends
    there, or if y (at least n + cut_reach(n) bp, or all there is) has no place within cut_reach(n) that fits the tip at 98% and better than n does by as many
    differences as the two are bases apart (20 at most). So in a tandem repeat or a run of one base, where several places fit alike, n stands, and else the place nearest to n.
    An indel of over 20 bp inside the tip, or an n longer than a short overlap, keeps the whole tip from fitting anywhere. Then its last 300 bp are tried, and its last 100, at
    places where the whole tip differs by no more than that one indel, and by less than unrelated sequence before those last bases would (half of them; two fifths is the limit): a far shift
    would allow that much, and a short repeat could then take the edge. With fit, also the differences of the tip there (None if no length of it fits, or it is too short to compare).'''
    r = cut_reach(n); whole = None
    for m in sorted({min(TIP, n, len(tip)), 300, 100}, reverse=True) if 0 < n <= len(y) else ():
        t = tip[-m:].upper(); lo = max(0, n - m - r); w = y[lo:n + r].upper()
        if m < 100 or m > min(n, len(tip)): continue
        if w[n - m - lo:n - lo] == t: return (n, 0) if fit else n
        peq = {c: int("".join("1" if x == c else "0" for x in t[::-1]), 2) for c in set(t)}
        mask = (1 << m) - 1; top = 1 << (m - 1); pv, mv, score = mask, 0, m; D = {}      # Myers 1999, t against every end in w, its start free
        for i, c in enumerate(w, lo + 1):
            eq = peq.get(c, 0); xv = eq | mv; xh = (((eq & pv) + pv) ^ pv) | eq
            ph = mv | (~(xh | pv) & mask); mh = pv & xh; score += 1 if ph & top else -1 if mh & top else 0
            ph = (ph << 1) & mask; mh = (mh << 1) & mask; pv = mh | (~(xv | ph) & mask); mv = ph & xv
            if i >= n - r: D[i] = score
        whole = whole or (D, m // 50, m); p = min(D, key=lambda i: (D[i], abs(i - n), i))
        if D[p] > m // 50: continue
        if D[n] - D[p] < min(abs(p - n), 20): p = n
        if D[p] <= m // 50 and (p == n or whole[0][p] <= whole[1] + min(abs(p - n), max(whole[2] - p, 2 * (whole[2] - m) // 5))): return (p, D[p]) if fit else p
    return (n, None) if fit else n
def link_ends(gfa):
    '''L lines of a GFA -> [frozenset of the two (unitig, end) that meet], in order; end "+" is the 3' end'''
    out = []
    for l in open(gfa):
        if l[0] == "L": s = l.rstrip("\n").split("\t"); out.append(frozenset(((s[1], s[2]), (s[3], FLIP[s[4]]))))
    return out
def graph_ends(links, inferred):
    '''The pairs of ends that the assembly graph links: stage 04's links.gfa is the graph's links followed by its own dovetails.gfa'''
    a, n = link_ends(links), len(link_ends(inferred)); return set(a[:len(a) - n])
def join_ends(left, right):
    '''The two ends that meet where a chain goes from left to right, both named with their strand'''
    return frozenset(((left[:-1], left[-1]), (right[:-1], FLIP[right[-1]])))
def end_overlaps(gfa):
    '''(unitig, end) -> longest overlap of any GFA link at that end; end "+" is the 3' end, "-" the 5' end'''
    ov = collections.defaultdict(int)
    for l in open(gfa):
        if l[0] != "L": continue
        s = l.rstrip("\n").split("\t"); o = gfa_overlap(s[5])
        k = (s[1], s[2]); ov[k] = max(ov[k], o); k = (s[3], FLIP[s[4]]); ov[k] = max(ov[k], o)
    return ov
def chain_interior(parts, L, ov, chains):
    '''chain -> (start, end) of its sequence outside graph overlaps at both ends. parts: chain -> [(unitig, strand), ...] in order'''
    iv = {}
    for c in chains:
        if not parts.get(c): continue
        u, o = parts[c][-1]; right = ov[(u, o)]
        u, o = parts[c][0]; left = ov[(u, FLIP[o])]
        iv[c] = (left, L[c] - right)
    return iv
def interior_cover(paf, iv, q20=False):
    '''bp of primary alignment inside each chain's interior (iv from chain_interior); with q20, also bp from MAPQ >= 20 alignments'''
    cov, q = collections.Counter(), collections.Counter()
    for l in gzip.open(paf, "rt"):
        s = l.split("\t", 12); c = s[5]
        if c not in iv or "tp:A:P" not in l: continue
        lo, hi = max(iv[c][0], int(s[7])), min(iv[c][1], int(s[8]))
        if hi > lo:
            cov[c] += hi - lo
            if int(s[11]) >= 20: q[c] += hi - lo
    return (cov, q) if q20 else cov
def utg_resolver(agp):
    '''A function that turns "utg:<unitig>[.gNN][+|-]" into the name of the chain holding that unitig in this AGP, keeping any copy
    suffix; an end sign is the end the unitig's own end faces, so it survives a chain written the other way round. Other names pass
    unchanged. Chain numbers change with any change upstream (TRAPS T16); a unitig name does not, so an edit written this way can be
    carried across a reset. Stops on a unitig in no chain or in more than one.'''
    where = collections.defaultdict(list)
    for l in open(agp):
        if l[0] == "#": continue
        s = l.rstrip("\n").split("\t")
        if s[4] not in "NU": where[s[5]].append((s[0], s[8]))
    def res(tok):
        m = re.fullmatch(r"utg:(.+?)((?:\.g\d+)?)([+-]?)", tok)
        if not m: return tok
        u, suf, end = m.groups(); w = where.get(u, [])
        if len({c for c, _ in w}) != 1:
            raise SystemExit(f"{tok}: unitig {u} is in {len({c for c, _ in w})} chains of {agp}" + (f" ({', '.join(sorted({c for c, _ in w}))})" if w else ""))
        c, st = w[0]
        return c + suf + (end if not end or st == "+" else FLIP[end])
    return res
