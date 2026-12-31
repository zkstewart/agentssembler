#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Reads across a gap: shared by readfill.py (stages 12 and 13), gap_consensus.py (a fill made by hand) and apply_manual_fills.py (stage 14). Not run by itself.

place(): one place per read across BOTH flanks. A read is aligned to each flank, keeping every alignment a repeat allows. A pair of alignments (one
that reaches the end of the left flank, one that starts at the start of the right one) is a reading of the gap: so many bases between the flanks, or an
overlap of so many. Its cost is what the read then leaves unexplained: differences from both flanks (an overlap has to match both), and read left over
where the flank goes on. The cheapest reading wins if every reading of another length costs >= MARGIN more; otherwise the read does not tell the length. Nor does it
where the flank is a tandem repeat of near-identical units and the read is too short to hold one unit more.
sort_haplotypes(): which reads are of the haplotype written in the flanks, from single-base differences in the flanks only, never from the gap itself.
unproved(): why a closed gap may still lack sequence. A length is proved by reads anchored on both sides in sequence that stands once near the gap, or that tell the copies of the join apart;
and by all reads near the gap, crossing or not, holding nothing that the closed sequence lacks (reads_against), and no homolog having more there that the reads do not rule out (longer_homolog).
consensus(): majority of the reads per column, on the medoid read, repeated on its own result until it stands still.
'''
import os, re, bisect, statistics, subprocess, collections, threading

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]
LAln = collections.namedtuple("LAln", "q qs qe strand t ts te cigar")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
MARGIN = 20        # edits (or bases left over) by which one reading of a read must beat every other, beyond the scatter of the read's errors
# where a satellite is aligned to itself, seeds of over 100 copies cost most of the time and tell nothing apart (a sixth of the time, the same best alignments)
LOCAL = ("--max-chain-iter", "1000", "-U", "50,100")
MAX_TRIM = 2000    # default of --maxTrim
SHORT = 1000       # an anchor this long can speak against a reading, not for one
PROOF = {"corrected": 3, "raw": 5}     # reads that have to show how many units a repeat over the join has: the same for readfill.py and gap_consensus.py, whatever --minReads says
CROSS = 3          # reads that have to cross a whole copy of what stands on both sides of the join, or none could show that it stands there a third time
STRAY = 2000       # bases of a read that the closed sequence does not hold, from which on the read is against it
TIP = 5000         # so near the next gap or the scaffold's end reads often stop matching: that is the matter of the other gap, unless it is so on both sides
MOST = 500000      # the longest stretch that a homolog may have more at the join: further on it is another place
NEAR = 60000       # how far from the join that counts: stage 13 has the reads this far, and a missing stretch of up to twice this has an end within it
MIN_PASS = 500     # bases a read must have beyond each end of an overlap, or it does not show the overlap's length

Aln = collections.namedtuple("Aln", "q ql qs qe strand t tl ts te mapq oqs oqe")

def parse_paf(line):
    s = line.split("\t", 12)
    ql, qs, qe = int(s[1]), int(s[2]), int(s[3])
    # oriented query coordinates: positions on the read as it runs along the target's + strand
    oqs, oqe = (qs, qe) if s[4] == "+" else (ql - qe, ql - qs)
    return Aln(s[0], ql, qs, qe, s[4], s[5], int(s[6]), int(s[7]), int(s[8]), int(s[11]), oqs, oqe)

def crossing(xs, sc, g0, g1, slack=1000, minAnchor=5000, maxOverlap=50000):
    '''alignments xs of one read, and the gap [g0, g1) of scaffold sc: -> (those that hold its left edge, those that hold its right edge, (strand, MAPQ) of the best pair in order, or None)'''
    L = [ x for x in xs if x.t == sc and x.te >= g0 - slack and x.ts <= g0 - minAnchor ]
    R = [ x for x in xs if x.t == sc and x.ts <= g1 + slack and x.te >= g1 + minAnchor ]
    best = None
    for l in L:
        for r in R:
            if l.strand != r.strand: continue
            if l is r or -maxOverlap <= r.oqs - l.oqe <= 10**6:
                mq = min(l.mapq, r.mapq)
                if best is None or mq > best[1]: best = (l.strand, mq)
    return L, R, best

class Fasta:
    '''random access through the .fai'''
    def __init__(self, fasta):
        self.f = open(fasta, "rb"); self.idx = {}
        for l in open(fasta + ".fai"):
            s = l.split("\t"); self.idx[s[0]] = (int(s[1]), int(s[2]), int(s[3]), int(s[4]))
    def get(self, name, start=0, end=None): # 0-based half-open
        ln, off, lb, by = self.idx[name]
        start = max(0, start); end = ln if end is None else min(ln, end)
        if end <= start: return ""
        a = off + (start // lb) * by + start % lb
        b = off + (end // lb) * by + end % lb
        return os.pread(self.f.fileno(), b - a, a).decode().replace("\n", "").replace("\r", "").upper()

def run_minimap2(mm2, preset, ref, qry, extra=()):
    out = subprocess.run([mm2, "-x", preset, "-c", "-t", "1", "--secondary=no", *extra, ref, qry],
                         capture_output=True, text=True, check=True).stdout
    alns = []
    for l in out.splitlines():
        s = l.split("\t")
        cg = next(x[5:] for x in s[12:] if x.startswith("cg:Z:"))
        alns.append(LAln(s[0], int(s[2]), int(s[3]), s[4], s[5], int(s[7]), int(s[8]),
                         [ (int(n), op) for n, op in CIG.findall(cg) ]))
    return alns

def q_at(a, t):
    '''query position at the reference boundary t (bases [ts, t) of the reference lie before it)'''
    qp, tp = a.qs, a.ts
    if t <= tp: return qp - (tp - t)
    for n, op in a.cigar:
        if op in "M=X":
            if tp + n >= t: return qp + (t - tp)
            qp += n; tp += n
        elif op in "DN":
            if tp + n >= t: return qp
            tp += n
        elif op == "I": qp += n
    return qp + (t - tp)

def t_at(a, q):
    '''reference position at the query boundary q'''
    qp, tp = a.qs, a.ts
    if q <= qp: return tp - (qp - q)
    for n, op in a.cigar:
        if op in "M=X":
            if qp + n >= q: return tp + (q - qp)
            qp += n; tp += n
        elif op in "DN": tp += n
        elif op == "I":
            if qp + n >= q: return tp
            qp += n
    return tp + (q - qp)

def max_indel(a, t0, t1):
    '''largest indel of alignment a within reference interval [t0, t1)'''
    tp, m = a.ts, 0
    for n, op in a.cigar:
        if op in "M=X": tp += n
        elif op in "DN":
            if tp < t1 and tp + n > t0: m = max(m, n)
            tp += n
        elif op == "I" and t0 <= tp <= t1: m = max(m, n)
    return m

def edit_distance(a, b):
    '''Exact edit distance of two whole sequences (Myers 1999, on Python integers of len(a) bits): 3 kb in milliseconds, 50 kb in about a second'''
    if a == b: return 0
    m = len(a)
    if not m or not b: return max(m, len(b))
    r = a[::-1]; peq = { c: int("".join("1" if x == c else "0" for x in r), 2) for c in set(a) }
    mask = (1 << m) - 1; top = 1 << (m - 1); pv, mv, score = mask, 0, m
    for c in b:
        eq = peq.get(c, 0); xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask); mh = pv & xh
        if ph & top: score += 1
        elif mh & top: score -= 1
        ph = ((ph << 1) | 1) & mask; mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask); mv = ph & xv
    return score

def pieces_of(a, n=100, least=500):
    '''alignment a, and its parts between indels of >= n bp: minimap2 joins a stretch of the gap that looks like the flank to the flank's own alignment, over kilobases'''
    cut = [ i for i, (k, op) in enumerate(a.cigar) if op in "ID" and k >= n ]
    if not cut: return [a]
    out, q, t, i0 = [a], a.qs, a.ts, 0; q0, t0 = q, t
    for i, (k, op) in enumerate(a.cigar + [(n, "I")]):
        if op in "ID" and k >= n:
            if q - q0 >= least: out.append(a._replace(qs=q0, qe=q, ts=t0, te=t, cigar=a.cigar[i0:i]))
            q0, t0, i0 = q + k * (op == "I"), t + k * (op == "D"), i + 1
        q += k * (op in "=XMI"); t += k * (op in "=XMD")
    return out

def edits(a):
    '''differences of an --eqx alignment; one long indel counts at most 100'''
    return sum(n if op == "X" else min(n, 100) for n, op in a.cigar if op in "XID")

# d: bases of the read between the flanks; negative, the flanks overlap by that many. aL, aR: bases of the read on each flank, cL, cR: the cost of each
Reading = collections.namedtuple("Reading", "cost d L R aL aR cL cR")

def readings(ql, As, LL, LR, maxTrim, maxOverlap, minAnchor):
    '''every reading of one read, cheapest first. As: its alignments to the left (t L) and right (t R) flank, of LL and LR bp'''
    # the read's own error rate, from its best alignment. Bases that a reading does not compare with a flank (between the flanks, or past the end of one) are charged at
    # this rate: without that, a noisy read would favour the reading that explains least of it. Bases of an overlap are compared twice, and get it back.
    out = []; e = min((edits(x) / (x.qe - x.qs) for x in As if x.qe - x.qs >= 3000), default=0)
    Ls = [ (x, q_at(x, LL), edits(x) + min(x.qs, x.ts) + LL - x.te) for x in As if x.t == "L" and x.te >= LL - maxTrim ]
    Rs = [ (x, q_at(x, 0), edits(x) + min(ql - x.qe, LR - x.te) + x.ts) for x in As if x.t == "R" and x.ts <= maxTrim ]
    for l, qa, cl in Ls:
        for r, qb, cr in Rs:
            d = qb - qa
            if qa < minAnchor or ql - qb < minAnchor or d < -maxOverlap: continue
            if d < 0 and (qb < MIN_PASS or ql - qa < MIN_PASS): continue
            out.append(Reading(cl + cr + e * (ql - (l.qe - l.qs) - (r.qe - r.qs)), d, l, r, qa, ql - qb, cl, cr))
    return sorted(out, key=lambda x: (x.cost, abs(x.d))), e

def same_d(x, y): return abs(x - y) <= max(50, 0.01 * abs(y))

def say_lengths(ds):
    '''what each read puts between the flanks, for a note: like lengths together, most reads first. Lengths that lie a unit apart are an array's'''
    out = []
    for d in sorted(ds):
        if out and same_d(d, out[-1][0]): out[-1].append(d)
        else: out.append([d])
    out.sort(key=lambda v: -len(v)); say = [ f"{f'an overlap of {-m}' if m < 0 else m} ({len(v)})" for v in out for m in [statistics.median_low(v)] ]
    return ", ".join(say[:6]) + (f" and {len(say) - 6} more lengths" if len(say) > 6 else "")

def far_ends(rseq, Lw, Rw, mm2, preset, tmp, maxTrim, threads=1):
    '''For a trim longer than the default (--maxTrim over MAX_TRIM), asked for by hand: where most reads leave the left flank and enter the right one, where that is further than MAX_TRIM
    from the gap: (bp to take off the left flank, bp off the right, reads that agree on both within 500 bp). A read's part on each flank is the pair of alignments that explains most of it.'''
    f, g = os.path.join(tmp, "far.fa"), os.path.join(tmp, "reads.fa"); open(f, "w").write(f">L\n{Lw}\n>R\n{Rw}\n"); open(g, "w").write("".join(f">{q}\n{s}\n" for q, s in rseq.items())); al = collections.defaultdict(list)
    for x in run_minimap2(mm2, preset, f, g, ("--secondary=yes", "-N", "20", "-p", "0.1", *LOCAL, "-t", str(threads))):
        if x.strand == "+" and x.qe - x.qs >= SHORT: al[x.q].append(x)
    P = []
    for v in al.values():
        c = [ (min(r.qe, len(Rw) + r.qs - r.ts) - l.qs - abs(r.qs - l.qe), len(Lw) - l.te, r.ts) for l in v for r in v if l.t == "L" and r.t == "R" and l.qs < r.qs and l.qe < r.qe and len(Lw) - l.te <= maxTrim and r.ts <= maxTrim ]
        if c: P.append(max(c)[1:])
    if not P: return 0, 0, 0
    near = lambda p: [ x for x in P if abs(x[0] - p[0]) <= 500 and abs(x[1] - p[1]) <= 500 ]
    v = near(max(P, key=lambda p: len(near(p)))); cut = [ statistics.median_low(x) for x in zip(*v) ]
    return (*(x if x > MAX_TRIM else 0 for x in cut), len(v)) if 2 * len(v) > len(rseq) else (0, 0, len(v))

def self_copies(Lw, Rw, mm2, preset, tmp):
    '''how far from the gap each flank repeats its last (first) 5 kb at >= 98%: ([bp into the left flank], [bp into the right one])'''
    f, g = os.path.join(tmp, "self.fa"), os.path.join(tmp, "end.fa"); out = []
    for w, end in ((Lw, Lw[-5000:]), (Rw, Rw[:5000])):
        open(f, "w").write(f">F\n{w}\n"); open(g, "w").write(f">E\n{end}\n"); S = set()
        for x in run_minimap2(mm2, preset, f, g, ("--secondary=yes", "-N", "100", "-p", "0.5", "--eqx", *LOCAL, "--q-occ-frac", "0")):
            d = len(w) - x.te - (len(end) - x.qe) if w is Lw else x.ts - x.qs
            if x.strand == "+" and d >= 100 and x.qe - x.qs >= 0.95 * len(end) and edits(x) <= 0.02 * len(end): S.add(d)
        out.append(sorted(S))
    return out

def blind(v, margin, copies, Lw, Rw, minAnchor, seen):
    '''A read too short to tell reading v from one more unit of a tandem repeat: a flank repeats itself s bp on, over all that the read holds of it and with
    fewer differences than the margin, and the read does not reach far enough past the gap for the longer reading to be tried.'''
    for side, w, a in (("L", Lw, v.aL), ("R", Rw, v.aR)):
        for s in copies[side == "R"]:
            n = min(a, len(w) - s, 20000) // 500 * 500
            if a - s >= minAnchor or n < 1000: continue
            if (side, s, n) not in seen: seen[(side, s, n)] = edit_distance(w[len(w) - s - n:len(w) - s], w[len(w) - n:]) if side == "L" else edit_distance(w[s:s + n], w[:n])
            if seen[(side, s, n)] < margin(s): return True
    return False

def place(rseq, Lw, Rw, mm2, preset, tmp, maxTrim=2000, maxOverlap=50000, minAnchor=5000, threads=1):
    '''rseq: {read: sequence, written along the scaffold}. -> ({read: Reading}, reads whose length is clear, reads that fit several lengths,
    reads with an alignment to both flanks but no reading: {read: (left flank not reached, right flank not reached)},
    reads that belong elsewhere: the best reading leaves over 5% of the read unexplained, beyond its own error rate)'''
    lf, rf, qf = (os.path.join(tmp, x) for x in ("L.fa", "R.fa", "reads.fa"))
    open(lf, "w").write(f">L\n{Lw}\n"); open(rf, "w").write(f">R\n{Rw}\n")
    with open(qf, "w") as fh:
        for q, s in rseq.items(): fh.write(f">{q}\n{s}\n")
    # each flank on its own: where the flanks overlap, a joint reference would give the overlapping read stretch to only one of them.
    # Secondary alignments too: in a repeat the right place of a read's far part can rank under a longer, worse alignment of its near part.
    # --q-occ-frac 0: by default minimap2 drops seeds that are frequent in the read too, which is every seed of an exact repeat.
    al = collections.defaultdict(list)
    for f in (lf, rf):
        for x in run_minimap2(mm2, preset, f, qf, ("--secondary=yes", "-N", "50", "-p", "0.02", "--eqx", *LOCAL, "--q-occ-frac", "0", "-t", str(threads))):
            if x.strand == "+": al[x.q] += pieces_of(x)
    best, clear, vague, off, alien = {}, set(), {}, {}, set(); copies = self_copies(Lw, Rw, mm2, preset, tmp); seen = {}
    for q, As in al.items():
        V, e = readings(len(rseq[q]), As, len(Lw), len(Rw), maxTrim, maxOverlap, 0.9 * minAnchor)
        if not V:
            l = [ len(Lw) - x.te for x in As if x.t == "L" ]; r = [ x.ts for x in As if x.t == "R" ]
            if l and r: off[q] = (min(l), min(r))
            continue
        if V[0].cost > (e + 0.05) * len(rseq[q]): alien.add(q); continue
        margin = lambda d: MARGIN + 4 * (e * d) ** 0.5     # beyond the scatter of the read's errors over d bases
        best[q] = V[0]; near = [ v for v in V if v.cost < V[0].cost + margin(abs(v.d - V[0].d)) and not same_d(v.d, V[0].d) ]
        # the same with one anchor short, if that anchor fits as well as the read's own errors allow: a tandem unit more or less, which leaves the read no room for more
        near += [ v for v in readings(len(rseq[q]), As, len(Lw), len(Rw), maxTrim, maxOverlap, SHORT)[0] if min(v.aL, v.aR) < 0.9 * minAnchor and max(v.aL, v.aR) >= 0.9 * minAnchor
                  and not same_d(v.d, V[0].d) and v.cost < V[0].cost + margin(abs(v.d - V[0].d)) and (v.cL <= 2 * e * v.aL + 3 if v.aL < v.aR else v.cR <= 2 * e * v.aR + 3) ]
        if near or blind(V[0], margin, copies, Lw, Rw, 0.9 * minAnchor, seen): vague[q] = [V[0]] + near
        else: clear.add(q)
    # a read that fits several lengths goes with the reads that know, if one of its lengths is theirs; it is no vote
    if clear and vague:
        m = statistics.median_low(best[q].d for q in clear)
        for q, vs in vague.items(): best[q] = min(vs, key=lambda v: abs(v.d - m))
    return best, clear, set(vague), off, alien

def snvs(a, t0, t1, seq):
    '''-> (first and last flank base of an --eqx alignment inside [t0, t1), {flank position: base of the read} where they differ)'''
    qp, tp, d = a.qs, a.ts, {}
    for n, op in a.cigar:
        if op == "X":
            for k in range(n):
                if t0 <= tp + k < t1: d[tp + k] = seq[qp + k]
        if op in "=X": qp += n; tp += n
        elif op == "D": tp += n
        elif op == "I": qp += n
    return max(t0, a.ts), min(t1, a.te), d

# this: reads of the haplotype written in the flanks; other: reads that differ from them; unclear: reads that cover too few sites to say. sites: what they were sorted by (0:
# nothing was sorted). shared: flank bases where >= 2 reads have one other base, sorted by or not. doubt: why the reads are not those of the flanks, or None.
# switch: that reads of two haplotypes cross and each fits one flank only, or None; nothing is sorted then. oneside: that all reads fit one flank and differ from the other, or None.
# Both come from a join of two haplotypes, or from a flank that both share and that is written with the bases of one (then the join is right)
Sorted = collections.namedtuple("Sorted", "this other unclear sites shared doubt switch oneside")
DOUBT = 0.0005     # shared differences per base of flank: well over the errors of a unitig (0 to 0.0002 at the closures of three citrus builds), and under two haplotypes 0.1% apart

def sort_haplotypes(place_, rseq, strand, cutL, cutR, minSites=3):
    '''Reads that cross one gap, by haplotype, from the flanks alone: -> Sorted.
    A site is a flank base where >= 2 reads, and >= 15%, have the flank's base and as many one other base (fewer do not stop a vote of 75%, and raw reads
    share errors in twos); a read with minSites of them is `this` where >= 80% have the flank's base, else `other`. Nothing is sorted
    (all reads returned as `this`, 0 sites) unless both groups have 2 reads and they are not simply the two strands: a base caller's errors go by strand.
    doubt: under 2 reads have the flank's base at many places on both sides, so the reads are not of the haplotype written there.'''
    D = {}
    for q, v in place_.items():
        D[q] = [ (side, *snvs(x, t0, t1, rseq[q])) for side, x, t0, t1 in (("L", v.L, 0, cutL), ("R", v.R, cutR, 10**9)) ]
    alt = collections.defaultdict(collections.Counter)
    for q, ds in D.items():
        for side, _, _, d in ds:
            for t, b in d.items(): alt[(side, t)][b] += 1
    S = {}; shared = 0
    for (side, t), c in alt.items():
        b, n = c.most_common(1)[0]
        cov = [ q for q, ds in D.items() for s, a, e, _ in ds if s == side and a <= t < e ]; ref = len(cov) - sum(c.values())
        if n < max(2, 0.15 * len(cov)) or sum(c.values()) - n > 0.1 * len(cov): continue
        shared += 1
        if ref >= max(2, 0.15 * len(cov)): S[(side, t)] = (b, set(cov))
    base = { q: { (s, t): b for s, _, _, d in ds for t, b in d.items() } for q, ds in D.items() }
    def sort_by(sites, most):
        G = ({}, {}, {})
        for q in D:
            c = [ (base[q].get(k), S[k][0]) for k in sites if q in S[k][1] ]
            na = sum(x == b for x, b in c); nr = sum(x is None for x, _ in c); n = na + nr
            G[2 if n < minSites or 0.2 * n < na < most * n else 1 if na > 0.2 * n else 0][q] = n
        return [ set(g) for g in G ]
    def split(sites, most):
        '''-> (this, other, unclear, sites that tell them apart), or None'''
        for _ in range(4):
            this, other, unclear = sort_by(sites, most)
            if len(this) < 2 or len(other) < 2: return None
            keep = set()
            for k in sites:     # a true site tells the two groups apart; an error does not, nor does a base that one of several other haplotypes has
                b, cov = S[k]; t_, o_ = this & cov, other & cov
                if t_ and o_ and sum(base[q].get(k) == b for q in o_) >= 0.8 * len(o_) and sum(base[q].get(k) == b for q in t_) <= 0.2 * len(t_): keep.add(k)
            if keep == sites: break
            sites = keep
        this, other, unclear = sort_by(sites, 0)      # in the end, a read that differs from the flanks at some of the sites is not one of theirs
        if len(sites) < minSites or len(this) < 2 or len(other) < 2: return None
        s1, s2 = { strand[q] for q in this }, { strand[q] for q in other }
        return None if len(s1) == len(s2) == 1 and s1 != s2 else (this, other, unclear, sites)
    # with three haplotypes or more a read of the second lacks the bases that only the third has: it differs from the flanks at some sites, not at 80% of them
    two = lambda sites: split(sites, 0.8) or split(sites, 0)
    switch = None; far = []
    l, r = (two({ k for k in S if k[0] == side }) for side in "LR")
    if l and r and len(l[0] & r[0]) < 2 and max(len(l[0] & r[1]), len(l[1] & r[0])) >= 2:
        switch = f"{len(l[0] & r[1])} reads have the left flank's bases and differ from the right flank, {len(l[1] & r[0])} the other way round ({len(l[3])} and {len(r[3])} places)"
    this, other, unclear, sites = (None if switch else two(set(S))) or (set(D), set(), set(), ())
    # are the reads that are left those of the flanks at all? Counted where at least half of them reach
    for side, name in (("L", "left"), ("R", "right")):
        iv = { q: (a, e) for q in this for s, a, e, _ in D[q] if s == side }; bp = statistics.median(max(0, e - a) for a, e in iv.values()); n = 0
        for (s, t), c in alt.items():
            if s == side and max(c.values()) >= 2:
                cov = [ q for q, (a, e) in iv.items() if a <= t < e ]; x = collections.Counter(base[q].get((s, t)) for q in cov); m = max((k for b, k in x.items() if b), default=0)
                n += len(cov) >= len(this) / 2 and m >= 2 and x[None] < 2 and m >= 0.9 * (len(cov) - x[None])
        if n >= max(5, DOUBT * bp): far.append(f"at {n} places in about {bp / 1000:.0f} kb of the {name} flank")
    few = f" under 2 of {len(this)} reads have the base written there"
    return Sorted(this, other, unclear, len(sites), shared, " and ".join(far) + few + ": they are of another haplotype" if len(far) == 2 else None, switch, far[0] + few if len(far) == 1 else None)

def repeats_at(new, j0, j1, mm2, tmp):
    '''tandem repeats that hold or touch [j0, j1) of the closed sequence `new`: [(first base, end, unit length, [(position, base of the copy one unit on or back)])].
    A direct repeat is an array from about one and a half units on (A-B-A); less is two copies with other sequence between.'''
    f = os.path.join(tmp, "closed.fa"); open(f, "w").write(f">N\n{new}\n"); out = []
    for x in run_minimap2(mm2, "asm20", f, f, ("-D", "--secondary=yes", "-N", "200", "-p", "0.02", "--eqx", *LOCAL)):
        s = x.ts - x.qs
        if x.strand != "+" or s <= 0 or x.qe - x.qs < (500 if s < 1000 else 1000) or x.qs > j1 + 200 or x.te < j0 - 200: continue
        qp, tp, d = x.qs, x.ts, []
        for n, op in x.cigar:
            if op == "X": d += [ y for k in range(n) for y in ((qp + k, new[tp + k]), (tp + k, new[qp + k])) ]
            if op in "=XI": qp += n
            if op in "=XD": tp += n
        out.append((x.qs, x.te, s, sorted(d)))
    return out

def satellite(R): return min((s for _, _, s, _ in R), default=5000) < 5000

def show_length(R, j0, j1, al, seqs):
    '''The reads that show how many units a repeat over the join has. al: {read: --eqx alignment to the closed sequence}. In an array every read over one border of two units fits
    a join that has lost units. On each side of the join a read has to reach 500 bp past the array, or have the bases of the units written there and not
    those of their neighbours: at >= 90% of at least MARGIN places where these differ (a read of other units has them at about half).
    That is asked for every shift by which the sequence repeats. In a satellite (units under 5 kb) long shifts leave bases without a partner: with < 5 kb of the read's side compared, the places of all shifts count.'''
    good = set(); every = sorted({ y for *_, site in R for y in site })
    for q, x in al.items():
        a, e, d = snvs(x, x.ts, x.te, seqs[q])
        def own(site, side):
            v = [ y for y in site[bisect.bisect_left(site, (a, "")):bisect.bisect_left(site, (e, ""))] if (y[0] < j0 if side == "L" else y[0] >= j1) ]
            return len(v) >= MARGIN and sum(d.get(t) == b for t, b in v) <= 0.1 * len(v)
        pooled = { side: satellite(R) and own(every, side) for side in "LR" }
        def shown(p, end, s, site):
            for side, past, u0, u1 in (("L", a <= p - 500, a, min(e, j0)), ("R", e >= end + 500, max(a, j1), e)):
                if past or own(site, side): continue
                bp = max(0, min(u1, end) - max(u0, p)) - max(0, min(u1, p + s) - max(u0, end - s))     # less what lies between the two copies
                if bp >= 5000 or not pooled[side]: return False
            return True
        if all(shown(*r) for r in R): good.add(q)
    return good

def over(n, e): return MARGIN + 4 * (e * n) ** 0.5     # differences that n bases of a read with error rate e may have beyond e * n

def edits_in(a, q0, q1):
    '''differences of an --eqx alignment within bases [q0, q1) of the read, counted along the target (as LAln.qs of a + alignment); one long indel counts at most 100'''
    q, c = a.qs, 0
    for n, op in a.cigar:
        m = n if op in "=XI" else 0
        if op != "=" and q < q1 and q + m >= q0: c += min(q + n, q1) - max(q, q0) if op == "X" else min(n, 100)
        q += m
    return c

def off_gaps(x, y, F):
    '''alignment y of a read to a place of the build (x: as minimap2 gave it) in its parts between the open gaps of that place: [(part, the gap on its left, on its right)], a gap by name and first base.
    minimap2 lays a read straight over the 100 N of a gap. The N, and what the read has there more or less than they stand for, say nothing of the place: such an indel is taken off within 100 bp of the N too, for a few chance bases can stand between.'''
    N = [ (x.ts + m.start(), x.ts + m.end()) for m in re.finditer("N{10,}", F.get(x.t, x.ts, x.te)) ]; out, q, t, ops, left = [], y.qs, x.ts, [], None
    def beside(u, v):
        m = re.search("N{10,}", F.get(x.t, u, v)); return (x.t, max(0, u) + m.start()) if m else None
    def part(ops, l, r):
        for at in (0, -1)[l is None:1 + (r is not None)]:         # the end or ends at a gap
            v = ops[::-1] if at else ops; far, cut = 0, 0
            for i, (k, op, *_) in enumerate(v):
                if op in "ID" and (i == 0 or k >= 50): cut = i + 1
                far += k * (op in "=X")
                if far > 100: break
            ops = v[cut:][::-1] if at else v[cut:]
        if ops:
            a, b = ops[0], ops[-1]; z = y._replace(qs=a[2], ts=a[3], qe=b[2] + b[0] * (b[1] in "=XI"), te=b[3] + b[0] * (b[1] in "=XD"), cigar=[ o[:2] for o in ops ])
            if z.qe - z.qs >= 500: out.append((z, l, r))
    for k, op in y.cigar:
        while k:
            n0, n1 = N[0] if N else (x.te + 1, 0); inside = op != "I" and t >= n0; m = k if op == "I" else min(k, (n1 if inside else n0) - t)
            if not inside: ops.append((m, op, q, t))
            elif ops or left != (x.t, n0): part(ops, left, (x.t, n0)); ops, left = [], (x.t, n0)
            q += m * (op in "=XI"); t += m * (op in "=XD"); k -= m
            if N and t >= n1: N.pop(0)
    part(ops, left, None)
    return [ (z, l or beside(z.ts - SHORT, z.ts), r or beside(z.te, z.te + SHORT)) for z, l, r in out ]

def nowhere_else(seqs, closed, own, assembly, mm2, preset, tmp, threads=1):
    '''the reads that belong at this gap, whatever their MAPQ: {read: edits by which the best other place in the build is worse}. MAPQ says how near the second place is to the first in the build as it
    stands, where a read across an open gap has only its parts to show. Here the read is laid whole on the gap as it would be closed (closed: the sequences to try), or on a flank as it stands (own: (scaffold,
    first base, end) of the gap with its flanks), and against every other place of the build: homologs, other chromosomes, unplaced sequence. It belongs here if every other place costs more than MARGIN
    edits more, unaligned bases counted. Bases that hang over a gap or an end are not held against any place, nor is what a read has in the gap where it lies on both sides of it (off_gaps): a homolog open at the
    same place is judged by its flanks. A place that then holds under half of the read is none, unless it holds both sides of a gap. A read with far more errors than the others is left out: it breaks anywhere.'''
    F = Fasta(assembly); f, g = os.path.join(tmp, "shut.fa"), os.path.join(tmp, "asked.fa"); open(f, "w").write("".join(f">N{i}\n{s}\n" for i, s in enumerate(closed))); open(g, "w").write("".join(f">{q}\n{s}\n" for q, s in seqs.items()))
    C = { f"N{i}": len(s) for i, s in enumerate(closed) }; here, there = collections.defaultdict(list), collections.defaultdict(list)
    opt = ("--eqx", "--secondary=yes", "-N", "20", "-p", "0.5", *LOCAL, "-t", str(threads))
    for ref, extra in ((f, opt), (assembly, (*opt, "-I", "500M"))):      # in parts of 500 Mb: a third of the memory
        for x in run_minimap2(mm2, preset, ref, g, extra):
            n = len(seqs[x.q]); a, b = (x.qs, n - x.qe) if x.strand == "+" else (n - x.qe, x.qs); y = x._replace(qs=a, qe=n - b)     # as the read runs along the place
            if ref is f: lo, hi = a > x.ts, b > C[x.t] - x.te
            else: lo, hi = ("N" in w or len(w) < SHORT for w in (F.get(x.t, x.ts - SHORT, x.ts) if x.ts >= SHORT else "", F.get(x.t, x.te, x.te + SHORT)))
            s0, s1 = (y.qs if lo else 0), (y.qe if hi else n)            # what of the read this place has to explain
            if ref is f or x.t == own[0] and x.te > own[1] and x.ts < own[2]: here[x.q].append((y, n, s0, s1))
            else: there[x.q] += [ ((z, n, s0 if z.qs == y.qs else z.qs, s1 if z.qe == y.qe else z.qe), l, r) for z, l, r in off_gaps(x, y, F) ]
    turn = lambda y, n, u, v: (u, v) if y.strand == "+" else (n - v, n - u)
    def cost(y, n, u, v):       # u, v on the read as it is given
        u, v = turn(y, n, u, v); return edits_in(y, u, v) + (v - u) - max(0, min(v, y.qe) - max(u, y.qs))
    out = {}; rate = { q: edits(y) / (y.qe - y.qs) for q in here for y in [max((v[0] for v in here[q] + [ r[0] for r in there[q] ]), key=lambda y: y.qe - y.qs)] }; poor = 0.02 + 2 * statistics.median(rate.values()) if rate else 0
    for q, H in here.items():
        if rate[q] > poor: continue
        n = len(seqs[q]); best = None; R = there[q]
        places = [ (r,) for r, *_ in R ] + [ (r, (z[0], n, max(z[2], r[3]), z[3])) for r, _, g in R for z, k, _ in R if g and g == k and r[0].strand == z[0].strand and r[2] < z[2] and r[3] < z[3] ]     # the last: both sides of one gap
        for h in H:
            least = n; a, b = turn(h[0], n, *h[2:])
            for v in places:
                V = [ (r[0], max(a, c), min(b, d)) for r in v for c, d in [turn(r[0], n, *r[2:])] ]; V = [ z for z in V if z[1] < z[2] ]
                if len(V) == 2 or V and V[0][2] - V[0][1] >= n / 2: least = min(least, sum(cost(y, n, c, d) - cost(h[0], n, c, d) for y, c, d in V))
            if h[3] - h[2] >= n / 2: best = least if best is None else max(best, least)
        if best is not None and best > MARGIN: out[q] = best
    return out

def of_homolog(seqs, rate, homolog, mm2, preset, tmp, threads=1):
    '''the reads that lie on a homologous scaffold from end to end, with the errors they have here (rate): the other haplotype's. Where both share a stretch, and it is masked on the homolog for the
    mapping, they come here and leave together where the stretch ends. homolog: (Fasta, the scaffolds)'''
    f, g = os.path.join(tmp, "homolog.fa"), os.path.join(tmp, "stray.fa"); F, names = homolog
    with open(f, "w") as fh:
        for n in names: fh.write(f">{n}\n{F.get(n)}\n")
    open(g, "w").write("".join(f">{q}\n{s}\n" for q, s in seqs.items()))
    return { x.q for x in run_minimap2(mm2, preset, f, g, ("--eqx", "-t", str(threads))) if x.qs + len(seqs[x.q]) - x.qe < STRAY and not any(op == "I" and n >= 500 for n, op in x.cigar) and edits(x) <= (rate[x.q] + 0.002) * (x.qe - x.qs) + over(x.qe - x.qs, rate[x.q]) }

SEARCHES = threading.BoundedSemaphore(4)     # homolog searches at once: each takes up to 1.5 GB in a satellite, and readfill.py works on as many gaps at once as it has threads
LOOSE = ("unplaced_", "repeat_")     # names of the scaffolds that are no part of a pseudochromosome
def longer_homolog(closed, j0, j1, homolog, mm2, tmp, threads=1):
    '''where a homologous scaffold has more at the join than the closed sequence. One stretch of it follows the closed sequence from before the join and leaves it at base e, a later one comes in at base p <= e and
    goes on beyond: closed[p:e] holds the join and stands there twice, or (p = e) other sequence stands between. The reads that would show it here map to the homolog.
    Unplaced sequence can be the missing piece itself, and take its reads: there closed[j:e] is followed by closed[p:j], with or without other sequence between, at most 2% off, and no flank is asked for. Of a homolog only the place that is nearest to each flank counts. -> [(p, e, bases more, scaffold)]'''
    f, g = os.path.join(tmp, "closed.fa"), os.path.join(tmp, "homolog.fa"); F, names = homolog; open(f, "w").write(f">N\n{closed}\n"); al = collections.defaultdict(list); out = []
    with open(g, "w") as fh:
        for n in names + [ n for n in F.idx if n.startswith(LOOSE) ]: fh.write(f">{n}\n{F.get(n)}\n")
    with SEARCHES: hits = list(run_minimap2(mm2, "asm10", f, g, ("--eqx", "-r", "1000,1000", "-m", "1000", "-s", "1500", "--secondary=yes", "-N", "5", "-p", "0.5", *LOCAL, "-t", str(threads))))
    for x in hits:
        if x.strand == "-": x = x._replace(qs=-x.qe, qe=-x.qs)       # as the homolog runs along the closed sequence
        al[(x.q, x.strand)] += [ y for y in pieces_of(x, STRAY, 3000) if y.te - y.ts >= 3000 ]
    off = lambda x: edits(x) / (x.qe - x.qs); every = [ (off(x), x) for (n, _), v in al.items() if not n.startswith(LOOSE) for x in v ]
    def home(x, t0, t1):      # no other place on a homolog is nearer to the flank closed[t0:t1]: in a satellite it has hundreds of relatives, 3 to 10% off
        return off(x) <= 0.005 + 1.5 * min(o for o, y in every if min(y.te, t1) - max(y.ts, t0) >= (t1 - t0) / 2)
    for (n, _), v in al.items():
        loose = n.startswith(LOOSE)
        if loose: v = [ x for x in v if off(x) <= 0.02 ]
        A = [ x for x in v if (loose or x.ts < j0 - 3000) and x.te >= j0 - 500 ]; B = [ x for x in v if (loose or x.te > j1 + 3000) and x.ts <= j1 + 500 ]
        for a in A:
            for b in B:
                p, e = sorted((a.te, b.ts)); m = (b.qs - a.qe) - (b.ts - a.te)
                if b.qs > a.qs and m >= STRAY and (a.te > b.ts and b.qs - a.qe <= 2 * NEAR if loose else a.ts <= p - 3000 and b.te >= e + 3000 and m <= MOST and home(a, max(a.ts, p - 10000), p) and home(b, e, min(b.te, e + 10000))): out.append((p, e, m, n))
    return out

def homologs(F, sc):
    '''the scaffolds of F that are another haplotype of sc, by name (chr_h1, chr_h2), for of_homolog and longer_homolog: (F, names)'''
    v = [ n for n in F.idx if n != sc and "_h" in n and n.rsplit("_h", 1)[0] == sc.rsplit("_h", 1)[0] ] if F else []
    return (F, v) if F else None

def open_homologs(closed, j0, j1, homolog, mm2, tmp, far=200000, near=20000):
    '''the homologous scaffolds that are open at the place [j0, j1) of the closed sequence: nowhere do the 10 kb before it and the 10 kb after it follow each other within `far` with no gap between, and a gap
    or the scaffold's end lies within `near` of what the homolog has of the flanks (anywhere on it, if it has nothing of them). The reads of such a haplotype have no place of their own, or only its flanks, so nowhere_else cannot tell that they do not
    belong here. A homolog that is whole, but built otherwise there (an inversion, another satellite), keeps its reads and is not listed'''
    if not homolog: return []
    F, names = homolog; f, g = os.path.join(tmp, "sides.fa"), os.path.join(tmp, "homolog.fa"); Q = {"L": closed[max(0, j0 - 10000):j0], "R": closed[j1:j1 + 10000], "l": closed[:j0], "r": closed[j1:]}; H = collections.defaultdict(lambda: ([], [])); at = collections.defaultdict(list)
    open(f, "w").write("".join(f">{k}\n{s}\n" for k, s in Q.items()))
    with open(g, "w") as fh:
        for n in names: fh.write(f">{n}\n{F.get(n)}\n")
    for x in run_minimap2(mm2, "asm20", g, f, ("--secondary=yes", "-N", "50", "-p", "0.3")):
        if x.qe - x.qs < 3000: continue
        at[x.t].append((x.ts, x.te))
        if x.q == "L" and x.qe >= len(Q["L"]) - 1000 or x.q == "R" and x.qs <= 1000: H[x.t, x.strand][x.q == "R"].append(x)
    def whole(a, b, st):
        s, e = (a.te, b.ts) if st == "+" else (b.te, a.ts); return -far <= e - s <= far and (a.ts < b.ts) == (st == "+") and "N" * 10 not in F.get(a.t, min(s, e), max(s, e))
    held = { n for (n, st), (A, B) in H.items() if any(whole(a, b, st) for a in A for b in B) }
    return [ n for n in names if n not in held and (any(s < near or e > F.idx[n][0] - near or "N" * 10 in F.get(n, s - near, e + near) for s, e in at[n]) if at[n] else "N" * 10 in F.get(n)) ]

def reads_against(closed, j0, j1, near, mm2, preset, tmp, threads=1, also=(), homolog=None):
    '''near: {read: sequence}, every read with an alignment beside the gap, crossing or not, of whatever haplotype. If units are missing from the closed sequence, some read runs over
    a border that is not in it: out of the last unit into one more (it leaves the closed sequence at one base), or out of one more into the first (it comes in at one base).
    A read is against the closure if no alignment explains it to within STRAY bases, less what hangs over the ends of the closed sequence; or if one does, but with more differences than its
    parts have where they fit best, each in another place (a border between two kinds of unit that are nearly alike); or if what hangs over an end is a second copy of all that lies from that end to some base.
    -> (the place with most such reads, >= 2 at one base (within 200) and a quarter of those that go on as written and hold as much of the sequence before (a tenth of all that go on: a few raw reads are two molecules joined): (base, reads against, reads for), or None; the alignments of the reads that fit).
    A part that is over 2% off, beyond the read's own errors, is a relative of the sequence here and says nothing. Places count within NEAR of the join and at the bases in `also`, but not within TIP of an end of the closed sequence, unless they are there at both ends (beside_both). homolog: of_homolog'''
    f, g = os.path.join(tmp, "closed.fa"), os.path.join(tmp, "near.fa"); open(f, "w").write(f">N\n{closed}\n"); open(g, "w").write("".join(f">{q}\n{s}\n" for q, s in near.items()))
    al = collections.defaultdict(list); fit, ends, tips = [], [], []
    for x in run_minimap2(mm2, preset, f, g, ("--secondary=yes", "-N", "20", "-p", "0.1", "--eqx", *LOCAL, "-t", str(threads))):
        if x.strand == "-": x = x._replace(qs=len(near[x.q]) - x.qe, qe=len(near[x.q]) - x.qs)     # as the read runs along the closed sequence
        a, b = min(x.qs, x.ts), min(len(near[x.q]) - x.qe, len(closed) - x.te); more, t = [], x.ts
        for n, op in x.cigar:
            if op == "I" and n >= 500: more.append((t, n))
            if op in "=XD": t += n
        al[x.q].append((x, a, b, more, a + b + sum(n for _, n in more)))
    rate = { q: min((edits(x) / (x.qe - x.qs) for x, *_ in v if x.qe - x.qs >= 3000), default=0) for q, v in al.items() }; poor = 0.02 + 2 * statistics.median(rate.values()) if rate else 0
    for q, v in al.items():
        e = rate[q]
        if e > poor: continue      # a bad raw read breaks anywhere
        whole = [ y for y in v if y[4] < STRAY ]; w = None
        if whole:
            w = min(whole, key=lambda y: y[4] + edits(y[0]))[0]; n = w.qe - w.qs
            twice = [ y for y in v if y[0].strand == w.strand and y[0].qe - y[0].qs - max(0, min(y[0].qe, w.qe) - max(y[0].qs, w.qs)) >= 3000
                      and (y[0].ts <= 500 if y[0].qs < w.qs else y[0].te >= len(closed) - 500) ]     # what hangs over an end is a copy of all that lies from that end on
            if edits(w) <= e * n + over(n, e): v = twice
        B, Z = [], []; mid = lambda t: TIP <= t <= len(closed) - TIP
        for y in v:
            x, a, b, more, c = y
            if x.te - x.ts < 3000 or c < STRAY or edits(x) > (e + 0.02) * (x.qe - x.qs) + over(x.qe - x.qs, e) or w and y not in twice and edits_in(w, x.qs, x.qe) < edits(x) + over(x.qe - x.qs, e): continue
            Z += [(1, x.te, x.te - x.ts, q)] * (b >= STRAY and x.te > len(closed) - TIP) + [(-1, x.ts, x.te - x.ts, q)] * (a >= STRAY and x.ts < TIP)
            B += [(1, x.te, x.te - x.ts, q)] * (b >= STRAY and mid(x.te)) + [(-1, x.ts, x.te - x.ts, q)] * (a >= STRAY and mid(x.ts)) + [(1, t, t - x.ts, q) for t, n in more if n >= STRAY]
        if w and not B: fit.append(w)
        near_join = lambda y: j0 - NEAR <= y[1] <= j1 + NEAR or any(abs(y[1] - t) <= 500 for t in also)
        ends += filter(near_join, B); tips += filter(near_join, Z)
    def most(ends):
        out = None
        for way, t, *_ in ends:
            v = collections.defaultdict(int)
            for w_, t_, run, q in ends:
                if w_ == way and 0 <= t_ - t <= 200: v[q] = max(v[q], run)
            on = lambda run: sum(x.ts <= t - run and x.te >= t + STRAY if way > 0 else x.te >= t + run and x.ts <= t - STRAY for x in fit); run = min(v.values()); n = on(run)
            if len(v) >= 2 and len(v) >= (len(v) + n) / 4 and len(v) >= (len(v) + on(3000)) / 10 and (out is None or (len(v), -n) > (out[1], -out[2])): out = (t, len(v), n)
        return out
    def beside_both(ends):      # reads leave beside the next gap on the right, and others come in beside the next one on the left: one gap's own matter explains one side, a missing unit of an array that fills all between them both
        v = [ most([ y for y in ends if y[0] == way ]) for way in (1, -1) ]
        return max(v, key=lambda x: x[1]) if all(v) else None
    for ends, judge in ((ends, most), (tips, beside_both)):
        out = judge(ends)
        if out and homolog and homolog[1]:
            his = of_homolog({ q: near[q] for *_, q in ends }, rate, homolog, mm2, preset, tmp, threads); out = judge([ y for y in ends if y[3] not in his ])
        if out: break
    return out, fit

def unproved(new, j0, j1, al, seqs, near, more, need, mm2, preset, tmp, threads=1, homolog=None):
    '''Why the reads do not prove the length of the closed sequence `new`, joined at [j0, j1), or None: they show a place where more belongs; or a homolog has more at the join, and under CROSS reads cross the place as written; or the same sequence stands on both sides of
    the join, or the join lies in an array, and fewer than `need` reads cross such a copy or show the number of units. al, seqs: the reads that agree, aligned to `new`; near, homolog: reads_against;
    more: the scaffold before and after `new`, without which a read that leaves an array near the end of `new` would seem to hang over it'''
    o = len(more[0]); s = more[0] + new + more[1]; y = s.find("N", j1 + o); x = s.rfind("N", 0, j0 + o) + 1; s = s[x:y if y >= 0 else len(s)]; o -= x     # up to the next gap on either side
    R = repeats_at(s, j0 + o, j1 + o, mm2, tmp); w = max(0, j0 + o - 15000)      # the short units of a satellite once more on their own: over the whole window minimap2 lists some of them or not, as the window falls
    R += [ (p + w, e + w, s_, [ (t + w, b) for t, b in d ]) for p, e, s_, d in repeats_at(s[w:j1 + o + 15000], j0 + o - w, j1 + o - w, mm2, tmp) if s_ < 5000 and not any(abs(s_ - y[2]) <= 0.02 * s_ and y[0] <= p + w + 500 and y[1] >= e + w - 500 for y in R) ]
    apart = [ (p, p + s_, e) for p, e, s_, _ in R if 5000 <= e - p - s_ < 0.4 * s_ and s_ <= 3 * NEAR and not satellite(R) ]     # copies with other sequence between, longer than the anchors of the reads; in a satellite every two stretches are such copies
    v, fit = reads_against(s, j0 + o, j1 + o, near, mm2, preset, tmp, threads, [ t for p, q, e in apart for t in (p, p + e - q, q, e) if j0 + o - 1.5 * NEAR <= t <= j1 + o + 1.5 * NEAR ], homolog)     # further out hardly a read near the gap reaches
    if v:
        t = v[0] - o; at = f"{(j0 - t) / 1000:.1f} kb before the join" if t < j0 - 50 else f"{(t - j1) / 1000:.1f} kb after the join" if t > j1 + 50 else "at the join"
        if at != "at the join": return (f"closed like this, {v[1]} reads near the gap fit the closed sequence nowhere well from end to end: they hold other sequence {at} than is written, where most of them leave it, and {v[2]} go on as written. "
            "That place is in a flank, which does not say where the fault is: sequence may be missing there, or, in an array, the closure may be short by whole units")
        return f"closed like this, {v[1]} reads hold other sequence {at} than is written, and {v[2]} go on as written: units of a repeat or other sequence may be missing"
    for p, q, e in apart:
        for c0, c1 in ((p, p + e - q), (q, e)):
            n = sum(x.ts <= max(0, c0 - 500) and x.te >= min(len(s), c1 + 500) for x in fit)
            if n < CROSS and c1 > j0 + o - NEAR + STRAY and c0 < j1 + o + NEAR - STRAY: return (f"closed like this, the same {e - q} bp stand {(q - p) / 1000:.0f} kb apart with the join between them, and only {n} reads "
                f"cross one of the two whole, {CROSS} are needed: what lies between could be there more than once")
    short = satellite(R); R = [ (p - o, e - o, s_, [ (t - o, b) for t, b in d ]) for p, e, s_, d in R if e - p - s_ >= 0.4 * s_ ]
    n = len(show_length(R, j0, j1, al, seqs)) if R else need
    if n < need: return (f"closed like this, the join lies in {(max(x[1] for x in R) - min(x[0] for x in R)) / 1000:.0f} kb of tandem repeat (units of {min(x[2] for x in R)} bp or a multiple), and only {n} of {len(al)} reads "
        f"reach past it or tell its units apart, {need} are needed: units may be missing")
    for p, e, m, n in longer_homolog(s, j0 + o, j1 + o, homolog, mm2, tmp, threads) if homolog else ():
        if n.startswith(LOOSE) and short: continue
        k = sum(x.ts <= max(0, p - 500) and x.te >= min(len(s), e + 500) for x in fit)
        if k < CROSS: return (f"in {n} the {e - p} bp over the join follow on themselves" if n.startswith(LOOSE) else f"{n} has {m} bp more between the same flanks") + (f", with the {e - p} bp over the join twice" if e - p >= 500 and not n.startswith(LOOSE) else "") + f", and only {k} reads cross that stretch here as written, {CROSS} are needed: the same may be missing here, and its reads be on {n}"
    return None

def overlap_identity(Lw, Rw, cutL, trim):
    '''An overlap closure cuts `trim` bases off the right flank: how like the end of the left flank they are (1 - edit distance / length)'''
    return 1 - edit_distance(Lw[max(0, cutL - trim):cutL], Rw[:trim]) / max(trim, 1)

def consensus(pieces, cur, bounds, mm2, preset, tmp, rounds=5):
    '''pieces: {read: sequence} over one stretch; cur: the sequence to begin on; bounds: the part of it that is wanted. Each round every piece is aligned to
    the current sequence and each column takes its majority: a base, no base, or bases put in after it, position by position, so that a run of one letter gets
    the reads' median length. -> (sequence, bounds, columns inside them under 80% agreement: [(position in the part, {what: reads})], reads used in the last round)'''
    p0, p1 = bounds; seen = set(); qf, rf = os.path.join(tmp, "pieces.fa"), os.path.join(tmp, "cons.fa")
    open(qf, "w").write("".join(f">{q}\n{s}\n" for q, s in pieces.items()))
    for _ in range(rounds):
        open(rf, "w").write(f">C\n{cur}\n"); best = {}
        for x in run_minimap2(mm2, preset, rf, qf, ("--eqx", *LOCAL)):
            if x.strand == "+" and (x.q not in best or x.te - x.ts > best[x.q].te - best[x.q].ts): best[x.q] = x
        use = { q: x for q, x in best.items() if x.ts <= 50 and x.te >= len(cur) - 50 }
        if not use: return cur, (p0, p1), [], []
        col = [ collections.Counter() for _ in cur ]; ins = collections.defaultdict(list); dep = [0] * (len(cur) + 1)
        for q, x in use.items():
            s = pieces[q]; qp, tp = x.qs, x.ts; dep[x.ts] += 1; dep[x.te] -= 1
            for n, op in x.cigar:
                if op in "=X":
                    for k in range(n): col[tp + k][s[qp + k]] += 1
                    qp += n; tp += n
                elif op == "D":
                    for k in range(n): col[tp + k]["-"] += 1
                    tp += n
                elif op == "I": ins[tp - 1].append(s[qp:qp + n]); qp += n
        out, weak, d, n0, n1 = [], [], 0, 0, 0
        for i, c in enumerate(col):
            d += dep[i]
            if i == p1: n1 = len(out)
            if d:
                b, n = max(c.items(), key=lambda kv: (kv[1], kv[0] == cur[i]))
                if b != "-": out.append(b)
                if n < 0.8 * d: weak.append((i, len(out), dict(c)))
            else: out.append(cur[i])
            if i == p0 - 1: n0 = len(out)       # bases put in at the edge of the part belong to it
            for k in range(max(map(len, ins[i])) if i in ins else 0):
                v = collections.Counter(x[k] for x in ins[i] if len(x) > k); n = sum(v.values())
                if 2 * n > d: out.append(v.most_common(1)[0][0])
                if 0.2 * d < n < 0.8 * d: weak.append((i, len(out), {**v, "none": d - n}))
            if i == p1 - 1: n1 = len(out)
        new = "".join(out); w = [ (x - n0, c) for i, x, c in weak if p0 - 1 <= i < p1 ]
        done = new == cur or new in seen; seen.add(cur); cur, p0, p1 = new, n0, n1
        if done: break
    return cur, (p0, p1), w, sorted(use)

def consensus_fill(pieces, lf, start, rf, mm2, preset, tmp):
    '''the sequence between flank ends lf and rf that most of the pieces spell, each piece running from the start of lf to the end of rf; start: the fill to begin on.
    -> (fill, columns under 80% agreement, edits between the reads' consensus and the flanks as written, the whole consensus)'''
    seq, (x0, x1), weak, _ = consensus(pieces, lf + start + rf, (len(lf), len(lf) + len(start)), mm2, preset, tmp)
    if len(seq) >= len(lf) + len(rf) and seq.startswith(lf) and seq.endswith(rf): return seq[len(lf):len(seq) - len(rf)], weak, 0, seq
    return seq[x0:x1], weak, edit_distance(seq[:x0], lf) + edit_distance(seq[x1:], rf), seq
