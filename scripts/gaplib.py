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
consensus(): majority of the reads per column, on the medoid read, repeated on its own result until it stands still.
'''
import os, re, bisect, statistics, subprocess, collections

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]
LAln = collections.namedtuple("LAln", "q qs qe strand t ts te cigar")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
MARGIN = 20        # edits (or bases left over) by which one reading of a read must beat every other, beyond the scatter of the read's errors
# where a satellite is aligned to itself, seeds of over 100 copies cost most of the time and tell nothing apart (a sixth of the time, the same best alignments)
LOCAL = ("--max-chain-iter", "1000", "-U", "50,100")
SHORT = 1000       # an anchor this long can speak against a reading, not for one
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

def sort_haplotypes(place_, rseq, strand, cutL, cutR, minSites=3):
    '''Reads that cross one gap, by haplotype, from the flanks alone: -> (this, other, unclear, sites). this: the haplotype written in the flanks.
    A site is a flank base where >= 2 reads, and >= 15%, have the flank's base and as many one other base (fewer do not stop a vote of 75%, and raw reads
    share errors in twos); a read needs minSites of them, >= 80% one way. Nothing is sorted
    (all reads returned as `this`, 0 sites) unless both groups have 2 reads and they are not simply the two strands: a base caller's errors go by strand.'''
    D = {}
    for q, v in place_.items():
        D[q] = [ (side, *snvs(x, t0, t1, rseq[q])) for side, x, t0, t1 in (("L", v.L, 0, cutL), ("R", v.R, cutR, 10**9)) ]
    alt = collections.defaultdict(collections.Counter)
    for q, ds in D.items():
        for side, _, _, d in ds:
            for t, b in d.items(): alt[(side, t)][b] += 1
    none = (set(D), set(), set(), 0); S = {}
    for (side, t), c in alt.items():
        b, n = c.most_common(1)[0]
        cov = [ q for q, ds in D.items() for s, a, e, _ in ds if s == side and a <= t < e ]; ref = len(cov) - sum(c.values())
        if min(n, ref) >= max(2, 0.15 * len(cov)) and sum(c.values()) - n <= 0.1 * len(cov): S[(side, t)] = (b, set(cov))
    base = { q: { (s, t): b for s, _, _, d in ds for t, b in d.items() } for q, ds in D.items() }
    def sort_by(sites):
        G = ({}, {}, {})
        for q in D:
            c = [ (base[q].get(k), S[k][0]) for k in sites if q in S[k][1] ]
            na = sum(x == b for x, b in c); nr = sum(x is None for x, _ in c); n = na + nr
            G[2 if n < minSites or 0.2 * n < na < 0.8 * n else 1 if na >= 0.8 * n else 0][q] = n
        return [ set(g) for g in G ]
    sites = set(S)
    for _ in range(4):
        this, other, unclear = sort_by(sites)
        if len(this) < 2 or len(other) < 2: return none
        keep = set()
        for k in sites:     # a true site tells the two groups apart; an error does not
            b, cov = S[k]; t_, o_ = this & cov, other & cov
            if t_ and o_ and sum(base[q].get(k) == b for q in o_) >= 0.8 * len(o_) and sum(base[q].get(k) == b for q in t_) <= 0.2 * len(t_): keep.add(k)
        if keep == sites: break
        sites = keep
    this, other, unclear = sort_by(sites)
    if len(sites) < minSites or len(this) < 2 or len(other) < 2: return none
    s1, s2 = { strand[q] for q in this }, { strand[q] for q in other }
    if len(s1) == len(s2) == 1 and s1 != s2: return none
    return this, other, unclear, len(sites)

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
