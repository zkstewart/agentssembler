#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Does a chain join keep to one haplotype?

Two unitigs joined by a graph overlap spell the same sequence through it. Where that sequence differs from the other haplotype, both
unitigs carry this haplotype's allele, so the overlap itself keeps the phase. Where it is identical to the other haplotype, either
haplotype's next unitig would have fitted as well: the graph gives no reason to prefer this one, and the join is a coin flip.
Reads tiled across such an overlap cannot settle it, since there is no site in it for them to share. A single read that reaches a
differing site on both sides can.

Sequence: SNVs are counted over the overlap against every other unitig aligned over at least --minCover of it (03_unitig_align). Only those
--spacing apart count as separate sites: a tandem array that aligns badly gives hundreds of differences in one place, and is one
observation. Small indels are ignored, since read errors make them. Only the unitigs of --keep (07_chains2/kept2.txt) are compared:
a redundant one is often a copy of this same haplotype, and would match it everywhere. Where no kept one covers the overlap (no_allele), the
others are compared after all, sequence and reads alike, since the other haplotype may have been dropped as redundant. What they say stands in
the dropped_ columns and changes no verdict: a copy of this haplotype reads unphased there, which means nothing by itself.
Reads (--mapped and --reads, only for joins the sequence leaves open): a read whose primary alignment covers the nearest site on both
sides, on this chain or on the other haplotype's, is typed at up to --words sites a side by exact words of 31 bases. It keeps
the join when both sides carry this chain's allele and switches when only one does. At ploidy 2 a read with the other allele on
both sides keeps it too.

Columns: sites, snvs, cover and allele describe the closest unitig: spaced sites, all SNVs, the share of the overlap aligned, its name.
alleles is how many were compared, reach the bp a read must cover, reads those typed on both sides, keep and switch their votes. same_reads_at: for reads_switch,
other joins of the chain where half or more of the same reads switch: one change of haplotype seen twice, not two findings. dropped_verdict,
dropped_sites, dropped_allele, dropped_keep, dropped_switch: the same test against the dropped unitigs, for no_allele only. verdict:
  phased         at least --minSites sites in the overlap against every other haplotype
  reads_keep     fewer, but --minReads reads or more keep the join, and four times as many as switch
  reads_switch   the reverse: the chain changes haplotype here
  weak           one or two sites, and too few reads to tell
  unphased       no site, and too few reads to tell
  no_allele      nothing aligned over the overlap: a hemizygous stretch, or an allele missing from the graph
Usage: join_phase.py joins.tsv unitigs.fasta unitigs_self.paf.gz out.tsv [--keep kept2.txt] [--ploidy 2]
       [--mapped ont_vs_chains.paf.gz --agp chains.agp --reads reads.fastq.gz [--seqkit seqkit]]
joins.tsv is chains.joins.tsv or joins.verify.tsv: chain, position, left and right unitig as traversed, overlap. unitigs.fasta needs its
.fai. --mapped, --agp and joins.tsv must be of the same chains. The reads are read once, whatever the number of joins.
'''
import argparse, collections, gzip, os, re, subprocess, tempfile
import numpy as np
from chainlib import lift, read_agp

COMP = bytes.maketrans(b"ACGTacgtNn", b"TGCATGCANN")
OPS = re.compile(r"(\d+)([MIDNSHP=X])")
HALF = 15                    # words are 2 * HALF + 1 bases, centred on the site
Aln = collections.namedtuple("Aln", "q qs qe strand t ts te cigar")
Site = collections.namedtuple("Site", "distance own other unitig at")   # distance from the overlap; words as the chain runs


def revcomp(s): return s.translate(COMP)[::-1]


class Fasta:
    '''Random access through the .fai, upper case.'''
    def __init__(self, path):
        self.f = open(path, "rb"); self.i = {}
        for l in open(path + ".fai"):
            s = l.rstrip("\n").split("\t"); self.i[s[0]] = tuple(map(int, s[1:5]))
    def length(self, u): return self.i[u][0]
    def get(self, u, lo, hi):
        n, off, bases, width = self.i[u]; lo, hi = max(0, lo), min(n, hi)
        if hi <= lo: return b""
        a, b = (off + x // bases * width + x % bases for x in (lo, hi))
        self.f.seek(a); return self.f.read(b - a).replace(b"\n", b"").upper()


def read_joins(path):
    for l in open(path):
        if l[0] == "#" or not l.strip(): continue
        c, p, left, right, o = l.split()[:5]
        yield c, int(p), left, right, int(o)


def zones(join, length):
    '''The overlap on each unitig, zero-based half-open: the end the chain leaves the left one by, the end it enters the right one by.'''
    _, _, left, right, o = join
    u, v = left[:-1], right[:-1]; m, n = length(u), length(v)
    return ((u, max(0, m - o), m) if left[-1] == "+" else (u, 0, min(o, m)),
            (v, 0, min(o, n)) if right[-1] == "+" else (v, max(0, n - o), n))


def differences(a, on_query, lo, hi, fa):
    '''Aligned bp and SNVs of one alignment within lo..hi on the query (or the target): [(position there, position on the other)]'''
    t, q, blocks = a.ts, 0, []
    x, y = (lo, hi) if not on_query else (lo - a.qs, hi - a.qs) if a.strand == "+" else (a.qe - hi, a.qe - lo)
    for n, op in OPS.findall(a.cigar):
        n = int(n)
        if op in "M=X":
            p = q if on_query else t
            s, e = max(p, x), min(p + n, y)
            if e > s: blocks.append((t + s - p, q + s - p, e - s))
        if op in "M=XDN": t += n
        if op in "M=XIS": q += n
        if (q if on_query else t) >= y: break
    if not blocks: return 0, []
    t0, t1 = blocks[0][0], blocks[-1][0] + blocks[-1][2]
    q0, q1 = blocks[0][1], blocks[-1][1] + blocks[-1][2]
    T = np.frombuffer(fa.get(a.t, t0, t1), np.uint8)
    Q = np.frombuffer(fa.get(a.q, a.qs + q0, a.qs + q1) if a.strand == "+" else revcomp(fa.get(a.q, a.qe - q1, a.qe - q0)), np.uint8)
    out, n = [], 0
    for tp, qp, m in blocks:
        n += m
        for i in np.flatnonzero(T[tp - t0:tp - t0 + m] != Q[qp - q0:qp - q0 + m]).tolist():
            pt, pq = tp + i, a.qs + qp + i if a.strand == "+" else a.qe - 1 - qp - i
            out.append((pq, pt) if on_query else (pt, pq))
    return n, sorted(out)


def spaced(positions, gap):
    n, last = 0, None
    for x in positions:
        if last is None or x - last >= gap: n += 1; last = x
    return n


def alignments(paf, wanted, keep=None):
    '''Self-alignments of kept unitigs touching a wanted interval (unitig -> [(start, end, key)]): key -> [(Aln, on_query)]'''
    found = collections.defaultdict(list)
    with gzip.open(paf, "rt") as f:
        for l in f:
            s = l.rstrip("\n").split("\t")
            if s[0] not in wanted and s[5] not in wanted or keep is not None and not (s[0] in keep and s[5] in keep): continue
            a = None
            for u, x, y, on_query in ((s[0], int(s[2]), int(s[3]), True), (s[5], int(s[7]), int(s[8]), False)):
                for lo, hi, k in wanted.get(u, ()):
                    if min(hi, y) - max(lo, x) <= 0: continue
                    if a is None:
                        cg = next((t[5:] for t in s[12:] if t.startswith("cg:Z:")), None)
                        if cg is None: raise SystemExit(f"{paf}: no cg tag. The self-alignment needs minimap2 -c.")
                        a = Aln(s[0], int(s[2]), int(s[3]), s[4], s[5], int(s[7]), int(s[8]), cg)
                    found[k].append((a, on_query))
    return found


def compare(join, hits, fa, spacing, cover):
    '''One row per other unitig over the overlap: (sites, snvs, -share covered, unitig), fewest sites first.'''
    own = {join[2][:-1], join[3][:-1]}; best = {}
    for side, (u, lo, hi) in enumerate(zones(join, fa.length)):
        by = collections.defaultdict(lambda: [0, set()])
        for a, on_query in hits.get(side, ()):
            v = a.t if on_query else a.q
            if v in own: continue
            n, d = differences(a, on_query, lo, hi, fa); by[v][0] += n; by[v][1].update(x for x, _ in d)
        for v, (n, d) in by.items():
            c = min(1., n / max(1, hi - lo))
            if c >= cover and c > best.get(v, (0, 0, 0))[2]: best[v] = (spaced(sorted(d), spacing), len(d), c)
    return sorted((s, d, -c, v) for v, (s, d, c) in best.items())


def verdict(rows, minimum):
    if not rows: return "no_allele"
    return "phased" if rows[0][0] >= minimum else "weak" if rows[0][0] else "unphased"


def flank_sites(join, side, hits, alike, fa, reach):
    '''The sites beyond the overlap, nearest first, where this chain differs from the unitigs that the overlap does not tell it from.'''
    u, lo, hi = zones(join, fa.length)[side]; up = hi == fa.length(u) and (join[2 + side][-1] == "+") == (side == 0)
    a0, a1 = (max(0, lo - reach), lo) if up else (hi, min(fa.length(u), hi + reach))
    forward = join[2 + side][-1] == "+"; out = {}
    for a, on_query in hits.get(side, ()):
        v = a.t if on_query else a.q
        if v not in alike: continue
        for x, y in differences(a, on_query, a0, a1, fa)[1]:
            w = fa.get(u, x - HALF, x + HALF + 1); z = fa.get(v, y - HALF, y + HALF + 1)
            if len(w) != 2 * HALF + 1 or len(z) != len(w): continue
            if a.strand == "-": z = revcomp(z)
            if not forward: w, z = revcomp(w), revcomp(z)
            d = lo - x if up else x + 1 - hi
            if d not in out: out[d] = Site(d, w, z, v, y)
    return [out[d] for d in sorted(out)]


def side_call(seq, sites):
    '''+1 this chain's allele, -1 another, 0 neither or both'''
    own = other = 0
    for s in sites:
        a, b = s.own in seq, s.other in seq
        own += a and not b; other += b and not a
    return 1 if own > 2 * other else -1 if other > 2 * own else 0


def vote(seq, left, right, ploidy):
    '''"keep", "switch" or None for one read, in whichever direction it carries more of the words'''
    words = [w for s in left + right for w in (s.own, s.other)]; back = revcomp(seq)
    if sum(w in back for w in words) > sum(w in seq for w in words): seq = back
    a, b = side_call(seq, left), side_call(seq, right)
    if not a or not b: return None
    if a == b: return "keep" if a > 0 or ploidy == 2 else None
    return "switch"


def covering(paf, spans):
    '''Reads whose primary alignment covers a span: spans chain -> [(start, end, key)] -> key -> names'''
    found = collections.defaultdict(set)
    with gzip.open(paf, "rt") as f:
        for l in f:
            s = l.split("\t", 12)
            if s[5] not in spans or "tp:A:P" not in s[12]: continue
            x, y = int(s[7]), int(s[8])
            for lo, hi, k in spans[s[5]]:
                if x <= lo and y >= hi: found[k].add(s[0])
    return found


def fetch(reads, names, seqkit):
    '''The named reads, streamed from the file through seqkit grep'''
    if not names: return
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as t:
        t.write("\n".join(sorted(names)) + "\n"); t.flush()
        p = subprocess.Popen([seqkit, "grep", "-j", "4", "-f", t.name, reads], stdout=subprocess.PIPE)
        q = subprocess.Popen([seqkit, "fx2tab", "-i"], stdin=p.stdout, stdout=subprocess.PIPE); p.stdout.close()
        for l in q.stdout:
            s = l.rstrip(b"\n").split(b"\t"); yield s[0].decode(), s[1].upper()
        if q.wait() or p.wait(): raise SystemExit(f"seqkit failed on {reads}")


def read_votes(J, flanks, agp, mapped, reads, ploidy, words, seqkit):
    '''index of the join -> (reach, Counter of votes, names of the reads that switch), for the joins with a site on both sides'''
    P, _ = read_agp(agp); spans = collections.defaultdict(list); result = {}
    for i, (left, right) in flanks.items():
        if not left or not right: continue
        c, p, _, _, o = J[i]; lo, hi = p - o - left[0].distance, p + right[0].distance
        result[i] = hi - lo, collections.Counter(), set(); spans[c].append((lo - HALF, hi + HALF, i))
        (d, x), (e, y) = lift(P, left[0].unitig, left[0].at), lift(P, right[0].unitig, right[0].at)
        if d and d == e and abs(x - y) <= 2 * (hi - lo): spans[d].append((min(x, y) - HALF, max(x, y) + HALF, i))
    names = covering(mapped, spans); joins = collections.defaultdict(list)
    for i, v in names.items():
        for n in v: joins[n].append(i)
    seen = set()
    for n, seq in fetch(reads, set(joins), seqkit):
        if n in seen: continue
        seen.add(n)
        for i in joins[n]:
            left, right = flanks[i]; v = vote(seq, left[:words], right[:words], ploidy)
            if v: result[i][1][v] += 1
            if v == "switch": result[i][2].add(n)
    if len(seen) < len(joins): print(f"WARNING: {len(joins) - len(seen)} of {len(joins)} reads named in {mapped} are not in {reads}")
    return result


def settle(v, votes, minimum):
    '''The verdict after the reads: four to one, and at least the minimum'''
    k, s = votes["keep"], votes["switch"]
    return "reads_keep" if k >= minimum and k >= 4 * s else "reads_switch" if s >= minimum and s >= 4 * k else v


def same_reads(J, votes, switched):
    '''index of the join -> positions of the other switching joins of its chain that rest on the same reads: half or more of its own switch there too'''
    return {i: [J[k][1] for k in switched if k != i and J[k][0] == J[i][0] and 2 * len(votes[i][2] & votes[k][2]) >= len(votes[i][2])] for i in switched}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    [p.add_argument(x) for x in "joins unitigs paf out".split()]
    p.add_argument("--keep", help="unitigs that count as alleles, one per line (default: all)")
    p.add_argument("--minSites", type=int, default=3); p.add_argument("--spacing", type=int, default=1000)
    p.add_argument("--minCover", type=float, default=.5); p.add_argument("--ploidy", type=int, default=2)
    p.add_argument("--mapped"); p.add_argument("--agp"); p.add_argument("--reads"); p.add_argument("--seqkit", default="seqkit")
    p.add_argument("--reach", type=int, default=60000, help="how far past the overlap to look for a site (default 60000)")
    p.add_argument("--words", type=int, default=12); p.add_argument("--minReads", type=int, default=3); a = p.parse_args()
    if len({bool(a.mapped), bool(a.agp), bool(a.reads)}) > 1: p.error("--mapped, --agp and --reads go together")
    fa = Fasta(a.unitigs); J = list(read_joins(a.joins)); wanted = collections.defaultdict(list)
    for i, j in enumerate(J):
        for side, (u, lo, hi) in enumerate(zones(j, fa.length)):
            if hi > lo: wanted[u].append((lo - a.reach, hi + a.reach, (i, side)))
    keep = {l.strip() for l in open(a.keep)} if a.keep else None
    found = alignments(a.paf, wanted); tested, V, flanks, dropped = [], [], {}, {}
    for i, j in enumerate(J):
        every = {s: found.get((i, s), ()) for s in (0, 1)}
        hits = {s: [h for h in v if keep is None or (h[0].t if h[1] else h[0].q) in keep] for s, v in every.items()}; r = compare(j, hits, fa, a.spacing, a.minCover)
        tested.append(r); V.append(verdict(r, a.minSites)); w = V[i]
        if not r and keep is not None: hits = every; r = compare(j, hits, fa, a.spacing, a.minCover); w = verdict(r, a.minSites)
        if r is not tested[i] and r: dropped[i] = w, r[0]
        if a.reads and w in ("weak", "unphased"):
            alike = {x[3] for x in r if x[0] < a.minSites}
            flanks[i] = [flank_sites(j, s, hits, alike, fa, a.reach) for s in (0, 1)]
    votes = read_votes(J, flanks, a.agp, a.mapped, a.reads, a.ploidy, a.words, a.seqkit) if flanks else {}
    tally = collections.Counter(); verdicts = [settle(V[i], votes[i][1], a.minReads) if i in votes and i not in dropped else V[i] for i in range(len(J))]
    also = same_reads(J, votes, [i for i, v in enumerate(verdicts) if v == "reads_switch"])
    with open(a.out + ".part", "w") as o:
        o.write("#chain\tpos\tleft\tright\toverlap\tverdict\tsites\tsnvs\tcover\tallele\talleles\treach\treads\tkeep\tswitch\tsame_reads_at\tdropped_verdict\tdropped_sites\tdropped_allele\tdropped_keep\tdropped_switch\n")
        for i, (j, r) in enumerate(zip(J, tested)):
            reach, n, _ = votes.get(i, (".", None, None)); v = verdicts[i]; tally[v] += 1; other = ["."] * 5
            if i in dropped:
                w, q = dropped[i]; other = [settle(w, n, a.minReads) if n else w, q[0], q[3], *((n["keep"], n["switch"]) if n is not None else "..")]; reach, n = ".", None
            s, d, c, u = r[0] if r else (".", ".", 0, ".")
            print(*j, v, s, d, f"{-c:.2f}", u, len(r), reach, *((sum(n.values()), n["keep"], n["switch"]) if n is not None else "..."), ",".join(map(str, also.get(i, ()))) or ".", *other, sep="\t", file=o)
    os.replace(a.out + ".part", a.out)
    print(f"{len(J)} joins: " + ", ".join(f"{n} {k}" for k, n in tally.most_common()))


if __name__ == "__main__": main()
