#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Haplotype-aware gap filling from long reads mapped competitively to all haplotypes.

The reads must be mapped (minimap2, PAF, no secondary alignments) to the whole assembly: every
pseudochromosome of every haplotype plus the unplaced sequences, so that each read lands on the
haplotype it matches best and its MAPQ says how uniquely. A gap is filled only from reads that

  1. anchor >= --minAnchor bp in BOTH flanks with MAPQ >= --minMapq (the read belongs to this
     haplotype at both ends, not to a homolog), reaching the gap edge (within --slack bp), in a
     consistent order and orientation. Each read then gets one place across both flanks together (gaplib.py place):
     in a repeat, a read that fits several spacings has no say, and with < --minReads (or under a quarter) that know the gap stays open
     (ambiguous_repeat). So it does where the reads near the closed gap, crossing or not, do not prove its length
     (gaplib.py unproved): some of them hold more than is written, a homolog has more there and too few reads cross as written, or the join lies in a repeat whose units too few of them count;
  2. are of this haplotype, as far as differences in the flanks tell (gaplib.py sort_haplotypes): the others are left out. Where
     hardly a read has the bases of either flank the gap stays open (other_haplotype); where reads fit one flank only the note says
     two_haplotypes, and the vote decides; and
  3. agree with each other: the fill each read spells between fixed cut points in the flanks is
     >= --minIdentity identical to the medoid fill for >= --minAgree of the reads (and
     >= --minReads reads). A read that finds no place agrees with nothing.

The fill is the medoid read's sequence between the cut points (with --consensus, the consensus of the reads that agree). The cut points sit at the flank
ends, moved inwards (trimming the flank by <= --maxTrim bp) only where the reads stop matching a
flank before its end. Where the reads show the flanks overlap, the overlap is removed instead, if it stands on both
flanks at >= --minIdentity (else overlap_differs).
With --hap, a gap beside an array stays open (array_depth): one where a flank reads over --maxDepth haplotypes, by the reads given here or by --depth.
An overlap longer than the component at the gap edge is removed with whole components, but only where
the read depth of its two copies adds up to one copy (--depth): two copies of a repeat look the same
to the reads across the gap, and would be made one.
Each fill is checked by realigning the spanning reads to the new local sequence: >= --minReads
must align through the fill +/- 1 kb without an indel > 50 bp.

Reads anchored uniquely at a gap edge that continue elsewhere (another scaffold, or far away on
this one) are counted; when they outnumber the spanning reads the join is reported as
'read_conflict' (a candidate misjoin for curation) and not filled.

Outputs (--out prefix):
  .agp            the input AGP with the filled gaps replaced (fill components rf_[TAG_]SCAFFOLD_N; N continues past names already in the
                  input AGP, and --fillTag keeps each pass's names apart: a later FASTA would otherwise silently replace an earlier fill)
  .fills.fasta    the fill sequences (components of the AGP besides the unitigs)
  .report.tsv     one row per gap of the input AGP
  .membership.tsv fill component -> scaffold, how = readfill
  .excised.tsv    components removed as false duplications (see below)
  .conflicts.tsv  for every read_conflict, each place where >= --minReads of its reads go on: `reads` that do, `across_gap` those that cross the gap instead, `past_position` those that
                  run over that place as it is written (within --window of the gap), and `trim`, the flank and the bp to take off it
                  with which they would cross the gap, where no more reads run over the place than skip to it
  .links.tsv      for every gap edge, where uniquely anchored reads continue instead (curation hints)

False duplications. When uniquely anchored reads leave the left edge of one gap and continue, in
the same direction, at the right edge of a later gap on the same scaffold, the segment between is
not in this haplotype. It is excised if >= --minDupCover of it also has a copy elsewhere in
--target at >= --minDupIdentity (a homozygous or other-haplotype copy placed twice); the two
gaps are then bridged from those reads like any other gap (or left as one gap). Segments without
such a copy are unique sequence in the wrong place: they are only reported.

Usage: readfill.py --agp in.agp --fasta in.fasta --paf reads.paf.gz --reads reads.fasta --out prefix
'''
import os, re, sys, gzip, bisect, argparse, tempfile, statistics, subprocess, collections, concurrent.futures
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chainlib import ChainDepth
from gaplib import LOCAL, Fasta, parse_paf, crossing, rc, run_minimap2, q_at, t_at, max_indel, edit_distance, overlap_identity, place, sort_haplotypes, consensus_fill, unproved, homologs, PROOF, MAX_TRIM, far_ends, say_lengths
try:
    import parasail
except ImportError:
    parasail = None

def read_agp(path):
    rows = collections.defaultdict(list)
    for l in open(path):
        if l.startswith("#"): continue
        s = l.rstrip("\n").split("\t")
        rows[s[0]].append(s)
    return rows

def clen(r): return int(r[7]) - int(r[6]) + 1

def whole_trim(rs, edits, k, trim, step):
    '''Whole components off a flank, from row k away from the gap (step -1 or 1), while the trim covers them. -> (rows taken, the row
    then at the edge, bp left to trim from it), or None where that would take the last component before another gap, or touch a row
    that another join has changed'''
    out = []
    while trim >= clen(rs[k]):
        n = k + step
        if not 0 <= n < len(rs) or rs[n][4] in ("N", "U") or k in edits or n in edits: return None
        trim -= clen(rs[k]); out.append(k); k = n
    return out, k, trim

def side_depths(rs, i, i2, n, depth):
    '''Read depth of the n bp before the gap (rows i to i2) and of the n bp after it, less at another gap or the scaffold's end: [left, right].
    None for a side where under half of the bases asked for have a depth.'''
    out = []
    for k, step in ((i - 1, -1), (i2 + 1, 1)):
        bp = s = 0; need = n
        while need > 0 and 0 <= k < len(rs) and rs[k][4] not in ("N", "U"):
            r = rs[k]; x0, x1 = int(r[6]) - 1, int(r[7]); m = min(need, x1 - x0)
            x0, x1 = (x1 - m, x1) if (r[8] == "+") == (step == -1) else (x0, x0 + m)   # the end that faces the gap
            b, d, _ = depth.over(r[5], x0, x1); bp += b; s += d; need -= m; k += step
        out.append(s / bp if bp and bp >= n / 2 else None)
    return out

def flank_copies(rs, i, i2, n, depth, hap):
    '''side_depths added up, in copies. One overlap written on both sides has one copy's reads between them; two copies of a repeat have two. None where a side has no depth.'''
    d = side_depths(rs, i, i2, n, depth)
    return None if None in d else sum(d) / hap

def identity(a, b, mm2, tmp):
    '''matching bases / longer length'''
    la, lb = len(a), len(b)
    if max(la, lb) == 0: return 1.0
    if min(la, lb) == 0: return 0.0
    if min(la, lb) / max(la, lb) < 0.9: return min(la, lb) / max(la, lb) * 0.9 # cannot be similar
    if max(la, lb) <= 3000 and parasail is not None:
        r = parasail.nw_stats_striped_16(a, b, 5, 2, parasail.dnafull)
        return r.matches / max(la, lb)
    if max(la, lb) <= 3000: return 1 - edit_distance(a, b) / max(la, lb) # no parasail; minimap2 cannot align so short a sequence whole
    fa, fb = os.path.join(tmp, "a.fa"), os.path.join(tmp, "b.fa")
    open(fa, "w").write(f">a\n{a}\n"); open(fb, "w").write(f">b\n{b}\n")
    out = subprocess.run([mm2, "-x", "asm20", "-c", "-t", "1", fa, fb], capture_output=True, text=True, check=True).stdout
    m = sum(int(s.split("\t")[9]) for s in out.splitlines() if "tp:A:P" in s and s.split("\t")[4] == "+")
    return min(1.0, m / max(la, lb))

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--agp", required=True, help="AGP over the unitigs")
    p.add_argument("--fasta", required=True, help="the AGP's scaffold FASTA (with .fai)")
    p.add_argument("--paf", required=True, help="reads mapped to the whole assembly + unplaced (minimap2, --secondary=no)")
    p.add_argument("--reads", required=True, help="the reads: FASTA or FASTQ, gzipped or not")
    p.add_argument("--out", required=True)
    p.add_argument("--gapfillReport", help="optional TSV annotating each gap with a graph outcome: id, left unitig with strand, right unitig with strand, outcome")
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--seqkit", default="seqkit")
    p.add_argument("--preset", default="lr:hq", help="minimap2 preset for the reads (lr:hq corrected/Q20 ONT, map-hifi, map-ont)")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--fillTag", default="", help="tag in fill names, rf_TAG_SCAFFOLD_N: one per pass (retry, raw)")
    p.add_argument("--minMapq", type=int, default=20)
    p.add_argument("--minAnchor", type=int, default=5000)
    p.add_argument("--slack", type=int, default=1000, help="anchors must reach within this of the gap edge")
    p.add_argument("--maxTrim", type=int, default=MAX_TRIM, help="most bp taken off a flank whose end the reads do not match. Over the default, the flanks are first cut where most of the reads leave them; a gap where they do not leave together is judged as with the default")
    p.add_argument("--maxOverlap", type=int, default=50000, help="largest flank overlap accepted from the reads")
    p.add_argument("--window", type=int, default=60000, help="flank length used for the local realignment")
    p.add_argument("--minReads", type=int, default=2)
    p.add_argument("--minAgree", type=float, default=0.75)
    p.add_argument("--minIdentity", type=float, default=0.98)
    p.add_argument("--consensus", action="store_true", help="fill with the consensus of the reads that agree, where there are 3 or more, not with one of them (stage 13: a raw read keeps about 1%% error)")
    p.add_argument("--target", help="the FASTA the reads were mapped to (assembly + unplaced): enables excision of "
                   "segments that reads skip and that are duplicated elsewhere")
    p.add_argument("--assembly", help="FASTA (with .fai) with the scaffolds of all haplotypes, if --fasta lacks some: a read that fits a homolog (chr_h1, chr_h2) from end to end does not speak against a closure, and where a homolog has more between the same flanks, or unplaced sequence looks like the missing piece, 3 reads have to cross the place as it is closed")
    p.add_argument("--chains", help="the chain AGP of --depth (12_broken/chains.agp)"); p.add_argument("--hap", type=float, help="read depth of one haplotype, for --depth")
    p.add_argument("--depth", help="read depth in windows along the chains (11_ont_chains/depth.windows.tsv). With it, a flank overlap longer than the component at the "
                   "gap edge may remove whole components, where the reads there are one copy's; without it such a gap stays (trim_too_long)")
    p.add_argument("--maxDepth", type=float, default=4.4, help="with --depth: a gap is an array's, and stays open (array_depth), where the last --arrayFlank bp of either flank read over this "
                   "many times one haplotype. The stages give repeat_depth / hap_depth, which is over what all haplotypes together read")
    p.add_argument("--arrayFlank", type=int, default=20000)
    p.add_argument("--maxCopies", type=float, default=1.5, help="whole components go only where the reads of the two sides add up to this many copies or fewer")
    p.add_argument("--maxExcise", type=int, default=2000000, help="longest segment that may be excised")
    p.add_argument("--minDupCover", type=float, default=0.9, help="excise only if >= this fraction of the segment ...")
    p.add_argument("--minDupIdentity", type=float, default=0.99, help="... has a copy elsewhere at >= this identity")
    a = p.parse_args()
    if a.depth and not (a.chains and a.hap): p.error("--depth needs --chains and --hap")
    depth = ChainDepth(a.chains, a.depth) if a.depth else None
    slack = a.slack
    if a.maxTrim > MAX_TRIM: a.slack = max(a.slack, a.maxTrim)      # the reads end as far from the gap as the trim that is asked for

    rows = read_agp(a.agp)
    gaps = [] # (scaf, row index, g0, g1) 0-based half-open
    for sc, rs in rows.items():
        for i, r in enumerate(rs):
            if r[4] in ("N", "U") and 0 < i < len(rs) - 1 and rs[i-1][4] not in ("N", "U") and rs[i+1][4] not in ("N", "U"):
                gaps.append((sc, i, int(r[1]) - 1, int(r[2])))
    gid = { (g[0], g[1]): f"{g[0]}:{g[2]+1}" for g in gaps }
    byscaf = collections.defaultdict(list)
    for g in gaps: byscaf[g[0]].append(g)
    for v in byscaf.values(): v.sort(key=lambda g: g[2])
    starts = { k: [ g[2] for g in v ] for k, v in byscaf.items() }
    print(f"# {len(gaps)} gaps", file=sys.stderr)

    def near(t, ts, te):
        '''gaps of scaffold t whose edge this alignment touches'''
        if t not in byscaf: return []
        v, out = byscaf[t], []
        i = bisect.bisect_right(starts[t], te + a.slack) - 1
        while i >= 0 and v[i][3] >= ts - a.slack - 10**6:
            g = v[i]
            if (te >= g[2] - a.slack and ts <= g[2] - a.minAnchor) or (ts <= g[3] + a.slack and te >= g[3] + a.minAnchor):
                out.append(g)
            i -= 1
        return out

    # pass 1: reads touching a gap edge; pass 2: all their alignments
    op = (lambda f: gzip.open(f, "rt")) if a.paf.endswith(".gz") else open
    touch = set(); near_ = collections.defaultdict(dict); placed = collections.defaultdict(list); beside = collections.defaultdict(lambda: [0] * 4)     # gap -> bp of alignments, any MAPQ, in the last 5 and 20 kb of the left flank and the first of the right
    with op(a.paf) as fh:
        for l in fh:
            x = parse_paf(l)
            if near(x.t, x.ts, x.te): touch.add(x.q)
            v = byscaf.get(x.t, ()); i = bisect.bisect_left(starts[x.t], x.ts - 10**6) if v else 0
            while i < len(v) and v[i][2] - a.window < x.te:
                for k, (u0, u1) in enumerate((v[i][2] - w, v[i][2]) if not side else (v[i][3], v[i][3] + w) for side in (0, 1) for w in (5000, a.arrayFlank)): beside[v[i]][k] += max(0, min(u1, x.te) - max(u0, x.ts))
                if min(x.te, v[i][3] + a.window) - max(x.ts, v[i][2] - a.window) >= 1500: near_[v[i]][x.q] = x.ql; placed[v[i]].append((x.ts, x.te, x.q))      # all reads beside the gap, for reads_against and .conflicts.tsv
                i += 1
    alns = collections.defaultdict(list)
    with op(a.paf) as fh:
        for l in fh:
            q = l.split("\t", 1)[0]
            if q in touch: alns[q].append(parse_paf(l))
    print(f"# {len(touch)} reads touch a gap edge", file=sys.stderr)

    # classify reads per gap
    span = collections.defaultdict(dict)     # gap -> read -> (strand, mapq)
    lowq = collections.defaultdict(set)
    elsewhere = collections.defaultdict(lambda: collections.Counter()) # gap -> target -> reads
    deadend = collections.Counter()
    links = []                               # gap edge -> where uniquely anchored reads continue instead
    skiplinks = []                           # ... the subset continuing along the same scaffold
    for q, xs in alns.items():
        for g in { g for x in xs for g in near(x.t, x.ts, x.te) }:
            sc, _, g0, g1 = g
            L, R, best = crossing(xs, sc, g0, g1, a.slack, a.minAnchor, a.maxOverlap)
            if best:
                if best[1] >= a.minMapq: span[g][q] = best
                else: lowq[g].add(q)
                continue
            # not spanning: does a unique edge anchor continue elsewhere?
            for side, A in (("L", L), ("R", R)):
                for x in A:
                    if x.mapq < a.minMapq: continue
                    lo, hi = (x.oqe, x.ql) if side == "L" else (0, x.oqs)
                    if hi - lo < a.minAnchor: continue
                    other = [ y for y in xs if y is not x and y.mapq >= a.minMapq
                              and min(hi, y.oqe) - max(lo, y.oqs) >= a.minAnchor ]
                    if other:
                        y = max(other, key=lambda y: y.qe - y.qs)
                        elsewhere[g][y.t if y.t != sc else f"{sc}:{y.ts//50000*50}kb"] += 1
                        # where the read joins y, and whether it runs along y in the same direction
                        same = y.strand == x.strand
                        jpos = (y.ts if same else y.te) if side == "L" else (y.te if same else y.ts)
                        links.append((gid[(sc, g[1])], side, q, y.t, jpos, "same" if same else "opposite", min(x.mapq, y.mapq)))
                        if y.t == sc and same: skiplinks.append((g, side, q, jpos, x.strand, min(x.mapq, y.mapq)))
                    else: deadend[g] += 1

    # Joins that skip a segment: reads leave the left edge of gap g1 and continue, in the same
    # direction, at the right edge of a later gap g2 (and/or the reverse). The segment between is
    # excised when it also has a near-identical copy elsewhere (a false duplication).
    skip = collections.defaultdict(dict)
    for g, side, q, j, strand, mq in skiplinks:
        sc = g[0]
        for g2 in byscaf[sc]:
            if side == "L" and g2[2] > g[2] and abs(j - g2[3]) <= a.slack: skip[(g, g2)][q] = (strand, mq)
            if side == "R" and g2[2] < g[2] and abs(j - g2[2]) <= a.slack: skip[(g2, g)][q] = (strand, mq)
    skipc = sorted(((k, v) for k, v in skip.items() if len(v) >= a.minReads and k[1][2] - k[0][3] <= a.maxExcise),
                   key=lambda kv: -len(kv[1]))
    dup = {}
    if skipc and a.target:
        d = tempfile.mkdtemp(prefix="readfill.excise.", dir=os.path.dirname(os.path.abspath(a.out)))
        asm0 = Fasta(a.fasta)
        # 10 kb chunks: a copy split across places, or one a whole-segment alignment ranks as a
        # weak secondary, still counts
        own, chunks = {}, collections.defaultdict(list)
        with open(os.path.join(d, "seg.fa"), "w") as fh:
            for (g1, g2), _ in skipc:
                k = gid[(g1[0], g1[1])]; own[k] = (g1[0], g1[3], g2[2])
                seq = asm0.get(g1[0], g1[3], g2[2])
                for o in range(0, len(seq), 10000):
                    c = seq[o:o + 10000]
                    if len(c) - c.count("N") >= 1000:
                        fh.write(f">{k}|{o}\n{c}\n"); chunks[k].append((o, len(c) - c.count("N")))
        out = subprocess.run([a.minimap2, "-I", "1000G", "-x", "asm5", "-c", "-t", str(a.threads), "--secondary=yes", "-N", "50", "-p", "0.5",
                              a.target, os.path.join(d, "seg.fa")], capture_output=True, text=True, check=True).stdout
        cov = collections.defaultdict(list)
        for l in out.splitlines():
            x = l.split("\t"); k, o = x[0].split("|")
            sc, s0, s1 = own[k]
            if x[5] == sc and int(x[7]) < s1 and int(x[8]) > s0: continue # itself
            if int(x[9]) / int(x[10]) >= a.minDupIdentity: cov[x[0]].append((int(x[2]), int(x[3])))
        for k, cs in chunks.items():
            c = 0
            for o, n in cs:
                end = 0
                for x0, x1 in sorted(cov[f"{k}|{o}"]):
                    if x1 > end: c += x1 - max(x0, end); end = x1
            dup[k] = min(1.0, c / max(1, sum(n for _, n in cs)))
        with open(a.out + ".skipped.tsv", "w") as fh:
            fh.write("#join_id\tscaffold\tstart\tend\tskip_reads\tdup_cover\n")
            for (g1, g2), v in skipc:
                k = gid[(g1[0], g1[1])]
                fh.write(f"{k}\t{g1[0]}\t{g1[3]+1}\t{g2[2]}\t{len(v)}\t{dup[k]:.3f}\n")
        subprocess.run(["rm", "-rf", d])
    joins, inside, excise = [], set(), {}
    for (g1, g2), v in skipc:
        if dup.get(gid[(g1[0], g1[1])], 0) < a.minDupCover: continue
        rr = set(range(g1[1], g2[1] + 1))
        if any((g1[0], i) in inside for i in rr): continue
        inside |= { (g1[0], i) for i in rr }
        J = (g1[0], g1[1], g2[1], g1[2], g2[3]); joins.append(J); span[J] = v; excise[J] = (g1, g2)
    for g in gaps:
        if (g[0], g[1]) not in inside: joins.append((g[0], g[1], g[1], g[2], g[3])); span[joins[-1]] = span[g]
    for J in joins:
        g = next(g for g in gaps if (g[0], g[1]) == (J[0], J[1]))
        if J not in excise: lowq[J] = lowq[g]; elsewhere[J] = elsewhere[g]; deadend[J] = deadend[g]
    print(f"# {len(skipc)} segments skipped by >= {a.minReads} reads; {len(excise)} duplicated elsewhere -> excised", file=sys.stderr)

    # A flank in an array holds the reads of many copies: whatever crosses there does not show how many copies the gap has lost. No closure, and no retry.
    # Two measures, since correction can lose nearly all of an array's reads: the reads given here beside the gap (raw ones show an array that corrected ones do not), and --depth.
    array = {}
    if a.hap:
        for J in joins:
            if span[J] or lowq[J]:
                g = next(g for g in gaps if (g[0], g[1]) == (J[0], J[1])); x = [ n / w for n, w in zip(beside[g], (5000, a.arrayFlank) * 2) ]
                if depth: x += [ y for y in side_depths(rows[J[0]], J[1], J[2], a.arrayFlank, depth) if y is not None ]
                if max(x) > a.maxDepth * a.hap: array[J] = max(x) / a.hap
    # read sequences needed for the fills
    cand = [ J for J in joins if len(span[J]) >= a.minReads and J not in array ]
    by = { (g[0], g[1]): v for g, v in near_.items() }
    beside_ = { J: set(sorted(v, key=lambda q: (-v[q], q))[:1000]) for J in cand for v in ({ **by.get((J[0], J[1]), {}), **by.get((J[0], J[2]), {}) },) }     # the longest 1,000
    need = { q for g in cand for q in (*span[g], *beside_[g]) }
    tmp = tempfile.mkdtemp(prefix="readfill.", dir=os.path.dirname(os.path.abspath(a.out)))
    names = os.path.join(tmp, "names.txt"); rf = os.path.join(tmp, "reads.fasta")
    open(names, "w").write("".join(q + "\n" for q in sorted(need)))
    if need:
        subprocess.run(f"{a.seqkit} grep -j {a.threads} -f {names} {a.reads} | {a.seqkit} fq2fa | {a.seqkit} seq -w 0 > {rf} && {a.seqkit} faidx {rf}",
                       shell=True, check=True)
    else:
        open(rf, "w").close(); open(rf + ".fai", "w").close()
    reads = Fasta(rf)
    asm = Fasta(a.fasta); whole = Fasta(a.assembly) if a.assembly else asm
    print(f"# {len(cand)} joins with >= {a.minReads} uniquely anchored spanning reads ({len(need)} reads)", file=sys.stderr)

    each = max(1, a.threads // max(1, len(cand)))     # minimap2 threads per gap, where there are fewer gaps than threads

    def build(g):
        '''-> (status, note, bp off the left flank, bp off the right, fill, n_agree, ident_median, n_support)'''
        sc, _, _, g0, g1 = g
        d = tempfile.mkdtemp(dir=tmp)
        flanks = lambda w: (asm.get(sc, max(0, g0 - w), g0), asm.get(sc, g1, g1 + w)); w = a.window; tl = tr = 0
        rseq = { q: (reads.get(q) if st == "+" else rc(reads.get(q))) for q, (st, _) in span[g].items() }
        if a.maxTrim > MAX_TRIM:
            Lw, Rw = flanks(w + a.maxTrim); tl, tr, n = far_ends(rseq, Lw, Rw, a.minimap2, a.preset, d, a.maxTrim, each)
            if not (tl or tr):      # the trim is meant for another gap of the scaffold: this one is judged as without it
                rseq = { q: s for q, s in rseq.items() if g in excise or (crossing(alns[q], sc, g0, g1, slack, a.minAnchor, a.maxOverlap)[2] or (0, -1))[1] >= a.minMapq }
                if len(rseq) < a.minReads: return ("too_few_reads", f"{len(rseq)} reads reach the gap, and those that end up to {a.maxTrim} bp from it do not leave the flanks at one place", 0, 0, "", 0, 0, 0)
        if tl or tr:
            w += a.maxTrim; Lw = Lw[:len(Lw) - tl]; Rw = Rw[tr:]
            for h in gaps:      # the reads of what is cut away by hand do not speak against the closure without it
                if (h[0], h[1]) in ((g[0], g[1]), (g[0], g[2])): beside_[g] -= { q for ts, te, q in placed[h] if min(te, g0) - max(ts, g0 - tl) >= 1500 or min(te, g1 + tr) - max(ts, g1) >= 1500 }
        else: Lw, Rw = flanks(w)
        more = asm.get(sc, max(0, g0 - w - a.window), max(0, g0 - w)), asm.get(sc, g1 + w, g1 + w + a.window)
        P, clear, vague, off, alien = place(rseq, Lw, Rw, a.minimap2, a.preset, d, min(a.maxTrim, MAX_TRIM), a.maxOverlap, a.minAnchor, each)
        qf = os.path.join(d, "reads.fa")
        if len(P) < a.minReads:
            obs = (f"; the reads stop matching the left flank a median {statistics.median(x for x, _ in off.values()):.0f} bp "
                   f"before the gap and start on the right flank {statistics.median(x for _, x in off.values()):.0f} bp after it") if off else ""
            return ("local_realign_failed", f"{len(P)} reads realign to both flank ends within --maxTrim{obs}", 0, 0, "", 0, 0, 0)
        if len(clear) < max(a.minReads, len(P) / 4):
            return ("ambiguous_repeat", f"{len(vague)} of {len(P)} reads fit both flanks at more than one spacing (a repeat on both sides), so they do not show the length", 0, 0, "", len(clear), 0, 0)
        cutL = min(v.L.te for v in P.values()); cutR = max(v.R.ts for v in P.values())
        this, other, unclear, sites, shared, doubt, switch, oneside = sort_haplotypes(P, rseq, { q: v[0] for q, v in span[g].items() if q in rseq }, cutL, cutR)
        note = f"reads by haplotype, from {sites} differences in the flanks: {len(this)} as the flanks, {len(other)} other, {len(unclear)} unclear" if sites else ""
        if switch or oneside: note += ("; " if note else "") + f"two_haplotypes: {switch or oneside}"
        if doubt: return ("other_haplotype", doubt, 0, 0, "", 0, 0, 0)
        lost = len(rseq) - len(P) - len(alien)     # reads across the gap that could not be placed: they agree with nothing
        # reads of the other haplotype have no say; those the flanks cannot tell apart have one, unless they stand in the way of reads known to be this haplotype's
        for use in ([ set(P) - other ] + ([ this ] if unclear else [])):
            res = vote(g, { q: {"L": P[q].L, "R": P[q].R} for q in P if q in use }, clear & use, lost, rseq, Lw, Rw, more, qf, d)
            if res[0] == "filled": break
        if sites and unclear and res[0] == "filled": note += " (left out)" if use == this else " (used)"
        if tl or tr: note = f"cut where {n} of {len(rseq)} reads leave the flanks, {tl} bp before and {tr} bp after the gap" + ("; " if note else "") + note
        return (res[0], "; ".join(x for x in (note, res[1]) if x), len(Lw) - res[2], tr + res[3], *res[4:])      # the bases taken off each flank

    def vote(g, ok, clear, lost, rseq, Lw, Rw, more, qf, d):
        '''the outcome from the reads in ok; those not in clear fit more than one length, and add nothing to the number that agree. lost: reads with no place'''
        n = len(ok) + lost
        if not clear: return ("ambiguous_repeat", f"none of the {len(ok)} reads that count shows the length (a repeat on both sides)", len(Lw), 0, "", 0, 0, 0)
        cutL = min(v["L"].te for v in ok.values()); cutR = max(v["R"].ts for v in ok.values())
        qa = { q: q_at(v["L"], cutL) for q, v in ok.items() }
        qb = { q: q_at(v["R"], cutR) for q, v in ok.items() }
        note = ""; between = "; bp between the flanks (reads): " + say_lengths(qb[q] - qa[q] for q in ok)
        # 3 bases either way are read errors: such a read goes with the others
        if statistics.median_low(qb[q] - qa[q] for q in sorted(clear)) < 0:
            over = [ q for q in ok if qb[q] - qa[q] <= 3 ]
            if len(over) < n * a.minAgree:
                return ("inconsistent", f"{len(over)} of {n} reads overlap the flanks{between}", cutL, cutR, "", 0, 0, 0)
            ts_ = sorted(t_at(ok[q]["R"], qa[q]) for q in over)
            cutR = max(0, ts_[len(ts_) // 2]) # median position in R that follows the left cut
            if cutR > 0:
                like = overlap_identity(Lw, Rw, cutL, cutR)
                if like < a.minIdentity:
                    return ("overlap_differs", f"{len(over)} of {len(ok)} reads overlap the flanks by {cutR} bp, but that much of the two flanks is only {like:.1%} alike: not one stretch written twice", cutL, cutR, "", 0, 0, 0)
            agree = [ q for q in over if abs(t_at(ok[q]["R"], qa[q]) - cutR) <= 50 ]
            fills = { q: "" for q in agree }; med = 1.0
            note = f"flanks overlap: right flank trimmed by {cutR} bp"
            best = None
        else:
            fills = { q: rseq[q][qa[q]:qb[q]] for q in ok if qb[q] - qa[q] >= -3 }
            qs_ = list(fills)
            M = { (i, j): 1.0 for i in qs_ for j in qs_ if i == j }
            for i in range(len(qs_)):
                for j in range(i + 1, len(qs_)):
                    M[(qs_[i], qs_[j])] = M[(qs_[j], qs_[i])] = identity(fills[qs_[i]], fills[qs_[j]], a.minimap2, d)
            best = max(qs_, key=lambda i: (sum(M[(i, j)] for j in qs_), -abs(len(fills[i]) - statistics.median(len(f) for f in fills.values()))))
            agree = [ j for j in qs_ if M[(best, j)] >= a.minIdentity or (max(len(fills[best]), len(fills[j])) < 200 and edit_distance(fills[best], fills[j]) <= 3) ]
            others = [ M[(best, j)] for j in qs_ if j != best ]
            med = statistics.median(others) if others else 1.0
        if len(clear & set(agree)) < a.minReads or len(agree) < n * a.minAgree:
            return ("inconsistent", f"{len(agree)} of {n} reads agree with the medoid fill{between}", cutL, cutR, "", len(agree), med, 0)
        fill = fills[best] if best else ""
        if a.consensus and fill and len(agree) > 2:
            lf, rf_ = Lw[max(0, cutL - 1000):cutL], Rw[cutR:cutR + 1000]
            new = consensus_fill({ q: rseq[q][max(0, q_at(ok[q]["L"], cutL - len(lf))):q_at(ok[q]["R"], cutR + len(rf_))] for q in agree }, lf, fill, rf_, a.minimap2, a.preset, d)[0]
            if new and identity(new, fill, a.minimap2, d) >= a.minIdentity: fill = new; note = f"consensus of {len(agree)} reads"
        # check: the spanning reads realign through the new local sequence
        new = Lw[:cutL] + fill + Rw[cutR:]
        nref = os.path.join(d, "new.fa"); open(nref, "w").write(f">N\n{new}\n")
        t0, t1 = cutL - 1000, cutL + len(fill) + 1000
        sup = set(); best_ = {}
        for x in run_minimap2(a.minimap2, a.preset, nref, qf, ("--eqx", *LOCAL, "-t", str(each))):
            if x.q in agree and x.strand == "+" and (x.q not in best_ or x.te - x.ts > best_[x.q].te - best_[x.q].ts): best_[x.q] = x
            if x.q in ok and x.strand == "+" and x.ts <= t0 and x.te >= t1 and max_indel(x, cutL - 500, cutL + len(fill) + 500) <= 50:
                sup.add(x.q)
        if len(sup) < a.minReads:
            return ("check_failed", f"only {len(sup)} reads align through the filled sequence", cutL, cutR, fill, len(agree), med, len(sup))
        why = unproved(new, cutL, cutL + len(fill), best_, rseq, { q: reads.get(q) for q in beside_[g] }, more, PROOF["raw" if a.consensus else "corrected"], a.minimap2, a.preset, d, each, homologs(whole, g[0]))
        if why: return ("ambiguous_repeat", why, cutL, cutR, "", len(agree), med, len(sup))
        return ("filled", note, cutL, cutR, fill, len(agree), med, len(sup))

    results = {}
    with concurrent.futures.ThreadPoolExecutor(a.threads) as ex:
        futs = { ex.submit(build, g): g for g in cand }
        for f in concurrent.futures.as_completed(futs):
            g = futs[f]
            try: results[g] = f.result()
            except subprocess.CalledProcessError as e: results[g] = ("error", str(e)[:200], 0, 0, "", 0, 0, 0)

    # graph outcome of each gap (from --gapfillReport), keyed by its flanking unitigs
    graph = {}
    if a.gapfillReport:
        for l in open(a.gapfillReport):
            if l.startswith("#"): continue
            s = l.rstrip("\n").split("\t")
            graph[(s[1][:-1], s[2][:-1])] = s[3]

    # where the reads of a read_conflict go, how many reads hold that place as it is written, and the trim with which they would cross the gap
    def conflict_rows(g):
        out = []; v = [ (l[1], l[3], l[5], l[4]) for l in links if l[0] == gid[(g[0], g[1])] ]; g0, g1 = g[3], g[4]
        while v:
            x = max(v, key=lambda x: sum(y[:3] == x[:3] and abs(y[3] - x[3]) <= 1000 for y in v)); m = [ y for y in v if y[:3] == x[:3] and abs(y[3] - x[3]) <= 1000 ]; v = [ y for y in v if y not in m ]
            if len(m) < a.minReads: break
            side, t, way, _ = x; j = statistics.median_low(y[3] for y in m); trim = 0
            if t == g[0] and way == "same": trim = j - g1 if side == "L" else g0 - j
            if any(min(g1, j) <= h[2] < max(g0, j) for h in byscaf[g[0]] if h[1] != g[1]): trim = 0      # a trim ends at the next gap
            past = len({ q for ts, te, q in placed[next(h for h in gaps if (h[0], h[1]) == (g[0], g[1]))] if ts <= j - 2000 and te >= j + 2000 }) if t == g[0] and g0 - a.window < j < g1 + a.window else "."
            out.append((gid[(g[0], g[1])], side, t, j + 1, way, len(m), len(span[g]) + len(lowq[g]), past, f"{'right' if side == 'L' else 'left'}:{trim}" if a.maxTrim < trim <= min(a.maxOverlap, a.window) and len(m) >= past else "."))
        return out

    # new AGP
    out_agp = open(a.out + ".agp", "w"); out_agp.write("##agp-version 2.1\n")
    out_fa = open(a.out + ".fills.fasta", "w")
    exc = open(a.out + ".excised.tsv", "w")
    exc.write("#join_id\tscaffold\tstart\tend\tcomponent\tcomp_start\tcomp_end\tstrand\tskip_reads\tdup_cover\n")
    memb = open(a.out + ".membership.tsv", "w"); memb.write("#contig\tscaffold\thow\n")
    rep = open(a.out + ".report.tsv", "w")
    rep.write("#gap_id\tleft\tright\tgraph_outcome\tmethod\tfilled\tspan_unique\tspan_lowmapq\telsewhere\tdeadend\t"
              "agree\tidentity_median\tsupport_after\ttrim_left\ttrim_right\tfill_bp\tnote\n")
    conf = open(a.out + ".conflicts.tsv", "w"); conf.write("#gap_id\tedge\tto\tposition\tdirection\treads\tacross_gap\tpast_position\ttrim\n")
    summary = collections.Counter(); added = trimmed = 0; excised_bp = [0]
    for sc in sorted(rows, key=lambda s: [ int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s) ]):
        rs = [ list(r) for r in rows[sc] ]
        edits = {} # gap row -> fill component row (or None)
        pre = f"rf_{a.fillTag + '_' if a.fillTag else ''}{sc}_"
        nfill = max([int(r[5][len(pre):]) for r in rs if r[4] == "W" and r[5].startswith(pre) and r[5][len(pre):].isdigit()] or [0])
        for g in sorted((J for J in joins if J[0] == sc), key=lambda J: J[1]):
            _, i, i2, g0, g1 = g
            left, right = rs[i-1], rs[i2+1]
            if g in excise:
                for k in range(i, i2 + 1):
                    edits[k] = None
                    r = rs[k]
                    if r[4] not in ("N", "U"):
                        exc.write(f"{gid[(sc, i)]}\t{sc}\t{r[1]}\t{r[2]}\t{r[5]}\t{r[6]}\t{r[7]}\t{r[8]}\t{len(span[g])}\t{dup[gid[(sc, i)]]:.3f}\n")
                    elif k != i:
                        rep.write(f"{gid[(sc, k)]}\t.\t.\t.\tmerged\t.\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\tmerged into {gid[(sc, i)]} by excision\n")
                edits[i] = rs[i] # a gap unless filled below
                xs = f"excised {sc}:{g[3]+1}-{g[4]} ({g[4]-g[3]} bp incl. gaps, {dup[gid[(sc, i)]]:.0%} duplicated elsewhere)"
                summary["excised"] += 1; excised_bp[0] += g[4] - g[3]
            lu, ru = left[5] + left[8], right[5] + right[8]
            go = graph.get((left[5], right[5]), ".")
            ns, nl = len(span[g]), len(lowq[g])
            ew = elsewhere[g]; ewn = sum(ew.values())
            res = results.get(g)
            if res and res[0] == "filled":
                st, note, tl, tr, fill, agree, med, sup = res
                gone = []
                if tl >= clen(left) or tr >= clen(right):
                    # the overlap is longer than the component at the gap edge: whole components go, if the reads there are one copy's
                    wl, wr = whole_trim(rs, edits, i - 1, tl, -1), whole_trim(rs, edits, i2 + 1, tr, 1)
                    n = flank_copies(rs, i, i2, tl + tr, depth, a.hap) if depth and wl and wr else None
                    if n is None or n > a.maxCopies:
                        res = ("trim_too_long", "trim would remove a whole component" + (f"; the reads there are those of {n:.1f} copies, a repeat rather than one overlap" if n else ""), *res[2:])
                    else:
                        gone = wl[0] + wr[0]; left, right = rs[wl[1]], rs[wr[1]]; cut = tl, tr; tl, tr = wl[2], wr[2]
                        lu, ru = left[5] + left[8], right[5] + right[8]   # audit_joins.py finds a join by the components at it
                        for k in gone: edits[k] = None
                        note = (note + "; " if note and note != "." else "") + f"trim removed {len(gone)} whole component(s), {','.join(rs[k][5] for k in gone)}; reads of {n:.1f} copies"
            if res and res[0] == "filled":
                if tl:
                    if left[8] == "+": left[7] = str(int(left[7]) - tl)
                    else: left[6] = str(int(left[6]) + tl)
                if tr:
                    if right[8] == "+": right[6] = str(int(right[6]) + tr)
                    else: right[7] = str(int(right[7]) - tr)
                if int(left[7]) < int(left[6]) or int(right[7]) < int(right[6]):
                    sys.exit(f"ERROR: trimming emptied a component at {gid[(sc, i)]}")
                if fill:
                    nfill += 1; name = f"{pre}{nfill}"
                    out_fa.write(f">{name}\n{fill}\n")
                    edits[i] = [sc, "0", "0", "0", "W", name, "1", str(len(fill)), "+"]
                    memb.write(f"{name}\t{sc}\treadfill\n")
                else:
                    edits[i] = None
                method = ("reads_overlap" if not fill else "reads") + ("_excised" if g in excise else "")
                if g in excise: note = xs + ("; " + note if note else "")
                if gone: tl, tr = cut   # the whole trim is reported
                summary[method] += 1; added += len(fill); trimmed += tl + tr
                rep.write(f"{gid[(sc, i)]}\t{lu}\t{ru}\t{go}\t{method}\tyes\t{ns}\t{nl}\t{ewn}\t{deadend[g]}\t{agree}\t{med:.4f}\t{sup}\t{tl}\t{tr}\t{len(fill)}\t{note or '.'}\n")
                continue
            if res: method, note = res[0], res[1]
            if g in excise: method, note = "excised_gap", xs + "; fill " + (f"{method}: {note}" if res else "not attempted")
            elif g in array: method, note = "array_depth", f"a flank reads {array[g]:.1f} times one haplotype's depth within {a.arrayFlank // 1000} kb of the gap: an array, where reads that cross do not show how many units are missing unless they cross all of it"
            elif res: pass
            elif ew and ew.most_common(1)[0][1] >= max(a.minReads, ns): method, note = "read_conflict", ",".join(f"{k}:{n}" for k, n in ew.most_common(3))
            elif ns: method, note = "too_few_reads", "."
            else: method, note = "no_span", "."
            if method != "read_conflict" and ewn: note = (note if note != "." else "") + (";" if note != "." else "") + "elsewhere=" + ",".join(f"{k}:{n}" for k, n in ew.most_common(3))
            summary[method] += 1
            if method == "read_conflict": conf.writelines("\t".join(map(str, r)) + "\n" for r in conflict_rows(g))
            agree = res[5] if res else 0; med = res[6] if res else 0; sup = res[7] if res else 0
            rep.write(f"{gid[(sc, i)]}\t{lu}\t{ru}\t{go}\t{method}\tno\t{ns}\t{nl}\t{ewn}\t{deadend[g]}\t{agree}\t{med:.4f}\t{sup}\t0\t0\t0\t{note}\n")
        # write the scaffold with new coordinates
        pos, part = 0, 0
        for i, r in enumerate(rs):
            if i in edits:
                if edits[i] is None: continue
                r = edits[i]
            n = int(r[7]) - int(r[6]) + 1 if r[4] not in ("N", "U") else int(r[5])
            part += 1
            r = [sc, str(pos + 1), str(pos + n), str(part)] + r[4:]
            pos += n
            out_agp.write("\t".join(r) + "\n")
    print("# " + ", ".join(f"{k}: {n}" for k, n in sorted(summary.items())), file=sys.stderr)
    nf = sum(n for k, n in summary.items() if k.startswith("reads"))
    print(f"# filled {nf} joins ({summary['excised']} after excising a duplicated segment, {excised_bp[0]} bp); "
          f"{added} bp of read sequence added, {trimmed} bp of flank trimmed", file=sys.stderr)
    with open(a.out + ".links.tsv", "w") as fh:
        fh.write("#gap_id\tedge\tread\ttarget\tjunction\torientation\tmapq\n")
        for r in sorted(links): fh.write("\t".join(map(str, r)) + "\n")
    subprocess.run(["rm", "-rf", tmp])

if __name__ == "__main__":
    main()
