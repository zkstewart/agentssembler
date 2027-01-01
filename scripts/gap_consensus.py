#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
The sequence of one gap from the reads that cross it, with its evidence and its row for edits/manual_fills.tsv (decisions D11 and D18). It proposes; nothing in WORK changes.
1. The reads that anchor in both flanks, as readfill.py takes them, each at one place across both flanks. In a repeat, a read that fits several lengths has no say.
2. Reads sorted by haplotype, from differences in the flanks alone. Only those of the haplotype written in the flanks go on.
3. Their majority per column, on the read nearest the others, repeated until it stands still. Raw reads keep about 1% error each, so one of them is never the fill.
4. Each read against the result: a read agrees with no indel over 50 bp and at least --minIdentity (0.98 for corrected reads, 0.95 with raw ones).
Verdict: `fill`, `none` (the flanks meet or overlap; the row then holds the trims), or `refused` with the reason: too few reads (under --minReads), under 75% agree, a repeat in which the
reads do not show the length (or how many units it has), an array (--maxDepth), flanks that overlap but differ, reads of another haplotype than the flanks', or flanks of two haplotypes. A refusal is a result: leave the gap.
A gap that too few reads of MAPQ --minMapq show is tried once more with all reads that come up to it, whatever their MAPQ, if they fit it, closed, better than any other place in the build (gaplib.py nowhere_else;
the numbers of reads that are asked for stay), and if no homolog in the build is open at this place: the reads of one that is would pass for this haplotype's (homolog_open). That needs --assembly, all haplotypes and the unplaced sequence; 13_scaffold/target.fasta is taken by itself. About a minute and 4 GB for 1 Gb.
Writes PREFIX.txt (evidence), PREFIX.reads.tsv (a line per read) and, unless refused, PREFIX.row.tsv and PREFIX.fasta. Before copying the row, put your own reason in front of its last column.
Usage: gap_consensus.py WORK SCAFFOLD LEFT_UNITIG RIGHT_UNITIG --out PREFIX [--reads corrected|raw|both]
       gap_consensus.py - SCAFFOLD LEFT_UNITIG RIGHT_UNITIG --out PREFIX --set corrected=in.agp,in.fasta,reads.paf.gz,reads.fasta [--set raw=...] [--depth W --chains C --hap H]
With both kinds, raw reads of a molecule that is also there corrected are left out, and the corrected reads make the consensus alone if at least 3 of this haplotype agree.
'''
import argparse, collections, gzip, json, os, re, shutil, statistics, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gaplib import LOCAL, Fasta, parse_paf, crossing, rc, run_minimap2, q_at, t_at, max_indel, edit_distance, overlap_identity, place, sort_haplotypes, consensus_fill, unproved, homologs, nowhere_else, open_homologs, PROOF, say_lengths, same_d
from readfill import read_agp, side_depths
from chainlib import ChainDepth
from apply_manual_fills import join_md5

NONE = "refused: too_few_reads. No two reads place across both flanks at one length"
def work_sets(w, sc, kinds):
    '''the files of stages 12 and 13 that hold the reads near this scaffold's gaps -> ({kind: (agp, fasta, paf, reads, preset)}, depth arguments)'''
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin", "agentssembler"), "env", w], capture_output=True, text=True)
    if r.returncode: sys.exit(f"agentssembler env failed:\n{r.stderr}")
    e = { k: json.loads(v) for k, v in (l[7:].split("=", 1) for l in r.stdout.splitlines() if l.startswith("export ")) }
    s, h, S = e["AS_SAMPLE"], sc.rsplit("_", 1)[-1], {}; col = e["AS_COLLAPSED"] == "true"; A = f"{w}/17_raw_reads"
    if "corrected" in kinds:
        d = f"{w}/14_readfill/{h}"
        S["corrected"] = ((f"{d}/in.agp", f"{d}/in.fasta", f"{d}/ont.paf.gz") if col else (f"{w}/13_scaffold/{s}.graph.agp", f"{w}/13_scaffold/{s}.graph.fasta", f"{w}/14_readfill/ont_vs_target.paf.gz")) + (f"{w}/{e['AS_READS_LINK']}", e["AS_READ_PRESET"])
    if "raw" in kinds:
        d = f"{A}/fill/{h}"
        S["raw"] = ((f"{d}/in.agp", f"{d}/in.fasta", f"{d}/raw.paf.gz") if col else (f"{w}/15_final/{s}.final.agp", f"{A}/fill/in.fasta", f"{A}/fill/raw.paf.gz")) + (f"{A}/neargap.fasta", e["AS_RAW_PRESET"])
    dep = (f"{w}/11_ont_chains/depth.windows.tsv", f"{w}/12_broken/chains.agp", float(e["AS_HAP"]), float(e["AS_REPEAT"]) / float(e["AS_HAP"])) if e.get("AS_HAP") and os.path.exists(f"{w}/11_ont_chains/depth.windows.tsv") else None
    return S, dep, e["AS_MINIMAP2"], e["AS_SEQKIT"]

def gap_of(agp, sc, lu, ru):
    '''-> (rows, row of the gap, does it run from lu to ru)'''
    v = read_agp(agp).get(sc, []); hit = [ i for i in range(1, len(v) - 1) if v[i][4] in "NU" and (v[i - 1][5], v[i + 1][5]) in ((lu, ru), (ru, lu)) ]
    if len(hit) != 1: sys.exit(f"{len(hit)} gaps between {lu} and {ru} on {sc} in {agp}, not one")
    return v, hit[0], v[hit[0] - 1][5] == lu

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("work", "scaffold", "left", "right"): p.add_argument(x)
    p.add_argument("--out", required=True); p.add_argument("--reads", choices=("corrected", "raw", "both"), default="corrected"); p.add_argument("--set", action="append", default=[])
    p.add_argument("--assembly", help="FASTA (with .fai) of all haplotypes, as for readfill.py; from WORK by itself"); p.add_argument("--depth"); p.add_argument("--chains"); p.add_argument("--hap", type=float); p.add_argument("--maxDepth", type=float, default=4.4); p.add_argument("--arrayFlank", type=int, default=20000)
    p.add_argument("--minimap2"); p.add_argument("--seqkit"); p.add_argument("--preset"); p.add_argument("--name", help="name of the fill (default rf_manual_SCAFFOLD_LEFT_RIGHT)")
    p.add_argument("--threads", type=int, default=4); p.add_argument("--minMapq", type=int, default=20); p.add_argument("--minAnchor", type=int, default=5000); p.add_argument("--window", type=int, default=60000); p.add_argument("--maxTrim", type=int, default=2000); p.add_argument("--maxOverlap", type=int, default=50000)
    p.add_argument("--minReads", type=int, help="reads that have to agree (default 3 corrected, or 5 when raw reads make the consensus)"); p.add_argument("--minAgree", type=float, default=0.75); p.add_argument("--minIdentity", type=float)
    a = p.parse_args(); sc, lu, ru = a.scaffold, a.left, a.right; kinds = ("corrected", "raw") if a.reads == "both" else (a.reads,)
    if a.work == "-":
        S = { k: (*v.split(","), a.preset or "lr:hq") for k, v in (x.split("=", 1) for x in a.set) }; dep = (a.depth, a.chains, a.hap, a.maxDepth) if a.depth else None; mm, sk = a.minimap2 or "minimap2", a.seqkit or "seqkit"
    else:
        S, dep, mm, sk = work_sets(a.work, sc, kinds); mm, sk = a.minimap2 or mm, a.seqkit or sk
        if not a.assembly: a.assembly = next((f for f in (f"{a.work}/13_scaffold/target.fasta", f"{a.work}/17_raw_reads/fill/in.fasta") if os.path.exists(f + ".fai") and os.path.exists(f)), None)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True); tmp = tempfile.mkdtemp(prefix="gapcons.", dir=os.path.dirname(os.path.abspath(a.out))); T = []
    for x in (".txt", ".reads.tsv", ".row.tsv", ".fasta"):
        if os.path.exists(a.out + x): os.remove(a.out + x)
    def say(x): T.append(x); print(x)
    a.known = 0      # reads across the gap at --minMapq
    try:
        verdict = work(a, S, dep, mm, sk, tmp, say)
        if (a.assembly or a.work == "-") and verdict.startswith(("refused: too_few_reads", "refused: ambiguous_repeat", *["refused: inconsistent"] * (a.known < (a.minReads or 5)))):
            say(f"With reads anchored at MAPQ {a.minMapq}: {verdict}\nOnce more, with the reads at the gap whose MAPQ is lower, or that are anchored on one side only, where no other place in the build fits them as well:")
            again = work(a, S, dep, mm, sk, tmp, say, wide=True)
            if again == NONE: say(again[9:] + ": the first verdict stands")
            else: verdict = again
    finally: shutil.rmtree(tmp, ignore_errors=True)
    say("Verdict: " + verdict); open(a.out + ".txt", "w").write("\n".join(T) + "\n")

def belong(a, L, R, rseq, sure, own, mm, preset, tmp, asm):
    '''nowhere_else for the reads at the gap, on the gap closed at each length (up to three) that two or more of them show; None where no two agree'''
    P, clear, *_ = place(rseq, L, R, mm, preset, tmp, a.maxTrim, a.maxOverlap, a.minAnchor, a.threads) if rseq else ({}, set()); G = []
    for q in sorted(P, key=lambda q: P[q].d):
        if G and same_d(P[q].d, P[G[-1][0]].d): G[-1].append(q)
        else: G.append([q])
    shut = []
    for v in sorted((v for v in G if len(v) > 1), key=lambda v: (-len(clear & set(v)), -len(v)))[:3]:
        d = statistics.median_low(P[q].d for q in v); q = min(v, key=lambda q: (abs(P[q].d - d), P[q].cost)); x = P[q]; cl, cr = x.L.te, x.R.ts; q0, q1 = q_at(x.L, cl), q_at(x.R, cr)
        if q1 < q0: cr = t_at(x.R, q0)
        shut.append(L[:cl] + rseq[q][q0:max(q0, q1)] + R[max(0, cr):])
    if not shut: return None
    F = a.assembly or asm.f.name; sc, g0, g1, fwd = own; A = Fasta(F); end = L[-500:] if fwd else rc(L[-500:])
    p = [ m.start() for m in re.finditer(end, A.get(sc)) ] if sc in A.idx else []; x = min(p, key=lambda x: abs(x - g0), default=g0)       # the build searched can be of another stage, with other positions
    own = (sc, x - a.window, x + a.window)
    return nowhere_else(rseq, shut, own, F, mm, preset, tmp, a.threads)

def work(a, S, dep, mm, sk, tmp, say, wide=False):
    sc, lu, ru = a.scaffold, a.left, a.right; W = None; sure = set(); own = None; rseq, strand, kind, beside = {}, {}, {}, {}; preset = None; nlow = collections.Counter()
    for k, (agp, fa, paf, reads, pre) in S.items():
        for f in (agp, fa, paf, reads):
            if not os.path.exists(f): sys.exit(f"missing {f}" + (" (deleted by a cleanup? clean_work.py restore remakes it)" if f.endswith("in.fasta") else ""))
        rs, i, fwd = gap_of(agp, sc, lu, ru); g0, g1 = int(rs[i][1]) - 1, int(rs[i][2])
        if not os.path.exists(fa + ".fai"): subprocess.run([sk, "faidx", fa], check=True, capture_output=True)
        asm = Fasta(fa); L, R = asm.get(sc, max(0, g0 - a.window), g0), asm.get(sc, g1, g1 + a.window); more = asm.get(sc, max(0, g0 - 2 * a.window), max(0, g0 - a.window)), asm.get(sc, g1 + a.window, g1 + 2 * a.window)
        if not fwd: L, R = rc(R), rc(L); more = rc(more[1]), rc(more[0])
        if W and (L[-5000:], R[:5000]) != (W[0][-5000:], W[1][:5000]): sys.exit("the flanks of this gap differ between the two sets of reads (one of them was trimmed since): use one kind of reads")
        W = (L, R); own = (sc, g0, g1, fwd); preset = pre; nl, nr = (int(r[7]) - int(r[6]) + 1 for r in ((rs[i - 1], rs[i + 1]) if fwd else (rs[i + 1], rs[i - 1])))     # raw reads, where there are any, set the preset
        if dep:
            d = [ x / dep[2] for x in side_depths(rs, i, i, a.arrayFlank, ChainDepth(dep[1], dep[0])) if x is not None ]
        near4 = [0] * 4; op = gzip.open if paf.endswith(".gz") else open; near, X, by = set(), collections.defaultdict(list), {}
        for turn in (0, 1):
            with op(paf, "rt") as fh:
                for l in fh:
                    q, _, rest = l.partition("\t")
                    if turn and q in near: X[q].append(parse_paf(l))
                    elif not turn:
                        s = l.split("\t", 9)
                        if s[5] == sc and int(s[7]) <= g1 + a.window and int(s[8]) >= g0 - a.window:
                            x0, x1 = int(s[7]), int(s[8])
                            if min(x1, g1 + a.window) - max(x0, g0 - a.window) >= 1500: by[q] = int(s[1])     # all reads beside the gap, for reads_against
                            if x0 <= g1 + 1000 and x1 >= g0 - 1000: near.add(q)
                            for j, (u0, u1) in enumerate(((g0 - 5000, g0), (g0 - a.arrayFlank, g0), (g1, g1 + 5000), (g1, g1 + a.arrayFlank))): near4[j] += max(0, min(u1, x1) - max(u0, x0))
        if dep:     # as readfill.py: the reads given here beside the gap, and the corrected reads on the chains
            e = [ n / w / dep[2] for n, w in zip(near4, (5000, a.arrayFlank) * 2) ]
            say(f"Depth beside the gap, in haplotypes: {k} reads {e[0]:.1f} and {e[2]:.1f} within 5 kb, {e[1]:.1f} and {e[3]:.1f} within {a.arrayFlank // 1000} kb; corrected reads on the chains " + " and ".join(f"{x:.1f}" for x in d))
            if max(e + d) > dep[3]: return f"refused: array_depth. A flank reads {max(e + d):.1f} times one haplotype's depth: an array, whose length the reads do not show"
        take = {}
        for q, xs in X.items():
            b = crossing(xs, sc, g0, g1, minAnchor=a.minAnchor, maxOverlap=a.maxOverlap)[2]
            if b and b[1] >= a.minMapq: take[q] = b[0]; sure.add(q)
            elif b: nlow[k] += 1
            if wide and q not in take:       # any read that comes up to the gap and goes on for an anchor's length; place() finds its other part
                l, r, _ = crossing(xs, sc, g0, g1, minAnchor=1500); least = 0.9 * a.minAnchor; side = [ x for x in l if x.ql - x.oqe + max(0, x.te - g0) >= least ] + [ x for x in r if x.oqs + max(0, g1 - x.ts) >= least ]
                if side: take[q] = max(side, key=lambda x: x.qe - x.qs).strand
        new = [ q for q in take if q not in rseq ]     # the corrected reads come first; a raw read of the same name is the same molecule
        by = { q for q in sorted(by, key=lambda q: (-by[q], q))[:1000] if q not in beside }     # as readfill.py, the longest 1,000
        if new or by:
            ids = os.path.join(tmp, "ids"); open(ids, "w").write("\n".join(by.union(new)) + "\n")
            o = subprocess.run(f"{sk} grep -f {ids} {reads} | {sk} seq -w 0", shell=True, capture_output=True, text=True, check=True).stdout.splitlines()
            fq = o and o[0][0] == "@"
            for n, s in zip(o[::4 if fq else 2], o[1::4 if fq else 2]):
                q = n[1:].split()[0]; s = s.upper()
                if q in by: beside[q] = s
                if q in take and q not in rseq: st = (take[q] == "+") == fwd; rseq[q] = s if st else rc(s); strand[q] = "+" if st else "-"; kind[q] = k
    L, R = W; LL = len(L); spare = {}; a.known = len(sure)
    if wide:
        spare = belong(a, L, R, rseq, sure, own, mm, preset, tmp, asm)
        if spare is None: return NONE
        for q in list(rseq):
            if q not in sure and q not in spare: del rseq[q], strand[q], kind[q]
        say(f"{len(rseq)} reads at the gap: {len(sure & set(rseq))} at MAPQ {a.minMapq}, and {len(rseq) - len(sure & set(rseq))} others that fit it better than any other place in the build, by over 20 edits" + (f" (median {statistics.median(v for q, v in spare.items() if q not in sure):.0f})" if set(spare) - sure else ""))
    else: say(f"{sc}, {lu} | {ru}: reads that anchor {a.minAnchor} bp in both flanks at MAPQ {a.minMapq}: " + ", ".join(f"{k} {sum(v == k for v in kind.values())}" + (f" (and {nlow[k]} under that MAPQ, not used)" if nlow[k] else "") for k in S))
    P, clear, vague, off, alien = place(rseq, L, R, mm, preset, tmp, a.maxTrim, a.maxOverlap, a.minAnchor, a.threads) if rseq else ({}, set(), set(), {}, set())
    minReads = a.minReads or (3 if "corrected" in S else 5)
    say(f"Placed across both flanks: {len(P)}; of these {len(vague)} fit more than one length (a repeat on both sides) and have no say. Not placed, though aligned to both: {len(off)}; from elsewhere (over 5% of the read fits neither flank): {len(alien)}")
    if len(clear) < max(2, len(P) / 4): return f"refused: {'ambiguous_repeat' if vague else 'too_few_reads'}. {len(clear)} of {len(P)} reads show a length"
    # flank ends the reads do not match are trimmed; a read that stops earlier than the others is left out instead
    mL, mR = statistics.median_low(LL - P[q].L.te for q in clear), statistics.median_low(P[q].R.ts for q in clear); mL, mR = (0 if mL <= 50 else mL), (0 if mR <= 50 else mR)
    this, other, unclear, sites, shared, doubt, switch, oneside = sort_haplotypes(P, rseq, strand, LL - mL, mR)
    say(f"By haplotype, from {sites} differences in the flanks: {len(this)} as the flanks, {len(other)} that differ, {len(unclear)} unclear" if sites else "By haplotype: " + (switch if switch else "the flanks show no difference between these reads" if not shared else
        f"at {shared} places in the flanks 2 or more reads have one other base, but these do not sort the reads into groups") + ", so all are used")
    if doubt: return f"refused: other_haplotype. {doubt[0].upper() + doubt[1:]}"
    if switch: return "refused: two_haplotypes. Reads of two haplotypes cross, and neither fit both flanks. Look at the join first (D17)"
    if oneside: say(f"TWO HAPLOTYPES? {oneside[0].upper() + oneside[1:]}, though they fit the other flank. Either the join is of two haplotypes, or that flank is sequence both share, written with the bases of one. The fill is of these reads' haplotype")
    use = [ q for q in P if q in this and q in clear and LL - P[q].L.te <= mL + 50 and P[q].R.ts <= mR + 50 ]
    corr = [ q for q in use if kind[q] == "corrected" ]; make = corr if len(corr) >= 3 else use; rawmade = any(kind[q] == "raw" for q in make); minReads = a.minReads or (5 if rawmade else 3); minId = a.minIdentity or (0.95 if rawmade else 0.98)
    if len(make) < 2: return f"refused: too_few_reads. {len(use)} reads of this haplotype reach both flank ends"
    cutL, cutR, D = LL - mL, mR, 1000; gapbp = { q: q_at(P[q].R, cutR) - q_at(P[q].L, cutL) for q in use }; m = statistics.median_low(gapbp[q] for q in make)
    say(f"Read bases between the flanks: median {m}, range {min(gapbp.values())} to {max(gapbp.values())}; by length (reads): {say_lengths(gapbp.values())}")
    if m < 0: cutR = statistics.median_low(t_at(P[q].R, q_at(P[q].L, cutL)) for q in make)
    if cutR < 0: return "refused: inconsistent. Some reads overlap the flanks and others put bases between them"
    if cutR >= len(R) - D: return "refused: the overlap is as long as the window"
    pieces = { q: rseq[q][max(0, q_at(P[q].L, cutL - D)):q_at(P[q].R, cutR + D)] for q in use }; lf, rf = L[cutL - D:cutL], R[cutR:cutR + D]
    inner = { q: rseq[q][q_at(P[q].L, cutL):q_at(P[q].R, cutR)] if m >= 0 else "" for q in make }
    if m >= 0:
        near = sorted(make, key=lambda q: (abs(len(inner[q]) - m), q))[:15]; med = min(near, key=lambda q: sum(edit_distance(inner[q], inner[z]) for z in near)); start = inner[med]
    else: start = ""
    fill, weak, off_, seq = consensus_fill({ q: pieces[q] for q in make }, lf, start, rf, mm, preset, tmp)
    if off_:
        say(f"The reads differ from the written flanks within {D} bp of the gap at {off_} places")
        if m < 0:     # an overlap a few bases longer or shorter than the median said
            k = next((k for k in sorted(range(-30, 31), key=abs) if cutR + k >= 0 and seq == lf + R[cutR + k:cutR + k + len(seq) - D]), None)
            if k is not None: cutR += k; fill = ""; rf = R[cutR:cutR + D]
    if m < 0 and fill: return "refused: the flanks overlap, but the reads do not read as the two flanks joined there"
    trimL, trimR = LL - cutL, cutR
    if m < 0 and trimR:
        like = overlap_identity(L, R, cutL, trimR); say(f"The flanks overlap by {trimR} bp, which on the two flanks is {like:.2%} alike")
        if like < 0.98: return "refused: overlap_differs. The stretch is not one written twice"
    # every read against the result
    ref = lf + fill + rf; nf = os.path.join(tmp, "new.fa"); qf = os.path.join(tmp, "all.fa"); open(nf, "w").write(f">N\n{ref}\n"); open(qf, "w").write("".join(f">{q}\n{s}\n" for q, s in pieces.items())); al = {}
    for x in run_minimap2(mm, preset, nf, qf, ("--eqx", *LOCAL)):
        if x.strand == "+" and (x.q not in al or x.te - x.ts > al[x.q].te - al[x.q].ts): al[x.q] = x
    rows, agree, exact = [], set(), 0
    for q in rseq:
        v = P.get(q); hap = "." if not v or not sites else "this" if q in this else "other" if q in other else "unclear"; r = [q, kind[q], len(rseq[q]), hap, v.d if v else ".", "." if not v else "several" if q in vague else "one"]
        if q in pieces:
            x = al.get(q); ed = edit_distance(pieces[q], ref); idn = 1 - ed / len(ref); mx = max_indel(x, D - 500, D + len(fill) + 500) if x else None
            ok = x is not None and x.ts <= 100 and x.te >= len(ref) - 100 and mx <= 50 and idn >= minId; exact += lf[-50:] + fill + rf[:50] in pieces[q]
            if ok: agree.add(q)
            r += [ed, f"{idn:.4f}", mx if x else ".", int(ref[D - 50:D + 50] in pieces[q]), int(ref[D + len(fill) - 50:D + len(fill) + 50] in pieces[q]), "yes" if ok else "no"]
        else: r += ["."] * 5 + ["not used"]
        rows.append(r)
    with open(a.out + ".reads.tsv", "w") as o:
        o.write("#read\tkind\tlength\thaplotype\tbases_between\tlengths_it_fits\tedits\tidentity\tlargest_indel\tleft_join_exact\tright_join_exact\tagrees\n")      # edits: over the fill and 1 kb of each flank
        for r in sorted(rows, key=lambda r: (r[3], r[1], r[-1], r[0])): o.write("\t".join(map(str, r)) + "\n")
    good = [ q for q in make if q in agree ]; J = { r[0]: r for r in rows }; jl, jr = (sum(J[q][k] == 1 for q in use) for k in (9, 10))
    src = " and ".join(sorted({ kind[q] for q in make })); ev = f"consensus of {len(make)} {src} reads" + (f" of this haplotype ({len(other)} that differ and {len(unclear)} unclear left out, {sites} differences in the flanks)" if sites else "") + f"; {len(agree)} of {len(clear & this) + len(off)} agree, {exact} exactly; {len(weak)} columns under 80%; joins read exactly by {jl} and {jr}"
    if wide: ev += f"; {len(agree - sure)} of them under MAPQ {a.minMapq}, which fit the closed gap better than any other place in the build by {min((spare[q] for q in agree - sure), default=0)} edits or more"
    say(f"Result: {len(fill)} bp; " + ev)
    if weak: say("Columns under 80% (position in the fill, reads): " + "; ".join(f"{x} {dict(c)}" for x, c in weak[:20]) + (" ..." if len(weak) > 20 else ""))
    if rawmade: say("Made from raw reads: runs of one letter are the weak point, and errors shared by most reads stay in")
    closed = L[:cutL] + fill + R[cutR:]; quiet = set()
    if wide:     # a read that ends within the fill or soon after it was looked at too: it has no place across both flanks, but where it lies on the closed sequence from end to end it does not speak against it
        q_ = (set(off) | clear & this) - agree - sure; open(nf, "w").write(f">N\n{closed}\n"); open(qf, "w").write("".join(f">{q}\n{rseq[q]}\n" for q in q_))
        quiet = { x.q for x in (run_minimap2(mm, preset, nf, qf, ("--eqx", *LOCAL)) if q_ else ()) if x.strand == "+" and min(x.qs, x.ts) + min(len(rseq[x.q]) - x.qe, len(closed) - x.te) < 500 and max_indel(x, 0, len(closed)) <= 50 }
    n = len(clear & this) + len(off) - len(quiet)     # reads that stop short of a flank end, or find no place, agree with nothing
    if quiet: ev += f"; {len(quiet)} of those that do not agree lie whole on the closed gap without showing its length, and are not counted against it"; say(f"Not counted: {len(quiet)} reads that lie on the closed sequence from end to end, but do not reach far enough over the gap to show its length")
    if len(agree) < a.minAgree * n: return f"refused: inconsistent. {len(agree)} of {n} reads agree with the consensus"
    if len(good) < minReads: return f"refused: too_few_reads. {len(good)} agree, {minReads} are needed"
    open(nf, "w").write(f">N\n{closed}\n"); open(qf, "w").write("".join(f">{q}\n{rseq[q]}\n" for q in good)); al = {}
    for x in run_minimap2(mm, preset, nf, qf, ("--eqx", *LOCAL)):
        if x.strand == "+" and (x.q not in al or x.te - x.ts > al[x.q].te - al[x.q].ts): al[x.q] = x
    lost = unproved(closed, cutL, cutL + len(fill), al, rseq, beside, more, PROOF["raw" if rawmade else "corrected"], mm, preset, tmp, a.threads, homologs(Fasta(a.assembly) if a.assembly else asm, sc))
    if lost: return f"refused: ambiguous_repeat. {lost[0].upper() + lost[1:]}"
    gone = open_homologs(closed, cutL, cutL + len(fill), homologs(Fasta(a.assembly) if a.assembly else asm, sc), mm, tmp) if wide else ()
    if gone: return f"refused: homolog_open. {len(fill) if fill or not cutR else -cutR} bp by these reads, but {' and '.join(gone)} {'is' if len(gone) == 1 else 'are'} open at this place too: reads of low MAPQ can be that haplotype's, with no place of their own to go to"
    if trimL >= nl or trimR >= nr: return "refused: the reads take off a whole unitig at the edge of the gap"
    name = a.name or f"rf_manual_{sc}_{lu}_{ru}"; tr = (f" trimLeft={trimL}" if trimL else "") + (f" trimRight={trimR}" if trimR else "")
    if fill: open(a.out + ".fasta", "w").write(f">{name}\n{fill}\n")
    md5 = join_md5(L[max(0, LL - nl):cutL], fill, R[cutR:nr])
    open(a.out + ".row.tsv", "w").write("\t".join((sc, lu, ru, (name if fill else "none") + tr, md5, ev)) + "\n")
    return ("fill, " + f"{len(fill)} bp" if fill else "none: the flanks " + (f"overlap by {trimR} bp" if trimR else "meet")) + (f"; {trimL} bp of the left" + (f" and {trimR} bp of the right" if trimR else "") + " flank taken off, which the reads do not match" if trimL else f"; {trimR} bp of the right flank taken off, which the reads do not match" if fill and trimR else "")

if __name__ == "__main__": main()
