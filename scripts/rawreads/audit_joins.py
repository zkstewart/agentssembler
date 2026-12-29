#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Test read-derived joins against reads that were not used to make them (normally raw reads). One row per join; a suggested verdict
that the agent must read, not obey. See docs/decisions/D11_gap_closures.md.

Input: readfill reports (label=report.tsv), the AGP holding the joins, a PAF from `minimap2 -c --eqx` against that AGP's sequences, and
for the overlap test the FASTA each report's gap IDs refer to.

If collapsed, there is one PAF per haplotype, each with only the other's shared sequence masked, so a read over unshared sequence is in both; and in any
build a read that folds back on itself aligns twice over the same place. Every read is counted once, by its best alignment (MAPQ, then the smallest indel);
depth_40kb sums the files as they are, so if collapsed it is up to twice the real depth.
Columns: reads through the join with at least --flank bp each side, the same at MAPQ >= 20, those with no indel above --maxIndel within 2 kb,
reads that stop with 2 kb or more left over (breaks: the most within 1 kb of each other, from 500 bp before the join to 500 bp past it or its fill; a read
that ends there by itself is not counted), identity at the join and in the flanks, read/target length ratio, alignments per kb within 20 kb (a tandem
array shows hundreds of times normal depth), and for overlap joins the share of the trimmed sequence with a copy in the kept flank. That
copy is found with minimap2 -x asm20, or -x sr for a trim under --shortTrim bp: asm20 cannot seed so short a query and returns nothing,
which read as no copy (RECORD, 2026-12: chr2_h2:35126979, a 150 bp trim: asm20 no alignment, sr 150/150; asm20 aligns it from 300 bp).
through_q20_clean looks 2 kb each way only. clean_far_left and clean_far_right are the clean reads with an indel above --maxIndel further off on that side. Where a
shared chain lies beside the join, reads of the other haplotype cross it too, and this is where they differ: many of them mean that the clean count is of both.
trim_kept_on: for each trim, the scaffolds of the AGP that still hold the trimmed bases (same unitig, same coordinates). At the edge of a unitig cut inside (D04) a
trim can be the other haplotype's arm: it then matches the kept flank under 99%, and is whole on the homolog. With . no scaffold holds it, and only the copy in the kept flank (trim_cover, trim_identity) says that nothing is lost.

Each --report is label=report.tsv or label=report.tsv,pre.fasta, where pre.fasta is the sequence that report's gap IDs refer to.
Usage: audit_joins.py --agp final.agp --paf audit.paf.gz --report corrected=a.report.tsv,pre1.fasta --report raw=b.report.tsv,pre2.fasta
         [--minimap2 minimap2] --hapDepth H --out audit.tsv
'''
import argparse, collections, csv, gzip, os, re, statistics as st, subprocess, tempfile
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--agp", required=True); ap.add_argument("--paf", required=True, nargs="+"); ap.add_argument("--report", action="append", required=True)
ap.add_argument("--minimap2", default="minimap2"); ap.add_argument("--hapDepth", type=float, required=True)
ap.add_argument("--flank", type=int, default=3000); ap.add_argument("--shortTrim", type=int, default=300); ap.add_argument("--maxIndel", type=int, default=50); ap.add_argument("--out", required=True)
a = ap.parse_args()
rows = collections.defaultdict(list)
for l in open(a.agp):
    if l[0] == "#": continue
    s = l.rstrip("\n").split("\t"); rows[s[0]].append(s)
J = []
for x in a.report:
    src, p = x.split("=", 1); p, _, pre = p.partition(",")
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["filled"] != "yes": continue
        t = r["#gap_id"].split(":")[0]; lc, rc = r["left"][:-1], r["right"][:-1]; v = rows[t]; hit = ends = None
        for i in range(len(v) - 1):
            b, c = v[i], v[i + 1]; d = v[i + 2] if i + 2 < len(v) else None
            if b[4] == "W" == c[4] and {b[5], c[5]} == {lc, rc}: hit = (int(b[2]), int(c[1]) - 1); ends = b, c; break
            if d is not None and c[5].startswith("rf_") and {b[5], d[5]} == {lc, rc}: hit = (int(b[2]), int(d[1]) - 1); ends = b, d; break
        J.append(dict(id=r["#gap_id"], src=src, method=r["method"], t=t, pos=hit, trimL=int(r["trim_left"]), trimR=int(r["trim_right"]), fill=int(r["fill_bp"]), reads=[], stops=[], aln=0, pre=pre, ends=ends))
A = collections.defaultdict(list)
for j in J:
    if j["pos"]: A[j["t"]].append(j)
for path in a.paf:
    for l in gzip.open(path, "rt"):
        s = l.rstrip("\n").split("\t"); t = s[5]
        if t not in A: continue
        ts, te = int(s[7]), int(s[8])
        for j in A[t]:
            x0, x1 = j["pos"]
            if ts < x1 + 20000 and te > x0 - 20000: j["aln"] += min(te, x1 + 20000) - max(ts, x0 - 20000)
            if not (ts < x1 + 5000 and te > x0 - 5000): continue
            ql, qs, qe, mq = int(s[1]), int(s[2]), int(s[3]), int(s[11])
            lo, hi = (qs, ql - qe) if s[4] == "+" else (ql - qe, qs)
            cg = next((y[5:] for y in s[12:] if y.startswith("cg:Z:")), "")
            x = ts; eqJ = nJ = eqF = nF = rb = tb = mx = farL = farR = 0
            for n, o in re.findall(r"(\d+)([=XID])", cg):
                n = int(n)
                if o in "=X":
                    e = x + n; oj = max(0, min(e, x1 + 500) - max(x, x0 - 500)); of = max(0, min(e, x0 - 500) - max(x, x0 - 5000)) + max(0, min(e, x1 + 5000) - max(x, x1 + 500)); ow = max(0, min(e, x1 + a.flank) - max(x, x0 - a.flank))
                    nJ += oj; nF += of; rb += ow; tb += ow
                    if o == "=": eqJ += oj; eqF += of
                    x = e
                else:
                    inw = x0 - a.flank <= x < x1 + a.flank
                    if x0 - 2000 <= x < x1 + 2000: mx = max(mx, n)
                    elif n > a.maxIndel: farL |= x < x0; farR |= x >= x1
                    if x0 - 500 <= x < x1 + 500: nJ += n
                    elif x0 - 5000 <= x < x1 + 5000: nF += n
                    if o == "D":
                        if inw: tb += n
                        x += n
                    elif inw: rb += n
            if te - ts >= 2000:   # a read that stops here with 2 kb or more of it left over; one that stops at its own end is no break
                if x0 - 500 <= te <= x1 + 500 and hi >= 2000: j["stops"].append((te, s[0]))
                if x0 - 500 <= ts <= x1 + 500 and lo >= 2000: j["stops"].append((ts, s[0]))
            j["reads"].append(dict(name=s[0], thru=ts <= x0 - a.flank and te >= x1 + a.flank, mq=mq, mx=mx, farL=farL, farR=farR,
                idJ=eqJ / nJ if nJ >= 200 else None, idF=eqF / nF if nF >= 200 else None, ratio=rb / tb if tb else None))
def faidx(fa, t, x, y):
    return "".join(subprocess.run(["samtools", "faidx", fa, f"{t}:{x + 1}-{y}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
def overlapTest(j):
    if not j["pre"] or j["method"] != "reads_overlap": return None
    t, p = j["id"].split(":"); p = int(p) - 1; tr = j["trimR"] + j["trimL"]
    if tr == 0: return None
    with tempfile.TemporaryDirectory() as d:
        open(d + "/L.fa", "w").write(">L\n" + faidx(j["pre"], t, max(0, p - tr - 20000), p) + "\n")
        open(d + "/R.fa", "w").write(">R\n" + faidx(j["pre"], t, p + 100, p + 100 + j["trimR"] if j["trimR"] else p + 100 + 1) + "\n")
        o = subprocess.run([a.minimap2, "-x", "sr" if j["trimR"] < a.shortTrim else "asm20", "-c", "--secondary=no", d + "/L.fa", d + "/R.fa"], capture_output=True, text=True).stdout.splitlines()
    if not o: return (0.0, 0.0)
    b = max((x.split("\t") for x in o), key=lambda s: int(s[10]))
    return (int(b[3]) - int(b[2])) / max(1, j["trimR"]), int(b[9]) / int(b[10])
def breaks(j):
    '''most reads that stop within 1 kb of each other, at the join or in its fill: reads turn away from a wrong join at one place, and chance ends (chimeric reads) are spread over a long fill'''
    v = sorted(j["stops"]); return max((len({r for y, r in v[i:] if y <= x + 1000}) for i, (x, _) in enumerate(v)), default=0)
def kept_on(j):
    '''per trim: scaffolds that still hold the bases trimmed off that flank'''
    out = []
    for side, n in (("left", j["trimL"]), ("right", j["trimR"])):
        if not n: continue
        if not j["ends"]: out.append(f"{side}:?"); continue
        c = j["ends"][side == "right"]; low = (c[8] != "-") == (side == "right")   # the trim lies below or above the bases kept
        x, y = (int(c[6]) - n, int(c[6]) - 1) if low else (int(c[7]) + 1, int(c[7]) + n)
        out.append(f"{side}:" + (",".join(sorted({t for t, v in rows.items() for s in v if s[4] == "W" and s[5] == c[5] and int(s[6]) <= x and y <= int(s[7])})) or "."))
    return ";".join(out) or "."
med = lambda R, k: round(st.median(x[k] for x in R if x[k] is not None), 4) if any(x[k] is not None for x in R) else None
with open(a.out, "w") as o:
    o.write("#join\tsource\tmethod\tscaffold\tposition\tfill_bp\ttrim_left\ttrim_right\tthrough\tthrough_q20\tthrough_q20_clean\tbreaks\tid_join\tid_flank\tlen_ratio\tdepth_40kb\ttrim_cover\ttrim_identity\tclean_far_left\tclean_far_right\ttrim_kept_on\tsuggest\n")
    for j in J:
        R = j["reads"]; T = list({x["name"]: x for x in sorted((x for x in R if x["thru"]), key=lambda x: (x["mq"], -x["mx"]))}.values()); Q = [x for x in T if x["mq"] >= 20]; C = [x for x in Q if x["mx"] <= a.maxIndel]; br = breaks(j)
        depth = (j["aln"] / 40000) if j["pos"] else 0; ov = overlapTest(j); ratio = med(Q, "ratio"); why = []
        if not j["pos"]: why.append("join_not_found")
        if len(C) < 2: why.append("under_2_clean_q20_reads")
        if depth > 4 * a.hapDepth: why.append("array_depth")
        if ov and (ov[0] < 0.9 or ov[1] < 0.99): why.append("trim_has_no_copy_in_kept_flank")
        if ratio is not None and abs(ratio - 1) > 0.02: why.append("length_ratio_off")
        if br > max(3, len(T)): why.append("reads_break_here")
        idJ, idF = med(Q, "idJ"), med(Q, "idF")
        if idJ is not None and idJ < 0.95: why.append("low_identity_at_join")
        p = j["pos"][0] if j["pos"] else "."
        o.write("\t".join(str(x) for x in (j["id"], j["src"], j["method"], j["t"], p, j["fill"], j["trimL"], j["trimR"], len(T), len(Q), len(C), br, idJ, idF, ratio, round(depth, 1), round(ov[0], 3) if ov else ".", round(ov[1], 4) if ov else ".", sum(x["farL"] for x in C), sum(x["farR"] for x in C), kept_on(j), "pass" if not why else ",".join(why))) + "\n")
print(f"{len(J)} joins written to {a.out}")
