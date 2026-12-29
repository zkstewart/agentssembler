#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Put the sequences of edits/manual_fills.tsv into gaps (stage 14, after edits/join_decisions.tsv; decisions D11 and D18). gap_consensus.py makes a sequence and its row.
A row, tab-separated: scaffold, left_unitig, right_unitig, fill, md5, reason. The gap between the two unitigs, and nothing else, is replaced. Unitigs without orientation;
`fill` runs from left_unitig to right_unitig, so a scaffold that edits/flip.txt has turned round takes the same row.
fill: the name of a sequence in edits/manual_fills.fasta, which has to begin with rf_manual_; or `none`, where the reads show that the flanks meet or overlap. After it, separated by
spaces, trimLeft=N and trimRight=N take N bases off the end of a flank at the gap.
md5: of the join: up to 1,000 kept bases of left_unitig, the fill, up to 1,000 kept bases of right_unitig, as in.agp has them before any row is applied. So a row holds only for the
fill and the flanks it was made for.
Everything is refused, and nothing written, if one row does not fit exactly: no such gap or two of them, another md5, letters other than ACGT, a trim of a whole unitig, a trim
over --maxTrim beside a fill, or without a fill a trim that is no overlap (the stretch cut from one flank has to stand at the end of the other at >= 98% identity).
Usage: apply_manual_fills.py in.agp manual_fills.tsv manual_fills.fasta contigs.fasta[,more.fasta...] out.agp [--report applied.tsv] [--maxTrim 2000] [--minIdentity 0.98]
'''
import argparse, collections, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gaplib import rc, edit_distance
JOIN = 1000

def read_fasta(path, want=None):
    seqs, name = {}, None
    for l in open(path):
        if l[0] == ">":
            name = l[1:].split()[0]
            if want is not None and name not in want: name = None
            elif name in seqs: sys.exit(f"{path}: {name} is there twice")
            else: seqs[name] = []
        elif name is not None: seqs[name].append(l.strip())
    return { k: "".join(v).upper() for k, v in seqs.items() }

def join_md5(left, fill, right): return hashlib.md5((left[-JOIN:] + fill + right[:JOIN]).encode()).hexdigest()

def trims_fit(left, right, fill, tl, tr, maxTrim, minIdentity):
    '''left, right: the flanks before trimming, gap between them. With a fill, a trim is a short end that the reads do not match. Without one, the longer trim has to be the
    other flank's copy of an overlap'''
    if fill: return tl <= maxTrim and tr <= maxTrim
    kl, kr = left[:len(left) - tl], right[tr:]
    copy = lambda x, y: len(x) == len(y) and 1 - edit_distance(x, y) / max(len(x), 1) >= minIdentity
    return min(tl, tr) <= maxTrim and (copy(right[:tr], kl[max(0, len(kl) - tr):]) if tr >= tl else copy(left[len(left) - tl:], kr[:tl]))

def read_rows(path):
    '''-> [(line number, scaffold, left, right, fill or None, trimLeft, trimRight, md5, reason)]'''
    out = []
    for n, l in enumerate(open(path), 1):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t"); at = f"{path} line {n}"
        if len(s) != 6: sys.exit(f"{at}: {len(s)} columns, not 6")
        sc, a, b, what, md5, why = (x.strip() for x in s)
        if not why: sys.exit(f"{at}: no reason given")
        if a == b: sys.exit(f"{at}: {a} on both sides, so the direction of the fill cannot be told")
        name, *opts = what.split(); trim = {"trimLeft": 0, "trimRight": 0}
        for o in opts:
            k, _, v = o.partition("=")
            if k not in trim or not v.isdigit(): sys.exit(f"{at}: unknown option {o}")
            trim[k] = int(v)
        if name != "none" and not name.startswith("rf_manual_"): sys.exit(f"{at}: the fill's name has to begin with rf_manual_, not {name}")
        out.append((at, sc, a, b, None if name == "none" else name, trim["trimLeft"], trim["trimRight"], md5, why))
    return out

def no_gap(v, lu, ru):
    '''why rows v of a scaffold hold no gap between the two unitigs, and what to do'''
    n = [r[5] for r in v if r[4] not in "NU"]
    for i, x in enumerate(n):
        for k in (1, 2):
            if i + k < len(n) and { x, n[i + k] } == { lu, ru } and (k == 1 or n[i + 1].startswith("rf_")):
                return ("they are joined already" if k == 1 else f"the fill {n[i + 1]} stands between them already") + ". Take this row out; to put another sequence there, first reopen the join in edits/join_decisions.tsv"
    miss = [ u for u in (lu, ru) if u not in n ]
    return f"{' and '.join(miss)} not on this scaffold" if miss else "they are not neighbours"

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("agp", "rows", "fills", "contigs", "out"): p.add_argument(x)
    p.add_argument("--report"); p.add_argument("--maxTrim", type=int, default=2000); p.add_argument("--minIdentity", type=float, default=0.98)
    a = p.parse_args(); A = collections.OrderedDict()
    for l in open(a.agp):
        if l[0] != "#": s = l.rstrip("\n").split("\t"); A.setdefault(s[0], []).append(s)
    todo = read_rows(a.rows); names = { r[4] for r in todo if r[4] }; fills = {}
    if names and not os.path.exists(a.fills): sys.exit(f"{next(r[0] for r in todo if r[4])}: no file {a.fills}, which has to hold the sequence {next(r[4] for r in todo if r[4])}. gap_consensus.py wrote it to PREFIX.fasta: add it there")
    if names: fills = read_fasta(a.fills, names)
    need = { u for r in todo for u in (r[2], r[3]) }; contigs = {}
    for f in a.contigs.split(",") if need else (): contigs.update(read_fasta(f, need))
    # the two unitigs of every row as in.agp has them: a row beside another one's trim fits as it did when it was made
    whole = { id(r): (contigs[r[5]][int(r[6]) - 1:int(r[7])] if r[8] != "-" else rc(contigs[r[5]][int(r[6]) - 1:int(r[7])])) for v in A.values() for r in v if r[4] not in "NU" and r[5] in contigs }
    used = { r[5] for v in A.values() for r in v if r[4] not in "NU" }; done, had = [], {}
    for at, sc, lu, ru, name, tl, tr, md5, why in todo:
        k = (sc, frozenset((lu, ru)))
        if k in had: sys.exit(f"{at}: the same gap as {had[k]}")
        had[k] = at
        v = A.get(sc); hit = [ i for i in range(1, len(v or ()) - 1) if v[i][4] in "NU" and (v[i - 1][5], v[i + 1][5]) in ((lu, ru), (ru, lu)) ]
        if len(hit) != 1: sys.exit(f"{at}: {len(hit)} gaps between {lu} and {ru} on {sc}, not one" + ("" if hit else f": {no_gap(v, lu, ru)}" if v else ": no such scaffold"))
        i = hit[0]; fwd = v[i - 1][5] == lu; L, R = (v[i - 1], v[i + 1]) if fwd else (v[i + 1], v[i - 1])
        fill = ""
        if name:
            if name in used: sys.exit(f"{at}: {name} is in the AGP already")
            if name not in fills: sys.exit(f"{at}: no {name} in {a.fills}")
            fill = fills[name]; used.add(name)
            if not fill or set(fill) - set("ACGT"): sys.exit(f"{at}: {name} is empty or holds letters other than ACGT")
        for u in (lu, ru):
            if u not in contigs: sys.exit(f"{at}: no sequence of {u} in {a.contigs}")
        l_, r_ = (whole[id(r)] if fwd else rc(whole[id(r)]) for r in (L, R))      # as they run from left_unitig to right_unitig
        if any(n >= int(r[7]) - int(r[6]) + 1 for n, r in ((tl, L), (tr, R))): sys.exit(f"{at}: a trim would remove a whole unitig")
        if not trims_fit(l_, r_, fill, tl, tr, a.maxTrim, a.minIdentity): sys.exit(f"{at}: " + (f"a trim beside a fill is over {a.maxTrim} bp" if fill else f"the stretch cut off has no copy of {a.minIdentity:.0%} identity at the end of the other flank"))
        if join_md5(l_[:len(l_) - tl], fill, r_[tr:]) != md5: sys.exit(f"{at}: md5 differs: the fill, or a flank beside it, is not the one this row was made for" + (" (it is the md5 of the fill alone, which says nothing of the flanks: make the row again)" if md5 == hashlib.md5(fill.encode()).hexdigest() else ""))
        # the end that faces the gap, in the unitig's own direction: column 8 (end) or 7 (start)
        for r, n, before in ((L, tl, fwd), (R, tr, not fwd)):
            if n: k, d = (7, -n) if (r[8] != "-") == before else (6, n); r[k] = str(int(r[k]) + d)
        row = [[sc, "0", "0", "0", "W", name, "1", str(len(fill)), "+" if fwd else "-"]] if name else []
        done.append((sc, L, R, row[0] if row else None, lu, ru, name or "none", len(fill), tl, tr, v[i][5], why)); v[i:i + 1] = row
    with open(a.out, "w") as o:
        o.write("##agp-version 2.1\n")
        for sc, v in A.items():
            x = 1
            for i, r in enumerate(v, 1):
                n = int(r[5]) if r[4] in "NU" else int(r[7]) - int(r[6]) + 1
                r[1], r[2], r[3] = str(x), str(x + n - 1), str(i); x += n; o.write("\t".join(r) + "\n")
    if a.report:
        with open(a.report, "w") as o:
            o.write("#scaffold\tstart\tend\tleft_unitig\tright_unitig\tfill\tfill_bp\ttrim_left\ttrim_right\tgap_bp\treason\n")     # start, end: the fill in out.agp; with none, the bases on each side of the join
            for sc, L, R, row, lu, ru, name, n, tl, tr, g, why in done:
                x, y = (row[1], row[2]) if row else sorted((min(int(L[2]), int(R[2])), max(int(L[1]), int(R[1]))))
                o.write("\t".join(map(str, (sc, x, y, lu, ru, name, n, tl, tr, g, why))) + "\n")
    print(f"{len(done)} manual fills applied: " + "; ".join(f"{d[0]} {d[4]}|{d[5]} {d[7]} bp" + (f", {d[8]} and {d[9]} bp trimmed" if d[8] or d[9] else "") for d in done))

if __name__ == "__main__": main()
