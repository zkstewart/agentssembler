#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Measure, in base space, the overlap of each graph-adjacent pair of piece ends from links_report.tsv.

The HPC utig4 overlap says two piece ends are adjacent in the graph, but Verkko's contig consensus does not
start or end on node boundaries, so the overlap length cannot be converted. Instead: A's 3' end window and
B's 5' end window are aligned (minimap2 asm5, -c, one call per pair), and the link is kept when the best alignment is a dovetail:
it reaches within SLACK bp of A's end and of B's start, spans >= MINOV bp and has identity >= MINID.
Overlap written = aligned span on B plus A's unaligned overhang (so B is entered past everything A holds).

Usage: measure_links.py pieces.fasta links_report.tsv minimap2 threads outdir
Writes outdir/links_measured.tsv and outdir/pieces.gfa (S lines for every piece, L lines both directions).'''
import sys, os, subprocess, collections
fa, rep, mm2, thr, out = sys.argv[1:6]
SLACK, MINOV, MINID = 1000, 1000, 0.99
FLIP = {"+": "-", "-": "+"}
fai = {}
for l in open(fa + ".fai"):
    n, ln, off, lb, by = l.split("\t")[:5]; fai[n] = (int(ln), int(off), int(lb), int(by))
fh = open(fa, "rb")
def fetch(n, s, e):
    ln, off, lb, by = fai[n]; s = max(0, s); e = min(ln, e)
    a = off + (s // lb) * by + s % lb; b = off + (e // lb) * by + e % lb
    fh.seek(a); return fh.read(b - a).replace(b"\n", b"").decode()
def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
def oend(n, o, w):   # 3' end window of oriented piece
    ln = fai[n][0]; return fetch(n, ln - w, ln) if o == "+" else rc(fetch(n, 0, w))
def ostart(n, o, w):
    ln = fai[n][0]; return fetch(n, 0, w) if o == "+" else rc(fetch(n, ln - w, ln))

pairs = {}
for l in open(rep):
    s = l.rstrip("\n").split("\t")
    if s[0] == "from" or s[0] == s[2]: continue
    a, ao, b, bo, k = s[0], s[1], s[2], s[3], int(s[5])
    key = min((a, ao, b, bo), (b, FLIP[bo], a, FLIP[ao]))
    pairs[key] = max(pairs.get(key, 0), k)
print(f"candidate pairs {len(pairs)}", file=sys.stderr)
os.makedirs(f"{out}/pairs", exist_ok=True)
win = {}
for i, ((a, ao, b, bo), k) in enumerate(sorted(pairs.items())):
    w = min(int(k * 1.8) + 20000, 3_000_000)
    win[i] = ((a, ao, b, bo), k, w)
    with open(f"{out}/pairs/q{i}.fa", "w") as f: f.write(f">p{i}\n{oend(a, ao, w)}\n")
    with open(f"{out}/pairs/t{i}.fa", "w") as f: f.write(f">p{i}\n{ostart(b, bo, w)}\n")
# One small alignment per pair: identical windows shared between pairs can never take each other's hits.
def run(i):
    return subprocess.run([mm2, "-x", "asm5", "-c", "-t", "1", f"{out}/pairs/t{i}.fa", f"{out}/pairs/q{i}.fa"],
                          capture_output=True, text=True).stdout
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(int(thr)) as ex, open(f"{out}/pairs.paf", "w") as o:
    for res in ex.map(run, list(win)): o.write(res)
best = {}
for l in open(f"{out}/pairs.paf"):
    s = l.split("\t")
    if s[0] != s[5] or s[4] != "+": continue
    i = int(s[0][1:]); ql, qs, qe, tl, ts, te, m, bl = int(s[1]), int(s[2]), int(s[3]), int(s[6]), int(s[7]), int(s[8]), int(s[9]), int(s[10])
    sc = (ql - qe <= SLACK and ts <= SLACK, bl)
    if i not in best or sc > best[i][0]: best[i] = (sc, ql, qs, qe, ts, te, m, bl)
kept = []
with open(f"{out}/links_measured.tsv", "w") as o:
    o.write("from\tfrom_o\tto\tto_o\thpc_overlap\twindow\tq_overhang\tt_start\taligned_b\tidentity\tdovetail\toverlap\tkept\n")
    for i, ((a, ao, b, bo), k, w) in win.items():
        if i not in best:
            o.write(f"{a}\t{ao}\t{b}\t{bo}\t{k}\t{w}\tNA\tNA\t0\tNA\t0\t0\t0\n"); continue
        _, ql, qs, qe, ts, te, m, bl = best[i]
        idy = m / bl if bl else 0; dove = ql - qe <= SLACK and ts <= SLACK
        ov = te + (ql - qe)
        keep = dove and te - ts >= MINOV and idy >= MINID
        o.write(f"{a}\t{ao}\t{b}\t{bo}\t{k}\t{w}\t{ql - qe}\t{ts}\t{te - ts}\t{idy:.4f}\t{int(dove)}\t{ov}\t{int(keep)}\n")
        if keep: kept.append((a, ao, b, bo, ov))
with open(f"{out}/pieces.gfa.tmp", "w") as o:
    o.write("H\tVN:Z:1.0\n")
    for n in fai: o.write(f"S\t{n}\t*\tLN:i:{fai[n][0]}\n")
    for a, ao, b, bo, ov in sorted(kept):
        o.write(f"L\t{a}\t{ao}\t{b}\t{bo}\t{ov}M\n"); o.write(f"L\t{b}\t{FLIP[bo]}\t{a}\t{FLIP[ao]}\t{ov}M\n")
os.replace(f"{out}/pieces.gfa.tmp", f"{out}/pieces.gfa")
deg = collections.Counter((a, ao) for a, ao, *_ in kept) + collections.Counter((b, FLIP[bo]) for _, _, b, bo, _ in kept)
print(f"pairs aligned {len(best)} of {len(win)}; kept {len(kept)}; piece ends with >=1 link {len(deg)}; ends with >1 link {sum(1 for v in deg.values() if v > 1)}", file=sys.stderr)
