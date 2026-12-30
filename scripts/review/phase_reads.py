#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Do raw reads phase arms labelled arbitrary? No new mapping. For each such junction, finds the arm on the scaffold and the nearest haplotype-specific chain on each side, then counts reads linking them.
cis: one alignment (MAPQ >= 20) overlaps the arm and runs at least minAnchor into specific sequence of this scaffold. trans: the read leaves the arm here and
goes on in specific sequence of a homolog, as one molecule can: the two alignments cover different parts of the read, and the second lies beyond the matching edge
of the homologous arm, on the right strand and within the read's length. That arm is found from the nearest unitig both scaffolds hold, beside the arm or in it (homolog_arm; within --maxRef).
Where there is none, no place can be asked for (homolog_arm is .), and trans is, on each side of the arm, the largest set of reads whose two alignments meet (within 5 kb) and that agree on one place within 10 kb.
trans_unfit: reads with an alignment in specific sequence of a homolog that fits no molecule there. They do not enter the class: counted as trans, they made all
67 conflicts of 13 saved builds. 0 to 15 an arm is usual (chimeric reads, repeats). Many more can be a real switch with homolog_arm in the wrong place: the haplotypes
differ in length between the arm and the unitig it was found from. Look at where those reads go.
confirmed: cis >= 2 and at least 5 x trans. conflict: trans >= 2 and over cis. mixed: other cases with at least 2 of either. thin or no_reads: reads cannot say. Most arms can lie too far from specific sequence for reads to reach.
Hi-C cannot do this (see the D15 guide). A conflict is a prompt, and no arm has been swapped on this evidence.
Usage: phase_reads.py graph.agp chains.agp junctions.tsv groups.tsv out.tsv --paf a.paf.gz [b.paf.gz] [--suffix _h1 _h2]'''
import argparse, collections, gzip, re
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in "agp chains junctions groups out".split(): p.add_argument(x)
p.add_argument("--paf", nargs="+", required=True); p.add_argument("--suffix", nargs="*", default=[]); p.add_argument("--minAnchor", type=int, default=2000); p.add_argument("--minQ", type=int, default=20); p.add_argument("--maxRef", type=int, default=2000000); a = p.parse_args()
U2C = {}
for l in open(a.chains):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t")
    if f[4] == "W": U2C.setdefault(f[5], []).append(f[0])
G = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(a.groups) if l[0] != "#"}
# Specific: an assigned chain with no .gNN suffix; a unitig shared with other chains still counts only if it belongs to such a chain
def spec(u):
    return any(re.match(r"g\d+$", G.get(c, "")) and ".g" not in c and not c.startswith(("chain8", "chain9")) for c in U2C.get(u, []))
S = collections.defaultdict(list)
for l in open(a.agp):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t")
    if f[4] == "W": S[f[0]].append((int(f[1]) - 1, int(f[2]), f[5], spec(f[5]), f[8]))
for k in S: S[k].sort()
J = []
for l in open(a.junctions):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t")
    if len(f) > 10 and f[10].startswith("arbitrary") and f[4] == "bridge":
        J.append(dict(s=f[0], pos=int(f[1]), left=f[2], right=f[3], path=f[7]))
def intervals(s):
    '''merged specific intervals of a scaffold'''
    out = []
    for x0, x1, u, sp, _ in S[s]:
        if sp:
            if out and x0 <= out[-1][1] + 1000: out[-1][1] = max(out[-1][1], x1)
            else: out.append([x0, x1])
    return out
I = {s: intervals(s) for s in S}
stem = lambda t: t.rsplit("_h", 1)[0]
def inspec(t, x0, x1, min_bp):
    return any(min(x1, b) - max(x0, a_) >= min_bp for a_, b in I.get(t, []))
for j in J:
    v = S[j["s"]]; ch = {c.rstrip("+-") for c in j["path"].split(",")}
    us = [x for x in v if set(U2C.get(x[2], [])) & ch and abs((x[0] + x[1]) / 2 - j["pos"]) < 2e6]
    # arm: path unitigs nearest the junction
    if us:
        us.sort(key=lambda x: abs((x[0] + x[1]) // 2 - j["pos"])); arm0 = min(x[0] for x in us); arm1 = max(x[1] for x in us)
    else: arm0, arm1 = j["pos"], j["pos"] + 1
    j.update(arm0=arm0, arm1=arm1)
    L = [b for a_, b in I[j["s"]] if b <= arm0 + 1000]; R = [a_ for a_, b in I[j["s"]] if a_ >= arm1 - 1000]
    j["lspec"] = max(L) if L else None; j["rspec"] = min(R) if R else None
    j.update(cisL=set(), cisR=set(), through=set(), trans=set(), far=set(), free=collections.defaultdict(dict), arm_reads=set(), hom={})
by = collections.defaultdict(list)
for j in J: by[j["s"]].append(j)
at = collections.defaultdict(lambda: collections.defaultdict(list))   # unitig -> scaffold -> its rows
for s in S:
    for x in S[s]: at[x[2]][s].append(x)
def homolog(j, t2, right):
    '''Where the arm's right (or left) edge falls on t2: (position, +1 if t2 runs the same way there or -1, distance to the unitig used), or None'''
    if (t2, right) not in j["hom"]:
        e = j["arm1"] if right else j["arm0"]; best = None
        for x in S[j["s"]]:
            y = at[x[2]].get(t2, ())
            if len(y) != 1 or len(at[x[2]][j["s"]]) != 1: continue
            if x[0] >= j["arm1"] - 1000: k = 0     # use the unitig's edge that faces the arm
            elif x[1] <= j["arm0"] + 1000: k = 1
            else: k = 1 if right else 0            # it lies in the arm: the edge nearest e
            d = abs(x[k] - e)
            if d <= a.maxRef and (best is None or d < best[2]):
                r = 1 if x[4] == y[0][4] else -1; best = (y[0][k if r == 1 else 1 - k] + r * (e - x[k]), r, d)
        j["hom"][t2, right] = best
    return j["hom"][t2, right]
def fits(j, A, B):
    '''Can one molecule run from arm alignment A to B on a homolog? None if not, else (B's scaffold, side, strand, the place of the arm's edge B implies), and whether that place was tested'''
    t, x0, x1, q0, q1, st, n = A; t2, y0, y1, p0, p1, st2, _ = B
    if min(p1 - max(p0, q1), q1 - q0) < a.minAnchor and min(min(p1, q0) - p0, q1 - q0) < a.minAnchor: return None   # the same part of the read
    after = p0 + p1 > q0 + q1; right = after == (st == "+")
    u = p0 - q1 if after else q0 - p1                             # read between the two (negative: they overlap)
    past = x1 - j["arm1"] if right else j["arm0"] - x0            # how far A runs past the arm's edge, or stops short of it
    if past < -n: return None
    h = homolog(j, t2, right); r = h[1] if h else 1
    if (st == st2) != (r == 1): return None
    out = right == (r == 1)                                       # the read goes up t2
    edge = y0 - u - past if out else y1 + u + past
    if h is None: return ((t2, right, r, edge), False) if u <= 5000 else None   # no shared sequence near, so nothing to lie between them
    beyond = y1 - h[0] if out else h[0] - y0                      # B's far end, from the edge of the homologous arm
    return ((t2, right, r, edge), True) if beyond >= a.minAnchor and abs(edge - h[0]) <= n + h[2] / 10 else None
stems = {stem(j["s"]) for j in J}
def scan(f, suf):
    reads = collections.defaultdict(list)
    for l in gzip.open(f, "rt"):
        x = l.split("\t", 12)
        if int(x[11]) >= a.minQ and stem(x[5]) in stems: reads[x[0]].append((x[5], int(x[7]), int(x[8]), int(x[2]), int(x[3]), x[4], int(x[1])))
    for r, al in reads.items():
        for A in al:
            t, x0, x1 = A[:3]
            if suf and not t.endswith(suf): continue
            for j in by.get(t, []):
                if min(x1, j["arm1"]) - max(x0, j["arm0"]) < a.minAnchor: continue   # must overlap the arm, not cover it all
                j["arm_reads"].add(r)
                cl = j["lspec"] is not None and x0 <= j["lspec"] - a.minAnchor and x1 >= j["arm0"] + a.minAnchor
                cr = j["rspec"] is not None and x1 >= j["rspec"] + a.minAnchor and x0 <= j["arm1"] - a.minAnchor
                if cl: j["cisL"].add(r)
                if cr: j["cisR"].add(r)
                if cl and cr: j["through"].add(r)
                for B in al:
                    if B[0] == t or stem(B[0]) != stem(t) or not inspec(*B[:3], a.minAnchor): continue
                    f = fits(j, A, B)
                    if f is None: j["far"].add(r)
                    elif f[1]: j["trans"].add(r)
                    else: j["free"][f[0][:3]][r] = f[0][3]
if a.suffix:
    for f, s in zip(a.paf, a.suffix): scan(f, s)
else: scan(a.paf[0], "")
for j in J:   # no place to ask for: the reads have to agree with each other
    best = {True: set(), False: set()}   # one place on each side of the arm
    for (_, right, _), v in j["free"].items():
        z = sorted((e, r) for r, e in v.items())
        for i, (e, _) in enumerate(z): best[right] = max(best[right], {r for f, r in z[i:] if f - e <= 10000}, key=len)
    j["trans"] |= best[True] | best[False]; j["far"] |= {r for v in j["free"].values() for r in v}; j["far"] -= j["trans"]
n = len(J); cl = collections.Counter()
with open(a.out, "w") as o:
    o.write("scaffold\tpos\tarm_start\tarm_end\tarm_bp\tdist_left_specific\tdist_right_specific\tarm_reads\tcis_left\tcis_right\tthrough\ttrans\ttrans_unfit\thomolog_arm\tclass\n")
    for j in J:
        d0 = j["arm0"] - j["lspec"] if j["lspec"] is not None else -1; d1 = j["rspec"] - j["arm1"] if j["rspec"] is not None else -1
        c, t = len(j["cisL"] | j["cisR"]), len(j["trans"])
        k = "no_reads" if not c and not t else "thin" if c < 2 and t < 2 else "confirmed" if c >= 2 and c >= 5 * t else "conflict" if t >= 2 and t > c else "mixed"
        cl[k] += 1
        hm = []
        for t2 in sorted(S):
            if t2 != j["s"] and stem(t2) == stem(j["s"]) and (l := homolog(j, t2, False)) and (r := homolog(j, t2, True)): hm.append(f"{t2}:{max(0, min(l[0], r[0]))}-{max(0, l[0], r[0])}")
        hm = ",".join(hm) or "."
        o.write(f"{j['s']}\t{j['pos']}\t{j['arm0']}\t{j['arm1']}\t{j['arm1'] - j['arm0']}\t{d0}\t{d1}\t{len(j['arm_reads'])}\t{len(j['cisL'])}\t{len(j['cisR'])}\t{len(j['through'])}\t{t}\t{len(j['far'])}\t{hm}\t{k}\n")
print(f"Arbitrary bridge junctions {n}: " + ", ".join(f"{k} {v}" for k, v in cl.most_common()) + ".")
