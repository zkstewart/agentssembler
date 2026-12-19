#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Score a grouping run against a build's adopted groups (10_groups/final.tsv, final.chroms.tsv, final.shared.tsv): sets, groups, adopted sets
recovered (95% of the set's grouped bp in one run set, and that set 95% it), Mb in a minority set, Mb the adopted groups place and the run does
not, Mb on the other haplotype, and shared chains right/wrong/unassigned. An adopted set counts as recovered by its chains that the run grouped,
so read it with the Mb left out; one with none grouped counts as not recovered.
PREFIX is the run's output prefix (PREFIX.tsv, PREFIX.chroms.tsv, PREFIX.shared.tsv), as written by hic_group.py or group_joint.py.
Usage: evaladopt.py WORKDIR PREFIX
'''
import sys, collections
w, pre = sys.argv[1], sys.argv[2]
def rows(f):
    try: return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"]
    except FileNotFoundError: return []
L = {r[0]: int(r[1]) for r in rows(f"{w}/12_broken/chains.fasta.fai")}
FC = {r[0]: r[1] for r in (l.split() for l in open(f"{w}/10_groups/final.chroms.tsv"))}
ad = {}
for r in rows(f"{w}/10_groups/final.tsv"):
    if r[2] in FC: ad[r[0]] = FC[r[2]]
for r in rows(f"{w}/10_groups/final.shared.tsv"):
    if r[2] != "unassigned": ad[r[0]] = r[2]
shared = {r[0] for r in rows(f"{w}/10_groups/final.shared.tsv")} | {r[0] for r in rows(f"{pre}.shared.tsv")}
G = {r[0]: r[2] for r in rows(f"{pre}.tsv")}
CH = {r[0]: r[1] for r in (l.split() for l in open(f"{pre}.chroms.tsv"))}
S = collections.defaultdict(collections.Counter)
for c, g in G.items():
    if g in CH and c in ad and c not in shared: S[CH[g]][ad[c]] += L.get(c, 0)
lab = {k: v.most_common(1)[0][0] for k, v in S.items() if v}
minor = sum(sum(v.values()) - max(v.values()) for v in S.values() if v)
tot = sum(sum(v.values()) for v in S.values())
# adopted set recovered as exactly one run set: >= 95% of its grouped bp in one run set, and that set >= 95% it
A = collections.defaultdict(collections.Counter)
for k, v in S.items():
    for a, n in v.items(): A[a][k] += n
rec = 0; miss = []
for a, v in A.items():
    k, n = v.most_common(1)[0]
    if n >= 0.95 * sum(v.values()) and S[k][a] >= 0.95 * sum(S[k].values()): rec += 1
    else: miss.append(f"{a}:{n/sum(v.values()):.2f}/{S[k][a]/sum(S[k].values()):.2f}")
alone = {r[0]: r[2] for r in rows(f"{w}/10_groups/final.tsv") if r[2] in FC and r[0] not in shared}; every = {FC[g] for g in alone.values()}
nad = len(every)  # adopted sets holding chains that are not shared; shared labels like c0+c5 and emptied groups are not sets
miss += [f"{a}:0.00/." for a in sorted(every - set(A))]; out = sum(L.get(c, 0) for c in alone if G.get(c) not in CH)
# haplotypes: in each pair of adopted set and run set, the Mb outside the best one-to-one match of their groups
M = collections.defaultdict(collections.Counter); other = 0
for c, g in alone.items():
    if G.get(c) in CH: M[(FC[g], CH[G[c]])][(g, G[c])] += L.get(c, 0)
for v in M.values():
    used = [set(), set()]; keep = 0
    for (x, y), n in v.most_common():
        if x not in used[0] and y not in used[1]: keep += n; used[0].add(x); used[1].add(y)
    other += sum(v.values()) - keep
sh = collections.Counter()
for r in rows(f"{pre}.shared.tsv"):
    c = r[0]
    if c not in ad: continue
    if r[2] == "unassigned": sh["un"] += L.get(c, 0)
    else: sh["ok" if lab.get(r[2]) == ad[c] else "bad"] += L.get(c, 0)
print(f"{len(S)} sets, {len(set(G.values()) & set(CH))} groups; adopted sets recovered {rec}/{nad}; "
      f"minority {minor/1e6:.1f} Mb of {tot/1e6:.0f} Mb; left out {out/1e6:.1f} Mb; other haplotype {other/1e6:.1f} Mb; shared right/wrong/unassigned {sh['ok']/1e6:.1f}/{sh['bad']/1e6:.1f}/{sh['un']/1e6:.1f} Mb" + (f"; not recovered (share of adopted set / purity of its run set): {' '.join(sorted(miss))}" if miss else ""))
