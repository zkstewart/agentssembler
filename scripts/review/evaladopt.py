#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Score a grouping run against a build's adopted groups (10_groups/final.tsv, final.chroms.tsv, final.shared.tsv): sets, groups, adopted sets
recovered (95% of the set's grouped bp in one run set, and that set 95% it), Mb in a minority set, and shared chains right/wrong/unassigned.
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
nad = len(A)  # adopted sets holding grouped (not shared) chains; shared labels like c0+c5 and emptied groups are not sets
sh = collections.Counter()
for r in rows(f"{pre}.shared.tsv"):
    c = r[0]
    if c not in ad: continue
    if r[2] == "unassigned": sh["un"] += L.get(c, 0)
    else: sh["ok" if lab.get(r[2]) == ad[c] else "bad"] += L.get(c, 0)
print(f"{len(S)} sets, {len(set(G.values()) & set(CH))} groups; adopted sets recovered {rec}/{nad}; "
      f"minority {minor/1e6:.1f} Mb of {tot/1e6:.0f} Mb; shared right/wrong/unassigned {sh['ok']/1e6:.1f}/{sh['bad']/1e6:.1f}/{sh['un']/1e6:.1f} Mb" + (f"; not recovered (share of adopted set / purity of its run set): {' '.join(sorted(miss))}" if miss else ""))
