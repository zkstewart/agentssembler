#!/usr/bin/env python3
"""orderdiff.py TRIAL_ORDER ADOPTED_ORDER MAP: per matched group, the junctions (on chains common to both orders, others dropped)
that differ. MAP is 'g01=g01 g04=g06 ...' (trial=adopted). A junction is an oriented adjacency read either way round.
Also prints chains present in one order and not the other."""
import sys, collections
def load(f):
    O = collections.defaultdict(list)
    for l in open(f):
        if l[0] == "#" or not l.strip(): continue
        r = l.split("\t"); O[r[0]].append((r[2], r[3], int(r[4])))
    return O
T, A = load(sys.argv[1]), load(sys.argv[2])
M = dict(x.split("=") for x in sys.argv[3].split())
flip = {"+": "-", "-": "+"}
def juncs(o):
    s = set()
    for (a, oa, _), (b, ob, _) in zip(o, o[1:]):
        j = (a + oa, b + ob); r = (b + flip[ob], a + flip[oa]); s.add(min(j, r))
    return s
tot_t = tot_same = 0
for t in sorted(M):
    a = M[t]; ot, oa = T.get(t, []), A.get(a, [])
    ct, ca = {c for c, _, _ in ot}, {c for c, _, _ in oa}
    com = ct & ca
    jt, ja = juncs([x for x in ot if x[0] in com]), juncs([x for x in oa if x[0] in com])
    tot_t += len(jt); tot_same += len(jt & ja)
    only_t = sorted(jt - ja); only_a = sorted(ja - jt)
    L = {c: n for c, _, n in ot + oa}
    print(f"== {t}={a}: {len(ot)} vs {len(oa)} chains, {len(com)} common; junctions on common chains {len(jt)}, same {len(jt & ja)}")
    for x in only_t: print(f"   trial only   {x[0]}|{x[1]}")
    for x in only_a: print(f"   adopted only {x[0]}|{x[1]}")
    for c in sorted(ct - ca, key=lambda c: -L[c]): print(f"   only in trial order   {c} {L[c]/1e3:.0f} kb")
    for c in sorted(ca - ct, key=lambda c: -L[c]): print(f"   only in adopted order {c} {L[c]/1e3:.0f} kb")
print(f"# total junctions on common chains {tot_t}, same {tot_same}")
