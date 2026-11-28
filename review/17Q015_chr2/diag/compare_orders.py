#!/usr/bin/env python3
"""Compare per-chromosome order files (DIR/c*.order.tsv) with a reference order.tsv: per group, same (either direction) or the
adjacencies that differ. Usage: compare_orders.py order.tsv DIR"""
import sys, glob, collections
def rd(fs):
    O = collections.defaultdict(list)
    for f in fs:
        for l in open(f):
            r = l.rstrip("\n").split("\t")
            if r[0][0] != "#" and r[1] != ".": O[r[0]].append((r[2], r[3]))
    return O
A = rd([sys.argv[1]]); B = rd([f for f in glob.glob(sys.argv[2] + "/c*.order.tsv") if ".stage3." not in f])
fl = lambda o: "-" if o == "+" else "+"
adj = lambda o: {frozenset([(o[i][0], o[i][1]), (o[i + 1][0], fl(o[i + 1][1]))]) for i in range(len(o) - 1)}
same = 0
for g in sorted(A):
    a, b = A[g], B.get(g, [])
    if a == b or a == [(c, fl(o)) for c, o in reversed(b)]: same += 1; continue
    s = lambda k: "|".join(sorted(f"{c}{o}" for c, o in k))
    print(f"{g}\tCHANGED\tonly_ref: {', '.join(s(k) for k in adj(a) - adj(b))}\tonly_new: {', '.join(s(k) for k in adj(b) - adj(a))}")
print(f"# {same} of {len(A)} groups identical")
