#!/usr/bin/env python3
"""grouplinks.py ORDER_TSV END_LINKS GROUP [ORDER2 GROUP2]: every end link between two chains of the order, and whether each order joins them.
A link a+|b- means a's + end meets b's - end ... as in end_links.tsv (end_a end_b): honoured when the two chains are adjacent with those ends facing."""
import sys
def order(f, g):
    return [(l.split("\t")[2], l.split("\t")[3]) for l in open(f) if l.split("\t")[0] == g]
def adj(o):
    s = set()
    for (a, oa), (b, ob) in zip(o, o[1:]):
        # right end of a: '+' if oa=='+' else '-'; left end of b: '-' if ob=='+' else '+'
        ea = a + ("+" if oa == "+" else "-"); eb = b + ("-" if ob == "+" else "+")
        s.add(frozenset([ea, eb]))
    return s
o1 = order(sys.argv[1], sys.argv[3]); A1 = adj(o1)
o2 = order(sys.argv[4], sys.argv[5]) if len(sys.argv) > 5 else []; A2 = adj(o2)
cs = {c for c, _ in o1} | {c for c, _ in o2}
for l in open(sys.argv[2]):
    if l[0] == "#": continue
    r = l.rstrip("\n").split("\t")
    if r[0][:-1] in cs and r[1][:-1] in cs:
        k = frozenset([r[0], r[1]])
        print(f"{r[0]}|{r[1]}\treads={r[2]}\toverlap={r[4]}\ttrial={'yes' if k in A1 else 'no'}" + (f"\tadopted={'yes' if k in A2 else 'no'}" if o2 else ""))
