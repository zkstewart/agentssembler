# For every junction in order.tsv: Hi-C pairs inside each 500 kb window next to it (self) and across it (cross), measured pairs only.
import sys, gzip, bisect, collections, math
order, pairs, fai, links = sys.argv[1:5]; W = 500000; GAP = 20000
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
lk = set()
for l in open(links):
    if l[0] != "#" and l.strip(): a, b = l.split()[:2]; lk.add(frozenset((a, b)))
O = collections.defaultdict(list)
for l in open(order):
    r = l.rstrip("\n").split("\t")
    if r[0][0] != "#" and r[1] != ".": O[r[0]].append((r[2], r[3]))
place = {}; J = {}
for g, v in O.items():
    pos = 0; js = []
    for k, (c, o) in enumerate(v):
        if k:
            pc, po = v[k - 1]; link = frozenset((pc + po, c + ("-" if o == "+" else "+"))) in lk
            js.append((pos - GAP // 2, f"{pc}{po}|{c}{o}", link))
        place[c] = (g, pos, o); pos += L[c] + GAP
    J[g] = js
cnt = collections.defaultdict(lambda: [0, 0, 0])
for l in gzip.open(pairs, "rt"):
    x, u, y, v = l.split("\t")
    if x not in place or y not in place: continue
    gx, sx, ox = place[x]; gy, sy, oy = place[y]
    if gx != gy: continue
    p = sx + (int(u) if ox == "+" else L[x] - int(u)); q = sy + (int(v) if oy == "+" else L[y] - int(v))
    if p > q: p, q = q, p
    js = J[gx]; pts = [j[0] for j in js]
    for k in range(bisect.bisect_left(pts, p - W), bisect.bisect_right(pts, q + W)):
        j = pts[k]
        if j - W <= p < j and j - W <= q < j: cnt[(gx, k)][0] += 1
        elif j <= p < j + W and j <= q < j + W: cnt[(gx, k)][1] += 1
        elif j - W <= p < j <= q < j + W: cnt[(gx, k)][2] += 1
print("#group\tjunction\tpos_Mb\tlinked\tself_left\tself_right\tcross\tratio")
for g in sorted(J):
    for k, (j, name, link) in enumerate(J[g]):
        a, b, x = cnt[(g, k)]; r = x / math.sqrt(a * b) if a and b else float("nan")
        print(f"{g}\t{name}\t{j/1e6:.2f}\t{'yes' if link else 'no'}\t{a}\t{b}\t{x}\t{r:.3f}")
