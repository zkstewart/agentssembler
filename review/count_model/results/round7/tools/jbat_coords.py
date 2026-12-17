"""jbat_coords.py COMPONENTS ASSEMBLY REGIONS: add Juicebox (JBAT assembly) coordinates to each region of region_maps.py."""
import sys
comp = {}; L = {}
for l in open(sys.argv[1]):
    if l[0] == "#": continue
    s = l.rstrip("\n").split("\t"); comp[int(s[1])] = (s[3], int(s[4]), int(s[5])); L[int(s[1])] = int(s[2])
order = [int(x) for l in open(sys.argv[2]) if l[0] != ">" for x in l.split()]
off = {}; n = 0
for i in order: off[abs(i)] = n; n += L[abs(i)]
def jb(sc, p):
    for i, (s, a, b) in comp.items():
        if s == sc and a <= p <= b: return off[i] + p - a
    best = min((abs(p - a), off[i]) for i, (s, a, b) in comp.items() if s == sc); return best[1]
print("#region\tscaffold\tstart\tend\tjbat_start\tjbat_end")
for l in open(sys.argv[3]):
    if l[0] == "#": continue
    r = l.split("\t"); print("\t".join(r[:4] + [str(jb(r[1], int(r[2]))), str(jb(r[1], int(r[3])))]))
