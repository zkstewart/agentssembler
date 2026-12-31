# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Where the paths between two chain ends differ in sequence, and the reads over the difference: the order of the paths for choose_bridges.py.

The reads are mapped to all paths at once. A read over a stretch that two paths share falls to either by chance, and the seams mostly lie in
such stretches. So a path is judged against another by the reads over the places where the two differ, --minSide bp on both sides, and
none elsewhere. A long insert counts by the mean of its two edges, or its length would favour it. A third path that is like one of the two at
that place lends it its reads. These reads do not say which haplotype an arm belongs to, so choose_bridges.py keeps the seams where another
junction can take the same arm.
  10 bases or more apart  the path with more reads there comes first; at a tie, the one with more at its weaker seam, as before
  fewer                   the path with 3 reads or more and twice the other's; otherwise neither
Paths go by wins less losses, then by their unitig names (chainlib.stable_key): a rerun with the same evidence gives the same path.
"""
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from itertools import combinations
import os
import re
import subprocess
import tempfile

OPS = re.compile(r"(\d+)([M=XID])")
SAME = 50          # bases: an indel this long is named, and a read with one there holds neither path
FEW = 10           # bases: paths that differ by fewer in all can swap places between two mappings of the same reads, so the names decide
PAD = 2000         # bases kept on both sides of what differs, for the alignment
MOST = 24          # paths: with more at one junction (a tangle) the seams decide, as every two have to be aligned


def align(minimap2, a, b):
    """[(a start, a stop, b start, b stop)] of the differences between two sequences with common ends; one place without length is an insertion"""
    if a == b:
        return []
    same = os.path.commonprefix((a, b))
    tail = os.path.commonprefix((a[len(same):][::-1], b[len(same):][::-1]))
    if min(len(a), len(b))-len(same)-len(tail) <= 1:      # one base changed, or one insertion
        return [(len(same), len(a)-len(tail), len(same), len(b)-len(tail))]
    skip = max(0, len(same)-PAD)
    end = max(0, len(tail)-PAD)
    return [(x+skip, y+skip, u+skip, v+skip) for x, y, u, v in aligned(minimap2, a[skip:len(a)-end], b[skip:len(b)-end])]


def aligned(minimap2, a, b):
    with tempfile.TemporaryDirectory() as d:
        for name, seq in ("a", a), ("b", b):
            with open(os.path.join(d, name), "w") as f:
                f.write(f">{name}\n{seq}\n")
        # -U: on so small a target minimap2 keeps the k-mers of a satellite array, and is slow (direct_or_path.py)
        r = subprocess.run([minimap2, "-cx", "asm5", "--eqx", "-U", "5,20", "-t", "1", os.path.join(d, "a"), os.path.join(d, "b")],
                           check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    blocks = []
    for line in r.stdout.splitlines():
        s = line.split("\t")
        if s[4] == "+":
            blocks.append((*map(int, (s[7], s[8], s[2], s[3])), next(t[5:] for t in s[12:] if t.startswith("cg:Z:"))))
    blocks.sort(key=lambda k: k[0]-k[1])
    kept = []
    for k in blocks:      # the longest first, then what lies before or after it in both
        if all((k[1] <= o[0] and k[3] <= o[2]) or (k[0] >= o[1] and k[2] >= o[3]) for o in kept):
            kept.append(k)
    found, t, q = [], 0, 0
    for x, _, u, _, cigar in sorted(kept):
        if x > t or u > q:
            found.append((t, x, q, u))
        t, q = x, u
        for n, op in OPS.findall(cigar):
            n = int(n)
            dt, dq = n if op != "I" else 0, n if op != "D" else 0
            if op != "=":
                found.append((t, t+dt, q, q+dq))
            t += dt
            q += dq
    if t < len(a) or q < len(b):
        found.append((t, len(a), q, len(b)))
    return found


def size(d):
    return max(d[1]-d[0], d[3]-d[2])


def long(found):
    return [d for d in found if size(d) >= SAME]


def turned(found):
    return [(u, v, x, y) for x, y, u, v in found]


def lift(found, at):
    """A place on the first sequence, on the second"""
    return at+sum((v-u)-(y-x) for x, y, u, v in found if y <= at)


def holds(read, at, side):
    """An alignment (start, stop, cigar) covers a place with side bases on both sides, and has no indel of SAME bases or more there"""
    pos, stop, cigar = read
    if pos > at-side or stop < at+side:
        return False
    for n, op in OPS.findall(cigar):
        n = int(n)
        if op in "ID" and n >= SAME and pos <= at+side and pos+(n if op == "D" else 0) >= at-side:
            return False
        if op != "I":
            pos += n
        if pos > at+side:
            break
    return True


def support(i, j, found, count, paths):
    """Reads over the places where i differs from j that are like i there: a mean over the places. found[i, j]: the differences, i first"""
    where = long(found[i, j]) or found[i, j]
    total = 0
    for x, y, *_ in where:
        near = min(SAME, max(size(d) for d in found[i, j] if d[:2] == (x, y)))
        for k in range(paths):
            if k == j or k != i and any(size(d) >= near and d[0] <= y+1 and d[1] >= x-1 for d in found[i, k]):
                continue
            for at in (x, y):
                at = at if k == i else lift(found[i, k], at)
                total += count(k, at)/2
    return total/len(where) if where else 0


def compare(seqs, reads, side, minimap2, threads=1):
    """seqs, reads: one entry for each path, the sequences with the same flanks. {(i, j): differences} and {(i, j): reads for i against j}"""
    pairs = list(combinations(range(len(seqs)), 2))
    with ThreadPoolExecutor(threads) as pool:
        found = dict(zip(pairs, pool.map(lambda p: align(minimap2, seqs[p[0]], seqs[p[1]]), pairs)))
    found.update({(j, i): turned(d) for (i, j), d in list(found.items())})

    @cache
    def count(k, at):
        return sum(holds(r, at, side) for r in reads[k])
    return found, {p: support(*p, found, count, len(seqs)) for p in found}


def order(found, votes, seams, names):
    """The paths, best first. seams: the old rank of each path, higher is better; names: a key that a rerun does not change"""
    won = [0]*len(names)
    for i, j in combinations(range(len(names)), 2):
        a, b = votes[i, j], votes[j, i]
        if sum(map(size, found[i, j])) >= FEW:
            a, b = (a, b) if a != b else (seams[i], seams[j])
            d = (a > b)-(a < b)
        else:
            d = (a >= 3 and a >= 2*b)-(b >= 3 and b >= 2*a)
        won[i] += d
        won[j] -= d
    return sorted(range(len(names)), key=lambda i: (-won[i], names[i]))


def versions(first, found, votes, paths):
    """The paths that differ from the first by SAME bases or more in one place: (path, bp only in the first, bp only in the other, places, reads, reads of the other)"""
    for k in range(paths):
        d = long(found[first, k]) if k != first else []
        if d:
            yield k, sum(y-x for x, y, *_ in d), sum(v-u for *_, u, v in d), len(d), votes[first, k], votes[k, first]


def favours(a, b, least=3):
    if max(a, b) < least:
        return "few"
    return "first" if a >= 2*b else "other" if b >= 2*a else "both"
