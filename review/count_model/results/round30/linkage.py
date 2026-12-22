"""Alignment-independent check of exact words carried by individual recruited reads.

Used by verify.py on the same read set as the competitive alignments.
"""
from collections import defaultdict
from score import joins, positions, K, SEPARATION
from targets import fasta, orient


def index(arms, sites, k):
    lookup = {}
    for c, offsets in sites.items():
        for x in offsets:
            word = arms[c][x:x+k]
            if len(word) != k:
                raise ValueError("marker outside window")
            for sign, key in ((1, word), (-1, orient(word, "-"))):
                if key in lookup:
                    raise ValueError("marker is not unique")
                lookup[key] = c, sign, x
    return lookup


def links(a, b, shift, tolerance=2000):
    """Hits ordered by oriented read coordinate. Require concordant order and spacing.

    Each (q, x) gives the word start in the read and intact target respectively.
    Use the first and last marker in each arm, checking all four offsets.
    """
    if not a or not b or a[-1][0] >= b[0][0]:
        return 0
    endpoints = (a[0], a[-1], b[0], b[-1])
    offsets = [q-x-(shift if i >= 2 else 0) for i, (q, x) in enumerate(endpoints)]
    if max(offsets)-min(offsets) > tolerance:
        return 0
    separated = all(min(v[-1][i]-v[0][i] for i in (0, 1)) >= SEPARATION for v in (a, b))
    return 2 if separated else 1


def scan(seq, lookup, k):
    hits = defaultdict(list)
    for q in range(len(seq)-k+1):
        hit = lookup.get(seq[q:q+k])
        if hit is not None:
            c, sign, x = hit
            hits[c, sign].append((q if sign == 1 else len(seq)-q-k, x))
    for (c, sign), v in hits.items():
        if sign == -1:
            v.reverse()
    return hits


def audit(panel, reads, directory, k):
    targets = joins(panel)
    arms = {r.left: seq for name, seq in fasta(panel/"upstream.fa")
            if (r := targets[name]).left == r.right}
    lookup = index(arms, positions(directory, k), k)
    found = defaultdict(set)
    for read, seq in fasta(reads):
        hits = scan(seq, lookup, k)
        for name, j in targets.items():
            shift = j.restore+j.gap
            for sign in (1, -1):
                if (j.left, sign) not in hits or (j.right, sign) not in hits:
                    continue
                for band in ("inner", "outer"):
                    lo, hi = getattr(j, band+"_start"), getattr(j, band+"_stop")
                    a = [(q, x) for q, x in hits[j.left, sign] if x+k <= lo]
                    b = [(q, x) for q, x in hits[j.right, sign] if x+shift >= hi]
                    n = links(a, b, shift)
                    for level in range(1, n+1):
                        found[name, band, level].add(read)
    return found
