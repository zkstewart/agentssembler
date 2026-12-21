# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Screen graph joins for opposite Hi-C preferences within a chromosome set."""
from bisect import bisect_left
from collections import Counter, defaultdict
import gzip
from math import log


def joins(agp, lengths):
    """Return the last 1-based base before each direct W/W boundary."""
    ends, previous = {}, {}
    cuts = defaultdict(list)
    with open(agp) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            c, start, stop, _, kind, *_ = line.split()
            end = ends.get(c, 0)
            if int(start) != end+1 or int(stop) <= end:
                raise ValueError(f"noncontiguous AGP at {c}:{start}")
            if kind == "W" and previous.get(c) == "W":
                cuts[c].append(end)
            ends[c], previous[c] = int(stop), kind
    if ends != lengths:
        raise ValueError("chain AGP and FASTA index disagree")
    return cuts


def strength(favour, against):
    """Log likelihood gain over equal shares after losing the largest supporting peer.

    A descriptive margin only. Hi-C observations can be correlated and
    the two haplotypes need not offer equal contact opportunities.
    """
    a = sum(favour.values()) - max(favour.values(), default=0)
    b = sum(against.values())
    if a <= b:
        return 0.
    return a*log(2*a/(a+b)) + (b*log(2*b/(a+b)) if b else 0.)


def strongest(boundaries, segments, home, groups, minimum):
    """Test each rival separately. Keep one warning, ranked by the weaker side."""
    left, right = defaultdict(Counter), defaultdict(Counter)
    for counts in segments:
        for peer, count in counts.items():
            right[groups[peer]][peer] += count
    rivals = sorted(set(right)-{home})
    best = None
    for cut, counts in zip(boundaries, segments):
        for peer, count in counts.items():
            group = groups[peer]
            left[group][peer] += count
            right[group][peer] -= count
        for rival in rivals:
            a, b, x, y = left[home], left[rival], right[home], right[rival]
            l, r = (strength(a, b), strength(y, x)) if sum(a.values()) > sum(b.values()) else (
                strength(b, a), strength(x, y))
            score = min(l, r)
            if score > 0 and score >= minimum and (best is None or score > best[0]):
                best = score, cut, rival, [sum(v.values()) for v in (a, b, x, y)], l, r
    return best


def switches(agp, pairs, alleles, lengths, retained, minimum):
    """Use a frozen mask of accepted single-copy placements, with allele pairs excluded."""
    cuts = {c: v for c, v in joins(agp, lengths).items() if c in retained}
    if not cuts:
        return
    groups = {c: g for c, (_, g) in retained.items()}
    omit = defaultdict(set)
    with open(alleles) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, b, *_ = line.split()
            omit[a].add(b)
            omit[b].add(a)
    by_segment = {c: [Counter() for _ in range(len(v)+1)] for c, v in cuts.items()}
    with gzip.open(pairs, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, p, b, q, *_ = line.split()
            if a == b or (a not in cuts and b not in cuts) or a not in retained or b not in retained:
                continue
            if retained[a][0] != retained[b][0] or b in omit[a]:
                continue
            for c, pos, peer in ((a, int(p), b), (b, int(q), a)):
                if c in cuts:
                    if not 1 <= pos <= lengths[c]:
                        raise ValueError(f"contact outside {c}:{pos}")
                    by_segment[c][bisect_left(cuts[c], pos)][peer] += 1
    for c, segments in by_segment.items():
        best = strongest(cuts[c], segments, groups[c], groups, minimum)
        if best:
            _, cut, rival, (a, b, x, y), l, r = best
            yield c, (f"join after {cut} bp, Hi-C {groups[c]} vs {rival} left {a}/{b}, right {x}/{y}, "
                      f"margins {l:.2f}/{r:.2f} after removing each side's strongest supporting peer")
