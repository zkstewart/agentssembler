# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Coordinates of oriented graph bridges with flanks outside the terminal overlaps."""
import re
from typing import NamedTuple

OPS = re.compile(r"(\d+)([M=XIDN])")


def opposite(end):
    return end[:-1] + ("-" if end[-1] == "+" else "+")


class Target(NamedTuple):
    size: int
    left_start: int
    left_stop: int
    right_start: int
    right_stop: int
    trims: tuple
    graph: str

    def possible(self, anchor):
        return self.graph == "known" and self.left_start >= anchor and self.size-self.right_stop >= anchor


def layout(lengths, overlaps, a, b, path, flank, expanded=True):
    """Zero-based half-open overlap intervals on the merged sequence.

    The upstream sequence owns each overlap. Preserve a full flank *before*
    the first overlap and *after* the last. Overlaps may cover one another.
    """
    if not path or flank < 1:
        raise ValueError("a bridge requires intermediates and a positive flank")
    cuts = []
    graph = "known"
    for x, y in zip((a, *path), (*map(opposite, path), b)):
        overlap = overlaps.get(frozenset((x, y)), -1)
        if overlap < 0 and graph == "known":
            graph = "unknown"
        overlap = max(0, overlap)
        if overlap > min(lengths[x[:-1]], lengths[y[:-1]]):
            # A break may leave less sequence than the original graph edge.
            # Retain the historical splice for comparison, never certify it.
            graph = "overlong"
        overlap = min(overlap, lengths[y[:-1]])
        cuts.append(overlap)
    left = min(lengths[a[:-1]], flank+cuts[0] if expanded else flank)
    right = left + sum(lengths[e[:-1]]-trim for e, trim in zip(path, cuts))
    size = right + min(lengths[b[:-1]]-cuts[-1], flank)
    return Target(size, left-cuts[0], left, right-cuts[-1], right, tuple(cuts), graph)


def windows(lengths, a, b, path, target, legacy_flank=None):
    """Read recruitment intervals in the original chain orientations."""
    # The original read set only covered the terminal flank on B, even
    # though its splice sequence was taken from after the overlap.
    right = target.size-target.right_start if legacy_flank is None else min(legacy_flank, lengths[b[:-1]])
    for end, n in ((a, target.left_stop), (b, right)):
        c = end[:-1]
        start = lengths[c]-n if end[-1] == "+" else 0
        yield c, (start, start+n)
    for end in path:
        yield end[:-1], (0, lengths[end[:-1]])


def sequence(seqs, a, b, path, target):
    """Extract flanks before reverse complementing, even for very long chains."""
    tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    def orient(s, strand):
        return s if strand == "+" else s.translate(tr)[::-1]
    left = seqs[a[:-1]]
    right = seqs[b[:-1]]
    n, m = target.left_stop, target.size-target.right_start
    parts = [orient(left[-n:] if a[-1] == "+" else left[:n], a[-1])]
    for e, cut in zip(path, target.trims):
        parts.append(orient(seqs[e[:-1]], e[-1])[cut:])
    parts.append(orient(right[:m] if b[-1] == "-" else right[-m:], opposite(b)[-1])[target.trims[-1]:])
    result = "".join(parts)
    if len(result) != target.size:
        raise ValueError(f"target length mismatch for {a} to {b}")
    return result


def anchored(target, fields, anchor):
    """One primary PAF alignment must reach both outer chains beyond the overlaps.

    Count aligned query bases, excluding deletions in the flanks. A gap as
    large as an anchor anywhere in the alignment disqualifies this witness.
    This tests continuity on the candidate panel, not genomic uniqueness.
    """
    if not target.possible(anchor) or not 20 <= int(fields[11]) < 255:
        return False
    pos, stop = map(int, fields[7:9])
    if pos > target.left_start-anchor or stop < target.right_stop+anchor:
        return False
    tags = fields[12].strip().split("\t")
    if "tp:A:P" not in tags:
        return False
    cigar = next((tag[5:] for tag in tags if tag.startswith("cg:Z:")), "")
    before = after = used = 0
    for token in OPS.finditer(cigar):
        if token.start() != used:
            return False
        used = token.end()
        n, op = int(token[1]), token[2]
        if op in "IDN" and n >= anchor:
            return False
        if op in "M=X":
            before += max(0, min(pos+n, target.left_start)-pos)
            after += max(0, pos+n-max(pos, target.right_stop))
        if op != "I":
            pos += n
    return used == len(cigar) and pos == stop and min(before, after) >= anchor
