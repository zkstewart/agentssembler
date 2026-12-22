#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Compare saved primary mappings to a reciprocal connector and to the original chains.

Usage: phase_routes.py WORK PREFIX > routes.tsv
PREFIX.phase_breaks.tsv supplies check_pair candidates. A connector alignment
can test sequence through its middle. It cannot reach both outer anchors.
"""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path
from statistics import median
import sys

from bridge_targets import OPS
from phase_breaks import flip, graph, rows, unitig_cuts


@dataclass(frozen=True)
class Region:
    target: str
    length: int
    start: int
    stop: int
    forward: bool

    def reverse(self):
        return Region(self.target, self.length, self.start, self.stop, not self.forward)


def original_joins(joins, lengths):
    """Look up the pre-break interval by signed unitig ends, never by chain ID."""
    result = defaultdict(list)
    for c, p, left, right, overlap in joins:
        lo, hi = int(p)-int(overlap), int(p)
        if lo < 0 or hi > lengths[c] or lo >= hi:
            continue
        region = Region(c, lengths[c], lo, hi, True)
        result[left, flip(right)].append(region)
        result[flip(right), left].append(region.reverse())
    return {key: v[0] for key, v in result.items() if len(v) == 1}


def middle(entry, size, a, b):
    """Between the two overlaps, or their intersection when they overlap."""
    if min(a, b) <= 0 or max(a, b) > size:
        raise ValueError("invalid connector overlap")
    lo, hi = sorted((a, size-b))
    if entry.endswith("+"):
        lo, hi = size-hi, size-lo
    return Region(entry[:-1], size, lo, hi, entry.endswith("-"))


def routes(cuts, adj, sizes):
    """One row per route, with both paths traversed from the first chain."""
    for c, r in sorted(cuts.items()):
        peer = r["peer"]
        if peer not in cuts or cuts[peer]["peer"] != c or peer == c or (
                r["peer_side_for_left"] not in ("left", "right") or
                cuts[peer]["peer_side_for_left"] != r["peer_side_for_left"]):
            raise ValueError(f"inconsistent reciprocal phase pair for {c}")
        if c > peer:
            continue
        for side in ("left", "right"):
            other = r["peer_side_for_left"]
            if side == "right":
                other = "left" if other == "right" else "right"
            a, b = r[side+"_exit"], cuts[peer][other+"_exit"]
            via = r["via_"+side]
            if flip(via) != cuts[peer]["via_"+other]:
                raise ValueError(f"nonreciprocal graph route for {c}")
            m, n = adj[a][via], adj[b][flip(via)]
            size = sizes[via[:-1]]
            gap = size-m-n
            valid = (0 < m <= min(size, sizes[a[:-1]]) and 0 < n <= min(size, sizes[b[:-1]]))
            key = (c, side, peer, other, via, size, m, n, gap)
            yield key, middle(via, size, m, n) if valid else None


def aligned(cigar, start, stop, query_bp, region, anchor):
    """Require real aligned bases on both sides. Track large indels separately."""
    used = before = after = query = longest = 0
    pos = start
    for token in OPS.finditer(cigar):
        if token.start() != used:
            return None
        used = token.end()
        n, op = int(token[1]), token[2]
        if n == 0:
            return None
        if op in "M=X":
            before += max(0, min(pos+n, region.start)-pos)
            after += max(0, pos+n-max(pos, region.stop))
        else:
            longest = max(longest, n)
        if op != "I":
            pos += n
        if op not in "DN":
            query += n
    if used != len(cigar) or pos != stop or query != query_bp or min(before, after) < anchor:
        return None
    return longest


def observe(path, regions, anchor=2000):
    """Retain only spanning primaries. Exclude multiply represented read names later."""
    targets = defaultdict(list)
    for key, region in regions.items():
        targets[region.target.encode()].append((key, region))
    found = defaultdict(lambda: defaultdict(list))
    if not targets:
        return found
    with gzip.open(path, "rb") as f:
        for line in f:
            s = line.split(b"\t", 12)
            if len(s) < 13 or s[5] not in targets:
                continue
            tags = s[12].rstrip().split(b"\t")
            if b"tp:A:P" not in tags:
                continue
            lo, hi = int(s[7]), int(s[8])
            for key, region in targets[s[5]]:
                if int(s[6]) != region.length:
                    raise ValueError(f"stale PAF length for {region.target}")
                if lo > region.start-anchor or hi < region.stop+anchor:
                    continue
                cg = next((t[5:].decode() for t in tags if t.startswith(b"cg:Z:")), "")
                nm = next((int(t[5:]) for t in tags if t.startswith(b"NM:i:")), None)
                if not cg or nm is None:
                    continue
                span = aligned(cg, lo, hi, int(s[3])-int(s[2]), region, anchor)
                if span is None:
                    continue
                query = (int(s[1]), int(s[2]), int(s[3]), (s[4] == b"+") == region.forward)
                found[key][s[0]].append((query, nm, int(s[11]), span))
    return found


def compare(via, originals, anchor=2000):
    differences = []
    both_high = old_gaps = new_gaps = 0
    for name, alignments in via.items():
        old = [hit for d in originals for hit in d.get(name, ())]
        if len(alignments) != 1 or len(old) != 1:
            continue
        query, nm, q, gap = alignments[0]
        old_query, old_nm, old_q, old_gap = old[0]
        if query != old_query:
            continue
        differences.append(old_nm-nm)
        both_high += 20 <= q < 255 and 20 <= old_q < 255
        old_gaps += old_gap >= anchor
        new_gaps += gap >= anchor
    return (len(via), len(differences), sum(d > 0 for d in differences), differences.count(0),
            sum(d < 0 for d in differences), median(differences) if differences else ".",
            both_high, old_gaps, new_gaps)


HEADER = ("#chain side peer peer_side entry connector_bp first_overlap second_overlap gap_bp "
          "via_spans compared fewer_edits_via ties fewer_edits_original median_edits_saved "
          "both_q20 original_large_gap via_large_gap pair_original_spans longest_via_read_bp status").split()


def audit(work, prefix):
    with open(str(prefix)+".phase_breaks.tsv") as f:
        cuts = {r["#chain"]: r for r in csv.DictReader(f, delimiter="\t") if r["review"] == "check_pair"}
    if not cuts:
        return
    pieces = unitig_cuts(work)
    sizes = {u: int(n) for u, n, *_ in rows(work/"04_copynumber/copy_number.tsv")} | pieces.size
    proposals = dict(routes(cuts, graph(work), sizes))
    stage = work/"07_chains2"
    joins, fai = stage/"chains.joins.tsv", stage/"chains.fasta.fai"
    unitig_paf = work/"02_ont_map/ont_vs_unitigs.paf.gz"
    chain_paf = stage/"ont_vs_chains.paf.gz"
    available = all(p.is_file() for p in (unitig_paf, chain_paf, joins, fai))
    original = {}
    if available:
        lengths = {c: int(n) for c, n, *_ in rows(fai)}
        index = original_joins(rows(joins), lengths)
        for c, r in cuts.items():
            region = index.get((pieces.to_unitig(r["left_exit"]), pieces.to_unitig(r["right_exit"])))
            if region:
                original[c, "left"] = region
                original[c, "right"] = region.reverse()
        via = observe(unitig_paf, {k: v for k, v in proposals.items() if v})
        direct = observe(chain_paf, original)
        # Supplementary primaries can occur even with secondary alignments
        # disabled. Never count one read for two alternative routes.
        multiplicity = Counter(name for hits in via.values() for name in hits)
        for hits in via.values():
            for name in list(hits):
                if multiplicity[name] > 1:
                    del hits[name]
    for key, region in proposals.items():
        c, side, b, other = key[:4]
        stats = (".",)*11
        if not region:
            status = "invalid_overlap"
        elif not available:
            status = "missing_inputs"
        elif (c, side) not in original or (b, other) not in original:
            status = "unmapped_join"
        else:
            # Travel out of the first half and into the second one.
            reverse = "right" if other == "left" else "left"
            stats = compare(via[key], (direct[c, side], direct[b, reverse]))
            stats += (len(direct[c, side].keys() | direct[b, reverse].keys()),)
            stats += (max((hit[0][0] for hits in via[key].values() for hit in hits), default="."),)
            status = "compared" if stats[1] else "no_comparison"
        yield (*key, *stats, status)


def write_routes(work, prefix, f):
    print(*HEADER, sep="\t", file=f)
    for row in audit(Path(work), prefix):
        print(*row, sep="\t", file=f)


def save_routes(work, prefix):
    path = Path(str(prefix)+".phase_routes.tsv")
    temp = path.with_suffix(".tsv.part")
    with temp.open("w") as f:
        write_routes(work, prefix, f)
    temp.replace(path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("prefix")
    args = p.parse_args()
    write_routes(args.work, args.prefix, sys.stdout)
