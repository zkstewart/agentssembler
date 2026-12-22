# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Review internal phase changes against read spans, graph routes and the original D04 coordinates."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
from pathlib import Path

from chainlib import UnitigCuts, gfa_overlap
from phase_switch import Switch


def flip(end):
    return end[:-1] + ("-" if end[-1] == "+" else "+")


def rows(path):
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                yield line.split()


def boundaries(path):
    """Identify a join by its oriented component ends, independent of chain naming."""
    previous = {}
    for c, start, end, _, kind, u, lo, hi, sign in rows(path):
        if kind != "W":
            previous.pop(c, None)
            continue
        if c in previous:
            pos, left, exit_pos = previous[c]
            if pos != int(start)-1:
                raise ValueError(f"AGP discontinuity at {c}:{start}")
            yield (c, pos), (left, flip(u+sign), exit_pos, int(lo), int(hi))
        previous[c] = int(end), u+sign, int(hi if sign == "+" else lo)


@dataclass(frozen=True)
class Site:
    change: Switch
    ends: tuple
    length: int
    overlap: int
    original: tuple


def unitig_cuts(work):
    return UnitigCuts(work/"12_broken/unitig_cuts.tsv")


def whole(pair, cuts):
    """A join on whole unitigs: its two ends, and the last base before it and the first after it.

    The far end of a component can move without changing the join, where D04 cut its unitig.
    """
    left, right, exit_pos, lo, hi = pair
    return (cuts.to_unitig(left), cuts.to_unitig(right), cuts.position(left[:-1], exit_pos),
            cuts.position(right[:-1], lo if right[-1] == "-" else hi))


def sites(work, changes):
    original = defaultdict(list)
    cuts = unitig_cuts(work)
    for key, pair in boundaries(work/"08_final_chains/chains.agp"):
        original[whole(pair, cuts)].append(key)
    current = dict(boundaries(work/"12_broken/chains.agp"))
    lengths = {c: int(n) for c, n, *_ in rows(work/"12_broken/chains.fasta.fai")}
    unitigs = {u: int(n) for u, n, *_ in rows(work/"04_copynumber/copy_number.tsv")} | cuts.size
    result = {}
    for change in changes:
        c = change.chain
        edge = current[c, change.cut]
        left, right, _, lo, hi = edge
        # The right end faces outwards, opposite to its traversal strand.
        overlap = lo-1 if right[-1] == "-" else unitigs[right[:-1]]-hi
        if overlap < 0:
            raise ValueError(f"negative restored overlap at {c}")
        match = original[whole(edge, cuts)]
        result[c] = Site(change, (left, right), lengths[c], overlap,
                         match[0] if len(match) == 1 else (".", "."))
    return result


def spans(path, sites, anchor=2000):
    """Distinct primary reads. A read confined to the shared overlap cannot resolve the join."""
    candidates = defaultdict(list)
    reads = {}
    for site in sites:
        c, p = site.change.chain, site.change.cut
        candidates[c].append(site)
        reads[c, p] = [set() for _ in range(4)]
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            s = line.rstrip().split("\t", 12)
            c = s[5]
            if c not in candidates or len(s) < 13 or "tp:A:P" not in s[12].split("\t"):
                continue
            if int(s[6]) != candidates[c][0].length:
                raise ValueError(f"PAF target length mismatch for {c}")
            start, end = int(s[7]), int(s[8])
            high = 20 <= int(s[11]) < 255
            for site in candidates[c]:
                cut = site.change.cut
                nominal, nominal_q20, outer, outer_q20 = reads[c, cut]
                if start <= cut-anchor and end >= cut+anchor:
                    nominal.add(s[0])
                    if high:
                        nominal_q20.add(s[0])
                    if start <= cut-site.overlap-anchor:
                        outer.add(s[0])
                        if high:
                            outer_q20.add(s[0])
    return {k: tuple(map(len, values)) for k, values in reads.items()}


def graph(work):
    # Stage 04 concatenates raw graph links and inferred dovetails. Do not
    # promote an inferred overlap to an independent assembly graph route.
    # Name the ends as 12_broken/chains.agp does, by the pieces of a cut unitig.
    cuts = unitig_cuts(work)
    folder = work/"07_chains2"
    combined = (folder/"links.gfa").read_bytes()
    inferred = (folder/"dovetails.gfa").read_bytes()
    if not combined.endswith(inferred):
        raise ValueError("stage 04 links do not end with dovetails.gfa")
    adj = defaultdict(dict)
    for line in combined[:len(combined)-len(inferred)].decode().splitlines():
        if not line.startswith("L\t"):
            continue
        _, u, s, v, t, cigar, *_ = line.split()
        a, b = cuts.to_piece(u+s), cuts.to_piece(flip(v+t))
        n = max(adj[a].get(b, 0), gfa_overlap(cigar))
        adj[a][b] = adj[b][a] = n
    return adj


def alternatives(adj, used, first, second):
    """One absent unitig between exposed ends, entering and leaving opposite ends."""
    for entry, left in adj[first].items():
        right = adj[second].get(flip(entry), 0)
        if entry[:-1] not in used and min(left, right) > 0:
            yield entry, left, right


def exchanges(candidates, adj, used):
    """Two disjoint alternative paths, each between ends of the same inferred phase."""
    pairs = []
    for a, x in sorted(candidates.items()):
        for b, y in sorted(candidates.items()):
            if a >= b or {x.change.left, x.change.right} != {y.change.left, y.change.right}:
                continue
            j = int(x.change.left == y.change.right)
            paths = [list(alternatives(adj, used, x.ends[i], y.ends[j ^ i])) for i in (0, 1)]
            if any(len(v) != 1 for v in paths):
                continue
            one, two = paths[0][0], paths[1][0]
            if one[0][:-1] == two[0][:-1]:
                continue
            pairs.append((a, b, j, one, two))
    # Avoid choosing a partner by iteration order in a tangle.
    degree = Counter(c for a, b, *_ in pairs for c in (a, b))
    return [p for p in pairs if degree[p[0]] == degree[p[1]] == 1]


def flanks(site, left, right):
    """Keep only bases outside both the original and competing overlaps."""
    p, ov = site.change.cut, site.overlap
    return p-max(ov, left), p+max(0, right-ov)


def contacts(path, candidates, pairs):
    """Compare the four possible joins with a common window size, counting each pair once."""
    windows, counts = {}, defaultdict(Counter)
    for a, b, j, one, two in pairs:
        x, y = candidates[a], candidates[b]
        u, v = (two, one) if j else (one, two)
        l, r = flanks(x, one[1], two[1])
        s, t = flanks(y, u[2], v[2])
        width = max(0, min(250000, l, x.length-r, s, y.length-t))
        windows[a], windows[b] = (a, l, r, width), (a, s, t, width)
    if not windows:
        return {}
    def side(c, pos):
        _, l, r, width = windows[c]
        if l-width < pos <= l:
            return c, 0
        if r < pos <= r+width:
            return c, 1
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, p, b, q, *_ = line.split()
            if a not in windows or b not in windows or windows[a][0] != windows[b][0]:
                continue
            i, k = side(a, int(p)), side(b, int(q))
            if i and k:
                counts[windows[a][0]][tuple(sorted((i, k)))] += 1
    result = {}
    for a, b, j, one, two in pairs:
        n = counts[a]
        aa, bb = n[(a, 0), (a, 1)], n[(b, 0), (b, 1)]
        ab, ba = n[(a, 0), (b, j)], n[(a, 1), (b, 1-j)]
        w = windows[a][3]
        result[a] = (b, j, one[0], two[0], w, aa, bb, ab, ba)
        if j:
            one, two, ab, ba = two, one, ba, ab
        result[b] = (a, j, flip(one[0]), flip(two[0]), w, bb, aa, ab, ba)
    return result


HEADER = ("#chain cut_bp d04_chain d04_bp left_phase right_phase other_cuts left_exit right_exit "
          "restore_bp graph_edge nominal nominal_q20 outer outer_q20 peer peer_side_for_left "
          "via_left via_right window_bp original peer_original reroute_left reroute_right adjacent_left adjacent_right localized review").split()


def evidence(work, changes):
    if not changes:
        return
    candidates = sites(work, changes)
    adj = graph(work)
    used = {r[5] for r in rows(work/"12_broken/chains.agp") if r[4] == "W"}
    paths = exchanges(candidates, adj, used)
    local = contacts(work/"12_broken/pairs.tsv.gz", candidates, paths)
    support = spans(work/"11_ont_chains/ont_vs_chains.paf.gz", candidates.values())
    for c, site in candidates.items():
        s = site.change
        a, b = site.ends
        options = ",".join(map(str, s.alternatives)) or "."
        reads = support[c, s.cut]
        status = "check_join"
        detail = ["."]*9
        if c in local:
            peer, j, u, v, width, aa, bb, ab, ba = local[c]
            detail = [peer, ("left", "right")[j], u, v, width, aa, bb, ab, ba]
            if min(ab, ba) > max(aa, bb) and min(ab, ba) >= 3:
                status = "check_pair"
                if support[peer, candidates[peer].change.cut][-1] >= 3 or candidates[peer].original[0] == ".":
                    status = "check_join"
        if status == "check_join" and not s.localized:
            status = "uncertain_cut"
        if reads[-1] >= 3:
            status = "read_support"
        if site.original[0] == ".":
            status = "unmapped"
        yield (c, s.cut, *site.original, s.left, s.right, options, a, b, site.overlap,
               int(b in adj[a]), *reads, *detail, *(f"{x:.2f}" for x in s.adjacent), int(s.localized), status)


def write_breaks(work, inputs, changes, output):
    work = Path(work)
    for supplied, name in zip(inputs, ("chains.agp", "pairs.tsv.gz")):
        if not (work/"12_broken"/name).samefile(supplied):
            raise ValueError("phase break work directory does not match --phaseJoins")
    path = Path(output)
    temp = path.with_suffix(".tsv.part")
    with temp.open("w") as f:
        print(*HEADER, sep="\t", file=f)
        for row in evidence(work, changes):
            print(*row, sep="\t", file=f)
    temp.replace(path)
