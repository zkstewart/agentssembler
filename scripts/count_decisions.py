# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Audit provisional count placements for D05/D06 and D14.
Overlapping concerns are grouped into review cases. Alternative chains are context unless explicitly flagged.
"""
from collections import Counter, defaultdict


def independent_links(path, connectors, minimum, unplaced=()):
    """Audit direct evidence and paths through up to three unplaced chains.

    As in chain_bridges, enter and exit opposite ends. Only follow unbranched
    interiors with a unique first step. A branch at the far end makes the path
    a competing possibility. Neither class of path forces a placement.
    """
    adj = defaultdict(dict)
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            a, b, count, _, overlap, *_ = line.split()
            r, bp = int(count), int(overlap)
            if bp < minimum and r < 3:
                continue
            edge = max((bp, r), adj[a].get(b, (-1, 0)))
            adj[a][b] = adj[b][a] = edge
    through = set(unplaced) | connectors
    for a in sorted(adj):
        if a[:-1] in through:
            continue
        for b, (bp, r) in sorted(adj[a].items()):
            if a < b and b[:-1] not in through:
                yield a, b, "direct", f"overlap {bp} bp, reads {r}"
        if len(adj[a]) != 1:
            continue
        b, = adj[a]
        path_ends = []
        evidence = [adj[a][b]]
        while b[:-1] in through and len(path_ends) < 3:
            c = b[:-1]
            other = c + ("-" if b[-1] == "+" else "+")
            if len(adj[b]) != 1 or len(adj.get(other, ())) != 1 or c in {x[:-1] for x in path_ends}:
                break
            path_ends.append(b)
            b, = adj[other]
            evidence.append(adj[other][b])
        if not path_ends or b[:-1] in through or b[:-1] == a[:-1]:
            continue
        reciprocal = len(adj[b]) == 1
        if reciprocal and a > b:
            continue
        kind = "connector" if reciprocal and all(x[:-1] in connectors for x in path_ends) else "path"
        detail = "via " + ",".join(path_ends) + ", overlaps/reads " + ",".join(f"{n}/{r}" for n, r in evidence)
        yield a, b, kind, detail + ("" if reciprocal else ", competing links at far end")


def matching(old, new, lengths):
    """Map a label only with reciprocal strict length majorities. No label-ID tiebreak."""
    total_old, total_new, overlap = Counter(), Counter(), Counter()
    for c in old.keys() & new.keys():
        bp = lengths[c]
        total_old[old[c]] += bp
        total_new[new[c]] += bp
        overlap[old[c], new[c]] += bp
    return {a: b for (a, b), n in overlap.items() if 2 * n > max(total_old[a], total_new[b])}


class GroupReview:
    def __init__(self, names, lengths, placements):
        self.names = names
        self.lengths = dict(zip(names, map(int, lengths)))
        self.placements = placements  # name -> (chromosome, group or shared carrier groups)
        self.issues = []
        self.reasons = defaultdict(set)

    def add(self, kind, chains, evidence, alternatives=()):
        affected = tuple(sorted(set(chains)))
        if not affected:
            return
        self.issues.append((kind, affected, evidence, tuple(sorted(set(alternatives)))))
        for c in affected:
            self.reasons[c].add(kind)

    def links(self, path, connectors, minimum):
        for a, b, kind, detail in independent_links(path, connectors, minimum, self.lengths.keys() - self.placements.keys()):
            x, y = a[:-1], b[:-1]
            if x not in self.placements or y not in self.placements:
                continue
            u, v = self.placements[x], self.placements[y]
            if u[0] != v[0] or set(u[1].split(",")).isdisjoint(v[1].split(",")):
                reason = "set" if u[0] != v[0] else "phase"
                self.add(kind + "_" + reason, [x, y], f"{a} to {b}, {detail}")

    def compare(self, old, new):
        """Unmodified fit vs masked fit at the same floor and start, before postprocessing."""
        labels = matching(old, new, self.lengths)
        changes = defaultdict(list)
        for c in sorted(old):
            if labels.get(old[c]) != new[c]:
                changes[old[c], new[c]].append(c)
        for (before, after), chains in sorted(changes.items()):
            others = [c for c in old if old[c] == before and new[c] != after]
            self.add("fit_changed", chains, "base group split or changed, compare former peers",
                     sorted(others, key=lambda c: (-self.lengths[c], c))[:5])

    def write(self, prefix):
        # Union only affected chains. A frequently mentioned alternative must
        # not collapse unrelated cases into one chromosome-wide review.
        parent = {c: c for c in self.reasons}

        def root(c):
            while parent[c] != c:
                parent[c] = parent[parent[c]]
                c = parent[c]
            return c
        for _, chains, _, _ in self.issues:
            for c in chains[1:]:
                x, y = root(c), root(chains[0])
                parent[max(x, y)] = min(x, y)
        ids = {c: f"R{i+1}" for i, c in enumerate(sorted({root(k) for k in parent}))}

        def describe(c):
            return c + "=" + ":".join(self.placements[c]) if c in self.placements else c + "=unplaced"

        with open(prefix + ".review.tsv", "w") as out:
            print("#case", "reason", "affected", "evidence", "alternatives", sep="\t", file=out)
            for kind, chains, detail, others in self.issues:
                print(ids[root(chains[0])], kind, " ".join(map(describe, chains)), detail,
                      " ".join(map(describe, others)) or ".", sep="\t", file=out)
        with open(prefix + ".decisions.tsv", "w") as out:
            print("#chain", "bp", "set", "groups", "status", "case", "reasons", sep="\t", file=out)
            for c in self.names:
                chrom, groups = self.placements.get(c, (".", "."))
                status = "unplaced" if c not in self.placements else "review" if c in parent else "accepted"
                print(c, self.lengths[c], chrom, groups, status, ids[root(c)] if c in parent else ".",
                      ",".join(sorted(self.reasons.get(c, ()))) or ".", sep="\t", file=out)
        return len(ids)
