# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Audit provisional count placements for D05/D06 and D14.
Overlapping concerns are grouped into review cases. Alternative chains are context unless explicitly flagged.
"""
from collections import Counter, defaultdict


def end_neighbors(path, minimum, cuts=()):
    """Qualifying neighbors of each physical end, including connectors.

    cuts: pairs of ends that meet at a unitig cut (chainlib.read_cut_links).
    They qualify whatever their overlap and reads.
    """
    adj = defaultdict(dict)
    for pair in cuts:
        if len(pair) == 2:
            a, b = pair
            adj[a][b] = adj[b][a] = (0, 0)
    if not path:
        return adj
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
    return adj


def phase_links(path, index, connectors, minimum, cuts=()):
    """Return scored pairs and a competing end for each ambiguous pair.

    A connector competes for an end even though it cannot be an anchor.
    Duplicate rows do not create a branch. One unbranched edge suffices to
    retain a chain pair in the sensitivity test. The two sides of a unitig
    cut are never ambiguous, but do compete with other links to their ends.
    """
    adj = end_neighbors(path, minimum, cuts)
    pairs, unbranched, forks = set(), set(), {}
    for x, neighbors in adj.items():
        if x[:-1] not in index:
            continue
        for y in neighbors:
            if x >= y or y[:-1] not in index or x[:-1] == y[:-1]:
                continue
            i, j = sorted((index[x[:-1]], index[y[:-1]]))
            if connectors[i] or connectors[j]:
                continue
            pair = i, j
            pairs.add(pair)
            if len(neighbors) == len(adj[y]) == 1 or frozenset((x, y)) in cuts:
                unbranched.add(pair)
            else:
                end, peer = (x, y) if len(neighbors) > 1 else (y, x)
                other = min(z for z in adj[end] if z != peer)
                example = (end, peer, other)
                forks[pair] = min(forks.get(pair, example), example)
    return pairs, {pair: fork for pair, fork in forks.items() if pair not in unbranched}


def independent_links(path, connectors, minimum, unplaced=(), cuts=()):
    """Audit direct evidence and paths through up to three unplaced chains.

    As in chain_bridges, enter and exit opposite ends. Only follow unbranched
    interiors with a unique first step. A branch at the far end makes the path
    a competing possibility. Neither class of path forces a placement.
    """
    adj = end_neighbors(path, minimum, cuts)
    through = set(unplaced) | connectors
    for a in sorted(adj):
        if a[:-1] in through:
            continue
        for b, (bp, r) in sorted(adj[a].items()):
            if a < b and b[:-1] not in through:
                yield a, b, "direct", "the two sides of a unitig cut" if frozenset((a, b)) in cuts else f"overlap {bp} bp, reads {r}"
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


# Review broad structural concerns first, then inspect local evidence.
PRIORITY = ("set_count", "connector_set", "direct_set", "path_set", "fit_limit", "base_limit",
            "weak_seam", "history", "displaced", "crossing", "rejected", "fit_changed",
            "set_structure", "dosage", "connector_phase", "path_phase", "direct_phase",
            "phase_switch", "phase_block", "branched_phase", "weak_phase", "conditional", "allele_conflict", "depends_on_core", "sole_allele")


def sole_allele(contacts, alleles, links, eligible):
    """One retained allele partner and no other support in this set.

    The late likelihood masks Hi-C between allele partners, so contact with
    that same partner cannot independently corroborate the assignment.
    """
    partners = {w for w, score in alleles.items() if score > 0 and eligible(w)}
    if len(partners) != 1 or any(eligible(w) for w in links):
        return None
    if any(n > 0 and w not in partners and eligible(w) for w, n in contacts):
        return None
    return partners.pop()


def review_queue(issues, placements, lengths):
    """Return an index into the full evidence, retaining each case exactly once.

    Independent phase links on the same pair of groups can be inspected on one
    map. Never combine cases involving a third group, shared carriers, or
    another kind of concern in a phase batch. Dependent chains follow their
    original case. Isolated checks of the same kind share a checklist.
    """
    priority = {k: i for i, k in enumerate(PRIORITY)}
    batches = defaultdict(list)
    for case, rows in issues.items():
        if len(rows) == 1 and rows[0][0] in ("sole_allele", "branched_phase", "phase_switch"):
            batches[rows[0][0]].append(case)
            continue
        pairs = set()
        for reason, chains, *_ in rows:
            if reason == "depends_on_core":
                continue
            if reason not in ("connector_phase", "direct_phase", "path_phase"):
                break
            pair = tuple(sorted(placements[c] for c in chains))
            if len(pair) != 2 or any("," in groups for _, groups in pair):
                break
            pairs.add(pair)
        else:
            if len(pairs) == 1:
                batches[pairs.pop()].append(case)
                continue
        batches[case].append(case)

    queue = []
    for key, cases in batches.items():
        rows = [row for case in cases for row in issues[case]]
        affected = {c for _, chains, *_ in rows for c in chains}
        placed = affected & placements.keys()
        reasons = sorted({row[0] for row in rows}, key=lambda r: (priority.get(r, len(priority)), r))
        view = " ".join(k + ":" + g for k, g in key) if isinstance(key, tuple) else "."
        queue.append((reasons[0], view, len(cases), len(placed), sum(lengths[c] for c in placed),
                      len(affected - placed), len(rows), ",".join(reasons), ",".join(cases)))
    return sorted(queue, key=lambda r: (priority.get(r[0], len(priority)), -r[4], r[-1]))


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

    def links(self, path, connectors, minimum, cuts=()):
        for a, b, kind, detail in independent_links(path, connectors, minimum, self.lengths.keys() - self.placements.keys(), cuts):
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

        by_case = defaultdict(list)
        with open(prefix + ".review.tsv", "w") as out:
            print("#case", "reason", "affected", "evidence", "alternatives", sep="\t", file=out)
            for kind, chains, detail, others in self.issues:
                case = ids[root(chains[0])]
                by_case[case].append((kind, chains))
                print(case, kind, " ".join(map(describe, chains)), detail,
                      " ".join(map(describe, others)) or ".", sep="\t", file=out)
        with open(prefix + ".queue.tsv", "w") as out:
            print("#priority_reason", "phase_groups", "cases", "review_chains", "review_bp", "unplaced_chains",
                  "evidence_rows", "reasons", "case_ids", sep="\t", file=out)
            for row in review_queue(by_case, self.placements, self.lengths):
                print(*row, sep="\t", file=out)
        with open(prefix + ".decisions.tsv", "w") as out:
            print("#chain", "bp", "set", "groups", "status", "case", "reasons", sep="\t", file=out)
            for c in self.names:
                chrom, groups = self.placements.get(c, (".", "."))
                status = "unplaced" if c not in self.placements else "review" if c in parent else "accepted"
                print(c, self.lengths[c], chrom, groups, status, ids[root(c)] if c in parent else ".",
                      ",".join(sorted(self.reasons.get(c, ()))) or ".", sep="\t", file=out)
        return len(ids)
