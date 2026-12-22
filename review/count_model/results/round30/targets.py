"""Build matched 110 kb flanks for the human_v2 reciprocal joins in round 29.

Usage: targets.py INPUT_DIRECTORY UNITIG_SUBSET.fa CHAIN_ASSEMBLY.fa NEW_DIRECTORY
"""
import csv
from dataclasses import dataclass, asdict
from pathlib import Path
import sys
from focus import windows, WIDTH


def table(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
        if name:
            yield name, "".join(parts).upper()


def orient(seq, sign):
    if sign == "+":
        return seq
    if sign != "-":
        raise ValueError("invalid orientation")
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


@dataclass(frozen=True)
class Join:
    name: str
    left: str
    right: str
    gap: int
    restore: int
    inner_start: int
    inner_stop: int
    outer_start: int
    outer_stop: int

    @property
    def size(self):
        return WIDTH*2 + self.gap + self.restore


def splice(left, right, via, m, n):
    """Same geometry, different ownership of the intersecting overlaps."""
    if not (0 < m <= min(len(left), len(via)) and 0 < n <= min(len(right), len(via))):
        raise ValueError("overlap outside connector or flank")
    return dict(upstream=left+via[m:]+right[n:],
                connector=left[:-m]+via+right[n:],
                downstream=left[:-m]+via[:-n]+right)


def build(directory, units, originals):
    cuts = {r["#chain"]: r for r in table(directory/"breaks.tsv") if r["review"] == "check_pair"}
    left, right, restore = {}, {}, {}
    for c, r in cuts.items():
        a, b = r["left_exit"], r["right_exit"]
        restore[c] = ov = int(r["restore_bp"])
        left[c] = orient(units[a[:-1]], a[-1])[-WIDTH:]
        right[c] = orient(units[b[:-1]], "+" if b[-1] == "-" else "-")[:WIDTH+ov]
        if not 0 < ov < WIDTH or left[c]+right[c][ov:] != originals[c]:
            raise ValueError(f"cannot reproduce intact chain {c}")
    routes = {}
    before, after, prefix, suffix = {}, {}, {}, {}
    for r in table(directory/"routes.tsv"):
        a, b, entry = r["#chain"], r["peer"], r["entry"]
        m, n = int(r["first_overlap"]), int(r["second_overlap"])
        if r["side"] == r["peer_side"]:
            raise ValueError("this replay requires left-right paths")
        if r["side"] == "right":
            a, b, m, n = b, a, n, m
        if cuts[a]["peer"] != b or cuts[a]["via_left"][:-1] != entry[:-1]:
            raise ValueError("stale route")
        # For right-to-left rows, reversing the path also reverses the traversal.
        via = orient(units[entry[:-1]], "+" if cuts[a]["via_left"][-1] == "-" else "-")
        gap = len(via)-m-n
        if gap != int(r["gap_bp"]) or gap >= 0:
            raise ValueError("expected intersecting overlaps")
        routes[a] = b, gap, splice(left[a], right[b], via, m, n)
        # Use the same excluded bases of each arm against either competitor.
        before[a], after[b] = max(-gap, restore[a]), max(-gap, restore[b])
        prefix[a], suffix[b] = max(m, restore[a]), max(n, restore[b])
    if routes.keys() != cuts.keys() or after.keys() != cuts.keys():
        raise ValueError("incomplete route set")
    for a, (b, gap, paths) in sorted(routes.items()):
        ov = restore[a]
        current = dict(upstream=originals[a], connector=originals[a], downstream=left[a][:-ov]+right[a])
        for dest, g, versions in [(a, -ov, current), (b, gap, paths)]:
            start = WIDTH+g
            j = Join(a+"_"+dest, a, dest, g, restore[dest], WIDTH-before[a], start+after[dest],
                     WIDTH-prefix[a], start+suffix[dest])
            for seq in versions.values():
                if (len(seq) != j.size or seq[:j.outer_start] != left[a][:j.outer_start]
                        or seq[j.outer_stop:] != right[dest][suffix[dest]:]):
                    raise ValueError("inconsistent path geometry")
            yield j, versions


def main(directory, path, assembly, out):
    originals = dict(windows(assembly, directory/"breaks.tsv"))
    entries = list(build(directory, dict(fasta(path)), originals))
    out.mkdir()
    with (out/"joins.tsv").open("w") as f:
        print(*asdict(entries[0][0]), sep="\t", file=f)
        for j, versions in entries:
            print(*asdict(j).values(), sep="\t", file=f)
    for mode in ("upstream", "downstream", "connector"):
        with (out/(mode+".fa")).open("w") as f:
            for j, versions in entries:
                print(">"+j.name, versions[mode], sep="\n", file=f)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
