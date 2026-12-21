#!/usr/bin/env python3
'''group_joint.py on saved builds, as a regression: every build of a list through compare_models.py --only group, at this code and at any
older code given, with three things said of each run:
  the groups files against the first code's, byte for byte;
  evaladopt.py against the build's adopted groups (10_groups/final.*), which were made with hic_group.py and the agent's edits;
  the build's own translocation calls (16_validate/sv/sv_calls.tsv, graded high or medium at D12, which asks for reads or graph links
      across the junction): are the chains inside each call grouped with the rest of the scaffold they were built into? That is the one
      yardstick here that does not rest on Hi-C grouping alone. A call that lies inside one chain is no matter for grouping, and is said.
Nothing in a build is written. The list is the user's and is not kept in the repository: one line per build, name and work directory,
tab-separated, # for comments. For a build of a tidied genome folder the work directory is its adopted_build.

Usage: real_builds.py BUILDS.tsv OUT [--code TAG=REPOSITORY ...] [--only NAME,NAME]
       --code: a checkout of an older commit to run beside this one (git worktree add DIR COMMIT); the first --code is what the others
       are compared with. This code runs last, as "now".
Give a fresh OUT. A failed or unsupported run aborts the comparison. Use commit IDs as tags.
OUT/summary.tsv compares tables separately. OUT/calls.tsv measures agreement with the strict majority
of other placed chains on the scaffold. OUT/acceptance.tsv measures agreement with adopted placements.
Neither comparator is independent truth. Totals are by chain and may count reused sequence.
'''
import argparse, collections, os, re, subprocess, sys
from pathlib import Path
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))

sys.path.insert(0, os.path.join(REPO, "scripts"))
from count_decisions import matching


def rows(f):
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"] if os.path.exists(f) else []


def groups(pre):
    """chain -> (set, group) of a grouping written as PREFIX.tsv and PREFIX.chroms.tsv; shared chains are left out"""
    ch = dict(l.split()[:2] for l in open(pre + ".chroms.tsv")) if os.path.exists(pre + ".chroms.tsv") else {}
    return {r[0]: (ch[r[2]], r[2]) for r in rows(pre + ".tsv") if r[2] in ch}


def union(regions):
    merged = []
    for a, b in sorted(regions):
        if merged and a <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(merged[-1][1], b)
        else:
            merged.append((a, b))
    return merged


def spans(w):
    """Disjoint aligned intervals per chain and scaffold, zero-based half-open."""
    from glob import glob
    fa = collections.defaultdict(list)
    result = collections.defaultdict(lambda: collections.defaultdict(list))
    for d in ("15_final", "15_final_raw"):
        paths = glob(f"{w}/{d}/*.final.agp")
        if paths:
            break
    if len(paths) != 1:
        raise ValueError(f"{w}: expected one final AGP for calls, found {paths}")
    for r in rows(paths[0]):
        if r[4] == "W" and r[8] in ("+", "-"):
            fa[r[5]].append((r[0], int(r[1])-1, int(r[6])-1, int(r[7]), r[8]))
    for r in rows(f"{w}/12_broken/chains.agp"):
        if r[4] != "W":
            continue
        for sc, s, ca, cb, strand in fa[r[5]]:
            lo, hi = max(int(r[6])-1, ca), min(int(r[7]), cb)
            if hi > lo:
                result[r[0]][sc].append((s+lo-ca, s+hi-ca) if strand == "+" else (s+cb-hi, s+cb-lo))
    return {c: {sc: union(v) for sc, v in by.items()} for c, by in result.items()}


def calls(w):
    for r in rows(f"{w}/16_validate/sv/sv_calls.tsv"):
        if len(r) > 6 and "transloc" in r[0] and r[6] in ("high", "medium"):
            a, b = sorted(round(float(x)*1e6) for x in r[2:4])
            yield r[0], r[6], r[1], a, b


def at_call(call, spans, predicted, shared, decisions):
    """Score only aligned bases within the call. The comparator is a proxy."""
    _, _, sc, a, b = call
    rest = collections.Counter()
    inside = {}
    for c, by in spans.items():
        v = by.get(sc, ())
        if not v:
            continue
        bp = sum(y-x for x, y in v)
        hit = sum(max(0, min(b, y)-max(a, x)) for x, y in v)
        if hit or (a == b and any(x <= a < y for x, y in v)):
            inside[c] = hit, bp
        elif len(by) == 1 and c in predicted:
            rest[predicted[c]] += bp
    home = next((g for g, bp in rest.items() if 2*bp > sum(rest.values())), None)
    for c, (hit, bp) in sorted(inside.items()):
        if a == b: status = "point"
        elif c in shared: status = "shared"
        elif len(spans[c]) > 1: status = "multiple scaffolds"
        elif 2*hit < bp: status = "partial"
        elif c not in predicted: status = "unplaced"
        elif home is None: status = "no comparator"
        elif predicted[c] == home: status = "same group"
        elif predicted[c][0] == home[0]: status = "other haplotype"
        else: status = "other set"
        yield (*call, c, hit, bp, status, decisions.get(c, "."))
    if not inside:
        yield (*call, ".", 0, 0, "no aligned chain", ".")


def compare_files(first, out, suffixes):
    if first is None:
        return "-"
    for suffix in suffixes:
        x, y = (Path(p) / ("groups." + suffix + ".tsv" if suffix else "groups.tsv") for p in (first, out))
        if x.exists() != y.exists() or (x.exists() and x.read_bytes() != y.read_bytes()):
            return "DIFFERS"
    return "same"


def acceptance(pre, predicted, adopted):
    """Reciprocal strict bp majorities among comparable chains. Keep unmapped labels separate."""
    data = rows(pre + ".decisions.tsv")
    lengths = {r[0]: int(r[1]) for r in data}
    status = {r[0]: r[4] for r in data}
    if not data or len(status) != len(data) or lengths != {r[0]: int(r[1]) for r in rows(pre + ".tsv")}:
        raise ValueError(f"{pre}: incomplete decisions")
    labels = [matching({c: g[i] for c, g in predicted.items()}, {c: g[i] for c, g in adopted.items()}, lengths)
              for i in (0, 1)]
    tally = collections.Counter()
    for c, action in status.items():
        if action not in ("accepted", "review", "unplaced"):
            raise ValueError(f"{pre}: invalid status {action}")
        tally[action] += lengths[c]
        if action == "unplaced":
            continue
        if c not in predicted or c not in adopted or predicted[c][0] not in labels[0]:
            result = "unscored"
        elif labels[0][predicted[c][0]] != adopted[c][0]:
            result = "other_set"
        elif predicted[c][1] not in labels[1]:
            result = "unscored"
        elif labels[1][predicted[c][1]] != adopted[c][1]:
            result = "other_hap"
        else:
            result = "same"
        tally[action + "_" + result] += lengths[c]
    cases = {r[5] for r in data if r[5] != "."}
    if cases != {r[0] for r in rows(pre + ".review.tsv")}:
        raise ValueError(f"{pre}: inconsistent review cases")
    return status, [len(cases)] + [tally[k] for k in METRICS]


METRICS = ["unplaced"] + [a + k for a in ("accepted", "review") for k in ("", "_other_set", "_other_hap", "_unscored")]


def run(cmd, cwd):
    r = subprocess.run([sys.executable, *cmd], capture_output=True, text=True, cwd=cwd,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    if r.returncode:
        raise RuntimeError(f"{cmd} exited {r.returncode}\n{r.stderr or r.stdout}")
    return r.stdout


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("builds")
    p.add_argument("out", type=Path)
    p.add_argument("--code", action="append", default=[])
    p.add_argument("--only")
    a = p.parse_args()
    codes = [c.split("=", 1) for c in a.code] + [["now", REPO]]
    only = set(a.only.split(",")) if a.only else None
    builds = [(r[0], os.path.abspath(r[1])) for r in rows(a.builds) if only is None or r[0] in only]
    for items in (builds, codes):
        names = {r[0] for r in items}
        if not items or len(names) != len(items) or any(not re.fullmatch(r"[\w.-]+", n) or n in (".", "..") for n in names):
            p.error("missing, duplicate or invalid build name or code tag")
    if only and only != {r[0] for r in builds}:
        p.error("unknown build in --only")
    out = a.out.resolve()
    if out.exists() and any(out.iterdir()):
        p.error("OUT must be fresh or empty")
    summary = [["build", "code", "baseline", "group_tables", "margins", "dosage", "decisions_and_review",
                "recovered", "minority_Mb", "left_out_Mb", "other_hap_Mb", "displaced", "rejected_log", "rounds"]]
    details = [["build", "code", "call", "grade", "scaffold", "start", "end", "chain", "inside_bp", "aligned_bp", "agreement", "decision"]]
    quality = [["build", "code", "cases"] + [k + "_bp" for k in METRICS]]
    for name, w in builds:
        adopted = groups(f"{w}/10_groups/final")
        if not adopted:
            raise ValueError(f"{name}: missing adopted groups")
        events = list(calls(w))
        aligned = spans(w) if events else {}
        first = None
        for tag, code in codes:
            root = Path(code).resolve()
            o = out / name / tag
            if Path(w).resolve() in o.parents:
                p.error("OUT must be outside the build")
            o.mkdir(parents=True)
            run([root/"scripts/review/compare_models.py", w, o, "--only", "group"], root)
            pre = str(o/"groups")
            log = (o/"group_joint.log").read_text().splitlines()
            predicted = groups(pre)
            raw = rows(pre + ".tsv")
            if not predicted or not (o/"report.md").is_file() or not rows(pre + ".margins.tsv"):
                raise ValueError(f"{o}: incomplete comparison")
            shared = {r[0] for r in raw if r[2] == "shared"}
            if shared and {r[0] for r in rows(pre + ".shared.tsv")} != shared:
                raise ValueError(f"{o}: missing shared calls")
            ev = run([f"{REPO}/scripts/review/evaladopt.py", w, pre], REPO)
            m = re.search(r"recovered (\d+/\d+); minority ([0-9.]+) Mb of \d+ Mb; left out ([0-9.]+) Mb; other haplotype ([0-9.]+) Mb", ev)
            if not m:
                raise ValueError(f"{o}: could not score\n{ev}")
            decisions = {}
            if tag == "now" or os.path.exists(pre + ".decisions.tsv"):
                decisions, metrics = acceptance(pre, predicted, adopted)
                quality.append([name, tag, *metrics])
            for event in events:
                details.extend([name, tag, *row] for row in at_call(event, aligned, predicted, shared, decisions))
            checks = [compare_files(first, o, files) for files in (("", "chroms", "shared"), ("margins",), ("dosage",), ("decisions", "review"))]
            rnd = next((l.split()[1] for l in log if re.match(r"# \d+ rounds;", l)), "?")
            summary.append([name, tag, codes[0][0], *checks, *m.groups(), sum(l.startswith("# displaced:") for l in log),
                            sum(l.startswith("# not displaced:") for l in log), rnd])
            first = first or o
            print(*summary[-1], sep="\t", flush=True)
    for filename, table in (("calls", details), ("acceptance", quality), ("summary", summary)):
        with (out / (filename + ".tsv")).open("w") as f:
            for row in table:
                print(*row, sep="\t", file=f)


if __name__ == "__main__":
    main()
