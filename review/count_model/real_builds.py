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
Output: OUT/NAME/TAG/ (compare_models.py's), OUT/summary.tsv, OUT/calls.tsv; the summary is printed.
'''
import argparse, collections, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))


def rows(f):
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"] if os.path.exists(f) else []


def groups(pre):
    """chain -> (set, group) of a grouping written as PREFIX.tsv and PREFIX.chroms.tsv; shared chains are left out"""
    ch = dict(l.split()[:2] for l in open(pre + ".chroms.tsv")) if os.path.exists(pre + ".chroms.tsv") else {}
    return {r[0]: (ch[r[2]], r[2]) for r in rows(pre + ".tsv") if r[2] in ch}


def spans(w):
    """chain -> (final scaffold, start, end) by the unitigs both are made of; and chain lengths"""
    cu = collections.defaultdict(list); fa = collections.defaultdict(list); out = {}
    for r in rows(f"{w}/12_broken/chains.agp"):
        if len(r) > 8 and r[4] == "W": cu[r[0]].append((r[5], int(r[6]), int(r[7])))
    d = next((d for d in ("15_final", "15_final_raw") if os.path.isdir(f"{w}/{d}") and any(f.endswith(".final.agp") for f in os.listdir(f"{w}/{d}"))), None)
    if d is None: return out
    for r in rows(f"{w}/{d}/" + [f for f in os.listdir(f"{w}/{d}") if f.endswith(".final.agp")][0]):
        if len(r) > 8 and r[4] == "W": fa[r[5]].append((r[0], int(r[1]), int(r[6]), int(r[7]), r[8]))
    for c, us in cu.items():
        bp = collections.Counter(); pos = collections.defaultdict(list)
        for u, a, b in us:
            for sc, s, ca, cb, o in fa.get(u, []):
                lo, hi = max(a, ca), min(b, cb)
                if hi > lo: bp[sc] += hi - lo; pos[sc] += [s + (lo - ca), s + (hi - ca)] if o == "+" else [s + (cb - hi), s + (cb - lo)]
        if bp: sc = bp.most_common(1)[0][0]; out[c] = (sc, min(pos[sc]), max(pos[sc]))
    return out


def calls(w):
    """[(call, grade, scaffold, start bp, end bp)]: the build's translocation calls graded high or medium"""
    out = []
    for r in rows(f"{w}/16_validate/sv/sv_calls.tsv"):
        if len(r) > 6 and "transloc" in r[0] and r[6] in ("high", "medium"):
            try: out.append((r[0], r[6], r[1], float(r[2]) * 1e6, float(r[3]) * 1e6))
            except ValueError: pass
    return out


def at_calls(w, G, S=None, C=None):
    """one row per call: the chains with half their span or more inside it, and where the grouping G has them against the rest of
    the scaffold's chains: Mb with the group most of the rest is in, on another haplotype of its set, in another set, not grouped"""
    S = spans(w) if S is None else S; C = calls(w) if C is None else C; out = []
    for call, grade, sc, a, b in C:
        on = [(c, s, e) for c, (x, s, e) in S.items() if x == sc]; seg = [c for c, s, e in on if min(e, b) - max(s, a) >= 0.5 * (e - s)]; rest = [c for c, s, e in on if c not in seg]
        if not seg:
            over = [c for c, s, e in on if min(e, b) - max(s, a) > 0]; out.append((call, grade, sc, a, b, 0, 0.0, None, "inside " + ", ".join(sorted(over)[:3]) if over else "no chain there")); continue
        bp = lambda c: S[c][2] - S[c][1]; by = collections.Counter()
        for c in rest:
            if c in G: by[G[c]] += bp(c)
        res = collections.Counter()
        if by:
            home = by.most_common(1)[0][0]
            for c in seg: res["not grouped" if c not in G else "right" if G[c] == home else "other haplotype" if G[c][0] == home[0] else "other set"] += bp(c) / 1e6
        else: res["rest not grouped"] = sum(map(bp, seg)) / 1e6
        out.append((call, grade, sc, a, b, len(seg), sum(map(bp, seg)) / 1e6, dict(res), ", ".join(sorted(seg, key=lambda c: S[c][1])[:6])))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("builds"); p.add_argument("out"); p.add_argument("--code", action="append", default=[]); p.add_argument("--only")
    a = p.parse_args(); codes = [c.split("=", 1) for c in a.code] + [["now", REPO]]; only = set(a.only.split(",")) if a.only else None
    B = [(r[0], r[1]) for r in rows(a.builds) if len(r) > 1 and (only is None or r[0] in only)]; env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1"); summ = []; crow = []
    for name, w in B:
        S = spans(w); C = calls(w); first = None
        for tag, code in codes:
            o = f"{a.out}/{name}/{tag}"; os.makedirs(o, exist_ok=True)
            r = subprocess.run([sys.executable, f"{code}/scripts/review/compare_models.py", w, o, "--only", "group"], capture_output=True, text=True, env=env, cwd=code)
            if not os.path.exists(f"{o}/groups.tsv"): summ.append((name, tag, "no groups (" + (r.stderr.strip().split("\n")[-1][:60] if r.stderr.strip() else "see report.md") + ")")); continue
            ev = subprocess.run([sys.executable, f"{REPO}/scripts/review/evaladopt.py", w, f"{o}/groups"], capture_output=True, text=True).stdout.strip()
            m = re.search(r"recovered (\d+/\d+); minority ([0-9.]+) Mb of \d+ Mb; left out ([0-9.]+) Mb; other haplotype ([0-9.]+) Mb", ev); log = open(f"{o}/group_joint.log").read().split("\n")
            same = "" if first is None else "same" if all((not os.path.exists(f"{first}/{f}") and not os.path.exists(f"{o}/{f}")) or (os.path.exists(f"{first}/{f}") and os.path.exists(f"{o}/{f}") and open(f"{first}/{f}", "rb").read() == open(f"{o}/{f}", "rb").read()) for f in ("groups.tsv", "groups.chroms.tsv", "groups.shared.tsv")) else "DIFFERS"
            first = first or o; rnd = next((l.split()[1] for l in log if re.match(r"# \d+ rounds;", l)), "?")
            A = at_calls(w, groups(f"{o}/groups"), S, C); tot = collections.Counter()
            for row in A:
                crow.append((name, tag) + row[:7] + (("; ".join(f"{k} {v:.2f}" for k, v in sorted(row[7].items())) if row[7] else ""), row[8]))
                for k, v in (row[7] or {}).items(): tot[k] += v
            seg = sum(r_[6] for r_ in A)
            summ.append((name, tag, same or "-", m.group(1) if m else "?", m.group(2) if m else "?", m.group(3) if m else "?", m.group(4) if m else "?", sum(l.startswith("# displaced:") for l in log), sum(l.startswith("# not displaced:") for l in log), rnd,
                         f"{len(A)} calls, {sum(1 for r_ in A if r_[5])} with chains, {seg:.1f} Mb: right {tot['right']:.1f}, other haplotype {tot['other haplotype']:.1f}, other set {tot['other set']:.1f}, not grouped {tot['not grouped'] + tot['rest not grouped']:.1f}" if A else "no call"))
    head = ("build", "code", "groups against the first code", "adopted sets recovered", "minority Mb", "left out Mb", "other haplotype Mb", "displaced", "not displaced", "rounds", "chains inside the build's translocation calls")
    os.makedirs(a.out, exist_ok=True)
    with open(f"{a.out}/summary.tsv", "w") as f:
        for r in [head] + summ: f.write("\t".join(map(str, r)) + "\n"); print("\t".join(map(str, r)))
    with open(f"{a.out}/calls.tsv", "w") as f:
        f.write("build\tcode\tcall\tgrade\tscaffold\tstart\tend\tchains inside\tMb\twhere the grouping has them\tchains\n")
        for r in crow: f.write("\t".join(f"{x:.0f}" if isinstance(x, float) and i in (5, 6) else f"{x:.2f}" if isinstance(x, float) else str(x) for i, x in enumerate(r)) + "\n")


if __name__ == "__main__": main()
