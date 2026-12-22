#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Run the count-based grouping and ordering (group_method: joint, order_method: count) on a build that has already been made, and compare them
with what that build has. Nothing in WORK is written: everything goes to OUT.

  grouping   group_joint.py on WORK's stage 06 outputs, against 10_groups/groups.tsv (hic_group.py) and 10_groups/final.tsv (after the agent's edits)
  ordering   order_count.py on WORK's own 12_shared groups, pairs, links and telomeres, so that only the order differs, against
             12_shared/order.raw.tsv (hic_order.py) and order.tsv (after the agent's edits). All are also scored by order_count.py's objective.

The edited files are the nearest thing to the truth a real build has, so each is the main thing to read against. If the build has a reference,
each result is also held to it, as an audit: a real rearrangement counts against all of them alike. OUT/report.md has the summary, then every
disagreement with the evidence for it.
Usage: compare_models.py WORK OUT [--only group|order] [--threads 8]
'''
import argparse, collections, gzip, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(HERE); sys.path[:0] = [S, os.path.dirname(S)]
from chainlib import read_agp
FL = {"+": "-", "-": "+"}


def rows(f):
    if not f or not os.path.exists(f): return []
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and l[0] != "#"]
def run(cmd, log):
    t = time.time(); r = subprocess.run(["/usr/bin/env", "python3", *cmd], stdout=open(log, "w"), stderr=subprocess.STDOUT)
    if r.returncode: sys.exit(f"failed, see {log}:\n" + "".join(open(log).readlines()[-5:]))
    return time.time() - t
def table(head, body): return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in body] + [""]
def ref_paf(w):
    """the unitigs' alignment to the reference that goes with 12_broken/chains.agp: with the pieces, when D04 cut unitigs (split_unitigs.py)"""
    p = f"{w}/12_broken/unitigs/unitigs_vs_ref.paf.gz"; return p if os.path.exists(p) else f"{w}/03_unitig_align/unitigs_vs_ref.paf.gz"
def on_reference(agp, paf):
    """chain -> (reference sequence, middle position, strand, aligned bp): its largest share of unitig alignments, primary and MAPQ >= 20"""
    if not os.path.exists(paf): return {}
    P, _ = read_agp(agp); H = collections.defaultdict(lambda: collections.defaultdict(list))
    with gzip.open(paf, "rt") as fh:
        for l in fh:
            s = l.rstrip("\n").split("\t")
            if int(s[11]) < 20 or "tp:A:P" not in s or s[0] not in P: continue
            x = (int(s[2]) + int(s[3])) // 2
            for c, _, b, e, o in P[s[0]]:                                                      # every copy of a shared chain
                if b <= x < e: H[c][s[5]].append(((int(s[7]) + int(s[8])) // 2, int(s[3]) - int(s[2]), (s[4] == "+") == (o == "+")))
    out = {}
    for c, h in H.items():
        r = max(h, key=lambda t: sum(x[1] for x in h[t])); v = sorted(h[r]); tot = sum(x[1] for x in v); acc = 0
        for p, n, _ in v:
            acc += n
            if acc * 2 >= tot: break
        out[c] = (r, p, "+" if sum(n if t else -n for _, n, t in v) >= 0 else "-", tot)
    return out


def grouping(w, o, c, s, rep):
    need = [f"{w}/12_broken/links.tsv", f"{w}/10_groups/alleles.pairs.tsv", f"{w}/12_broken/chains.fasta.fai"]
    if [f for f in need if not os.path.exists(f)]: rep += ["Grouping: not compared, stage 06 outputs are missing.", ""]; return
    A = ["--chroms", str(c["chromosomes"]), "--ploidy", str(c["ploidy"])]
    phase = [f"{w}/12_broken/{name}" for name in ("chains.agp", "pairs.tsv.gz")]
    if all(os.path.isfile(f) and os.path.getsize(f) for f in phase):
        A += ["--phaseJoins", *phase]
        if all(os.path.isfile(f"{w}/{f}") for f in ("04_copynumber/copy_number.tsv", "08_final_chains/chains.agp",
                                                     "07_chains2/links.gfa", "07_chains2/dovetails.gfa",
                                                     "11_ont_chains/ont_vs_chains.paf.gz")):
            A += ["--phaseBreaks", w]
    for f, k in (("alleles.blocks.tsv", "--alleleBlocks"), ("chain_repeat.tsv", "--repeat"), ("end_links.tsv", "--endLinks"), ("../12_broken/connector_chains.tsv", "--connectors"), ("../12_broken/cut_links.tsv", "--cutLinks")):
        if os.path.exists(f"{w}/10_groups/{f}"): A += [k, f"{w}/10_groups/{f}"]
    if str(s.get("collapsed", "false")).lower() == "true" and os.path.exists(f"{w}/10_groups/shared.txt"): A += ["--shared", f"{w}/10_groups/shared.txt"]
    elif rows(f"{w}/10_groups/shared.txt"): rep += ["**This build has shared chains, but its settings do not say `collapsed: true`, so the grouping below was made without them.** That setting is in `decisions/`: is the folder here?", ""]
    if int(c["ploidy"]) > 2 and s.get("hap_depth") and os.path.exists(f"{w}/11_ont_chains/chain_class.tsv"): A += ["--classDepth", f"{w}/11_ont_chains/chain_class.tsv", "--hap", str(s["hap_depth"])]   # the dosage of shared chains
    sec = run([f"{S}/group_joint.py", *need, f"{o}/groups", *A], f"{o}/group_joint.log"); L = {r[0]: int(r[1]) for r in rows(need[2])}
    def read(p):
        ch = {r[0]: r[1] for r in rows(p + ".chroms.tsv")}; g = {r[0]: r[2] for r in rows(p + ".tsv")}; sh = {r[0]: r[2] for r in rows(p + ".shared.tsv")}
        return {x: (ch.get(sh.get(x), sh.get(x)) if y == "shared" else ch.get(y, y if y not in ("unassigned", "shared") else None), "both" if y == "shared" else y) for x, y in g.items()}
    G = {n: {x: (k, y) for x, (k, y) in read(p).items() if k and k != "unassigned" and y != "unassigned"} for n, p in
         (("hic_group.py", f"{w}/10_groups/groups"), ("after edits", f"{w}/10_groups/final"), ("group_joint.py", f"{o}/groups")) if os.path.exists(p + ".tsv")}
    al = [(r[0], r[1], min(int(r[2]), int(r[3]))) for r in rows(need[1])]; ref = on_reference(f"{w}/12_broken/chains.agp", ref_paf(w)); body = []
    for n, g in G.items():
        sets = collections.defaultdict(set)
        for x, (k, y) in g.items():
            if y != "both": sets[k].add(y)
        same = sum(b for x, y, b in al if x in g and y in g and g[x] == g[y] and g[x][1] != "both"); other = sum(b for x, y, b in al if x in g and y in g and g[x][0] != g[y][0]); hom = sum(b for x, y, b in al if x in g and y in g) - same - other
        q = "."
        if ref:
            by = collections.defaultdict(collections.Counter)
            for x, (k, _) in g.items():
                if x in ref: by[k][ref[x][0]] += L[x]
            q = f"{sum(sum(v.values()) - max(v.values()) for v in by.values()) / 1e6:.1f}"
        body.append([n, len(sets), sum(len(v) for v in sets.values()), f"{(sum(L.values()) - sum(L[x] for x in g)) / 1e6:.1f}", f"{hom / 1e6:.1f}", f"{same / 1e6:.1f}", f"{other / 1e6:.1f}", q])
    rep += ["## Grouping", "", f"group_joint.py took {sec:.0f} s. Expected: {c['chromosomes']} sets, {int(c['chromosomes']) * int(c['ploidy'])} groups.", ""]
    rep += table(["", "sets", "groups", "Mb not in a set", "allelic Mb between homologs", "within one group (bad)", "between sets (bad)", "Mb off its set's main reference chromosome"], body)
    rep += ["Warnings of group_joint.py:", ""] + ["- " + l[2:].strip() for l in open(f"{o}/group_joint.log") if l.startswith("# WARNING")] + [""]
    new = G["group_joint.py"]; marg = {r[0]: r for r in rows(f"{o}/groups.margins.tsv")}
    for n in ("after edits", "hic_group.py"):
        if n not in G or (n == "hic_group.py" and G.get("after edits") == G[n]): continue
        old = G[n]; ov = collections.Counter()                                                 # groups matched by shared bp, so that names do not matter
        for x in set(old) & set(new): ov[(old[x][0], new[x][0])] += L[x]
        ks = {}
        for (a, b), _ in ov.most_common(): ks.setdefault(a, b)
        hp = collections.Counter()
        for x in set(old) & set(new):
            if "both" not in (old[x][1], new[x][1]): hp[(old[x][1], new[x][1])] += L[x]
        hs = {}
        for (a, b), _ in hp.most_common(): hs.setdefault(a, b)
        D = []
        for x in L:
            p, q = old.get(x), new.get(x)
            if p is None and q is None: continue
            if p is None: t = "placed only by the new one"
            elif q is None: t = "left out by the new one"
            elif ks.get(p[0]) != q[0]: t = "other chromosome"
            elif "both" not in (p[1], q[1]) and hs.get(p[1]) != q[1]: t = "other haplotype"
            else: continue
            m = marg.get(x, ["."] * 7); D.append([x, f"{L[x] / 1e6:.2f}", t, ":".join(p) if p else ".", ":".join(q) if q else f"leans {m[3]}", m[4], m[5], ref[x][0] if x in ref else "."])
        tot = collections.Counter()
        for r in D: tot[r[2]] += float(r[1])
        rep += [f"### Chains placed otherwise than in {n}", "", f"{len(D)} chains: " + (", ".join(f"{k} {v:.1f} Mb" for k, v in tot.most_common()) or "none") + ".", ""]
        rep += table(["chain", "Mb", "difference", n, "group_joint.py", "set margin", "haplotype margin", "reference"], sorted(D, key=lambda r: -float(r[1]))[:40]) if D else []


def ordering(w, o, c, s, rep, threads):
    D = f"{w}/12_shared"; need = [f"{D}/groups.tsv", f"{D}/pairs.tsv.gz", f"{D}/chains.fasta.fai", f"{D}/order_links.tsv", f"{D}/telomeres.tsv", f"{D}/order.raw.tsv"]
    miss = [f for f in need if not os.path.exists(f)]
    if miss: rep += [f"Ordering: not compared, missing {', '.join(miss)}", ""]; return
    pairs = need[1] + (f",{D}/pairs.rescue_order.tsv.gz" if os.path.exists(f"{D}/pairs.rescue_order.tsv.gz") and os.path.getsize(f"{D}/pairs.rescue_order.tsv.gz") else ""); base = [f"{S}/order_count.py", need[0], pairs, need[2]]
    opt = ["--endLinks", need[3], "--telomeres", need[4], "--kernelDir", o, "--threads", str(threads)]; al = f"{w}/10_groups/alleles.blocks.tsv"; hom = ["--alleleBlocks", al, "--repeat", f"{w}/10_groups/chain_repeat.tsv"] if int(c["ploidy"]) > 1 and os.path.exists(al) else []
    sec = run([*base, f"{o}/order.tsv", *opt, *hom, "--runsOut", f"{o}/runs.tsv", "--junctionsOut", f"{o}/junctions.tsv", "--proposalsOut", f"{o}/proposals.tsv", "--flagsOut", f"{o}/flags.tsv", "--decisionsOut", f"{o}/decisions.tsv"], f"{o}/order_count.log")
    def read(f):
        O = collections.defaultdict(list)
        for r in rows(f):
            if r[1] != ".": O[r[0]].append((r[2], r[3]))
        return O
    O = {"hic_order.py": read(need[5])}
    if os.path.exists(f"{D}/order.tsv"): O["after edits"] = read(f"{D}/order.tsv")
    O["order_count.py"] = read(f"{o}/order.tsv"); short = {"hic_order.py": "raw", "after edits": "edited", "order_count.py": "new"}; gof = {r[0]: r[2] for r in rows(need[0])}; gs = sorted({g for v in O.values() for g in v}); L = {r[0]: int(r[1]) for r in rows(need[2])}
    # scored on the chains all of them place, so that the totals can be compared
    com = {g: set.intersection(*({x for x, _ in v.get(g, [])} for v in O.values())) & {x for x in gof if gof[x] == g} for g in gs}
    with open(f"{o}/orders.tsv", "w") as f:
        for g in gs:
            for n, v in O.items():
                q = [x for x in v.get(g, []) if x[0] in com[g]]
                if len(q) > 1: f.write(f"{short[n]}\t{g}\t{','.join(x + y for x, y in q)}\n")
    run([*base, f"{o}/scores.tsv", *opt, "--scoreOrders", f"{o}/orders.tsv"], f"{o}/scores.log"); sc = collections.defaultdict(dict)
    for r in rows(f"{o}/scores.tsv"): sc[r[1]][r[0]] = (float(r[3]), int(r[4]))
    LK = {frozenset(r[:2]) for r in rows(need[3])}; adj = lambda v: {frozenset((x[0] + x[1], y[0] + FL[y[1]])) for x, y in zip(v, v[1:])}; ref = on_reference(f"{D}/chains.agp", ref_paf(w))
    def audit(v):
        """neighbours in the order that are also neighbours on the reference and turned alike, of those that could be"""
        k = collections.Counter()
        for x, _ in v: k[ref[x][0]] += L[x] if x in ref else 0
        if not k: return 0, 0
        m = k.most_common(1)[0][0]; v = [x for x in v if x[0] in ref and ref[x[0]][0] == m and ref[x[0]][3] >= 50000]; rk = {x: i for i, x in enumerate(sorted((x for x, _ in v), key=lambda x: ref[x][1]))}; ok = 0
        for (x, a), (y, b) in zip(v, v[1:]):
            d = rk[y] - rk[x]; ok += abs(d) == 1 and (a == ref[x][2]) == (d > 0) and (b == ref[y][2]) == (d > 0)
        return ok, max(len(v) - 1, 0)
    ref = collections.defaultdict(lambda: (None, 0, "+", 0), ref) if ref else ref
    tel = {r[0]: r[4] for r in rows(need[4])}
    def facing(v):
        """telomeric ends that face out at the two ends of an order"""
        e = lambda x, s: tel.get(x[0], "--")[0 if (x[1] == "+") == s else 1] == "T"
        return e(v[0], True) + e(v[-1], False) if v else 0
    body = []
    for n, v in O.items():
        au = [audit([x for x in v.get(g, []) if x[0] in ref]) for g in gs] if ref else []
        body.append([n, sum(len(x) for x in v.values()), sum(len(LK & adj(x)) for x in v.values()), sum(facing(x) for x in v.values()), f"{sum(sc[g][short[n]][0] - max(t[0] for t in sc[g].values()) for g in gs if short[n] in sc[g]):,.0f}", f"{sum(a for a, _ in au)} of {sum(b for _, b in au)}" if au else "."])
    rep += ["## Ordering", "", f"order_count.py took {sec:.0f} s for {len(gs)} groups, on the build's own groups and links.", ""]
    rep += table(["", "chains ordered", "links honoured", "telomeres facing out", "Hi-C score below the best, over all groups", "neighbours that agree with the reference"], body)
    rep += ["The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.", ""]
    fl = collections.Counter(r[1] for r in rows(f"{o}/flags.tsv")); rep += ["Flags (flags.tsv): " + (", ".join(f"{k} {v}" for k, v in fl.most_common()) or "none") + f". Proposals from the homologs: {len(rows(f'{o}/proposals.tsv'))}.", ""]
    if "after edits" in O:
        adopted = {g: adj(v) for g, v in O["after edits"].items()}
        counts = collections.Counter()
        for g, x, y, status, *_ in rows(f"{o}/decisions.tsv"):
            counts[status] += 1
            if status != "unplaced" and frozenset((x, y)) not in adopted.get(g, set()):
                counts[status + "_different"] += 1
        rep += [f"Of {counts['accepted']} accepted joins, {counts['accepted_different']} differ from the edited order. "
                f"Of {counts['review']} joins for review, {counts['review_different']} differ. "
                f"{counts['unplaced']} chains unplaced. Agreement measures reproducibility only.", ""]
    conf = {}
    for r in rows(f"{o}/junctions.tsv"):
        if r[1] == "current": conf[frozenset((r[2], r[3]))] = (r[5], f"{r[7]} of {r[9]}")
    for n in ("after edits", "hic_order.py"):
        if n not in O or (n == "hic_order.py" and O.get("after edits") == O[n]): continue
        B = []; same = tot = 0
        for g in gs:
            a, b = adj(O[n].get(g, [])), adj(O["order_count.py"].get(g, [])); same += len(a & b); tot += len(b)
            d = {k: sc[g][k][0] for k in sc[g]}; t = short[n]
            for e in sorted(b - a, key=sorted):
                x = conf.get(e, ("link" if e in LK else "in a run", ".")); cs = [z[:-1] for z in e]; rr = " ".join(f"{z}:{ref[z][0]}:{ref[z][1] / 1e6:.1f}" for z in sorted(cs) if z in ref) if ref else "."
                B.append([g, "\\|".join(sorted(e)), x[0], x[1], f"{d['new'] - d[t]:,.0f}" if "new" in d and t in d else ".", rr])
        rep += [f"### Junctions of order_count.py that are not in {n}", "", f"{tot - same} of {tot}.", ""]
        if B: rep += table(["group", "junction", "confidence", "Hi-C pairs seen of expected", "Hi-C score over " + n + " in this group", "reference positions (Mb)"], B[:80])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("work"); p.add_argument("out"); p.add_argument("--only", choices=("group", "order")); p.add_argument("--threads", type=int, default=8); a = p.parse_args()
    from agentssembler import cli
    w = os.path.abspath(a.work); o = os.path.abspath(a.out)
    if os.path.commonpath([w, o]) == w: sys.exit("OUT must be outside WORK, so that the build is left as it is")
    os.makedirs(o, exist_ok=True); c, s = cli.cfg(w), cli.settings(w); rep = [f"# Count-based grouping and ordering against the build, {c.get('sample', '')}", "", f"agentssembler {cli.prov_text(cli.provenance())}; {c['chromosomes']} chromosomes, ploidy {c['ploidy']}", ""]
    if a.only != "order": grouping(w, o, c, s, rep)
    if a.only != "group": ordering(w, o, c, s, rep, a.threads)
    open(f"{o}/report.md", "w").write("\n".join(rep) + "\n"); print(f"{o}/report.md")


if __name__ == "__main__": main()
