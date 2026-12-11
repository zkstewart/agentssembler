#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Byte-identity of this checkout's scripts/hic_order.py against another revision's (default origin/main): order, log, every accepted
climb move (hex score) and total() on random orders, which must all be identical. For changes meant to be exact, such as the C
kernel (order_kernel.c). Both copies get the same test-only hooks, written into copies in OUT and never into the repository:
HO_TRACE (each accepted move), HO_RANDTEST (random-order totals, both stages) and HO_MAXROUNDS (the climb's round cap; unset, the script's own).

  synth OUT [--seeds 1 2 3]    made-up inputs built to hit the exactness traps: bin ties at 2500 mod 5000, names whose string order
                               differs from .fai order, one end linked to two others, telomeres at both ends and on a one-chain group,
                               an empty group, low-information chains, shared copies; settings: link bonus, --maxPairs subsampling,
                               --gap (also negative), --sharedPairWeight 0.5, a score-table bound small enough to be emptied often,
                               --noKernel, --scoreOrders and --orderIn with --runsOut/--junctionsOut
  shared OUT DIR...            stored stage 09 inputs (a work directory's 12_shared, read only): every by_chrom/cN.groups.tsv, at
                               weight 1, and at 0.5 too when the groups hold shared copies
Options: --ref REV (git revision), -j N (processes at once), --minWithin (shared mode; any value tests identity), --maxRounds N.
Exit 0 only when everything is identical.

--scores TOL: for a change that alters scores slightly on purpose (0.3.20: scores summed as integers in millionths), compare by score
instead of bytes. Each group's order passes if it is the same scaffold as the reference's (an order and its reverse are one), or
if, scored by the new copy (--scoreOrders, same settings), it is better: stage 1 objective at least the reference order's minus TOL,
and when the two are within TOL, stage 2 (with low-information chains) at least the reference's minus TOL. Every other file passes
when it is the same but for numbers within TOL (random-order totals: TOL plus 5e-7 per pair term). Logs and move traces are not
compared. Each changed group is listed with both scores. --totals TOL2: the tolerance for those other files alone (default TOL), for a
change to the score itself (0.3.21: score tables), where totals differ but the orders should not.
"""
import argparse, concurrent.futures as cf, glob, gzip, os, random, subprocess, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

TRACE = "TRACE.write(f\"{g}\\t{'low' if only_low else 'main'}\\t{rounds}\\t{size}\\t{x}\\t{pos}\\t{W_}\\t{s.hex()}\\n\")"
RAND = '''    if os.environ.get("HO_RANDTEST"):
        import random
        rr = random.Random(int(os.environ.get("HO_RANDSEED", "7"))); keep = stage2[0]
        with open(os.environ["HO_RANDTEST"], "w") as fo:
            for g in sorted(gr):
                cs_ = sorted(gr[g])
                for k in range(int(os.environ.get("HO_RANDN", "200"))):
                    m = rr.choice([0, 1, 2, len(cs_), len(cs_), rr.randint(0, len(cs_))])
                    o_ = [(c, rr.choice("+-")) for c in rr.sample(cs_, min(m, len(cs_)))]
                    for st_ in (False, True):
                        stage2[0] = st_; fo.write(f"{g}\\t{k}\\t{int(st_)}\\t{len(o_)}\\t{total(o_).hex()}\\n")
        stage2[0] = keep
'''


def instrument(src):
    s = src
    def sub(old, new):
        nonlocal s
        n = s.count(old)
        if n != 1: sys.exit(f"instrument: pattern found {n} times, expected 1:\n{old}")
        s = s.replace(old, new)
    sub("    rng = np.random.default_rng(1)\n", "    TRACE = open(os.environ['HO_TRACE'], 'w') if os.environ.get('HO_TRACE') else None\n    rng = np.random.default_rng(1)\n")
    if "rounds < 200:" in s:   # before 0.3.17: a fixed cap
        sub("            while improved and rounds < 200:\n", "            while improved and rounds < int(os.environ.get('HO_MAXROUNDS', '200')):\n")
    elif "a.roundsPerChain * n)\n" in s:   # 0.3.17, 0.3.18
        sub("            cap = max(a.minRounds, a.roundsPerChain * n)\n",
            "            cap = int(os.environ['HO_MAXROUNDS']) if os.environ.get('HO_MAXROUNDS') else max(a.minRounds, a.roundsPerChain * n)\n")
    else:   # 0.3.19: stage 2 counts its low-information chains
        old = "            cap = max(a.minRounds, a.roundsPerChain * (n if movable is None else movable))"
        sub(old, "            cap = int(os.environ['HO_MAXROUNDS']) if os.environ.get('HO_MAXROUNDS') else" + old.split("cap =")[1])
    sub("                                if s > cur + 1e-6: cur, order, improved = s, t, True; break\n",
        "                                if s > cur + 1e-6:\n                                    W_ = int(sg is rev)\n"
        f"                                    if TRACE: {TRACE}\n                                    cur, order, improved = s, t, True; break\n")
    if "K.scan(" in s:
        sub("                        cur, order, improved = s, base[:pos] + sg + base[pos:], True\n",
            f"                        W_ = w\n                        if TRACE: {TRACE}\n                        cur, order, improved = s, base[:pos] + sg + base[pos:], True\n")
    k = "    res = {}; OI = collections.defaultdict(list); OR = collections.defaultdict(list)"
    s = s.replace(k, RAND + k, 1) if s.count(k) == 1 else sub(k, "")   # sub() reports the missing pattern
    return s


def setup(out, ref):
    """OUT/ref and OUT/new: instrumented copies of hic_order.py (with the scripts beside them that it imports)"""
    for tag in ("ref", "new"):
        d = os.path.join(out, tag); os.makedirs(d, exist_ok=True)
        if tag == "new": src = {f: open(os.path.join(R, "scripts", f)).read() for f in os.listdir(os.path.join(R, "scripts")) if f.startswith(("hic_order.py", "order_kernel."))}
        else:
            ls = subprocess.run(["git", "-C", R, "ls-tree", "--name-only", ref, "scripts/"], capture_output=True, text=True, check=True).stdout.split()
            src = {os.path.basename(f): subprocess.run(["git", "-C", R, "show", f"{ref}:{f}"], capture_output=True, text=True, check=True).stdout
                   for f in ls if os.path.basename(f).startswith(("hic_order.py", "order_kernel."))}
        for f, t in src.items(): open(os.path.join(d, f), "w").write(instrument(t) if f == "hic_order.py" else t)
    return os.path.join(out, "ref", "hic_order.py"), os.path.join(out, "new", "hic_order.py")


def synth(out, seed):
    """made-up inputs (see the docstring)"""
    rr = random.Random(seed); os.makedirs(out, exist_ok=True)
    names = [f"chain{rr.randint(1, 999999):06d}" for _ in range(30)] + ["chain2000", "chain10000", "chain999", "chainZ.1", "chainZ.2",
             "c9", "c10", "chain000123.g01", "chain000123.g02", "x1"]
    names = list(dict.fromkeys(names)); rr.shuffle(names)
    gA, gB, gC, gD = names[:30], names[30:31], names[31:34], names[34:]
    L = {}
    for c in names: L[c] = rr.randint(6, 600) * 5000 + (2500 if rr.random() < 0.5 else rr.choice([0, 1, 2499, 2501, 4999]))
    for c in gC: L[c] = rr.randint(1, 3) * 5000 + 2500          # below --minLen: used only if linked or telomeric
    groups = [(c, "gA") for c in gA] + [(c, "gB") for c in gB] + [(c, "gC") for c in gC] + [(c, "gD") for c in gD] + [("chainUN1", "unassigned")]
    L["chainUN1"] = 50000
    with open(f"{out}/chains.fasta.fai", "w") as f:
        for c in rr.sample(list(L), len(L)): f.write(f"{c}\t{L[c]}\t0\t60\t61\n")
    with open(f"{out}/groups.tsv", "w") as f:
        f.write("#chain\tlength\tgroup\n")
        for c, g in groups: f.write(f"{c}\t{L[c]}\t{g}\n")
    rows = []
    for grp in (gA, gB, gC, gD):
        order = grp[:]; rr.shuffle(order); pos = {}; p = 0
        for c in order: pos[c] = p; p += L[c] + 20000
        for c in grp:
            for _ in range(rr.randint(20, 120)):
                u = rr.randint(0, L[c]); v = min(L[c], max(0, u + int(rr.expovariate(1 / 200000)) * rr.choice([1, -1]))); rows.append((c, u, c, v))
        for i, a in enumerate(grp):
            for b in grp[i + 1:]:
                if rr.random() < 0.25: continue
                n = int(rr.expovariate(1.0) * 400 / (1 + abs(pos[a] - pos[b]) / 1e6)) + (rr.random() < 0.3) * rr.randint(0, 5)
                for _ in range(n):
                    rows.append((a, rr.randint(0, L[a]), b, rr.randint(0, L[b])) if rr.random() < 0.5 else (b, rr.randint(0, L[b]), a, rr.randint(0, L[a])))
    rows += [("chainUN1", 10, gA[0], 20)] * 5; rr.shuffle(rows); half = len(rows) // 2
    for fn, part in (("pairs.tsv.gz", rows[:half]), ("pairs.rescue.tsv.gz", rows[half:])):
        with gzip.open(f"{out}/{fn}", "wt") as f:
            for x, u, y, v in part: f.write(f"{x}\t{u}\t{y}\t{v}\n")
    with open(f"{out}/order_links.tsv", "w") as f:
        f.write("#end_a\tend_b\n"); hub = gA[3] + "+"
        f.write(f"{hub}\t{gA[5]}-\n{hub}\t{gA[7]}+\n{hub}\t{gA[5]}-\n")          # one end, two partners, a duplicate
        for _ in range(12): f.write(f"{rr.choice(gA + gD)}{rr.choice('+-')}\t{rr.choice(gA + gD)}{rr.choice('+-')}\n")
        f.write(f"{gA[2]}+\tchainNOTHERE-\nchainUN1-\t{gA[9]}+\n")
    with open(f"{out}/telomeres.tsv", "w") as f:
        f.write("#seq\tlength\tstart_repeats\tend_repeats\tcall\n")
        for c, call in ((gA[1], "T-"), (gA[4], "-T"), (gA[6], "TT"), (gB[0], "TT"), (gD[0], "-T"), (gD[1], "T-")): f.write(f"{c}\t{L[c]}\t5\t5\t{call}\n")
    with open(f"{out}/chain_stats.tsv", "w") as f:
        f.write("#chain\tlength\twithin_per_mb\n")
        for c in names: f.write(f"{c}\t{L[c]}\t{rr.choice([50, 100, 122, 123, 124, 500, 5000, 20000])}\n")


def pair(ref, new, d, tag, args, new_only=(), rand=True, maxr=None):
    """run both copies with the same arguments in d; the files that differ (empty: identical), and the accepted-move count"""
    outs = {}
    for k, py in (("ref", ref), ("new", new)):
        env = dict(os.environ, HO_TRACE=f"{d}/{tag}.{k}.trace", OMP_NUM_THREADS="1")
        if rand: env.update(HO_RANDTEST=f"{d}/{tag}.{k}.rand", HO_RANDN="100")
        if maxr: env["HO_MAXROUNDS"] = str(maxr)
        a = [x.replace("{k}", k) for x in args] + (list(new_only) if k == "new" else [])
        r = subprocess.run([sys.executable, py, *a], cwd=d, env=env, capture_output=True, text=True)
        open(f"{d}/{tag}.{k}.log", "w").write(r.stdout + r.stderr); outs[k] = r.returncode
    diff = [f"exit {outs}"] if outs["ref"] or outs["new"] else []
    for f in sorted(glob.glob(f"{d}/{tag}.ref.*")):
        g = f.replace(f"{tag}.ref.", f"{tag}.new.")
        if not os.path.exists(g): diff.append(os.path.basename(f).split(".ref.")[1]); continue
        if open(f, "rb").read() == open(g, "rb").read(): continue
        kind = os.path.basename(f).split(".ref.")[1]
        if TOL is not None:
            if kind in ("log", "trace"): continue
            if kind == "out" and "--scoreOrders" not in args and "--orderIn" not in args:
                why = by_score(new, d, tag, args, new_only, f, g)
                if why: diff.append(why)
                continue
            if near(f, g, kind == "rand"): continue
        diff.append(kind)
    if "kernel not used" in open(f"{d}/{tag}.new.log").read() and "--noKernel" not in new_only: diff.append("kernel_not_used")
    moves = sum(1 for _ in open(f"{d}/{tag}.new.trace")) if os.path.exists(f"{d}/{tag}.new.trace") else 0
    return diff, moves


TOL = TOTALS = None   # --scores, --totals


def near(f, g, rand):
    """the same tokens, numbers within TOL (random-order totals, hex: TOL plus 5e-7 per term, at most the pairs of 40 chains)"""
    A, B = open(f).read().split(), open(g).read().split()
    if len(A) != len(B): return False
    for x, y in zip(A, B):
        if x == y: continue
        try: u, v = (float.fromhex(x), float.fromhex(y)) if rand else (float(x), float(y))
        except ValueError: return False
        if abs(u - v) > TOTALS + (5e-7 * 40 * 39 / 2 if rand else 0): return False
    return True


def by_score(new, d, tag, args, new_only, f, g):
    """None if every group's order is the same scaffold or scores at least as well (see --scores); else a description"""
    def rd(p):
        o = {}
        for l in open(p):
            r = l.rstrip("\n").split("\t")
            if l[0] != "#" and r[1] != ".": o.setdefault(r[0], []).append(r[2] + r[3])
        return o
    fl = lambda x: x[:-1] + ("-" if x[-1] == "+" else "+")
    a, b = rd(f), rd(g)
    if set(a) != set(b): return "out: groups differ"
    ch = [ k for k in sorted(a) if a[k] != b[k] and a[k] != [fl(x) for x in reversed(b[k])] ]
    if not ch: return None
    with open(f"{d}/{tag}.changed.tsv", "w") as o:
        for k in ch: o.write(f"ref\t{k}\t{','.join(a[k])}\nnew\t{k}\t{','.join(b[k])}\n")
    sa = [ x for x in args if "{k}" not in x ]   # the run's settings, without its output
    r = subprocess.run([sys.executable, new, *sa[:3], f"{tag}.changed.scores", *sa[3:], *[x for x in new_only if x != "--noKernel"],
                        "--scoreOrders", f"{tag}.changed.tsv"], cwd=d, capture_output=True, text=True)
    if r.returncode: return f"out: scoring failed: {r.stderr.strip()[-200:]}"
    S = {}
    for l in open(f"{d}/{tag}.changed.scores"):
        if l[0] == "#": continue
        n, k, _, t1, pri, h = l.rstrip("\n").split("\t"); S[(n, k)] = (float(t1), float(pri) + float(h))
    bad = []
    for k in ch:
        (r1, r2), (n1, n2) = S[("ref", k)], S[("new", k)]
        ok = n1 > r1 + TOL or (abs(n1 - r1) <= TOL and n2 >= r2 - TOL)
        CHANGED.append(f"{d}\t{k}\tstage 1 {n1 - r1:+.3f}\tstage 2 {n2 - r2:+.3f}\t{'ok' if ok else 'WORSE'}")
        if not ok: bad.append(k)
    return f"out: worse in {' '.join(bad)}" if bad else None


CHANGED = []


def synth_jobs(out, seeds, ref, new):
    """per seed: the settings, then --scoreOrders and --orderIn on the first one's order"""
    base = ["groups.tsv", "pairs.tsv.gz,pairs.rescue.tsv.gz", "chains.fasta.fai"]
    io = ["--endLinks", "order_links.tsv", "--telomeres", "telomeres.tsv", "--stats", "chain_stats.tsv", "--decayIn", "decay.tsv"]
    V = [("a", "--minWithin 123 --linkBonus 20000", ""), ("b", "--minWithin 700 --linkBonus 200 --maxPairs 40", ""),
         ("c", "--minWithin 123 --linkBonus 20000 --maxPairs 25 --gap 17500", ""),
         ("d", "--minWithin 123 --linkBonus 20000 --sharedPairWeight 0.5", "--memoGB 0.006"),
         ("e", "--minWithin 123 --linkBonus 20000 --gap -7500", ""), ("f", "--minWithin 123 --linkBonus 20000 --sharedPairWeight 0.5", "--noKernel"),
         ("g", "--minWithin 123 --linkBonus 20000 --patience 1 --starts 2", "--memoGB 0.006")]
    def one(seed):
        d = os.path.join(out, f"s{seed}"); synth(d, seed); res = []
        subprocess.run([sys.executable, ref, *base, "-", "--decayOut", "decay.tsv"], cwd=d, check=True, capture_output=True)
        for v, opts, nonly in V:
            kd = [] if "--noKernel" in nonly else ["--kernelDir", f"{out}/kernel"]
            diff, mv = pair(ref, new, d, v, base + [f"{v}.{{k}}.out"] + io + opts.split(), nonly.split() + kd)
            res.append((f"synth seed {seed} {v}", diff, mv))
        o = {}
        for l in open(f"{d}/a.ref.out"):
            r = l.split("\t")
            if l[0] != "#" and r[1] != ".": o.setdefault(r[0], []).append(r[2] + r[3])
        with open(f"{d}/so.tsv", "w") as f:
            for g in sorted(o): f.write(f"x_{g}\t{g}\t{','.join(o[g])}\ny_{g}\t{g}\t{','.join(reversed(o[g]))}\n")
            f.write("z\tgA\t\n")
        for w in ("1", "0.5"):
            diff, _ = pair(ref, new, d, f"so{w}", base + [f"so{w}.{{k}}.out"] + io + ["--minWithin", "123", "--linkBonus", "20000", "--sharedPairWeight", w,
                                                                                         "--scoreOrders", "so.tsv"], ["--kernelDir", f"{out}/kernel"], rand=False)
            res.append((f"synth seed {seed} scoreOrders w={w}", diff, 0))
        diff, _ = pair(ref, new, d, "oi", base + ["oi.{k}.out"] + io + ["--minWithin", "123", "--linkBonus", "20000", "--orderIn", "a.ref.out",
                                                                       "--runsOut", "oi.{k}.runs", "--junctionsOut", "oi.{k}.junc"], ["--kernelDir", f"{out}/kernel"], rand=False)
        res.append((f"synth seed {seed} orderIn", diff, 0))
        return res
    return [(one, s) for s in seeds]


def shared_jobs(out, dirs, ref, new, minWithin, maxr):
    jobs = []
    for S in dirs:
        S = os.path.abspath(S); tag = "_".join(S.split("/")[-3:-1])   # e.g. 17Q015_agentssembler_workdir
        P = ",".join(f"{S}/{f}" for f in ("pairs.tsv.gz", "pairs.rescue_order.tsv.gz") if os.path.exists(f"{S}/{f}"))
        dec = f"{S}/by_chrom/decay.tsv"
        if not os.path.exists(dec):
            os.makedirs(f"{out}/{tag}", exist_ok=True); dec = f"{out}/{tag}/decay.tsv"
            subprocess.run([sys.executable, ref, f"{S}/groups.tsv", P, f"{S}/chains.fasta.fai", "-", "--decayOut", dec], check=True, capture_output=True)
        ws = ["1", "0.5"] if any(l.split("\t")[0].count(".") for l in open(f"{S}/groups.tsv") if l[0] != "#") else ["1"]
        for G in sorted(glob.glob(f"{S}/by_chrom/c*.groups.tsv")):
            if "xcheck" in G: continue
            for w in ws:
                def one(a, S=S, P=P, dec=dec, G=G, w=w, tag=tag):
                    c = os.path.basename(G).split(".")[0]; d = f"{out}/{tag}/{c}.w{w}"; os.makedirs(d, exist_ok=True)
                    args = [G, P, f"{S}/chains.fasta.fai", "run.{k}.out", "--endLinks", f"{S}/order_links.tsv", "--linkBonus", "20000", "--telomeres",
                            f"{S}/telomeres.tsv", "--stats", f"{S}/chain_stats.tsv", "--minWithin", str(minWithin), "--decayIn", dec, "--sharedPairWeight", w]
                    diff, mv = pair(ref, new, d, "run", args, ["--kernelDir", f"{out}/kernel"], maxr=maxr)
                    return [(f"{tag} {c} w={w}", diff, mv)]
                jobs.append((one, None))
    return jobs


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["synth", "shared"]); p.add_argument("out"); p.add_argument("dirs", nargs="*")
    p.add_argument("--ref", default="origin/main"); p.add_argument("-j", type=int, default=2)
    p.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3]); p.add_argument("--minWithin", type=float, default=123)
    p.add_argument("--maxRounds", type=int); p.add_argument("--scores", type=float, metavar="TOL"); p.add_argument("--totals", type=float, metavar="TOL2")
    a = p.parse_args()
    global TOL, TOTALS; TOL = a.scores; TOTALS = a.scores if a.totals is None else a.totals
    os.makedirs(a.out, exist_ok=True); out = os.path.abspath(a.out)
    ref, new = setup(out, a.ref)
    sys.path.insert(0, os.path.dirname(new)); import order_kernel
    if not order_kernel.build(f"{out}/kernel")[0]: print("no C compiler: the new copy runs in Python", file=sys.stderr)
    jobs = synth_jobs(out, a.seeds, ref, new) if a.mode == "synth" else shared_jobs(out, a.dirs, ref, new, a.minWithin, a.maxRounds)
    bad = 0
    with cf.ThreadPoolExecutor(a.j) as ex:
        for fut in [ex.submit(f, x) for f, x in jobs]:
            for label, diff, mv in fut.result():
                print(f"{label}\t{('identical' if TOL is None else 'ok') if not diff else 'DIFF ' + ','.join(diff)}\t{mv} moves", flush=True); bad += bool(diff)
    for l in CHANGED: print("changed order\t" + l)
    what = "identical" if TOL is None else f"the same or better by score (tolerance {TOL})"
    print(f"{len(jobs)} jobs, {f'all {what}' if not bad else f'{bad} not {what}'}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__": main()
