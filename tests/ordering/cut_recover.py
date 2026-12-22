#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Cut pieces out of long unitigs, hide where they came from, and see whether stage 09 puts them back.

An adopted order was made by hic_order.py and hand edits, and a reference has its own rearrangements. Here the answer is made: a cassette of
known length is cut out of the inside of one unitig, which the assembler built from reads and overlaps with no Hi-C. Three pieces result:

      left anchor  |gap|  cassette  |gap|  right anchor

The sequence in both gaps is thrown away with its Hi-C, as a real gap would have it, so no end overlaps another. The cassette, the gaps and
--flank beyond them lie in one unitig; each anchor is at least --anchor long. No link says that the pieces belong together. Chains with
copies in several haplotypes are not cut. Every piece gets a random name and a random strand, and rows are shuffled, so that a tie broken by
name, by input order or toward "+" cannot look like skill. The stage's own script then runs (stages/09_order.sh of --code) for each method, on
the same cut layout: the build's groups, its automatic links without hand-made ones, no order edits, no stage 3 and no reference.

  right     the cassette lies between its two anchors, the right way round
  interrupted  the three in the right order and turns, with other chains between them, from one unsure one to a whole block
  turned    between them, the wrong way round
  one_side  one of its two junctions is right, and the three are not in order
  moved     placed, and neither junction is right
  out       left unordered

summary.tsv has the share of each by build, method and cassette length, cassettes.tsv one row per cassette and method, and report.md the
comparison: the two methods on the same cassettes (a sign test on those only one gets right), and how often a confident placement is wrong.
Confidence is the lower of the order table's orientation_llr and position_llr. The two methods' scales differ, so methods are compared by the
more confident half of their own placements; count's is also read by its documented bands (5 uncertain, 10 firm; D09). Only `right` counts as
right, there too; how many of the wrong were `interrupted` is given beside them, since those can be one unsure chain dropped into a sound junction.

**Reading it.** It asks whether Hi-C can order pieces of clean, single-copy sequence, so it is an upper bound: repeats, collapsed sequence and
misjoins are where real orders fail. Compare methods, lengths and code versions with it, and never quote the share as an assembly's accuracy.
A wrong unitig counts against every method alike. The groups are the adopted ones, but a cassette and its anchors are in one group whatever those are.
--scramble gives every pair between chains random positions: partners stay, distance and direction go. What is right then is chance, or a leak.

Usage: cut_recover.py BUILDS.tsv OUT [--only NAME,NAME] [--reps 3] [--methods search,count] [--code REPOSITORY] [--scramble]
       BUILDS.tsv: name and finished work directory, tab-separated. Nothing in a build is written. OUT must be fresh.
       The same seed gives the same cuts, so two versions of the code compare on the same cassettes: run twice, with --code.
'''
import argparse, collections, concurrent.futures, gzip, math, os, random, re, statistics, subprocess, sys, time
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
COPY = re.compile(r"\.g\d+$"); FLIP = {"+": "-", "-": "+"}
VERDICTS = ("right", "interrupted", "turned", "one_side", "moved", "out")
Piece = collections.namedtuple("Piece", "name chain a b strand")        # [a, b) of the chain, 0-based; strand "-": written reversed


def rows(f):
    f = Path(f); return [l.split("\t") for l in f.read_text().splitlines() if l.strip() and l[0] != "#"] if f.exists() else []


def choose(agp, group, sizes, gap, flank, anchor, every, rng):
    """cassettes [(chain, start, end)] in long unitigs of chains with no copy, no two sharing an anchor's --anchor bp; as many of each size"""
    copied = {COPY.sub("", c) for c in group if COPY.search(c)}; room = []; length = {}
    for r in agp:
        length[r[0]] = int(r[2])
        if r[4] == "W" and r[0] in group and group[r[0]] != "unassigned" and not COPY.search(r[0]) and r[0] not in copied: room.append((r[0], int(r[1])-1, int(r[2])))
    room = [x for x in room if x[2]-x[1] >= min(sizes)+2*(gap+flank)]; taken = collections.defaultdict(list); out = []
    want = max(1, round(sum(b-a for _, a, b in room)/every/len(sizes))) if room else 0
    for size in sorted(sizes, reverse=True):                            # the long ones first, while there is room
        fits = [x for x in room if x[2]-x[1] >= size+2*(gap+flank)]; n = 0
        for _ in range(400*want if fits else 0):
            if n == want: break
            c, a, b = rng.choices(fits, [x[2]-x[1] for x in fits])[0]; s = rng.randint(a+flank+gap, b-flank-gap-size); lo, hi = s-gap-anchor, s+size+gap+anchor
            if lo < 0 or hi > length[c] or any(lo < y+gap and x-gap < hi for x, y in taken[c]): continue
            taken[c].append((s, s+size)); out.append((c, s, s+size)); n += 1
    return sorted(out)


def cut(cassettes, length, gap, rng):
    """{chain: its pieces from left to right}, and the truth: [(cassette, left anchor, right anchor)] as pieces"""
    by = collections.defaultdict(list); P = {}; truth = []
    for c, s, e in cassettes: by[c].append((s, e))
    names = rng.sample(range(100000, 1000000), sum(2*len(v)+1 for v in by.values()))
    for c, v in sorted(by.items()):
        at = 0; P[c] = []; take = lambda a, b: P[c].append(Piece(f"chain{names.pop()}", c, a, b, rng.choice("+-")))
        for s, e in sorted(v): take(at, s-gap); take(s, e); at = e+gap
        take(at, length[c]); truth += [(P[c][i], P[c][i-1], P[c][i+1]) for i in range(1, len(P[c]), 2)]
    return P, truth


def end(p, side):
    """the name of a piece's end that was its left (-) or right (+) end on the chain"""
    return p.name+(side if p.strand == "+" else FLIP[side])


def lift(P, c, x):
    """1-based position on a chain -> (piece, position), or None in a gap"""
    if c not in P: return c, x
    for p in P[c]:
        if x <= p.a: return None
        if x <= p.b: return p.name, (x-p.a if p.strand == "+" else p.b-x+1)
    return None


def lift_pairs(src, dst, P, size, rng=None):
    """write a pairs file in the coordinates of the pieces; {piece: read ends}. rng: scatter pairs between chains over both"""
    n = collections.Counter(); mine = {p.name for v in P.values() for p in v}
    with gzip.open(src, "rt") as f, open(dst, "wb") as raw:
        z = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=raw, text=True); w = z.stdin.write
        for l in f:
            x, u, y, v, *more = l.rstrip("\n").split("\t"); cutx, cuty = x in P, y in P
            if cutx or cuty:
                a, b = lift(P, x, int(u)), lift(P, y, int(v))
                if not a or not b: continue
                (x, u), (y, v) = a, b
                if x in mine: n[x] += 1
                if y in mine: n[y] += 1
            if rng and x != y: u, v = rng.randint(1, size[x]), rng.randint(1, size[y])
            w("\t".join((x, str(u), y, str(v), *more))+"\n")
        z.stdin.close()
        if z.wait(): raise RuntimeError(f"gzip failed on {dst}")
    return n


def lay_out(w, o, P, rng, scramble):
    """a work directory with what stage 09 reads, and nothing that could be written back into the build"""
    D, d = w/"12_shared", o/"12_shared"; d.mkdir(parents=True); (o/"10_groups").mkdir()
    def table(name, body, head):
        body = [r for r in body]; rng.shuffle(body); (d/name).write_text("\n".join("\t".join(map(str, r)) for r in [head, *body])+"\n")
    pieces = lambda c: P.get(c) or [Piece(c, c, 0, length[c], "+")]; length = {r[0]: int(r[1]) for r in rows(D/"chains.fasta.fai")}
    size = {p.name: p.b-p.a for c in length for p in pieces(c)}
    table("groups.tsv", [(p.name, p.b-p.a, r[2]) for r in rows(D/"groups.tsv") for p in pieces(r[0])], ["#chain", "length", "group"])
    (d/"chains.fasta.fai").write_text("".join(f"{c}\t{n}\t0\t0\t0\n" for c, n in rng.sample(sorted(size.items()), len(size))))
    outer = lambda e: end(pieces(e[:-1])[0 if e[-1] == "-" else -1], e[-1])       # a chain's end is now its first or last piece's
    links = [(outer(r[0]), outer(r[1]), *r[2:]) for r in rows(D/"order_links.base.tsv") if r[0][:-1] in length and r[1][:-1] in length]
    table("order_links.base.tsv", links, ["#end_a", "end_b", "kind"])
    tel = []
    for r in rows(D/"telomeres.tsv"):
        if r[0] not in length: continue
        v = pieces(r[0])
        for i, p in enumerate(v):
            q = [r[2] if i == 0 else 0, r[3] if i == len(v)-1 else 0]; t = [r[4][0] if i == 0 else "-", r[4][1] if i == len(v)-1 else "-"]
            if p.strand == "-": q.reverse(); t.reverse()
            tel.append((p.name, p.b-p.a, *q, "".join(t)))
    table("telomeres.tsv", tel, ["#seq", "length", "start_repeats", "end_repeats", "call"])
    (o/"10_groups/final.chroms.tsv").write_text((w/"10_groups/final.chroms.tsv").read_text())
    for f in ("end_links.tsv", "graph.bridges.tsv"): (d/f).write_text("#none\n")   # read only by the reviews after the order
    seen = lift_pairs(D/"pairs.tsv.gz", d/"pairs.tsv.gz", P, size, rng if scramble else None)
    if (D/"pairs.rescue_order.tsv.gz").exists() and (D/"pairs.rescue_order.tsv.gz").stat().st_size: lift_pairs(D/"pairs.rescue_order.tsv.gz", d/"pairs.rescue_order.tsv.gz", P, size, rng if scramble else None)
    subprocess.run([sys.executable, REPO/"scripts/chain_stats.py", d/"pairs.tsv.gz", d/"chains.fasta.fai", os.devnull, "-", d/"chain_stats.tsv"], check=True)
    return seen


def run_stage(w, o, code, method, threads):
    """stages/09_order.sh with the build's settings; seconds it took"""
    env = dict(re.findall(r'export (AS_\w+)="(.*)"', subprocess.run([sys.executable, code/"bin/agentssembler", "env", w], capture_output=True, text=True, check=True).stdout))
    env.update(AS_WORK=str(o), AS_REPO=str(code), AS_ORDER_METHOD=method, AS_HOMOLOG_ORDER="false", AS_REFERENCE="", AS_THREADS=str(threads))
    t = time.time()
    with open(o/"stage.log", "w") as f: r = subprocess.run(["bash", code/"stages/09_order.sh"], env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", **env), stdout=f, stderr=subprocess.STDOUT)
    if r.returncode or not (o/"12_shared/order.raw.tsv").is_file(): raise RuntimeError(f"stage 09 exited {r.returncode}: see {o}/stage.log")
    return time.time()-t


def judge(order, truth):
    """order table rows -> [(verdict, confidence)] in the order of truth"""
    by = collections.defaultdict(list); conf = {}; meets = {}; at = {}
    for r in order:
        if r[1] == ".": continue
        by[r[0]].append((int(r[1]), r[2], r[3])); conf[r[2]] = min(float(r[6]), float(r[7]))
    for g, v in by.items():
        v.sort(); at.update((x, (g, i, s)) for i, (_, x, s) in enumerate(v))
        for (_, x, s), (_, y, t) in zip(v, v[1:]): a, b = x+s, y+FLIP[t]; meets[a] = b; meets[b] = a
    def in_order(*three):
        """left anchor, cassette and right anchor in one group, in this order and turned as on the chain, or all of that reversed"""
        if any(q.name not in at for q in three): return False
        g, i, s = zip(*(at[q.name] for q in three)); same = {x == q.strand for x, q in zip(s, three)}
        return len(set(g)) == 1 and (same == {True} and i[0] < i[1] < i[2] or same == {False} and i[0] > i[1] > i[2])
    out = []
    for p, l, r in truth:
        le, re_, a, b = end(l, "+"), end(r, "-"), end(p, "-"), end(p, "+"); x, y = meets.get(le) == a, meets.get(re_) == b
        v = "out" if p.name not in conf else "right" if x and y else "interrupted" if in_order(l, p, r) else "turned" if meets.get(le) == b and meets.get(re_) == a else "one_side" if x or y else "moved"
        out.append((v, conf.get(p.name, 0.0)))
    return out


def sign_test(a, b):
    """two-sided exact probability of a split at least this uneven, if either were as likely"""
    n = a+b; return min(1.0, 2*sum(math.comb(n, k) for k in range(max(a, b), n+1))/2**n) if n else 1.0


def one(job):
    """one replicate of one build: rows of cassettes.tsv"""
    name, w, rep, out, a = job; rng = random.Random(f"{a.seed}/{name}/{rep}"); D = w/"12_shared"
    group = {r[0]: r[2] for r in rows(D/"groups.tsv")}; length = {r[0]: int(r[1]) for r in rows(D/"chains.fasta.fai")}
    P, truth = cut(choose(rows(D/"chains.agp"), group, a.sizes, a.gap, a.flank, a.anchor, a.every, rng), length, a.gap, rng)
    if not truth: raise ValueError(f"{name}: no unitig is long enough to cut")
    first = None; res = []
    for m in a.methods:
        o = out/f"{name}.{rep}.{m}"
        if first is None: seen = lay_out(w, o, P, rng, a.scramble); first = o
        else:
            for d in ("12_shared", "10_groups"):
                (o/d).mkdir(parents=True)
                for f in sorted(inputs[d]): os.link(first/d/f, o/d/f)              # the same bytes for every method; no stage writes its inputs
        if first is o: inputs = {d: {f.name for f in (o/d).iterdir()} for d in ("12_shared", "10_groups")}
        sec = run_stage(w, o, a.code, m, a.threads)
        for (p, l, r), (v, q) in zip(truth, judge(rows(o/"12_shared/order.raw.tsv"), truth)):
            res.append([name, rep, m, group[p.chain], p.chain, p.a, p.b, p.b-p.a, round(seen[p.name]/((p.b-p.a)/1e6)), p.name, l.name, r.name, v, f"{q:.1f}", round(sec)])
    if not a.keep:
        for m in a.methods:
            for f in (out/f"{name}.{rep}.{m}/12_shared").glob("pairs*.gz"): f.unlink()
    print(f"# {name} replicate {rep}: {len(truth)} cassettes; "+", ".join(f"{m} {next(r[-1] for r in res if r[2] == m)} s" for m in a.methods), flush=True)
    return res


HEAD = ["build", "rep", "method", "group", "chain", "start", "end", "length", "read_ends_per_Mb", "piece", "left", "right", "verdict", "confidence", "stage_s"]


def report(R, methods, a):
    """report.md and the rows of summary.tsv"""
    kb = lambda n: f"{n/1e6:g} Mb" if n >= 1e6 else f"{n/1e3:g} kb"; pct = lambda n, d: f"{100*n/d:.0f}%" if d else "."
    builds = list(dict.fromkeys(r[0] for r in R)); sizes = sorted({r[7] for r in R}); S = []; seen = {}
    for b in builds: seen[b] = statistics.median(r[8] for r in R if r[0] == b)
    for b in builds+(["all"] if len(builds) > 1 else []):
        for m in methods:
            for z in [*map(kb, sizes), "all", "dim"]:
                v = [r[12] for r in R if b in (r[0], "all") and r[2] == m and (z in ("all", kb(r[7])) or (z == "dim" and 2*r[8] < seen[r[0]]))]
                if v: S.append([b, m, z, len(v), *(v.count(x) for x in VERDICTS), f"{v.count('right')/len(v):.3f}"])
    T = [f"# Cut and recover{': scrambled control' if a.scramble else ''}", "", f"Gaps of {kb(a.gap)} on each side, seed {a.seed}, code {a.code.name}. `dim`: cassettes with under half their build's median Hi-C.", "",
         "| Build | Method | "+" | ".join(map(kb, sizes))+" | dim | All | interrupted, turned, one side, moved, out |", "|---|---|"+"---:|"*(len(sizes)+3)]
    look = {tuple(s[:3]): s for s in S}
    for b in dict.fromkeys(s[0] for s in S):
        for m in methods:
            cell = lambda z: f"{pct(look[b, m, z][4], look[b, m, z][3])} of {look[b, m, z][3]}" if (b, m, z) in look else "."
            T.append(f"| {b} | `{m}` | "+" | ".join(cell(z) for z in [*map(kb, sizes), "dim", "all"])+f" | {', '.join(map(str, look[b, m, 'all'][5:10]))} |")
    T += ["", "**How often a confident placement is wrong.** The more confident half of each method's own placements, then `count` by its bands. In brackets, how many of the wrong were `interrupted`.", "", "| Build | Method | Wrong in the confident half | Under 5 | 5 to 10 | 10 to 20 | 20 and over |", "|---|---|---:|---:|---:|---:|---:|"]
    firm = {}
    for b in builds:
        for m in methods:
            v = sorted(((float(r[13]), r[12] != "right", r[12] == "interrupted") for r in R if r[0] == b and r[2] == m and r[12] != "out"), key=lambda x: -x[0]); h = v[:(len(v)+1)//2]
            say = lambda q: f"{sum(x[1] for x in q)} of {len(q)}"+(f" ({sum(x[2] for x in q)})" if any(x[2] for x in q) else ""); band = lambda lo, hi: say([x for x in v if lo <= x[0] < hi]) if m == "count" else "."
            firm[b, m] = [x[1] for x in v if x[0] >= 10]
            T.append(f"| {b} | `{m}` | {say(h)} | "+" | ".join(band(*x) for x in ((-math.inf, 5), (5, 10), (10, 20), (20, math.inf)))+" |")
    if {"search", "count"} <= set(methods):
        T += ["", "**The same cassettes, both methods.**", "", "| Build | Only `search` right | Only `count` right | Sign test |", "|---|---:|---:|---:|"]; tot = [0, 0]; worse = []
        for b in builds:
            V = collections.defaultdict(dict)
            for r in R:
                if r[0] == b: V[r[1], r[4], r[5]][r[2]] = r[12] == "right"
            s, c = sum(v["search"] and not v["count"] for v in V.values()), sum(v["count"] and not v["search"] for v in V.values()); tot[0] += s; tot[1] += c
            if (c-s)/len(V) < -.02: worse.append(b)
            T.append(f"| {b} | {s} | {c} | {sign_test(s, c):.2g} |")
        p = sign_test(*tot); T.append(f"| all | {tot[0]} | {tot[1]} | {p:.2g} |"); low = [b for b in builds if firm[b, "count"] and sum(firm[b, "count"]) > .05*len(firm[b, "count"])]
        none = [b for b in builds if not firm[b, "count"]]
        if not a.scramble:
            ok = [not worse, tot[1] > tot[0] and p < .05, not low and not none]
            T += ["", "**The pass mark for `count`,** fixed before the first run:", "", f"1. Not over 2 points behind `search` on any build: {'yes' if ok[0] else 'NO, '+', '.join(worse)}.", f"2. More right over all, sign test under 0.05: {'yes' if ok[1] else 'NO'}.",
                  f"3. At least 95% right at a confidence of 10 or more, on every build: {'yes' if ok[2] else 'NO, '+', '.join([*low, *(b+' (none so confident)' for b in none)])}.", "", f"**{'Passed' if all(ok) else 'Not passed'}.**"]
    return "\n".join(T)+"\n", S


def write(out, R, a):
    text, S = report(R, a.methods, a)
    for name, head, body in (("cassettes.tsv", HEAD, R), ("summary.tsv", ["build", "method", "length", "cassettes", *VERDICTS, "right_share"], S)):
        with open(out/name, "w") as f:
            for r in [head, *body]: print(*r, sep="\t", file=f)
    (out/"report.md").write_text(text); print(text)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("builds"); p.add_argument("out", type=Path); p.add_argument("--only"); p.add_argument("--reps", type=int, default=3, help="independent sets of cuts per build")
    p.add_argument("--methods", default="search,count"); p.add_argument("--code", type=Path, default=REPO, help="the repository whose stage 09 runs"); p.add_argument("--seed", type=int, default=1)
    p.add_argument("--sizes", default="50000,100000,200000,500000,1000000,2000000", help="cassette lengths, bp"); p.add_argument("--gap", type=int, default=50000, help="bp thrown away on each side of a cassette")
    p.add_argument("--flank", type=int, default=100000, help="bp beyond each gap that must be in the same unitig"); p.add_argument("--anchor", type=int, default=1000000, help="least length of the pieces on either side")
    p.add_argument("--every", type=float, default=10e6, help="about one cassette per this many bp of long unitigs: more cuts a set make a more broken genome than any real one")
    p.add_argument("--scramble", action="store_true", help="the control: random positions for pairs between chains"); p.add_argument("--keep", action="store_true", help="keep the pairs files, about 100 MB a set")
    p.add_argument("--jobs", type=int, default=3, help="sets at once"); p.add_argument("--threads", type=int, default=4, help="for each set's stage 09")
    a = p.parse_args(); a.sizes = [int(float(x)) for x in a.sizes.split(",")]; a.methods = a.methods.split(","); a.code = a.code.resolve(); out = a.out.resolve(); only = set(a.only.split(",")) if a.only else None
    builds = [(r[0], Path(r[1]).resolve()) for r in rows(a.builds) if only is None or r[0] in only]
    if not builds or len({b[0] for b in builds}) != len(builds) or (only and only != {b[0] for b in builds}): p.error("missing, unknown or duplicate build name")
    if out.exists() and any(out.iterdir()): p.error("OUT must be fresh or empty")
    if any(w == out or w in out.parents for _, w in builds): p.error("OUT must be outside the builds")
    if set(a.methods)-{"search", "count"} or min(a.sizes) < 20000 or a.gap < 0: p.error("methods are search and count, cassettes 20 kb or more (shorter chains are not ordered), gaps not negative")
    out.mkdir(parents=True, exist_ok=True); jobs = [(n, w, r, out, a) for r in range(1, a.reps+1) for n, w in builds]
    with concurrent.futures.ProcessPoolExecutor(a.jobs) as ex: R = [x for v in ex.map(one, jobs) for x in v]
    R.sort(key=lambda r: ([b[0] for b in builds].index(r[0]), r[1], a.methods.index(r[2])))
    write(out, R, a)


if __name__ == "__main__":
    main()
