#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Score hic_group.py and group_joint.py against somebody else's phased assembly of the same clone.

evaladopt.py asks whether a grouping matches the adopted one, which hic_group.py and hand edits made: it cannot see an error both have. Here the
answer comes from a published diploid assembly (the key) of the plant the builds were propagated from. Nothing of the key's making went into
the builds, and nothing of the builds into it. Diploids only.

  labels     words of 31 bases that occur once in the build's chains and once in the key's two haplotypes together (unique_markers.cpp)
             give each 100 kb bin of a chain a key chromosome and haplotype: at least --minWords words, --minShare of them on one haplotype.
  in_chain   bins that differ from the rest of their own chain. Grouping places whole chains, so these are never its error: a phase switch or
             misjoin made earlier (D03, D04), or a rearrangement. The same for every method.
  sv         a stretch of an adopted scaffold on another key chromosome than the rest of it, where the sample itself shows the junction: a
             translocation call graded high or medium at D12 lies on it (within --near), or one unitig runs across it. The key is wrong
             there, not the build, so these bins are taken out of the score and counted apart: sv_ok when the method has the chain in the set of
             the scaffold's main chromosome, sv_wrong when it does not. Stretches without such support stay in the score. segments.tsv has both.
  wrong_set  each set is matched with one key chromosome, largest overlap first; what lies elsewhere is wrong, a chromosome's second set too.
  wrong_hap  in the right set, but outside the best match of its groups with the key's two haplotypes. Haplotype numbers carry no meaning.
  left_out   labelled, and not placed in any group. Read wrong and left out together: a method that places less is wrong less. shared: the same
             for chains called shared, which have no one haplotype.

**Is it the same clone?** A relative that shares one haplotype gives labels too, and they mean nothing on the other. There most bins hold words
of both key haplotypes: `mixed` is their share, and a build over --maxMixed is refused. Six clones of one key had 0.1% or less, five relatives
6% to 96%.
**Is the key right?** Its own phase switches would show as the same place judged wrong in most builds: key_check.tsv, with a warning.
Several builds of one clone are one genotype, and one vote.

Usage: clone_key.py BUILDS.tsv HAP1.fa[.gz] HAP2.fa[.gz] OUT [--only NAME,NAME] [--groups TAG=PREFIX ...]
       BUILDS.tsv as for real_builds.py: name and work directory. Nothing in a build is written. OUT must be fresh.
       --groups: score saved groupings too. PREFIX holds {build}, for example trial=/runs/{build}/10_groups/groups
OUT/summary.tsv has the Mb per build and method, OUT/chains.tsv every labelled chain with each method's verdict: start where they differ.
'''
import argparse, bisect, collections, concurrent.futures, glob, gzip, itertools, os, re, statistics, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; S = REPO/"scripts"
sys.path[:0] = [str(HERE)]
from real_builds import calls, groups, rows

BIN = 100_000
TALLY = ("wrong_set", "wrong_hap", "left_out", "shared", "sv_ok", "sv_wrong", "right")


def write_key(haps, out, pattern, least):
    """Both haplotypes in one FASTA, as HAP|NAME; {key name: (chromosome, haplotype)} for sequences of at least `least` bp"""
    size, label = {}, {}
    with open(out, "w") as f:
        for h, path in enumerate(haps, 1):
            with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:   # text mode: Windows line ends go too
                for l in fh:
                    if l[0] == ">":
                        n = f"{h}|{l[1:].split()[0]}"; size[n] = 0; f.write(f">{n}\n")
                    else:
                        size[n] += len(l.strip()); f.write(l)
    for n, bp in size.items():
        if bp < least: continue
        m = re.search(pattern, n.split("|", 1)[1])
        if m: label[n] = (m[1], int(n[0]))
    if not label or len(set(label.values())) != len(label) or {c for c, h in label.values() if h == 1} != {c for c, h in label.values() if h == 2}:
        raise ValueError(f"--chromosome {pattern} does not find the same chromosomes once in each haplotype of the key: {sorted((c, h, n) for n, (c, h) in label.items())}")
    return label


def label_bins(hits, label, words, share):
    """marker rows -> {chain: {bin: (chromosome, haplotype, key position)}}, and the share of bins with enough words that hold both haplotypes"""
    n = collections.defaultdict(lambda: collections.defaultdict(list)); out = collections.defaultdict(dict); mixed = 0
    for l in hits:
        if l[0] == "#": continue
        c, x, k, p, _ = l.split()
        if k in label: n[c, int(x)//BIN][label[k]].append(int(p))
    enough = 0
    for (c, i), v in n.items():
        tot = sum(map(len, v.values()))
        if tot < words: continue
        enough += 1; k = max(v, key=lambda t: len(v[t]))
        if len(v[k]) >= share*tot: out[c][i] = (*k, int(statistics.median_low(v[k])))
        else: mixed += 1
    return dict(out), mixed/enough if enough else 1.0


def on_scaffolds(bins, chains, final):
    """every place of each labelled bin's middle on the final scaffolds: [(scaffold, position, unitig, chain, bin)]"""
    at = collections.defaultdict(list); comp = collections.defaultdict(list); out = []
    for r in final:
        if r[4] == "W": at[r[5]].append((int(r[6])-1, int(r[7]), r[0], int(r[1])-1, r[8]))
    for r in chains:
        if r[4] == "W": comp[r[0]].append((int(r[1])-1, int(r[2]), r[5], int(r[6])-1, int(r[7]), r[8]))
    for c, v in bins.items():
        v0 = sorted(comp.get(c, ())); starts = [x[0] for x in v0]
        for b in v:
            if not v0: continue
            x = min(b*BIN+BIN//2, (b*BIN+v0[-1][1])//2); s, e, u, lo, hi, sg = v0[bisect.bisect_right(starts, x)-1]
            if x >= e: continue
            p = lo+x-s if sg == "+" else hi-1-(x-s)
            for a, z, sc, q, sg2 in at.get(u, ()):
                if a <= p < z: out.append((sc, q+p-a if sg2 != "-" else q+z-1-p, u, c, b))
    return out


def translocated(bins, placed, events, near, least=3):
    """Stretches off their scaffold's main key chromosome, and the bins of those the sample itself supports: {(chain, bin): main chromosome}"""
    by = collections.defaultdict(list); mask = {}; seg = []
    unitig = collections.defaultdict(collections.Counter)
    for sc, p, u, c, b in placed: by[sc].append((p, bins[c][b][0], u, c, b))
    for sc, v in sorted(by.items()):
        v.sort(); main = collections.Counter(x[1] for x in v).most_common(1)[0][0]; unitig.clear()
        for x in v: unitig[x[2]][x[1]] += 1
        for k in sorted({x[1] for x in v}-{main}):
            run = []
            for x in [x for x in v if x[1] == k]+[None]:
                if run and (x is None or x[0]-run[-1][0] > 2_000_000):
                    if len(run) >= least:
                        a, z = run[0][0]-BIN//2, run[-1][0]+BIN//2
                        why = [f"call:{e[1]}" for e in events if e[2] == sc and e[3] <= z+near and e[4] >= a-near][:1]
                        why += [f"unitig:{u}" for u in sorted({q[2] for q in run}) if unitig[u][main] >= least and unitig[u][k] >= least][:1]
                        seg.append((sc, max(0, a), z, main, k, len(run)*BIN/1e6, ",".join(why) or "none"))
                        if why: mask.update({(q[3], q[4]): main for q in run})
                    run = []
                if x: run.append(x)
    return mask, seg


def score(bins, mask, placed, shared=()):
    """Mb of each kind, {chain: verdict}, and {chain: (chromosome, haplotype, bins)}. placed: chain -> (set, group)"""
    T = collections.Counter(); M = collections.defaultdict(collections.Counter); lab = {}; verdict = {}
    for c, v in bins.items():
        n = collections.Counter(x[0] for b, x in v.items() if (c, b) not in mask)
        if not n: continue
        k = n.most_common(1)[0][0]; h = collections.Counter(x[1] for b, x in v.items() if (c, b) not in mask and x[0] == k)
        h, m = h.most_common(1)[0]; lab[c] = k, h, m; T["in_chain"] += sum(n.values())-m
        if c in placed: M[placed[c][0], k][placed[c][1], h] += m
    home = {}
    for (s, k), _ in sorted(M.items(), key=lambda t: (-sum(t[1].values()), t[0])):      # one set, one chromosome
        if s not in home and k not in home.values(): home[s] = k
    hap = {}
    for s, k in home.items():
        gs = sorted({g for g, _ in M[s, k]})+[None]
        hap.update(zip(((s, 1), (s, 2)), max(itertools.permutations(gs, 2), key=lambda q: M[s, k][q[0], 1]+M[s, k][q[1], 2]) if len(gs) > 1 else (None, None)))
    for c, (k, h, m) in lab.items():
        if c in shared: r = "shared"
        elif c not in placed: r = "left_out"
        elif home.get(placed[c][0]) != k: r = "wrong_set"
        elif hap[placed[c][0], h] != placed[c][1]: r = "wrong_hap"
        else: r = "right"
        verdict[c] = r; T[r] += m
    for (c, b), k in mask.items():
        if c in placed: r = "sv_ok" if home.get(placed[c][0]) == k else "sv_wrong"
        else: r = "shared" if c in shared else "left_out"
        T[r] += 1
        if r == "sv_wrong" and verdict.get(c) == "right" or c not in lab: verdict[c] = r
    for c in {c for c, _ in mask}-set(lab):                                               # wholly on the moved piece: in the chain table all the same
        (k, h), m = collections.Counter(x[:2] for x in bins[c].values()).most_common(1)[0]; lab[c] = k, h, m
    return {t: T[t]*BIN/1e6 for t in ("in_chain", *TALLY)}, verdict, lab


def cluster_flags(w, env):
    """hic_group.py's options as stages/07_group.sh gives them (test_cluster_flags holds the two together)"""
    on = lambda k, d="false": env.get(k, d) == "true"; full = lambda f: (w/f).is_file() and (w/f).stat().st_size > 0; cut = "12_broken/cut_links.tsv"
    A = ["--chroms", env["AS_CHROMS"], "--ploidy", env["AS_PLOIDY"], "--seedLen", env["AS_SEED_LEN"], "--minWithin", env["AS_MIN_WITHIN"], "--stats", w/"10_groups/chain_stats.tsv",
         "--repeat", w/"10_groups/chain_repeat.tsv", "--hemiDensity", env.get("AS_HEMI_DENSITY", "5"), "--flatGate", env.get("AS_FLAT_GATE", "1.7")]
    if on("AS_HAP_FIRST"): A += ["--hapFirst"]+(["--refineChroms"] if on("AS_REFINE_CHROMS") else [])
    if full("12_broken/breaks.txt"): A += ["--breaks", w/"12_broken/breaks.txt"]+(["--cutLinks", w/cut] if full(cut) else [])
    if not on("AS_ALLELE_REPAIR", "true"): A += ["--noAlleleRepair"]
    if env.get("AS_HAP") and full("11_ont_chains/chain_class.tsv"): A += ["--classDepth", w/"11_ont_chains/chain_class.tsv", "--hap", env["AS_HAP"]]
    if on("AS_COLLAPSED"):
        A += ["--shared", w/"10_groups/shared.txt", "--endLinks", w/"10_groups/end_links.tsv"]+(["--foundSets"] if on("AS_FOUND_SETS", "true") else [])
    return A


def run(cmd, log):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2")
    with open(log, "w") as f: r = subprocess.run([sys.executable, *map(str, cmd)], stdout=f, stderr=subprocess.STDOUT, env=env)
    if r.returncode: raise RuntimeError(f"exit {r.returncode}, see {log}")


def one_build(name, w, out, a, exe, key, label):
    """label the chains, group them both ways, score: (name, mixed, summary rows, {tag: verdicts}, labels, segments, bins)"""
    o = out/name; o.mkdir()
    with open(o/"markers.log", "w") as err:
        q = subprocess.Popen([exe, w/"12_broken/chains.fasta", key, "31", str(a.stride)], stdout=subprocess.PIPE, stderr=err, text=True)
        bins, mixed = label_bins(q.stdout, label, a.minWords, a.minShare)
        if q.wait(): raise RuntimeError(f"{name}: see {o}/markers.log")
    if mixed > a.maxMixed: return name, mixed, [], {}, {}, [], bins
    env = dict(re.findall(r'export (AS_\w+)="(.*)"', subprocess.run([sys.executable, REPO/"bin/agentssembler", "env", w], capture_output=True, text=True, check=True).stdout))
    if env["AS_PLOIDY"] != "2": raise ValueError(f"{name}: ploidy {env['AS_PLOIDY']}, and the key has two haplotypes")
    final = next((g for d in ("15_final_raw", "15_final") for g in glob.glob(f"{w}/{d}/*.final.agp")), None)
    if not final: raise ValueError(f"{name}: no final AGP, so translocations cannot be told from errors")
    mask, seg = translocated(bins, on_scaffolds(bins, rows(w/"12_broken/chains.agp"), rows(final)), list(calls(w)), a.near)
    run([S/"hic_group.py", w/"12_broken/links.tsv", w/"10_groups/alleles.pairs.tsv", w/"12_broken/chains.fasta.fai", o/"cluster", *cluster_flags(w, env)], o/"cluster.log")
    run([S/"review/compare_models.py", w, o/"joint", "--only", "group"], o/"joint.log")
    pre = {"cluster": o/"cluster", "joint": o/"joint/groups", "adopted": w/"10_groups/final"}
    pre.update((t, Path(p.format(build=name))) for t, p in (g.split("=", 1) for g in a.groups))
    table, V, lab = [], {}, {}
    for t, p in pre.items():
        g = groups(str(p))
        if not g: raise ValueError(f"{name}: no groups in {p}")
        T, V[t], lab = score(bins, mask, g, {r[0] for r in rows(str(p)+".tsv") if r[2] == "shared"} | {r[0] for r in rows(str(p)+".shared.tsv")})
        table.append([name, t, *(f"{T[k]:.1f}" for k in ("in_chain", *TALLY))])
    return name, mixed, table, V, lab, seg, bins


def key_check(results):
    """key places (chromosome, haplotype, Mb) judged on the other haplotype by every method, and in how many builds of those that label them"""
    seen, bad = collections.defaultdict(set), collections.defaultdict(set)
    for name, _, _, V, lab, _, bins in results:
        for c in lab:
            for k, h, p in bins[c].values():
                seen[k, h, p//1_000_000].add(name)
                if all(v.get(c) == "wrong_hap" for v in V.values()): bad[k, h, p//1_000_000].add(name)
    return [(*x, len(bad[x]), len(seen[x]), ",".join(sorted(bad[x]))) for x in sorted(bad)]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("builds"); p.add_argument("hap1", type=Path); p.add_argument("hap2", type=Path); p.add_argument("out", type=Path)
    p.add_argument("--only"); p.add_argument("--groups", action="append", default=[], metavar="TAG=PREFIX")
    p.add_argument("--chromosome", default=r"(\d+)$", help="regular expression whose one group is the chromosome in a key sequence's name; names without it are unplaced sequence")
    p.add_argument("--minKey", type=int, default=5_000_000, help="shorter key sequences, and those without a chromosome in the name, only keep words from being called unique")
    p.add_argument("--stride", type=int, default=100, help="one word in this many is sampled"); p.add_argument("--minWords", type=int, default=8)
    p.add_argument("--minShare", type=float, default=.8); p.add_argument("--maxMixed", type=float, default=.02); p.add_argument("--near", type=int, default=500_000)
    p.add_argument("--jobs", type=int, default=3, help="builds at once: about 2 GB each")
    a = p.parse_args(); only = set(a.only.split(",")) if a.only else None
    builds = [(r[0], Path(r[1]).resolve()) for r in rows(a.builds) if only is None or r[0] in only]
    if not builds or len({b[0] for b in builds}) != len(builds) or (only and only != {b[0] for b in builds}): p.error("missing, unknown or duplicate build name")
    if any(not re.fullmatch(r"[\w.-]+=.*\{build\}.*", g) or g.split("=")[0] in ("cluster", "joint", "adopted") for g in a.groups): p.error("--groups takes TAG=PREFIX with {build} in PREFIX")
    out = a.out.resolve()
    if out.exists() and any(out.iterdir()): p.error("OUT must be fresh or empty")
    if any(w == out or w in out.parents for _, w in builds): p.error("OUT must be outside the builds")
    out.mkdir(parents=True, exist_ok=True); exe, key = out/"unique_markers", out/"key.fa"
    subprocess.run(["c++", "-O3", "-pthread", "-std=c++17", HERE/"unique_markers.cpp", "-o", exe], check=True)
    try:
        label = write_key((a.hap1, a.hap2), key, a.chromosome, a.minKey)
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex: R = list(ex.map(lambda b: one_build(*b, out, a, exe, key, label), builds))
    finally: key.unlink(missing_ok=True)      # the size of two haplotypes, and made again in seconds
    def write(name, head, body):
        with open(out/name, "w") as f:
            for r in [head, *body]: print(*r, sep="\t", file=f)
    head = ["build", "method", *(k+"_Mb" for k in ("in_chain", *TALLY))]; table = [r for x in R for r in x[2]]
    write("summary.tsv", head, table); print(*head, sep="\t")
    for r in table: print(*r, sep="\t")
    for name, mixed, t, *_ in R: print(f"# {name}: {mixed:.1%} of bins hold words of both key haplotypes"+("" if t else f": NOT SCORED, over --maxMixed {a.maxMixed:.0%}, so not the key's clone"))
    tags = ["cluster", "joint", "adopted", *(g.split("=")[0] for g in a.groups)]; body = []
    for name, _, _, V, lab, _, bins in R:
        for c, (k, h, m) in sorted(lab.items(), key=lambda t: (t[1][0], t[0])):
            q = sorted(x[2] for x in bins[c].values() if x[:2] == (k, h)); body.append([name, c, k, h, f"{q[0]/1e6:.1f}", f"{q[-1]/1e6:.1f}", f"{m*BIN/1e6:.1f}", *(V[t].get(c, ".") for t in tags)])
    write("chains.tsv", ["build", "chain", "key_chrom", "key_hap", "key_from_Mb", "key_to_Mb", "Mb", *tags], body)
    seg = [[x[0], *s[:1], *(f"{v/1e6:.1f}" for v in s[1:3]), *s[3:5], f"{s[5]:.1f}", s[6]] for x in R for s in x[5]]
    write("segments.tsv", ["build", "scaffold", "from_Mb", "to_Mb", "main_chrom", "key_chrom", "labelled_Mb", "support"], seg)
    print(f"# off their scaffold's chromosome: {sum(s[-1] != 'none' for s in seg)} stretches masked, {sum(s[-1] == 'none' for s in seg)} without support and kept (segments.tsv)")
    K = key_check([x for x in R if x[2]]); write("key_check.tsv", ["key_chrom", "key_hap", "Mb", "builds_wrong", "builds_seen", "names"], K)
    sus = [k for k in K if k[4] > 2 and 2*k[3] > k[4]]
    if sus: print(f"# WARNING: {len(sus)} Mb of the key are on the other haplotype by every method in most builds: a phase switch of the key? See key_check.tsv, builds_wrong")


if __name__ == "__main__":
    main()
