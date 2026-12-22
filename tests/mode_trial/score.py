#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Rows of the mode trial's scoring sheet (SCORING.md), read from files and never typed.

score.py build WORK --genome G --level raw|guided|best --arm A|B|C [--agent NAME]
    one build. Raw: its stage 11 files. Otherwise the final files and the stage 15 report.
score.py key CLONE_OUT
    clone_key.py's output folder: Mb wrong by each method, and how much of it nothing had pointed at (silent). A wrong chain is pointed at when joint
    marks it review or unplaced (groups.decisions.tsv), or cluster names it in a `# WARNING` of its log, which is what the stage 07 report raises; its interim notes do not count. `adopted` has no such marks.
Rows go to standard output: genome, level, arm, agent, measure, value, source. A measure whose file is missing is written as NA, not left out.
'''
import argparse, collections, csv, glob, re
from pathlib import Path
EDITS = ("group_edits.tsv", "order_edits.tsv", "order_links.tsv", "accepted_tails.tsv", "fill_retry.tsv", "join_decisions.tsv", "flip.txt")   # made after the fork; names.tsv changes no layout


def rows(f): return [l.split("\t") for l in Path(f).read_text().splitlines() if l.strip() and l[0] != "#"] if f and Path(f).is_file() else []


def agp(f):
    """placed bp, gaps, contig N50, scaffolds: a contig runs from gap to gap"""
    n = collections.Counter(); C = []; gaps = 0; last = None
    for r in rows(f):
        if r[0] != last or r[4] in "NU": C.append(0)
        last = r[0]
        if r[4] in "NU": gaps += 1
        else: C[-1] += int(r[2])-int(r[1])+1; n[r[0]] += int(r[2])-int(r[1])+1
    C = sorted((c for c in C if c), reverse=True); half = sum(C)/2; acc = 0; n50 = 0
    for n50 in C:
        acc += n50
        if acc >= half: break
    return sum(n.values()), gaps, n50, len(n)


def bases(f):
    return sum(len(l.strip()) for l in open(f) if l[0] != ">") if f and Path(f).is_file() else None


def alarms(f):
    """bullets under a report's Alarms heading; None without the report"""
    if not Path(f).is_file(): return None
    m = re.search(r"^## Alarms\n(.*?)(?=^## |\Z)", Path(f).read_text(), re.M | re.S); return len(re.findall(r"^- ", m[1], re.M)) if m else 0


def build(w, raw):
    one = lambda *p: next((g for q in p for g in sorted(glob.glob(f"{w}/{q}"))), None); out = []
    def put(k, v, src): out.append((k, "NA" if v is None else v, Path(src).relative_to(w) if src and str(src).startswith(str(w)) else src or "missing"))
    a = one("13_scaffold/*.graph.agp") if raw else one("15_final_raw/*.final.agp", "15_final/*.final.agp"); u = one("13_scaffold/*.graph.unplaced.fasta") if raw else one("15_final_raw/*.final.unplaced.fasta", "15_final/*.final.unplaced.fasta")
    bp, gaps, n50, sc = agp(a) if a else (None,)*4; mb = lambda x: None if x is None else round(x/1e6, 2)
    for k, v in (("placed_Mb", mb(bp)), ("scaffolds", sc), ("gaps", gaps), ("contig_N50_Mb", mb(n50))): put(k, v, a)
    put("unplaced_Mb", mb(bases(u)), u)
    f = w/"12_shared/written_twice.tsv"; put("written_twice_kb", round(sum(int(r[3]) for r in rows(f))/1e3) if f.is_file() else None, f)
    if not raw:
        f = w/"reports/15_validate.md"; t = f.read_text() if f.is_file() else ""
        g = lambda p: (lambda m: int(m[1]) if m else None)(re.search(p, t))
        put("telomere_to_telomere", g(r"telomere to telomere (\d+) of"), f); put("gene_copies_short", g(r"Gene copies short of \d+ per gene, on any scaffold: (\d+) of"), f)
        T = [x for x in glob.glob(f"{w}/16_validate/compleasm/h*/*/full_table_busco_format.tsv") if re.search(r"/h\d+/", x)]; m = re.search(r"^ploidy:\s*(\d+)", (w/"config.yaml").read_text(), re.M) if (w/"config.yaml").is_file() else None
        n = collections.Counter(r[0] for x in T for r in rows(x) if r[1] in ("Complete", "Duplicated")); put("genes_over_ploidy", sum(v > int(m[1]) for v in n.values()) if n and m else None, w/"16_validate/compleasm")
    for f in EDITS: put(f"edits:{f}", len(rows(w/"edits"/f)), w/"edits"/f)
    A = [alarms(x) for x in sorted(glob.glob(f"{w}/reports/*.md")) if Path(x).name[:2] >= "07"]; put("alarms_from_stage_07", sum(A) if A else None, w/"reports")
    put("resets", len([x for x in glob.glob(f"{w}/archive/*") if Path(x).is_dir()]), w/"archive"); return out


def silent(o, name):
    """{method: chains something pointed at}"""
    log = o/name/"cluster.log"; named = set(re.findall(r"\bchain\d+[a-z]?(?:\.g\d+)?\b", "\n".join(l for l in log.read_text().splitlines() if "WARNING" in l))) if log.is_file() else set()
    return {"cluster": named, "joint": {r[0] for r in rows(o/name/"joint/groups.decisions.tsv") if r[4] != "accepted"}}


def key(o):
    S = list(csv.DictReader(open(o/"summary.tsv"), delimiter="\t")); C = list(csv.DictReader(open(o/"chains.tsv"), delimiter="\t"))
    for r in S:
        b, m = r["build"], r["method"]
        for k in ("wrong_set_Mb", "wrong_hap_Mb", "sv_wrong_Mb", "left_out_Mb", "right_Mb"): yield b, m, k, r[k], "summary.tsv"
        if m in ("cluster", "joint"):
            told = silent(o, b)[m]; bad = [c for c in C if c["build"] == b and c[m] in ("wrong_set", "wrong_hap", "sv_wrong")]
            yield b, m, "silent_wrong_Mb", f"{sum(float(c['Mb']) for c in bad if c['chain'] not in told):.1f}", "chains.tsv"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = p.add_subparsers(dest="what", required=True)
    b = s.add_parser("build"); b.add_argument("work", type=Path); b.add_argument("--genome", required=True); b.add_argument("--level", required=True, choices=("raw", "guided", "best")); b.add_argument("--arm", required=True, choices=("A", "B", "C")); b.add_argument("--agent", default=".")
    k = s.add_parser("key"); k.add_argument("out", type=Path); a = p.parse_args(); print("#genome", "level", "arm", "agent", "measure", "value", "source", sep="\t")
    if a.what == "build":
        for r in build(a.work.resolve(), a.level == "raw"): print(a.genome, a.level, a.arm, a.agent, *r, sep="\t")
    else:
        for g, m, *r in key(a.out): print(g, "raw", m, ".", *r, sep="\t")


if __name__ == "__main__":
    main()
