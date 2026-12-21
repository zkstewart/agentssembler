#!/usr/bin/env python3
"""Round 16's 477 made-up genomes (none has a translocation) through an older group_joint.py and this one: are the group files the same byte
for byte, and does the log name a displaced chain or turn a candidate down?

Usage: earlier_cases.py OLD_SCRIPT     OLD_SCRIPT: git show 8ff4bfc:scripts/group_joint.py > old.py   (about 15 minutes on 4)"""
import sys, os, tempfile, subprocess, multiprocessing, collections, filecmp, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../round16")); import whole_chain_cases as wc
NEW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../scripts/group_joint.py"); OLD = sys.argv[1] if len(sys.argv) > 1 else None
def one(case):
    old, tag, P, ch, kw = case
    with tempfile.TemporaryDirectory() as d:
        C = wc.T.polygenome(d, P, ch, **kw); sh = any(len(v[1]) > 1 for v in C.values()); logs = []
        for pre, script in (("o", old), ("n", NEW)):
            o = subprocess.run([sys.executable, script, f"{d}/links.tsv", f"{d}/alleles", f"{d}/fai", f"{d}/{pre}", "--chroms", str(ch), "--ploidy", str(P)] + (["--shared", f"{d}/shared"] if sh else []), capture_output=True, text=True, check=True); logs.append(o.stdout)
        files = os.path.isfile(f"{d}/o.tsv") and all(os.path.exists(f"{d}/n.{f}") and os.path.exists(f"{d}/o.{f}") and filecmp.cmp(f"{d}/n.{f}", f"{d}/o.{f}", shallow=False) for f in ("tsv", "chroms.tsv", "shared.tsv", "margins.tsv") if os.path.exists(f"{d}/o.{f}") or os.path.exists(f"{d}/n.{f}"))
        return tag, kw.get("seed"), files, [l[:300] for l in logs[1].split("\n") if "displaced" in l or "lies beside" in l]
if __name__ == "__main__":
    K = [(os.path.abspath(OLD),) + c for c in wc.CASES]
    with multiprocessing.Pool(int(os.environ.get("WORKERS", "4"))) as p: R = p.map(one, K)
    print(f"group files identical to the older script's, byte for byte, in {sum(r[2] for r in R)} of {len(R)} runs; a chain named displaced in {sum(any(l.startswith('# displaced') for l in r[3]) for r in R)}; a candidate turned down (a '# not displaced' line, the only change to the log) in {sum(any(l.startswith('# not displaced') for l in r[3]) for r in R)}\n")
    for r in R:
        if not r[2] or r[3]: print(f"{r[0][:60]}, seed {r[1]}: {'files same' if r[2] else 'FILES DIFFER'}", *r[3][:3], sep="\n    ")
