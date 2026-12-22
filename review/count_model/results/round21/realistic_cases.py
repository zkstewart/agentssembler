#!/usr/bin/env python3
'''Round 20's made-up genomes with an exchange (real_like_cases.py), at the share of read ends on the wrong copy that real builds show.
wrong_copy.py puts it at 0.1 to 0.6% on 12 citrus builds and 1.1% on HG002 v2, as an upper bound. The made-up genomes of rounds 15 to 20
had 0%, 10% or 20%, and group_joint.py fails at 10%. Here: 0.5%, 1%, 2% and 5%.

Usage: realistic_cases.py OLD_SCRIPT [processes]      (about 15 minutes on 4)'''
import collections, multiprocessing, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../round20")); import real_like_cases as rl
CASES = []
for mm in (0.005, 0.01, 0.02, 0.05):
    for pl in (3, 2):
        CASES += [(f"{mm:.1%} of read ends on the wrong copy, ploidy {pl}, 10 Mb exchanged, chains ending at the breakpoint", pl, 6, dict(seed=s, mismap=mm, **rl.REAL)) for s in rl.SEEDS]
        CASES += [(f"{mm:.1%} of read ends on the wrong copy, ploidy {pl}, 10 Mb exchanged, a chain runs 3 Mb past the breakpoint", pl, 6, dict(seed=s, mismap=mm, over=3e6, tmin=3e5, tmax=4e6, **rl.REAL)) for s in rl.SEEDS]
if __name__ == "__main__":
    OLD = os.path.abspath(sys.argv[1]); res = collections.defaultdict(list)
    with multiprocessing.Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.imap(rl.one, [(OLD,) + c for c in CASES]): res[r[0]].append(r)
    right = lambda v, k: sum(1 for r in v if r[k] is not None and set(r[k][1]) | set(r[k][2]) <= {"right", "unassigned"} and r[k][1].get("unassigned", 0) + r[k][2].get("unassigned", 0) < 0.02 * r[3] and r[k][0] == r[2])
    for tag in dict.fromkeys(c[0] for c in CASES): v = res[tag]; print(f"{tag}: right before {right(v, 4)}/{len(v)}, after {right(v, 5)}/{len(v)}; displaced chains named in {sum(1 for r in v if r[5] and any(l.startswith('# displaced') for l in r[5][3]))}", flush=True)
