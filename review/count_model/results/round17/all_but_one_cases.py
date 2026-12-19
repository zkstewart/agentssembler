#!/usr/bin/env python3
'''group_joint.py on made-up genomes with most chromosomes as single chains of both haplotypes: the further cases of RESULTS17.md, run by
main's script and by this one. Scored as in round 16 (results/round16/whole_chain_cases.py, whose cases are run again for round 17 too).
Usage: all_but_one_cases.py OLD_SCRIPT [processes]     OLD_SCRIPT: git show main:scripts/group_joint.py > old.py   (about 3 minutes on 4)'''
import collections, multiprocessing, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../round16")); import whole_chain_cases as wc
CASES = [(f"{k} of {ch} chromosomes as one chain of both haplotypes" + (", the rest in chains of 1-3 Mb" if kw else ""), 2, ch, dict(seed=s, collapsed=wc.whole(range(k)), **kw))
         for ch, k, kw in ((2, 1, {}), (3, 2, {}), (4, 3, {}), (6, 5, {}), (9, 8, {}), (12, 11, {}), (6, 5, dict(cmin=1e6, cmax=3e6)), (6, 4, {}), (9, 7, {}), (12, 9, {})) for s in (7, 11, 12, 13, 14, 15)]
if __name__ == "__main__":
    OLD = os.path.abspath(sys.argv[1]); res = collections.defaultdict(list)
    with multiprocessing.Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.imap(wc.one, [(OLD,) + c for c in CASES]): res[r[0]].append(r)
    for tag in dict.fromkeys(c[0] for c in CASES):
        v = res[tag]; f = lambda k: f"{sum(r[k][0] for r in v)}/{len(v)} right; {sum(r[k][1] for r in v)} sets of two chromosomes; {sum(r[k][2] for r in v):.1f} Mb wrong haplotype; {sum(r[k][3] for r in v):.1f} Mb unassigned"
        print(f"{tag}\n     before: {f(2)}\n     after:  {f(3)}")
