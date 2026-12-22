# Count model, eighteenth round: the "moved" rule changed real builds

Written 2026-12-19 by Claude (Fable 5.2), the author of the scripts, after the implementor's report on `joint-polyploid` at 61fbb3e. Their files are in the user's `diag/joint_polyploid/report/`, not in this repository; I have read `REPORT.md` only. No version number is taken.

**In short.**
- **I was wrong in [round 16](RESULTS16.md).** I wrote "I expect the same groups" for the saved diploid builds. On 3 of 12 they changed: WatsonsChoice (9 of 657 chains), human (2 of 833) and human_v2 (7 of 13,643, with 8 rounds for 5). The other 9 are byte-identical to `main`.
- **The cause is one rule of mine,** as the implementor showed by switching it off: a chain at over twice or under half the level it was grouped at undid the grouping. It was meant for a chain that is a whole chromosome. On real builds it fired on ordinary chains.
- **The rule is narrowed** to what it was for: a chain of a chromosome's size, at over twice its level. On made-up genomes every count is as in round 17.
- **Not shown: that the three builds are now as on `main`.** I have no real build here. The implementor's list of the chains that fired says it should hold for WatsonsChoice and human; for human_v2 I have seen 1 of 33.
- **The triploid ran.** 13Q010 gives 27 groups in 9 sets, and differs from the adopted groups on 67 chains. Which is right is open, and needs a direct test (below).
- **The dosage calls have still never run on real data:** no saved build above ploidy 2 has shared chains.

## Why the rule fired

Each chain's level starts at 1, so at the first refit "the level it was grouped at" is the first guess. My made-up genomes kept ordinary chains within 2.13 times of it, and I set the rule at 2 on that. Real builds do not: the implementor found chains at 0.11 to 2.5.
- **WatsonsChoice:** 6 chains of 0.12-1.97 Mb, at 0.39-0.50.
- **human:** 4 chains (84, 69, 1.5 and 0.9 Mb), at 0.21-0.44.
- **human_v2:** 33 chains. One of 0.60 Mb (chain003213) went 0.44, 2.55, 0.65, 2.55 as it changed set, so the rule fired every round and the fit never settled.

The lengths here were corrected on 2026-12-19: the implementor's first list named chains by the wrong index, and their second report gives the right ones. Counts, levels and the conclusion did not change.

A chain under its level was grouped on less contact than it has. That is no reason to distrust a set it did join. A whole-chromosome chain is the other case: grouped on contact it does not have.

## What changed

- **`group_joint.py`:** the rule now needs a chain of a fifth of a mean chromosome or more (all its haplotypes counted), with enough Hi-C to other sets, at over twice the level it was grouped at. Under half no longer counts.
- **`compare_models.py`:** my `--classDepth` line had come between an `if` and its `elif`, so every collapsed build at ploidy 1 or 2 was told its settings lacked `collapsed: true` (11 of 11, found by the implementor). The groups were not affected. Fixed.
- **`order_count.py`:** the log's last line counted 5 flags where `flags.tsv` had 12, since uncertain turns, links left out and junctions under `--tie` are written to the file only. The line now counts the file's rows. This is on `main` too.

## What was run

Made-up genomes, as in rounds 16 and 17, each grouped by `main`'s script and this one.

| Check | Result |
|---|---|
| [Round 16's cases](results/round18/whole_chain_cases.txt), 471 runs | every count as in round 17: 106 of 107, 256 of 256, 108 of 108 right |
| [Further cases](results/round18/all_but_one_cases.txt), 60 runs | 60 right, as in round 17 |
| [Two chromosomes too many asked for](results/round18/too_many_asked.txt), 64 runs | no chromosome cut, as in round 17 |
| The 32 polyploid genomes of round 15 | the same line for line |
| Unit tests | 147 run, 1 skipped (needs seqkit) |

**Where the narrowed rule still acts** ([this script against itself with the rule off](results/round18/with_and_without_the_rule.txt), the same 471 runs):
- **Ordinary genomes: nowhere.** All 108 are byte-identical with and without it, and so are the other 192 genomes of few long chains.
- **Whole-chromosome chains:** it changes the output in 64 of 107 runs: 95 are right without it, 106 with it.
- **Haploid, few long chains:** 2 of 64 change, all 64 right either way.

So most of rounds 16 and 17 does not rest on this rule. The implementor's test says the same from the other side: with the rule off, the three builds gave `main`'s files.

## 13Q010, the first real run above ploidy 2

From the implementor's report; I have not seen the files.
- **It ran:** 27 groups in 9 sets in 3 s. `order_count.py` at ploidy 3 agreed with `hic_order.py` on all 140 junctions.
- **Against the adopted groups** it recovers 6 of 9 sets (`hic_group.py`: 9 of 9), with 31.9 Mb in another set and 28.7 Mb left out.
- **Against the alleles and the reference it does better:** 34.0 Mb of alleles in different sets against 86.4 Mb for the adopted groups, and 41.2 Mb off its set's main reference chromosome against 79.1 Mb.
- **Neither settles it.** The adopted build has 7 translocation calls. A translocated chain has its Hi-C in one set and its alleles in another, and this script counts alleles as evidence for a set. On 292 it followed the alleles where the curator followed the Hi-C ([RESULTS4](RESULTS4.md)). At ploidy 3 a chain has alleles on two other haplotypes, so that pull is twice as strong. By the evidence order Hi-C comes before alignment to homologs. If the chains that moved are the translocated ones, the script is undoing real translocations, and the weight of alleles above ploidy 2 must change. If they are not, the adopted groups may hold errors. The test: for each chain that moved, its Hi-C to both sets.

## Not shown

- That any real build is unchanged by the branch as it now stands.
- Which grouping of 13Q010 is right.
- Anything about dosage on real data.
- Whether the regrouping the old rule did on WatsonsChoice was an improvement: it put a 1.3 Mb set that had joined nothing into c2 with margins of 150 to 232. That is a question for later, and not part of this branch.
