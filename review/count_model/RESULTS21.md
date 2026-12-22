# Count model, twenty-first round: a yardstick from the builds' own calls, and what it showed

> **Later review.** See [round 22](RESULTS22.md) for a fresh comparison with an explicit baseline. The wrong-copy figures in this historical record are proxies without a guaranteed upper bound. Breakpoint reads and reads across a particular inter-chain join answer different questions. The single-pair and coverage tests alone do not explain the 292 placement.

Written 2026-12-21 by Claude (Fable 5.2), on the machine that holds the saved builds. The user asked for every step of [round 20](RESULTS20.md)'s list that needs no new genome. Five were taken up. The outputs are in the user's `diag/joint_polyploid/round7/`; the tables are in [`results/round21/`](results/round21/). No version number is taken.

**In short.**
- **A regression on the real builds is now one command,** [`real_builds.py`](real_builds.py): 14 adopted builds in about five minutes, at this code and any older one. It scores each grouping three ways, and the third is new: the chains inside the build's own translocation calls, which D12 graded on reads.
- **By that yardstick round 20 made 292 worse, and round 20 did not see it.** `main` has the 10.6 Mb at 292's t(5;8) with its scaffold; f96fa42 has it in another set. The score against the adopted groups had shown 0.5 Mb.
- **Reads on the wrong copy are 0.1 to 0.6% on 12 citrus builds and 1.1% on HG002 v2,** as upper bounds. The made-up genomes that fail have 10%. At 0.5% the made-up genomes with an exchange are all right (24 of 24), at 1% 23 of 24.
- **One change to the code:** an allele that nothing holds where it is no longer decides another chain's home. It changes no group on the 14 builds. A wider form of it broke two made-up diploids and was turned down.
- **A new report,** [`crossing_chains.py`](../../scripts/review/crossing_chains.py): chains whose alleles change set part of the way along. It lists 7 of the 10 graded calls that lie inside one chain.
- **Two places for two pairs of chains is still a trial.** With the change above it harms no build and helps one, and it still does not solve 292.

## 1. The harness

`real_builds.py BUILDS.tsv OUT [--code TAG=REPOSITORY ...]` runs `compare_models.py --only group` on every build of a list, at each code given and at this one, and says of each run:
- **the groups files against the first code's,** byte for byte;
- **`evaladopt.py`** against the adopted groups;
- **the build's translocation calls** (`16_validate/sv/sv_calls.tsv`, graded high or medium): the chains with half their span or more inside a call, and whether the grouping has them in the group most of the rest of that scaffold is in. A call that lies inside one chain is said to, and counts for nothing.

The list of builds is the user's and is not in the repository. The adopted groups were made with `hic_group.py` and the agent's edits, so the second score is not independent of Hi-C grouping. The third rests on D12, which asks for reads or graph links across a junction.

**The 14 adopted builds, `main` (47e43bc) and this code** ([table](results/round21/real_builds.summary.tsv), [per call](results/round21/real_builds.calls.tsv)):
- 12 of the 13 diploid builds give `main`'s groups byte for byte; 292 differs. 13Q010 has no `main` to compare (ploidy 3).
- 6 builds have graded translocation calls, 25 in all. 12 have chains inside them, 83.8 Mb; 10 lie inside one chain; 3 (IP21) are single points.

| Chains inside graded calls | In the scaffold's group | Other haplotype | Other set | Not grouped |
|---|---|---|---|---|
| 13Q010, 46.1 Mb (5 calls), this code | 45.9 | 0.0 | 0.0 | 0.2 |
| 292, 27.7 Mb (3 calls), `main` | 22.1 | 0.2 | 0.0 | 5.5 |
| 292, this code and f96fa42 | 16.7 | 0.0 | 10.6 | 0.4 |
| IrPhSD_3284, 2.3 Mb (1 call), `main` and this code | 0.0 | 0.0 | 1.9 | 0.4 |
| IrPhSD_4153, 7.7 Mb (3 calls), `main` and this code | 4.5 | 0.0 | 0.0 | 3.2 |

- **292 is a loss of round 20, by reads.** The 10.6 Mb is the block at chr08_h2 26.96-37.13, with 29 reads across its breakpoint. Round 20 gained chain0034 (5.06 Mb, at the t(4;8)) and lost this. [RESULTS20](RESULTS20.md) called 292 "not solved" and gave the two blocks as changing places; by the reads only one of the two places is wrong, and it is the one the code now has.
- **IrPhSD_3284 has the same fault on `main`:** chain0052 (1.51 Mb) at the t(5;9) on chr09_h1, with 29 reads across the breakpoint, is in another set. The log turns it down for touching in one pair.

## 2. A chain's home, and an allele that nothing holds

**The fault** ([round 20](RESULTS20.md), second addendum): a chain's home is the set its alleles are in, and a grouping can have put an allele in the wrong set. On IrPhSD_4346 a 5.7 Mb chain that touches no chain was put in the set of a 1 Mb segment it carries, and its homolog's 10.7 Mb chain then had most of its alleles "elsewhere".

**Tried first, and turned down:** leave out every allele that is in another set than most of its own alleles.
- On the 14 builds the groups are the same, and 5 namings go: the copy in place on 292, and 4 of the 5 chains named on HG002 v2 on 74 to 383 Hi-C pairs.
- On made-up genomes with an exchange and reads on the right copy it loses 2 of 72. In one, a diploid with a chain across the breakpoint, a chromosome comes out as two sets and 17.7 Mb of a haplotype that is in place is named. In a diploid the two copies of an exchanged segment are each other's only alleles: with both left out neither has a home.

**In the code:** an allele is left out if it is in another set than most of its own alleles **and no chain of that set touches it**. Nothing holds such a chain where it is, so it says nothing of where its alleles belong. One that touches a chain there still counts.

| Check | Result |
|---|---|
| The 14 adopted builds, against f96fa42 | groups byte-identical on 14; `# displaced:` lines the same on 13; HG002 v2 has 4 for 5; one `# not displaced:` line fewer on IP21 |
| Round 20's made-up genomes, against f96fa42 | the same line in all 15 cases: 36 of 36, 5 of 24, 30 of 30 |
| Round 19's made-up genomes, against f96fa42 | the same line in all 28 cases: 35 of 36, 17 of 60, 0 of 24, 1 of 6, 39 of 42 |
| Round 16's 477 runs, against f96fa42 | group files byte-identical in 477 of 477 |
| The 32 polyploid genomes of round 15; round 17's two sets | 32 of 32, the same line for line; the same files as round 18 recorded |
| Unit tests | 148 run, OK, 1 skipped (it needs minimap2 and seqkit); `test_joint_translocation` tests the rule directly |

**What it is for.** No build's groups change, so on its own it only spares HG002 v2 one warning. It is what makes "two places" safe (section 5).

## 3. Reads on the wrong copy

[`wrong_copy.py`](results/round21/wrong_copy.py) reads it from the pairs. Inside an aligned allele block, a pair with both ends on one chain within 50 kb is a pair as it should be; a pair with one end on each chain, at allelic places within 50 kb, is nearly always one haplotype's pair with an end on the other copy. If each end is misplaced with chance m, the second over the first is 2m / (1 - m).

| Build | m within 50 kb | Median over allele pairs of chains | Highest pair |
|---|---|---|---|
| minneola | 0.10% | 0.00% | 0.6% |
| 292, IrPhSD_4153 | 0.15%, 0.16% | 0.13%, 0.11% | 1.7%, 1.5% |
| 14Q044, 17Q015, IP21, IrPhSD_3252, IrPhSD_3284, IrPhSD_4346, irma | 0.19% to 0.23% | 0.09% to 0.33% | 0.7% to 1.6% |
| human | 0.28% | 0.08% | 0.8% |
| WatsonsChoice | 0.39% | 0.57% | 16.4% (one pair) |
| 13Q010 (ploidy 3) | 0.58% | 0.77% | 5.2% |
| human_v2 | 1.09% | 1.12% | 8.3% |

- **It is an upper bound:** contact between homologs counts as misplaced. At 50 to 500 kb the same sum gives 0.7 to 5.4%, which is what true contact between homologs does (one molecule's contact falls with distance, the homolog's does not) and misplacing does not.
- **Only uniquely mapped pairs are in it,** and those are what grouping reads. Ends that map to both copies alike are set aside at stage 09.
- **Round 20 gave a share of 0.02 to 0.21 from the log's "between homologs" figure,** and called it an upper bound. It was, by one to two orders.

**Made-up genomes at those levels** ([`realistic_cases.py`](results/round21/realistic_cases.py), [results](results/round21/realistic_cases.txt)): round 20's exchange genomes, 24 at each level, the same before and after this round's change.

| Read ends on the wrong copy | Right |
|---|---|
| 0.5% | 24 of 24 |
| 1% | 23 of 24 |
| 2% | 22 of 24 |
| 5% | 18 of 24 |
| 10% (round 20) | 5 of 24 |

So "two chromosomes become one set" is a failure of made-up genomes at 10 and 20%, and no build here is near it. It stays in the made-up sets as a stress, and is no longer a reason to hold the method back.

## 4. Chains that cross a breakpoint

`scripts/review/crossing_chains.py WORK PREFIX` takes each chain's aligned allele blocks in order along it, each with the set its partner chain is grouped in, and lists the chain if one cut divides them: the blocks before it in one set, those after it in another, 0.5 Mb or more on each side, 90% of the block bp in agreement.

- **Against the graded calls that lie inside one chain:** 7 of 10 are listed (13Q010's chain0023; IrPhSD_3284's three; IrPhSD_4153's one; 2 of IrPhSD_4346's 3). Not listed: 13Q010's chain0041, 292's chain0004, and IrPhSD_4346's 2.2 Mb segment that two chains share.
- **It also lists chains that run past a breakpoint by a little:** 13Q010's chain0003 (3.0 Mb), chain0048 and chain0075.
- **54 chains are listed on the 14 builds** ([list](results/round21/crossing_chains.txt)). What the other 44 are was not looked into. 10 are on HG002, most of them chains of 44 to 192 Mb with 0.7 to 1.5 Mb at one end whose alignments are to another chromosome's chains: most likely copies, not alleles.
- **It is a list to read, not a call.** D04 says whether a chain is two chains joined, D12 whether it is a translocation.

## 5. Two places for two pairs of chains: still a trial

[Round 20's addenda](RESULTS20.md) have the trial and why it harmed IrPhSD_4346. With this round's change to the home rule, on 13 adopted builds (HG002 v2 was not run again; [table](results/round21/two_places.txt)):

- **12 builds: the same groups.** 292, IP21 and IrPhSD_4153 have 1, 1 and 2 more chains named, each adopted with the chains it lies beside.
- **IrPhSD_4346: better.** Left out 16.5 to 12.3 Mb, other haplotype 1.4 to 0.0 Mb, 9 of 9 adopted sets as before. The chain in place is no longer named.
- **292 and IrPhSD_3284 are not solved by it.** 292's block touches chain0005 in 22 places and then fails the second test, with 4.76 of its 9.90 Mb in chains that touch.

**Why it is not in the code.**
- It needs Hi-C by window, which no stage writes, and the made-up genomes have no positions, so no regression set can run with it.
- It has shown one build better and none solved. The fault that matters, a block against reads on 292 and on IrPhSD_3284, is behind the second test, and one block that fails it by 0.02 is not ground to change it.

The trial copy, the window counter and the profiles are in [`results/round21/`](results/round21/) (`make_trial.py`, `windows.py`, `profile.py`, `make_dbg.py`).

## Not shown, and not solved

- **292's block at the t(5;8), 10.6 Mb, and IrPhSD_3284's chain0052, 1.5 Mb,** are in another set than their scaffold, against reads. They are the two cases to judge any next change by, and `real_builds.py` now shows them in one line each.
- **The second test** (half a block's bp in chains that touch) is what stops 292 once two places are counted. A block of several chains hung on one end can only touch at that end.
- **A naming still switches off the alleles that would correct a misplaced allele.** This round closes the case found; the general one stands.
- **Above ploidy 2:** one triploid, no shared chains, the dosage calls never run on real data. The guides still say `cluster`.
- **Not run:** HG002 v2 under the trial with this round's change; a build made from any of these groups.
