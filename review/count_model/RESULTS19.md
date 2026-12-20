# Count model, nineteenth round: a translocated segment followed its alleles, against its Hi-C

Written 2026-12-19 and 20 by Claude (Fable 5.2), the author of the scripts, after the implementor's second report on `joint-polyploid` (at 8ff4bfc). Their files are in the user's `diag/joint_polyploid/report/round2/`, not in this repository; I have read `REPORT.md` only. No version number is taken.

**Run on real builds since, and it failed:** on 13Q010 this check named nothing and changed nothing. [Round 20](RESULTS20.md) has what the implementor found, the check that replaces it, and that check's run on the 13 saved builds. The cost estimate below was also wrong: none was measurable.

**In short.**
- **The narrowed rule of round 18 holds on real builds.** At 8ff4bfc all 12 diploid builds give `main`'s groups byte for byte, in the same number of rounds, and the rule fires on none of 13 builds (implementor's run).
- **On 13Q010 (ploidy 3) the grouping undid the build's translocations.** 8 chains, 31.9 Mb, went to another set than the adopted one. All 8 have their alleles only in the new set, and all 8 have more Hi-C pairs with the adopted one. 7 lie inside the build's translocation calls. Hi-C comes before alignment to homologs, so this is a fault. In [round 18](RESULTS18.md) I named it as one of two possibilities; it is the one.
- **It is not only above ploidy 2.** On made-up diploids with a reciprocal exchange, `main`'s script gets 0 of 36 right, and with reads on the wrong copy it joins the two chromosomes into one set.
- **A check is added:** a stretch that lies on one chromosome and has its alleles on another is grouped by its Hi-C. On made-up genomes with an exchange, 106 of 120 are now right (14 before), and nothing is named in 42 without one.
- **Not shown: that it works on 13Q010,** or that the 12 diploid builds stay as they are. Nothing here ran on real data.
- **Not solved:** a chain that runs across the breakpoint (0 of 6 right, before and after), and a diploid with 20% of read ends on the wrong copy (4 of 12).

## Why alleles won

- **An allele pair is worth 12 or more,** and up to three times that for a long one. **A pair of chains is worth 6.9 by Hi-C at most,** so that one misjoined or repetitive chain cannot decide alone.
- **A long chain touches two or three others and has alleles with many.** In the implementor's split of the script's own score, chain0014 (16 Mb) scored 108.9 by its homologs and -9.4 by Hi-C where it was put, and +11.2 by Hi-C among its adopted chains.
- **Above ploidy 2 the alleles are on two haplotypes,** so the pull is double. That is why 13Q010 showed it first, and why 292's two blocks ([RESULTS4](RESULTS4.md)) showed the same at ploidy 2.
- **Reads on the wrong copy make it worse.** A displaced chain's reads fall partly on its alleles, which then show contact with its neighbours. Each chromosome then touches the other, and the two become one set.

## What changed

All in `group_joint.py`, in `displaced()` and where the pair scores are made.

- **Stretches.** Two chains touch if they lie on one haplotype beyond doubt: a pair worth 3 or more, with half as much Hi-C again as either has with an allele of the other, or a graph link. Chains that touch in turn are a stretch of one haplotype. This needs no grouping, so it also works where the grouping would have joined two chromosomes.
- **Parts.** The chains of a stretch have their alleles in other stretches. Alleles of shared chains are left out, since a shared chain is on the chain's own haplotype too. Where a stretch falls into two parts with alleles in different stretches, the smaller is displaced if all of this holds:
  - it touches the chains of the other parts themselves in two pairs or more, and scores 6 or more with them;
  - half its allele bp are in stretches of 1 Mb or more, or as large as itself;
  - those stretches and the ones holding the larger part's alleles share no chain and have no alleles with each other;
  - and they score -6 or less with each other as wholes. That tells different chromosomes from homologs, and from two pieces of one broken haplotype.
- **What follows for a displaced chain:**
  - its alleles count for no set, though they still keep it off their own haplotype;
  - showing the other haplotypes of its set less than homologs do counts for nothing, since they are not its homologs;
  - Hi-C between it and its alleles' stretches, and between its alleles and its own stretch, is ignored as Hi-C between alleles is.
- **What the log says:** a `# displaced:` line with the figures, a `# WARNING (D05)` for each, and a `# not displaced:` line for a part of 1 Mb or more that Hi-C holds to its neighbours and that failed one test, with the test. [D05](../../docs/decisions/D05_group_count.md) has the reading.
- **It is not a call.** The chain is grouped where its Hi-C is; whether it is a translocation is for D12, with reads or graph links across the junction.

**A false call, found by the round 15 genomes and fixed before this record.** In one of 32 (2x and 3x stretches, ploidy 3, seed 22) a first version named 29 Mb displaced where nothing was, and 5.8 Mb went to a wrong haplotype. One chance pair of chains on different chromosomes had joined two haplotypes into one stretch, through chains whose only alleles were collapsed chains. So the part must now touch the chains whose alleles are elsewhere directly, and alleles of shared chains do not count. One chance pair in 32 made-up genomes is a warning for real ones, where such pairs are many: the tests ask for two pairs and a score over all pairs, but they have met no real data.

Two versions before this one failed and are not in the code: one that compared single pairs of chains, which broke up under reads on the wrong copy, and one that looked for blocks in a finished grouping, which could not see two chromosomes already joined.

## What was run

Made-up genomes: [`translocation_cases.py`](results/round19/translocation_cases.py), 168 of them, each grouped by 8ff4bfc's script and by this one. One haplotype of each of two chromosomes exchange their ends; Hi-C follows where sequence is now, alleles where it came from. A haplotype belongs to the chromosome most of it came from. [The results](results/round19/translocation_cases.txt).

| Genomes | Right before | Right after |
|---|---|---|
| Exchange, chains end at the breakpoint: ploidy 2, 3, 4; 0-20% of read ends on the wrong copy; 3 to 20 Mb exchanged | 14 of 120 | 106 of 120 |
| Of those, ploidy 2 with 20% on the wrong copy | 0 of 12 | 4 of 12 |
| Exchange, chains run across the breakpoint | 0 of 6 | 0 of 6 |
| No exchange (controls) | 39 of 42 | 39 of 42 |

- **Displaced chains** (2,484 Mb in the 120): 826 Mb right before and 2,346 after; with their alleles 1,268 Mb before and 68 after; 50 Mb unassigned after.
- **The other chains** (59,184 Mb): 6,085 Mb in a wrong set or haplotype before, 381 after. Before, the two chromosomes were one set in most genomes with reads on the wrong copy.
- **Controls:** no chain is named displaced and no candidate is turned down in any of the 42. In round 16's 477 genomes, which have no exchange either, a candidate came up in 5 (6 candidates), mostly two chromosomes' haplotypes joined into one stretch by a chance pair. All 6 were turned down: 3 for touching in one pair, 2 by the score over all pairs, 1 because the alleles' stretches were not clearly apart. The 3 wrong ones are diploids with 20% on the wrong copy, wrong in the same way before and after. One control has a haplotype cut into chains of 0.3-1 Mb beside haplotypes in chains of 3-9 Mb.
- **Where it was right before** (3 Mb exchanged in chains of 1-3 Mb; homologs touching three times as much as other chromosomes) it still is.

Earlier cases, on the final code:

| Check | Result |
|---|---|
| [Round 16's 477 runs](results/round19/earlier_cases.txt), against 8ff4bfc | group files byte-identical in 477 of 477; no chain named displaced; a `# not displaced` line in 5 logs |
| Round 17's further cases and its control, against `main` | the same files as round 18 recorded, line for line |
| The 32 polyploid genomes of round 15 | 32 of 32 right, the same line for line as recorded |
| Unit tests, with the new `test_joint_translocation` | 148 run, OK, 1 skipped (no seqkit here) |

**Cost.** The check is made before every grouping. On 13,800 made-up chains it took 11 to 17 s and 2.4 GB above what was held already; HG002 v2 ran 5 rounds in 246 s, so expect a minute or two more there. Not timed on a real build.

## Not shown, and not solved

- **13Q010 has not been run.** Whether its chains form stretches as the made-up ones do is not known. The six chains of 0.3-3.8 Mb that moved together are the hard case: on a crude background only 3 or 4 of the 8 chains had the higher Hi-C ratio with the adopted set.
- **The 12 diploid builds have not been run with it.** They should be unchanged wherever no `# displaced:` line appears. 292 is the one to watch: its two blocks of [RESULTS4](RESULTS4.md) are this case, and the curator followed the Hi-C there.
- **A chain across the breakpoint** has alleles on both chromosomes itself, and joins them: 0 of 6 right. It is the same on `main` at ploidy 2. Not attempted.
- **A diploid with 20% of read ends on the wrong copy:** 4 of 12. The controls at that level are already wrong in 3 of 6.
- **The dosage calls** have still never run on real data: no saved build above ploidy 2 has shared chains.
