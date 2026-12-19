# Count model, fifteenth round: joint grouping above ploidy 2

Written 2026-12-19 by Claude (Fable 5.2), the author of the scripts. Branch `joint-polyploid`, from `main` at 0.3.37. No version number is taken: the unitig-cut branch holds 0.3.38.

**In short.**
- `group_joint.py` now runs at any ploidy. Until now it refused ploidy 3 and up, and stage 07 fell back to `hic_group.py`.
- **Ploidy 1 and 2 are unchanged.** On nine made-up genomes the groups, chromosome, shared and margin tables and the log are byte-identical to `main`'s.
- **Above ploidy 2 it has been run on made-up genomes only.** On 32 of them every group is one haplotype of one chromosome ([cases](results/round15/polyploid_cases.txt)). No real polyploid has been grouped with it. The script says so in a D05 warning on every such run.
- `order_count.py` needed no change: it has no ploidy limit. It has not been run above ploidy 2 either.

## What differs above ploidy 2

The score is the same sum over pairs of chains. Four things are new, all in `group_joint.py` (its header describes them):

1. **Matching haplotypes.** Two sets, or two parts of one, can be put together in as many ways as their haplotypes can be matched. Every matching is tried up to 6 haplotypes; above that the best is found greedily.
2. **The number of haplotypes in a set comes from its alleles, never from Hi-C.** Chains far apart on one haplotype touch about as much as homologs do. With two haplotypes, each named by the other's alleles, that does no harm. With a haplotype to spare, Hi-C would put the two ends of one haplotype on two. So a set has as many haplotypes as chains that are all alleles of each other are found together, over a tenth of its bp (`--hemiAllelic`), and a chain starts a new haplotype only with an allele on every one there is.
3. **Dosage.** A shared chain is in as many haplotypes as its depth says (`--classDepth`, `--hap`), from 2 up. Which ones: Hi-C and graph links to each haplotype's chains, and against a haplotype, its alleles of the shared chain. The calls go to `groups.dosage.tsv`, in `hic_group.py`'s format, which stage 08 already reads. A shared chain and its allele now hold each other in one set, where at ploidy 2 an allele of a shared chain speaks against it.
4. **Chains opposite a shared chain.** Such a chain has no allele among single-haplotype chains, so nothing names its haplotype. It is on none of the haplotypes that carry the shared chain, so the two are settled together (`by_shared` in `groups.margins.tsv`).

## What was run

All on genomes from `CountModel.polygenome` in the unit tests: 3 chromosomes of 30 Mb unless said, chains cut independently on each haplotype, Hi-C falling as 1/distance, a share of read ends moved to another haplotype at the same place. Replay with [polyploid_cases.py](results/round15/polyploid_cases.py) (3 minutes).

| Cases | Ploidy | Result |
|---|---|---|
| Plain, 7 | 3, 4, 6 | all groups right, nothing unassigned |
| Chains of 0.5-2 Mb, 3 | 3, 4 | the same |
| 15-30% of ends on another haplotype, 3 | 3, 4 | the same |
| A tenth of the Hi-C, 2 | 3, 4 | the same |
| 2x and 3x stretches, 6 seeds | 3 | groups right; 42 of 42 shared chains right or called `arbitrary` (2 arbitrary); 4 of 543 chains unassigned, all in one seed |
| 2x, 3x and 4x stretches, 4 seeds | 4 | groups right; 36 of 36 shared chains right or `arbitrary` (19 arbitrary); 5 of 458 chains unassigned |
| Two haplotypes collapsed along a whole chromosome, 4 | 3, 4 | groups right, also the third haplotype's (one group, not two) |
| 9 chromosomes, 543 and 1,152 chains | 3, 4 | groups right; the larger in under half a minute |

- **`arbitrary` is not counted as wrong, and some of those calls are wrong.** They are the stretches with no single-haplotype chain at all: two shared chains that are alleles of each other, and nothing beside them that Hi-C can use. The two are given different haplotypes, so they agree with each other, but which pair goes with which neighbours is a guess. D14 must settle those, from graph links where there are any.
- **One haplotype diverged from the others** (5% and 10%, against 0.3% between the others; triploid and tetraploid, 4 cases, run once and not in the replay script): all groups right.

## What this does not show

- **Nothing about real data.** The made-up Hi-C has no repeats, no misjoined chains, and reads misplaced only between alleles at the same place. Every threshold is the one set on diploids.
- **13Q010 is the one triploid build.** Its saved stage 06 outputs are enough to run the grouping: `compare_models.py` no longer skips ploidy 3, and passes the depth. That is the next test, with `evaladopt.py` against its adopted groups, and it is the implementor's to run.
- **No tetraploid build exists to test on.**
- **A haplotype present on part of a chromosome only.** With all three haplotypes distinct on under a tenth of a set's bp, the set gets two haplotypes, and the third's chains there are left out as `own_allele`. Not run.

## Found on the way, in `main`

**A chain that is a whole collapsed chromosome joins another chromosome's set.** At ploidy 2, with one chromosome's two haplotypes as a single 30 Mb shared chain, `main`'s script put it in the largest other set in 3 of 4 made-up genomes (set margin 6.9 to 13.8) and left it unassigned in the fourth. Such a chain has almost no contact outside itself, so its balanced expectation is too low and every other chain looks close to it. The background is fitted again after the first grouping, but the grouping is not redone when the rates have already settled. Cut into six chains, the same chromosome is grouped correctly. Not fixed in this round. **Fixed in [round 16](RESULTS16.md)**, which also found it wider than this: any chain alone in its set was left unassigned.

## Not done

- No run on a real build at any ploidy.
- `docs/RECORD.md` has no entry: there is no result on real data to record yet. `docs/TESTING.md` says what was and was not run.
- The unitig-cut branch adds `--cutLinks` to this script (commit 4942a68). The two branches touch nearby lines; whichever merges second must give the new shared-chain evidence (`evidence()`) the cut links' weight.
