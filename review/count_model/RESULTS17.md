# Count model, seventeenth round: most chromosomes as single chains

Written 2026-12-19 by Claude (Fable 5.2), the author of the scripts. Branch `joint-polyploid`, on top of [round 16](RESULTS16.md). No version number is taken.

**In short.**
- Round 16 left one case: with all chromosomes but one as single chains, those chains join each other in one set. That is fixed on made-up genomes: 25 of 25 such runs were wrong, and 24 are right now.
- **It acts only on a run that ends with too few sets.** A run with as many sets as `--chroms` is untouched: every result of round 16 that was right is the same, and the 108 ordinary genomes still keep the groups `main` gives them.
- **Made-up genomes only.** No real build has been run with rounds 15 to 17.

## Why the refit could not see it

Each whole-chromosome chain stands several times over the first background with every other. A few of them among many chains are put in wrong sets and corrected by the refit (round 16). Where they are most of the genome they join each other, and the only chains outside that set are the pieces of one chromosome. The background is then fitted between two sides, which cannot say which side is off. The fit agrees with itself and is wrong.

## What changed, all in `group_joint.py`

- **`own_level`: a level for each chain that needs no grouping.** For each chain, the chains it shows most are left out, up to 1.25 chromosomes' share of the genome by size, and the rest say what it shows by chance. Its own chromosome is among those left out. All chains are fitted together.
- **A second start.** With fewer sets than `--chroms` after the floors, the fit is begun once more from those levels. It is tried only if they differ from the first guess by 1.5 times or more for a fifth of the core, and not on sparse Hi-C.
- **It is used only if** it gives more sets, no more than `--chroms`, and puts no more alleles in different sets than before. The log says `fitted again from each chain's own level ... which is used` or `not used`.
- In a fit begun this way the contact rates are read again on each new background, not shifted.

## What was run

Each genome was grouped by `main`'s script and by this one. Scored as in round 16.

| Genomes | Runs | Right on `main` | Round 16 | Now |
|---|---|---|---|---|
| [Round 16's cases](results/round17/whole_chain_cases.txt): whole chromosomes as single chains | 107 | 0 | 84 | 106 |
| The same file: few long chains, none collapsed | 256 | 219 | 254 | 256 |
| The same file: ordinary genomes | 108 | 108 | 108 | 108 |
| [Further cases](results/round17/all_but_one_cases.txt): 1 of 2 up to 11 of 12 chromosomes as single chains, and 4 of 6, 7 of 9, 9 of 12 | 60 | 0 | not run | 60 |

- **Ordinary genomes:** 103 of 108 byte-identical to `main` and all 108 with the same chains together, as in round 16.
- **The one still wrong:** 3 chromosomes, two of them single chains, the third in chains of 1-3 Mb (1 of 4 seeds). It has 2 sets where `main` and round 16 had 1: the two single chains are together. The log warns of too few sets.
- **Above ploidy 2:** the 32 genomes of round 15 come out the same line for line, and the 60 further ones of round 16 have the same counts.
- **Unit tests:** 147 run, 1 skipped (it needs seqkit).

**A control: two chromosomes more asked for than the genome has** ([result](results/round17/too_many_asked.txt)). Then every run has "too few sets", and nothing may be cut to make more. In 64 runs no chromosome was put in two sets, before or after. On the 52 ordinary and few-chain genomes the new start was not tried at all. With 3 of 6 chromosomes as single chains it was tried 4 times and never used; with 5 of 6 it was used 4 times, rightly.

## A mistake of mine on the way

The first version took the new fit on its count of sets alone. On one genome it gave 3 sets for 3 chromosomes, with the two single chains in one set and the third chromosome's two haplotypes in two sets, every allele between them. The cause was rates left over from the starting background; the test on alleles is there so that no later fault of that kind is taken for a gain.

## What this does not show

- **Nothing about real data.** A real build with too few sets may now get this second fit, if a fifth of its core is off the first guess by 1.5 times. Whether any saved build is, I cannot tell here. `group_joint.log` says so in one line where it happens.
- **Time.** The level fit sorts every chain's pairs each round: under a second here, and 17 s on random counts for 3,000 chains, the most a core holds. The fit it starts then takes as long as any other.
- **Unequal chromosomes.** 1.25 chromosomes' share is enough for a chromosome up to 1.25 times the mean size. A chain on a larger one is read a little high. Not run.

## Wanted from the implementor

As in [round 16](RESULTS16.md): for each saved build, `scripts/review/compare_models.py WORK OUT --only group` on `main` and on this branch, and compare the groups. Also report any `group_joint.log` with the line `fitted again from each chain's own level`.
