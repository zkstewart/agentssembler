# Count model, sixteenth round: a chain that is a whole chromosome

Written 2026-12-19 by Claude (Fable 5.2), the author of the scripts. Branch `joint-polyploid`, on top of [round 15](RESULTS15.md). No version number is taken.

**In short.**
- Round 15 found that `main`'s `group_joint.py` puts a chain that is a whole collapsed chromosome into another chromosome's set. That is fixed, and it was wider than reported: **any chain alone in its set was left unassigned**, so a haploid assembly with one chain per chromosome came out with nothing grouped.
- **Made-up genomes only.** With one or more chromosomes as single chains: 0 of 107 right before, 84 of 107 after. With few, long chains and none collapsed: 219 of 256 before, 254 of 256 after ([cases](results/round16/whole_chain_cases.txt)).
- **Ordinary made-up genomes are unchanged:** 108 of 108 have the same chains together as on `main`, and 103 are byte-identical.
- **No real build has been run.** This changes the default path of `group_method: joint` at ploidy 2, so the saved builds must be replayed before it is merged (last section).
- **One case is not solved:** all chromosomes but one as single chains. They join each other in one set, as on `main`. It is warned.

## What was wrong

1. **The first background misreads a whole-chromosome chain.** The first guess of what two chains show each other by chance is a balance of each chain's total Hi-C to other chains. For most chains that total is mostly contact within their chromosome. For a chain that is a whole chromosome it is all background. So such a chain stood 5 to 10 times over the background with every other chain, and joined the largest set.
2. **The refit could not correct it.** The background is fitted again from chains in different sets, and that gives each chain its own level. But the grouping was not redone when the mean level had not moved, and one chain does not move the mean. With under 200 pairs of chains with enough Hi-C there was no refit at all, which is every assembly of few, long chains.
3. **A fit between two sides has no fixed scale.** With two sets (or three, with the pairs between two of them left out), any factor on one side with its inverse on the other fits the pairs between them equally well. Where the fit landed set what was expected within each side. On one made-up genome the levels within the two sets came out about fivefold apart (worked out from the ratios the script printed, not measured directly).
4. **A chain alone in its set had margin 0.** Its margin was measured against starting a set of its own, which is what it already was. So it was always under `--minMargin` and unassigned.

## What changed, all in `group_joint.py`

- **A chain off its level undoes the grouping.** If a chain with enough Hi-C to other sets (50 pairs expected) is at over twice or under half the level it was grouped at, the fit goes round again. The contact rates are then read again on the new background, each kind of pair by itself.
- **Few pairs because few chains.** With under 200 pairs, each chain's level is still fitted where at least half of all pairs between sets have enough Hi-C, or where a chain is off as above. Where pairs are many and few have enough Hi-C, the first guess is kept, as before.
- **Two sides.** The factors are taken as near 1 as they can be (`two_sides`, and three lines in `background`).
- **A chain alone in a set of a chromosome's size is kept**, whatever its margin. It joins nothing, so it claims nothing. Its margin is what it would lose in the nearest other set, and under 3 is a new D05 warning. Between two such chains that is common: one pair of chains says little.

## What was run

All on genomes from `CountModel.polygenome` in the unit tests: chromosomes of 30 Mb, Hi-C falling as 1/distance. Each genome was grouped by `main`'s script and by this one. Replay with [whole_chain_cases.py](results/round16/whole_chain_cases.py) (10 minutes on 4 processors). A run is right when it has as many sets as chromosomes, no set with two chromosomes, and under 2 Mb unassigned.

| Genomes | Runs | Right on `main` | Right here |
|---|---|---|---|
| A. One or two chromosomes as one chain of both haplotypes; 6 or 9 chromosomes | 40 | 0 | 40 |
| A. The same, 3 chromosomes | 16 | 0 | 8 |
| B. 1 to 9 chromosomes as such chains, not all but one | 27 | 0 | 27 |
| B. All but one as such chains | 15 | 0 | 0 |
| B. Ploidy 1, every chromosome one chain | 9 | 0 | 9 |
| B. Controls: ploidy 2 with every haplotype one chain; ploidy 1 in chains of 3-7 Mb | 6 | 6 | 6 |
| C. Few long chains (6 Mb and over), none collapsed, ploidy 2 | 192 | 189 | 192 |
| C. The same, ploidy 1 | 64 | 30 | 62 |
| D. Ordinary: chains of 0.5-25 Mb, collapsed stretches, sparse Hi-C, misplaced ends | 108 | 108 | 108 |

- **A, 3 chromosomes:** the 8 wrong are those with two of the three as single chains, which is "all but one".
- **C, ploidy 1:** the 2 still wrong have 7 chains for 6 chromosomes, which is "all but one" again. On `main` 34 were wrong: 7 sets held two chromosomes, and 8,072 Mb was unassigned.
- **C, groups:** chains in a group with chains of another haplotype or chromosome fell from 1,698 Mb to 708 Mb.
- **D:** every count is the same as on `main` (77.1 Mb on the wrong haplotype in both). 5 of 108 are not byte-identical; in those the same chains are together and margins differ.
- **Above ploidy 2:** the 32 genomes of [round 15](results/round15/polyploid_cases.txt) come out the same line for line. On 60 further ones (triploid and tetraploid; not in a replay script) every count is the same before and after.
- **Unit tests:** 147 run, 1 skipped (it needs seqkit). `test_joint_whole_chromosome_chain` is new, and each of its four genomes fails on the script as it was.

## Two mistakes of mine on the way

- **The first version changed ordinary genomes.** It regrouped once on every refitted background. Only 38 of 108 ordinary genomes stayed byte-identical, 9 were grouped differently, and haplotype errors rose from 137.5 to 163.2 Mb. It now acts only where a chain is clearly off its level.
- **The second version put 100 Mb on the wrong haplotype** in each of 4 genomes with two whole-chromosome chains among chains of 1-3 Mb (`main`: none, of 360 Mb). The rates were divided by one shift for all, taken over the pairs with enough Hi-C, and those were the whole chains' own. My first check of these cases counted sets only and did not see it; the replay script counts haplotypes too. Fixed by reading each kind of pair again.

## Not solved

**All chromosomes but one as single chains** (solved in [round 17](RESULTS17.md))**.** The single chains join each other in one set, at ploidy 1 and 2, here as on `main` (25 of 25 such runs wrong: 8 in A, 15 in B, 2 in C). Each is several times over the background with every other, the only chains outside the set are the pieces of one chromosome, and a fit between two sides cannot say which side is off. With every chromosome a single chain there is no such set, and the result is right. The log says `N chromosome sets for M chromosomes` and names a weak seam; [D05](../../docs/decisions/D05_group_count.md) says to split them by `edits/group_edits.tsv`. A first guess from each chain's own lower pairs would likely solve it, and would change the first round of every run.

**Found on the way, above ploidy 2.** In 1 of 12 triploids of 6 chromosomes, two pairs of allelic chains were exchanged between two haplotypes (22.4 of 540 Mb). Both pairs are named in D06 warnings (`turning it over together would lose only 0.0`). The same before and after this round.

## What a real diploid build could see

Four things can change a ploidy-2 result. None could be tested here: there is no real build on this machine.

1. A chain at over twice or under half its level when the fit would have stopped. The fit then goes on. The 21 saved logs of this script under `results/` all ran 2 rounds or more, so a stop after the first round changed none of them; a later round is not ruled out.
2. Under 200 pairs of chains with enough Hi-C between sets. In the saved logs the smallest core has 69 chains.
3. A background fitted between two sides: a round with two sets, or the check of two sets against a background fitted without them when there are three.
4. A chain alone in a set of a chromosome's size. It was unassigned, and is now a set.

**Wanted from the implementor,** for each saved build: `scripts/review/compare_models.py WORK OUT --only group` on `main` and on this branch, then compare `OUT/group/groups.tsv`, `groups.chroms.tsv`, `groups.shared.tsv` and the `# N rounds` line of `group_joint.log`. I expect the same groups. Any chain that moves is a finding, and so is a build where the number of rounds changes.

**Run, and I was wrong:** 3 of 12 builds changed, by the first rule under "What changed". It is narrowed in [round 18](RESULTS18.md).
