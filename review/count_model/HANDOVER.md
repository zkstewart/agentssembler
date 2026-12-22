# Replacements for hic_order.py and hic_group.py: hand-over

Branch `count-model`, from 0.3.33 (38998e0). Written 2026-12-15, with second and third rounds on 2026-12-16, by Claude (Fable 5.2) for whoever runs the real builds. Everything measured in this file is from simulations and public human Hi-C. Results on real builds are in [RESULTS.md](RESULTS.md) (first round), [RESULTS2.md](RESULTS2.md) (ten builds and soy123), [RESULTS3.md](RESULTS3.md) (the builds only the first agent has) [RESULTS4.md](RESULTS4.md) (grouping as it is now, on 14 builds), [RESULTS5.md](RESULTS5.md) (a trial build of 14Q044) [RESULTS6.md](RESULTS6.md) (the faults that trial showed), [RESULTS7.md](RESULTS7.md) (its rebuild) and **[RESULTS8.md](RESULTS8.md) (overlaps written twice, and what to run next)**.

**Nothing changes until you ask for it.** Both scripts sit beside the current ones and are off by default. `settings.order_method: count` turns on `order_count.py`, and `settings.group_method: joint` turns on `group_joint.py`. Output files keep their names and columns, so every later stage runs unchanged.

**One part now runs for every build from ploidy 2.** Since [round 31](RESULTS31.md), stage 05 uses `group_joint.py` for a trial grouping that proposes breaks at D04 where a chain changes haplotype, and stage 04 breaks a join where reads show it. The groups themselves still come from the `group_method` you set. That page also answers the read-continuity handoff written after round 30.

## Second round (2026-12-16)

Your results ([RESULTS.md](RESULTS.md)) showed five faults. Each is changed in the scripts, and each has a test in `CountModel` that fails on the first version. It had not been tried on real data then; the third round below has done that. The two HG002 failures were reproduced here from public human Hi-C (IMR90), with chains the size of whole chromosomes for v1 and with few pairs per chain for v2.

| Fault you found | Cause | Change |
|---|---|---|
| Competing links chosen wrongly (5 of 6 ordering misses), and wrong junctions with high confidence | The choice was made before the search, on one junction. A short chain between two long ones fits both, so the false link that skips it can have more Hi-C | Every choice is tried, and the one whose best order of the whole group scores highest is used. A junction's confidence now counts the other choices |
| `link_left_out` 19 to 30 times a build | Every unused link was listed | Only the close calls (the order would lose under 10), each with that figure, and hand-made links |
| HG002 v2: 1 set of 23 | Most pairs of chains have no Hi-C, so the background came out as 0.001. Your diagnosis was right | Where the middle pair has too few to say, the background is the level at which as many pairs would be empty as are |
| HG002 v1: 17 sets of 23 | With few chains per chromosome the first guess of contact within a chromosome was set by the strongest pairs of *different* ones, and merging those confirmed it | With too few sets, the fit is repeated with that contact held above a floor, and used only where two floors in turn agree on more sets |
| HG002 v1: X unassigned | One small chain with an allele gave X two haplotypes | Alleles are counted by aligned bp, and a one-haplotype set's few alleles hold nobody apart |
| More allelic Mb inside one group than the adopted builds | **Not found.** My cases have 0 Mb of it, so I could not trace it here | A chain of which 40% or more aligns as an allele to longer chains of its own haplotype is now left out and named (`own_allele`). This treats the symptom |

`evaladopt.py` is changed too. It scored 21 of 21 for a grouping I made with 764 Mb unassigned and the haplotypes drawn at random. It now also gives the Mb left out and the Mb on the other haplotype, and an adopted set with none of its chains grouped counts as not recovered.

### Third round: tried on real builds

The author then ran the scripts on the ten builds that the HPC holds, and ordering on soy123 as well. That answered most of what this section used to ask, and showed eleven more faults, all changed since: [RESULTS2.md](RESULTS2.md) lists them.

The third round's runs on 17Q015, WatsonsChoice and 292 are done ([RESULTS3.md](RESULTS3.md)), and the grouping faults they showed are changed in the fourth ([RESULTS4.md](RESULTS4.md)).

The trial build of 14Q044 is done ([RESULTS5.md](RESULTS5.md)). It was rebuilt in round 7 ([RESULTS7.md](RESULTS7.md)), which showed a fault in `group_joint.py`: connectors in groups. The rebuild without them is done ([RESULTS8.md](RESULTS8.md), [RESULTS9.md](RESULTS9.md)). The joins of [RESULTS10.md](RESULTS10.md) are made in the trial ([RESULTS11.md](RESULTS11.md)) and checked ([RESULTS12.md](RESULTS12.md)). The default path was compared with `main` on the adopted build and gives the same assembly ([RESULTS13.md](RESULTS13.md)); the 60% rule for reads across gaps is withdrawn ([RESULTS14.md](RESULTS14.md)). Nothing is left to run before the user's D13.

Please send back `report.md`, `flags.tsv`, `junctions.tsv`, `order_count.log`, `group_joint.log`, `groups.margins.tsv` and the full `evaladopt.py` output.

### What the second round measured here

The scripts have changed since. On these cases the third round gives the same or a little better: IMR90 with 250 kb chains 95 and 97, and the 670-chain group 756 and 756, taking 11% longer than the second round on the same day.

Ordering, with false links added that compete with true ones (half to two thirds as many as the true ones). True neighbours found, two sets of false links each:

| Case | First version | Now | Time, first | Time, now |
|---|---|---|---|---|
| IMR90, 250 kb chains | 85, 86 of 101 | 95, 95 | 5, 5 s | 9, 14 s |
| IMR90, 500 kb chains | 333, 340 of 342 | 340, 338 | 31, 29 s | 73, 56 s |
| IMR90, 670 chains in one group, 220 kb | 725, 739 of 770 | 754, 756 | 66, 89 s | 155, 131 s |
| K562, 1 Mb chains | 344, 351 of 351 | 351, 351 | 20, 21 s | 22, 21 s |
| The same at a tenth of the pairs | 341, 347 of 351 | 346, 347 | 15, 15 s | 17, 15 s |
| IMR90, whole genome, 2.8 M pairs | 924, 927 of 929 | 927, 927 | 13, 14 s | 15, 16 s |

One case is worse: 340 to 338 of 342, on IMR90 with 500 kb chains, where a false link scores 0.1 better than the true one and is flagged as a close call.

With no competing links, the 30 simulated cases give exactly the orders of the first version. **High confidence is still not proof:** on the 670-chain case, 11 of 503 junctions with confidence over 30 are wrong (8 of 500 with the other set of false links).

Grouping (true sets found; Mb in a wrong set):

| Case | First version | Now |
|---|---|---|
| IMR90 as whole chromosomes and arms, 6 random cuts | 16 to 18 of 23; 451 to 773 Mb | 23 of 23; 0 Mb, all 6 |
| The same with a small allele on X, 3 cuts | one arm of X (37 to 70 Mb) unassigned in all 3 | all of X on one haplotype in all 3; the 100 kb allele itself is unassigned |
| Human-sized simulation, 5% and 2% of the pairs | 1 of 23 | 23 of 23; 0 and 0.2 Mb |
| IMR90, one X, 2,358 chains, 2% of the pairs | 1 of 23 | 23 of 23; 0 Mb, 26.5 Mb on the wrong haplotype |

The earlier grouping cases (the simulations, IMR90 and K562 at full depth, 4,604 chains) score the same as in the first round.

Still open:

- **Two whole chromosomes held together by one noisy pair.** In 3 of 8 runs (two made-up genomes of 16 whole chromosomes, each at four levels of uneven background), one wrong merge is left. The log says there are too few sets, and the lowest `weakest seam` names the right chains (held by 5 to 8, the correct sets by 15 or more). It is not cut automatically.
- **K562, 6 chromosomes:** still 5 sets, with chr9 split and 16 Mb unassigned, as before. Thinned to a fiftieth of its pairs, 72 Mb is in a wrong set, and IMR90's 6 chromosomes at a twentieth also have one wrong merge.

## What is different

**Ordering.** `hic_order.py` adds up the log-probability of the pairs it sees. It never charges an order for pairs that order predicts and the library does not show. So a chain with few pairs costs least when it is pushed out of the way, and the link and telomere bonuses, the two-stage search, the cross-check and stage 3's blindness test all work around that.

`order_count.py` scores pairs seen against pairs expected. The expected number comes from a distance decay and a visibility for each chain and each 50 kb, all learned from pairs within chains.

- Links are kept rigid, so there is no bonus to tune.
- Telomeres face out.
- Each junction gets a confidence: what the best other arrangement that breaks it would lose.
- Homologs propose an order only among those Hi-C cannot tell apart.

**Grouping.** `hic_group.py` merges clusters and then repairs the result. `group_joint.py` gives a grouping one score, the sum over chain pairs of the log-odds from Hi-C, alleles and links, and looks for the best one. Shared chains take part from the start. The rates and the between-chromosome background are fitted to the library, so there is no flatness gate, and the number of sets is a result.

## What was measured in the first round

All on one slow laptop (Ryzen 3500U, 8 threads). "Real contacts" are public human Hi-C (GSE63525) cut into artificial chains, so the true order and groups are known. IMR90 is a normal line. K562 is a leukaemia line with rearranged chromosomes, used as a stress test.

**Ordering, true neighbours found:**

| Case | hic_order.py | order_count.py |
|---|---|---|
| Simulated, control | 306 of 306 | 306 of 306 |
| Simulated, 30% of chains poorly visible | 259 of 301 | 299 of 301 |
| The same, without links | 220 of 301 | 299 of 301 |
| The same, visibility uneven along chains | 262 of 301 | 299 of 301 |
| The same, thin Hi-C | 270 of 316 | 311 of 316 |
| K562, 6 chromosomes, 3 Mb chains | 208 of 209 (131 s) | 209 of 209 (15 s) |
| K562, 4 chromosomes, 1 Mb chains | 351 of 351 (167 s) | 351 of 351 (22 s) |
| The same at a tenth of the pairs | 345 of 351 (33 s) | 347 of 351 (17 s) |
| IMR90, whole genome, 976 chains | not run | 949 of 953 (77 s) |
| The same, 2.8 M pairs | not run | 927 of 929 (15 s) |
| IMR90, 670 chains in one group | not run | 756 of 770 for the case (group: 58 s) |

**On ordinary real contacts the two orders are equally good, and the gain is speed.** The gain in accuracy shows only where some chains are poorly visible to Hi-C, and so far only in simulation. Your citrus builds have such chains; human Hi-C mapped to a finished reference has few. That is the main thing your data can settle.

**Grouping:**

| Case | hic_group.py | group_joint.py |
|---|---|---|
| Simulated, 42 genomes of 9 chromosomes, sharp to flat | all 9 sets in 38 of 42 | 42 of 42 |
| of those, the 12 flattest: Mb left unassigned, mean | 41 | 0 |
| Simulated, 25 genomes with realistic uneven contact | 22 of 25 | 25 of 25 |
| Simulated, 6 genomes, very uneven | 0 of 6 | 5 of 6 |
| Simulated, 12 genomes, very uneven and flat | 0 of 12 | 0 of 12 |
| IMR90, 6 chromosomes | 6 of 6 sets; 59 of 1,302 Mb on the wrong haplotype (18 s) | 6 of 6; 0 Mb (2 s) |
| K562, 6 chromosomes | chr22 merged into chr12, chr9 split (17 s) | 0 Mb in a wrong set, chr9 split, 16 Mb unassigned (2 s) |
| IMR90, whole genome, 1,910 chains | stopped, not finished | 23 of 23; 6 of 5,581 Mb on the wrong haplotype (24 s) |
| The same, one X, one chromosome collapsed, 2,358 chains | not finished after 50 min | 23 of 23; 8.5 of 5,276 Mb on the wrong haplotype, 24 Mb unassigned (44 s) |
| Simulated, human-sized, 4,604 chains | not finished after 15 min | 23 of 23 (54 s) |

The unfinished runs shared the machine with my other jobs. Every wrong haplotype call on IMR90 had a margin under 45, and calls over 100 were all right (1,872 of them).

**Whole stages 07 and 09**, the real stage scripts on an IMR90 case (6 chromosomes, two haplotypes, 412 chains, 11.4 M pairs):

| | Grouping | Ordering | Neighbours right |
|---|---|---|---|
| Current ordering, on the new groups | | 416 s | 410 of 415 |
| New ordering, on the new groups | 2 s | 24 s | 410 of 415 |

The five misses of each are beside the centromeres of chr8 and chr9, where the Hi-C is nearly blind. Both warn about them. All five of the new one have a confidence under 5 and are flagged. The current one moved a 2.7 Mb chain that Hi-C hardly sees from 40 Mb to the far end of chr9, with a low `position_llr` (17), and stage 3 listed that junction as contradicted by a homolog.

On the *current* script's groups, which had chr9 in three pieces, the current ordering agreed with the reference at 404 of 413 places and the new one at 398. So a wrong group can hurt the new ordering more. Of the 13 junctions where the two differed, nine of the new one's had a confidence under 3, and three were over 40.

## Where I expect trouble

- **Wrong groups.** See the last paragraph above.
- **Between-chromosome background.** The first version merged human chromosomes 16, 17, 19, 20 and 22, which lie together in the nucleus. No simulation had shown it. Now that pattern is fitted from chains in different sets. Plant nuclei have their own patterns, such as centromeres clustering and arms lying parallel (Rabl), and the new script has not seen one. Look for chains near centromeres in the wrong set.
- **Very noisy flat libraries.** In simulations with a spread of 35% between chain pairs, neither script finds all the chromosomes. The new one leaves pieces apart and says so. I think real libraries are far from this, but your flat ones are the test.
- **Alleles from mapping.** My allele tables are cleaner than a real `alleles.pairs.tsv`. Paralogs, homeologs and duplications count against a grouping only through their coverage and divergence.
- **Fixed numbers.** Grouping: `--alleleOdds 12`, `--linkOdds 3.5`, `--minMargin 3`, `--poolZ 5`, and two in `robust()` (1 pair in 1,000 is a stray contact, 3% of homolog pairs are mis-mapped). Ordering: `--tie 5`. I set them by reasoning and simulation, not on real builds. Do not tune one to fix a build before we have looked at why it failed.
- **False links.** A link outranks Hi-C and is never broken, as your evidence order says. A false link therefore stays, with a `link_against_hic` flag if Hi-C can see it, unless another link competes with it.
- **Ploidy above 2.** Grouping falls back to `hic_group.py` with a warning. Ordering has been tried on one or two haplotypes only.
- **Memory.** Grouping took 1.7 GB at 3,000 core chains, the most it uses as a core (`--maxCore`). Ordering needs about 1 GB for a group of 800 runs, for each such group running at once.

## Questions for you

1. Pairs between two shared copies count as one share in each haplotype (a half in a diploid). `hic_order.py` counts them fully and cross-checks at half. Is there a build where that choice decided an order?
2. Is there a correct build where a true link has almost no Hi-C across it? `link_against_hic` would be a false alarm there.
3. Which alarms did agents act on in practice, and which were noise? The flags are meant to be few: `few_pairs` raised 10 on the 23 scaffolds of the whole-genome IMR90 case, 9 of them at reference gaps of over 2 Mb.

## How to run it

On a finished build whose `12_broken/` and `12_shared/` files are still there:

```bash
python3 scripts/review/compare_models.py WORK OUT --threads 8
```

It writes only to `OUT` and needs a C compiler; `--only group` or `--only order` runs one half. `OUT/report.md` has a summary table for each, then every chain and junction where the new result differs from the search's and from your edited files, with its confidence and its place on the reference. `python3 scripts/review/evaladopt.py WORK OUT/groups` scores the grouping.

## If it holds up

Set the defaults to `joint` and `count`, then delete `hic_order.py`, `order_kernel.c`, `order_kernel.py`, `hic_calibrate.py`, `score_orders.py`, `review/order_crosscheck.py` and `review/run_contrib.py`, with the parts of stage 09 that run them, and the settings listed under `group_method` and `order_method` in [SETTINGS](../../docs/SETTINGS.md). `hic_group.py` has to stay until something replaces it above ploidy 2.

Tests: `python3 tests/test_units.py CountModel`.
