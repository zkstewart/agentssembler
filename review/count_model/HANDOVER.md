# Replacements for hic_order.py and hic_group.py: hand-over

Branch `count-model`, from 0.3.33 (38998e0). Written 2026-12-15 by Claude (Fable 5.2) for whoever runs the real builds. No data from any of your genomes was used: everything below is from simulations and public human Hi-C. What is needed now is your results.

**Nothing changes until you ask for it.** Both scripts sit beside the current ones and are off by default. `settings.order_method: count` turns on `order_count.py`, and `settings.group_method: joint` turns on `group_joint.py`. Output files keep their names and columns, so every later stage runs unchanged.

## What to run

On a finished build whose `12_broken/` and `12_shared/` files are still there:

```bash
python3 scripts/review/compare_models.py WORK OUT --threads 8
```

It writes only to `OUT`, takes minutes, and needs a C compiler. `OUT/report.md` has a summary table for grouping and one for ordering, then every chain and junction where the new result differs from the search's and from your edited files, each with its confidence and its place on the reference.

Suggested order:

1. **Ordering: 14Q044, 17Q015, WatsonsChoice.** Each has an order that was corrected by hand: 14Q044 chr4 and chr9, 17Q015 chr2, WatsonsChoice g16 and chr3. Does `order_count.py` find the corrected order unaided, and if not, does it flag the place?
2. **Grouping: the 13 test builds**, with `--only group`. The five that `hic_group.py` got wrong matter most, then whether any of the eight correct ones gets worse. IrPhSD_4153 is the hardest: flat Hi-C, and chromosome 7 is 78% shared.
3. **Run time: HG002 and soy123.** HG002's 402-chain group took the current search 15 minutes.
4. If those look right, one build from stage 07 on with both settings, in a second work directory, compared with `agentssembler compare`.

**Please send back** `report.md`, `flags.tsv`, `junctions.tsv`, `group_joint.log` and `order_count.log` for each, and for every difference from an edited file, which of the two you believe and why. A build where the new one is wrong is worth more than one where it agrees.

## What is different

**Ordering.** `hic_order.py` adds up the log-probability of the pairs it sees. It never charges an order for pairs that order predicts and the library does not show. So a chain with few pairs costs least when it is pushed out of the way, and the link and telomere bonuses, the two-stage search, the cross-check and stage 3's blindness test all work around that.

`order_count.py` scores pairs seen against pairs expected. The expected number comes from a distance decay and a visibility for each chain and each 50 kb, all learned from pairs within chains.

- Links are kept rigid, so there is no bonus to tune.
- Telomeres face out.
- Each junction gets a confidence: what the best other arrangement that breaks it would lose.
- Homologs propose an order only among those Hi-C cannot tell apart.

**Grouping.** `hic_group.py` merges clusters and then repairs the result. `group_joint.py` gives a grouping one score, the sum over chain pairs of the log-odds from Hi-C, alleles and links, and looks for the best one. Shared chains take part from the start. The rates and the between-chromosome background are fitted to the library, so there is no flatness gate, and the number of sets is a result.

## What was measured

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
- **False links.** A link outranks Hi-C and is never broken, as your evidence order says. A false link therefore stays, with a `link_against_hic` flag if Hi-C can see it.
- **Ploidy above 2.** Grouping falls back to `hic_group.py` with a warning. Ordering has been tried on one or two haplotypes only.
- **Memory.** Grouping took 1.7 GB at 3,000 core chains, the most it uses as a core (`--maxCore`). Ordering needs about 1 GB for a group of 800 runs, for each such group running at once.

## Questions for you

1. Pairs between two shared copies count as one share in each haplotype (a half in a diploid). `hic_order.py` counts them fully and cross-checks at half. Is there a build where that choice decided an order?
2. Is there a correct build where a true link has almost no Hi-C across it? `link_against_hic` would be a false alarm there.
3. Which alarms did agents act on in practice, and which were noise? The flags are meant to be few: `few_pairs` raised 10 on the 23 scaffolds of the whole-genome IMR90 case, 9 of them at reference gaps of over 2 Mb.

## If it holds up

Set the defaults to `joint` and `count`, then delete `hic_order.py`, `order_kernel.c`, `order_kernel.py`, `hic_calibrate.py`, `score_orders.py`, `review/order_crosscheck.py` and `review/run_contrib.py`, with the parts of stage 09 that run them, and the settings listed under `group_method` and `order_method` in [SETTINGS](../../docs/SETTINGS.md). `hic_group.py` has to stay until something replaces it above ploidy 2.

Tests: `python3 tests/test_units.py CountModel`.
