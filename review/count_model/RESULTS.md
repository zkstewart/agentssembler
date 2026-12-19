# Count model on the real builds: results

Run 2026-12-15 by Claude (Opus 5.5) from `count-model` at ecb2ca0, with `scripts/review/compare_models.py` and nothing changed in any build. Everything ran on a local workstation (16 threads) from the local copies of each build. Per-build files are in `results/`. Paths in them are shortened to `GENOMES/`.

- `order_*`: `report.md`, `flags.tsv`, `junctions.tsv`, `order_count.log`.
- `group_*`: `report.md`, `group_joint.log`.

**14Q044** was added later the same day, once the HPC gate listed it. Its stage 06 to 12 files (108 MB) were downloaded, and its `12_shared/telomeres.tsv` is a link to `16_validate/telomeres.chains.tsv`. Its results are in `results/14Q044/`.

**Not run:** 13Q010. It is ploidy 3, so `compare_models.py` skips the grouping.

## Ordering

Which workdir holds each hand-corrected order:

- **14Q044 chr4 and chr9:** `agentssembler_workdir`, the adopted build after the D13 swap. g06 = chr9_h1, g12 = chr9_h2, g13 = chr4_h2, g14 = chr4_h1.
- **17Q015 chr2:** `trial4_workdir`, g12 = chr2_h1 and g16 = chr2_h2.
- **WatsonsChoice g16 and chr3:** the primary build `agentssembler_workdir`, extracted from its archive. g16 = chr7_h2, g17 = chr3_h1, g18 = chr3_h2.
- **WatsonsChoice `agentssembler_trial44`:** run as well, because it has three more hand-edited orders. g02 = chr5_h1 (a D12 inversion), g12 = chr1_h2 (a stage 3 proposal), g18 = chr3_h2.

Each run took 6 to 42 s and under 400 MB, including 14Q044.

### The hand-edited orders

Junctions are compared on the chains that both orders place, so a chain the curator unplaced does not count as a difference.

| Build | Group | Edit | order_count.py | Which I believe |
|---|---|---|---|---|
| 14Q044 | g14 chr4_h1 | the user's block flip (chain0055..chain0115), then the chain0115/chain0118 swap | **Keeps the whole flipped block and the swap.** Differs only in turning chain0099, the 1.0 Mb chain at the telomeric end (chain0055-\|chain0099+, chain0099+\|chain0066+, confidence 0.8, both `uncertain`). Its Hi-C is 1.1 better, on 2 pairs where 3 were expected. | **The edit** for chain0099: 12 of 12 reference neighbours agree, against 10, and the Hi-C cannot tell. |
| 14Q044 | g13 chr4_h2 | the homolog block flip, and chain0118 added | **Same order.** The raw search was 3,412 below it. | Both agree. |
| 14Q044 | g06 chr9_h1 | chain0009+chain0096 block flipped to the homolog orientation (the user's request) | **Keeps the flipped block.** Differs only in turning chain0195 (0.11 Mb; confidence 1.7, `uncertain`) and chain0060 (3.1 Mb, aligned to reference chr4; confidence 7.2, 3 and 0 pairs where 2.3 and 2.4 were expected, not flagged). The whole group is 12 better in Hi-C. | **The edit** for chain0195: 6 of 6 reference neighbours agree, against 4. For chain0060 neither is supported: it has almost no Hi-C, and it may not belong on chr9. |
| 14Q044 | g12 chr9_h2 | none in the order (the D09 flip of g06 follows its homolog here) | Same as the build. | Both agree. |
| 17Q015 trial4 | g12 chr2_h1 | stage 3 move of block C | **Same order.** The new junctions have confidence 188. | Both agree. |
| 17Q015 trial4 | g16 chr2_h2 | flip of blocks A and DCB | **Same order.** Junction confidence 4.1, 17.8 and 0.2. | Both agree. |
| WatsonsChoice primary | g16 chr7_h2 | reverse block chain0103..chain0266 | **Same order.** | Both agree. |
| WatsonsChoice primary | g17 chr3_h1 | chain0094/chain0131 placement and others | **Same order.** | Both agree. |
| WatsonsChoice primary | g01 chr5_h2 | chain0205..chain0520 order | Keeps both junctions the edit made. Differs only at chain0295, which the edit did not touch (confidence 0.3, flagged `uncertain`). | New at chain0295, weakly: 48 against 46 of 51 neighbours agree with the reference. |
| WatsonsChoice primary | g18 chr3_h2 | chain0094 reversed | **Differs.** It keeps the search's orientation (chain0131+\|chain0094-, confidence 7.6) but flags it `homolog_against` (31 pairs of 115 expected) and `few_pairs` at chain0494. | **The edit.** A graph path, a homolog and the 0.3.10 Hi-C (+186 without chain0494) support it. The new one finds the place but not the answer. |
| WatsonsChoice trial44 | g02 chr5_h1 | D12 inversion of ranks 36-42 | **Same at all 3 junctions the edit made** (confidence 185, 7.5 and 7.5). It also moves chain0570 from 1.3-4.0 Mb to beside chain0344/chain0379 at 11.8 Mb. That honours the link chain0344+\|chain0570+, with confidence 1,587 and 575. | Both agree on the edit. For chain0570, the new one: the link, the Hi-C and the reference all put it there, and its old place came from the search, not from the edit. |
| WatsonsChoice trial44 | g12 chr1_h2 | stage 3 proposal (moves chain0404 and chain0314) | **Differs at all 4 junctions the edit made.** | **The new one.** It is 1,781 better in Hi-C than the edit, which was itself 1,439 below the raw search. 17 of 20 neighbours agree with the reference, against 15 for the edit. chain0404 lands between chain0077 and chain0020b (reference 3.9, 5.3, 5.3 Mb), and chain0314 beside chain0268 and chain0359 (16.8, 16.3, 16.6 Mb). Its two weakest junctions have confidence 9.0 and 12.1. |
| WatsonsChoice trial44 | g18 chr3_h2 | chain0095 reversed, chain0502 unplaced | **Differs.** It puts chain0095 between chain0178 and chain0523 (confidence 1.0 and 2.7, both `uncertain`). It also scores 20 below the search's own order. | **The edit**, on the same kind of graph and homolog evidence as primary g18. |

14Q044's corrected orders are all found: the chr4 flip and swap in both haplotypes, and the chr9_h1 block flip. What differs there is the orientation of three small or foreign chains next to the edits, two of them flagged.

In the other builds, the new ordering gives the edit's order unaided in six of the nine edited groups. In the seventh (trial44 g12) I believe it over the edit. In the two chr3_h2 cases where it is wrong, it flags the place: once at confidence 7.6 with `homolog_against`, and once at confidence 1-3 with `uncertain`.

**Chains the curators unplaced.** These are chain0507, chain0457, chain0494 and chain0349 in the primary build, and chain0502, chain0463 and chain0350 in trial44. The new ordering places all seven, since it cannot unplace a chain. Every one sits at a junction of confidence 4.1 or less and is flagged `uncertain`, and five also have `few_pairs`.

### Its search misses, and why

On its own Hi-C objective, in six groups the order `order_count.py` returns scores below the search's (raw) order, with the same chains and the same number of links and telomeres facing out:

| Build | Group | Below raw by | Links used only by raw | Links used only by new | Reference neighbours, raw / new |
|---|---|---|---|---|---|
| 17Q015 trial4 | g15 | 184 | chain0116.g15-\|chain0131- | chain0110+\|chain0116.g15- | 5/5 / 3/5 |
| 17Q015 trial4 | g18 | 434 | chain0157.g18-\|chain0246+ | chain0096.g18+\|chain0157.g18- | 16/16 / 13/16 |
| WatsonsChoice trial44 | g01 | 860 | chain0422+\|chain0493- | chain0248-\|chain0422+ | 47/52 / 46/52 |
| WatsonsChoice trial44 | g10 | 258 | chain0249.g10-\|chain0364+ | chain0043-\|chain0249.g10- | 27/27 / 23/27 |
| WatsonsChoice trial44 | g18 | 20 | none | none | 51/54 / 50/54 |
| 14Q044 | g15 | 1,034 | chain0027+\|chain0174+ | chain0027+\|chain0037- | 8/10 / 7/10 |

**Five of the six are one cause:** two links compete for one chain end. `choose_links` picks one before the search, by hand links, then the count of links, then only the Hi-C across that one junction. The link left out is then never tried. In each of the five, the order built on the other link scores 184 to 1,034 higher on the whole group, and the reference agrees with it.

A fix that fits the design is to search each choice of a small tangle, which is at most 16 links and already enumerated in `choose_links`, and keep the best whole-group score. Another is to re-score the runs with the alternative link after the search. The fifth miss (20) is an ordinary local optimum.

`link_left_out` flags each of these, but it also flags 19 to 30 other places per build, so it does not single these out.

The other groups where the new order differs from an unedited raw order are mostly at junctions of confidence under 1 that carry `uncertain`:
- 17Q015 g04-g08;
- WatsonsChoice primary g04, g05, g10 and g12;
- trial44 g04, g05, g13 and g15.

Two are worth a look:
- **WatsonsChoice primary g04 (chr9_h1):** the new order is 1,894 better in Hi-C, but 27 of 30 neighbours agree with the reference against 30 of 30. The gain comes mostly from moving chain0083 and chain0055 (6.3 Mb, which align to reference chr5 or nowhere) from the end of the group to 13.4 Mb. It also takes the link chain0046\|chain0246 in place of chain0246\|chain0362 at 24.5 Mb, again a competing-link choice, where the reference sides with the raw order. The 24.5 Mb junctions have confidence 0.9 and are flagged. I believe the raw order at 24.5 Mb. Where chain0083 and chain0055 belong is a grouping question: they look foreign to chr9.
- **trial44 g13:** the new order beats raw on both counts, 459 in Hi-C and 16 against 13 of 16 reference neighbours.

## Grouping

`group_joint.py` took 0 to 7 s on each citrus build, 1 s on HG002 v1 and 225 s on HG002 v2 (13,643 chains, a 3,000-chain core).

Scores are against the adopted groups (`10_groups/final*`) with `scripts/review/evaladopt.py` (WORKDIR PREFIX, PREFIX being a grouping run's output prefix): adopted sets recovered, and Mb in a minority set. The 0.3.33 column is the current `hic_group.py` (on `main` and identical on `count-model`), run from the same stage 06 files with each build's settings.

| Build | hic_group.py 0.3.33 | group_joint.py | Warned? |
|---|---|---|---|
| IrPhSD_4153 | 8/9, 1.9 | **9/9, 0.0** | |
| irma | 9/9, 1.6 | **9/9, 0.2** | |
| IP21 | 7/9, 7.9 | 7/9, 4.4 | chain0043 not warned |
| IrPhSD_4346 | 7/9, 8.8 | 7/9, **28.3** | 2 of 3 chains warned |
| HG002 v2 | 23/23, 1.6 | **0/23**: 1 set | warned (1 set for 23) |
| minneola | 9/9, 0 | 9/9, 2.3 (10 sets) | yes |
| WatsonsChoice | 9/9, 0 | 9/9, 0 | |
| 292 | 9/9, 0 | **7/9, 10.8** | yes |
| 17Q015 | 9/9, 0 | 9/9, 0 | |
| IrPhSD_3284 | 9/9, 0 | 9/9, 1.5 | yes |
| IrPhSD_3252 | 9/9, 0 | 9/9, 0 | |
| HG002 v1 | 24/24, 0 | **14/22**, 779 (16 sets by the scorer) | warned (17 sets for 23) |
| 14Q044 | 9/9, 0 | 9/9, 0 | |
| 13Q010 (ploidy 3) | 9/9, 0 | not run | |

The first five are the ones `hic_group.py` gets wrong:
- `group_joint.py` fixes IrPhSD_4153 and nearly fixes irma.
- It is smaller in error on IP21, three times larger on IrPhSD_4346, and fails on HG002 v2.

Of the nine that `hic_group.py` gets right (with 14Q044), five get worse: 292, minneola, IrPhSD_3284 and both HG002 builds.

### Differences in set from the adopted grouping, and which I believe

- **292 (correct under 0.3.33, 7/9 here).** The adopted grouping keeps four chains in the chr8 set (c8): chain0036, chain0046, chain0076 and chain0097, 10.5 Mb, which align to reference chr5. The curator joined them there along TTT graph paths when breaking the chr5 hub (D15, and the `with:chain0046` edits in `group_edits.tsv`). `group_joint.py` puts them with chr5, which follows the alleles and the reference, and it warns on exactly this part: "c0: a part of 21.0 Mb is held to the rest by a score of only 11 (chain0036, chain0043, chain0044, chain0046, chain0076, chain0087)". **I believe the adopted grouping:** a translocation in one haplotype, followed by graph paths, is what Hi-C plus alleles would undo. The warning is right to point at it.
- **IrPhSD_4346 (7/9 both, minority 28.3 Mb against 8.8).** It moves chain0016 (11.8 Mb) and chain0020 (10.7 Mb) from the adopted c6 to c0, both warned, and chain0033 (5.7 Mb), not warned. There is no reference for this build. chain0033 is one of the three chains `hic_group.py` also gets wrong (FINAL_REVIEW). **I believe the adopted grouping:** it was curated against the alleles and the graph, and the new one's margins are low (7.7, 8.2 and 21.5).
- **IP21 (7/9 both, minority 4.4 Mb against 7.9).** The only chain on another chromosome is chain0043 (4.4 Mb, margin 19, no warning). It is one of the two chains `hic_group.py` also misplaces. chain0049, the other one, is now right. **I believe the adopted grouping** for chain0043. The new one has the smaller error.
- **minneola (9/9, but 10 sets and 19 groups, minority 2.3 Mb against 0).** chain0052 (2.3 Mb) goes from adopted c9 to c0, margin 5.0, warned. One extra small set also forms. **I believe the adopted grouping** (margin 5).
- **IrPhSD_3284 (9/9, minority 1.5 Mb against 0).** chain0052 (1.5 Mb) goes from c6 to c0, margin 7.8, warned. **I believe the adopted grouping.**
- **irma (minority 0.2 against 1.6), IrPhSD_4153 (9/9 at 0, against 8/9 at 1.9).** Both are better than 0.3.33. On IrPhSD_4153, the hardest flat build, every adopted set is recovered.
- **WatsonsChoice, 17Q015, IrPhSD_3252, 14Q044:** all sets recovered, as under 0.3.33. On 14Q044 it leaves 11.7 Mb unassigned against the adopted 20.7, with allelic Mb inside one group 9.8 against 7.0.

Every set error on the citrus builds carries a warning naming the chain, apart from IrPhSD_4346 chain0033 and IP21 chain0043. Those two are also the hardest cases for `hic_group.py`.

**Haplotypes.** Measured as allelic Mb placed inside one group, which should be 0, `group_joint.py` is worse than the adopted grouping on every citrus build:

| Build | Adopted (Mb) | group_joint.py (Mb) |
|---|---|---|
| minneola | 0.1 | 6.4 |
| irma | 0.8 | 4.0 |
| IrPhSD_4346 | 0.7 | 3.7 |
| IP21 | 4.5 | 7.8 |
| IrPhSD_3252 | 0.3 | 1.4 |
| 292 | 8.3 | 11.4 |

Some of it may come with placing more: on minneola, irma, IP21 and IrPhSD_4346 it leaves 33 to 60 Mb fewer unassigned than the adopted grouping. On 292 and IrPhSD_3252 it places less and is still worse. The "other haplotype" Mb in each report (up to 28 Mb on IrPhSD_4346 and 18.6 Mb on IP21) needs checking against the scaffolds' phasing before either side is believed.

### HG002: both fail

- **HG002 v2: one set of two groups for 23 chromosomes.** This is the first background guess: `th` = 0.001, the clamp. With 3,000 core chains from a fragmented assembly, `least = min(20, quantile(e, 0.9))` falls to 0.50 expected pairs. Then 62% of the pairs it uses have no Hi-C at all, the 47.8% quantile of seen over expected is 0, and every chain pair looks like contact within a chromosome. The later rounds re-fit the background only from chains in different sets, and there is only one set, so it never recovers. Only 10,032 core pairs have an expected count of 20 or more. A floor on `least`, or a pooled ratio (sum seen over sum expected) in place of a quantile of per-pair ratios, would avoid the zero quantile. I have not tried either, as the hand-over asks.
- **HG002 v1: 17 sets and 33 groups** (14 of 22 adopted sets recovered, 285 Mb unassigned). The adopted grouping, like 0.3.33's, is 24/24. Here the background fits normally (0.99 of the balanced expectation, but the top 5% of chain pairs are only 1.70 x background), so this library looks flat to the model. Its warnings name five parts of 28 to 121 Mb held by scores of 5 to 24, the merges that make 17 sets.

Both builds are our own; no other HG002 assembly was consulted.

## Answers to the hand-over's questions, where these runs bear on them

1. **Shared copies:** not tested. I did not rerun any group with the shared-pair weight changed.
2. **True links with almost no Hi-C:** `link_against_hic` fired 8 times over the three ordering runs (2 or 3 each). All eight junctions are kept in the curated orders. One is certainly a true link: trial44 g10 chain0310+\|chain0310b.g10+, the two pieces of one broken chain, with 0 pairs where 14 were expected. So that one is a false alarm. The other seven show 2 to 13 pairs where 17 to 52 were expected. I have not checked them against the reads.
3. **Which alarms were acted on:** the curators acted at the places that now carry `homolog_against`, `few_pairs` and `uncertain` (the unplaced chains and the chr3_h2 reversals). `link_left_out` (19-30 per build) and `uncertain` (13-23 per build) are too many to read one by one.
