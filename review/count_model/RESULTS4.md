# Count model, fourth round: the grouping faults found on WatsonsChoice, 292 and 17Q015

Run 2026-12-16 by Claude (Fable 5.2), the author of both scripts, on the grouping inputs of WatsonsChoice (primary and trial44), 292 and 17Q015 trial4 that the first agent copied to the HPC, and on the ten builds of [RESULTS2.md](RESULTS2.md). The third round's results ([RESULTS3.md](RESULTS3.md)) were reproduced exactly on all four before anything was changed. `order_count.py` is unchanged.

**The four new builds were used to find the faults and to measure the fixes**, so they no longer count as unseen.

## The merge of chr8 and chr9 on WatsonsChoice

**Cause.** The background between chromosomes is learned from chains in different sets. Early in the fit chr3 was in two sets, so its own contact was learned as background, and its two parts looked like strangers: 1.16 times that background, against 3.5 times one fitted without them. Chr8 and chr9 showed 1.24. With ten sets for nine chromosomes the script had to join a pair, and joined chr8 with chr9. The count was then nine, so nothing warned.

**Changes.**

1. When there are too many sets, each likely pair is judged on a background fitted without that pair.
2. Pairs are chosen by how strong their contact is (the ratio less two standard errors), not by its significance. Two whole chromosomes have about four times the contacts of two arms, so a slight excess between them used to come before a clear one between arms. **With change 1 alone, simulated cases that the previous version had right came out wrong**; with both, 38 of 40 are right where the arms' contact is the stronger (37 before).
3. A warning when two sets look like one chromosome. It fires on both wrong WatsonsChoice groupings (3.60 and 3.52) and on none of the 14 groupings below.

## Other changes

- **Identical copies.** `own_allele` left out chains that curators had placed. Where the copies differ by under 0.1% and the other haplotype lacks the sequence, the chain now goes there (`identical` in the margins). On 13 builds that is 167 chains, 21.8 Mb; curators left out 107 of them, put 38 on the same haplotype as this does, 19 on the other and 3 on another chromosome. On HG002 v2 the split between the haplotypes is even (44 and 42, with 92 left out). Identical copies can be swapped without changing the sequence, but the curators were more cautious than this is.
- **Satellite chains** of 500 kb or more that are left out are now listed (17Q015: 28, 35.8 Mb; 292: 16, 45.6 Mb). They are still not placed: their Hi-C does not separate the haplotypes (margins of 0.1 to 2.8 on the 12 largest of 17Q015).

## Grouping against the adopted builds

| Build | Sets recovered, before | Now | Wrong set, before | Now |
|---|---|---|---|---|
| **WatsonsChoice primary** | 6 of 9 | **9 of 9** | 76.7 Mb | **0.0 Mb** |
| **WatsonsChoice trial44** | 6 of 9 | **9 of 9** | 76.7 | **0.0** |
| 17Q015 trial4 | 9 of 9 | 9 of 9 | 0.0 | 0.0 |
| 292 | 7 of 9 | 7 of 9 | 10.5 | 10.5 |
| 14Q044, IrPhSD_3252, IrPhSD_4153 | 9 of 9 | 9 of 9 | 0.0 | 0.0 |
| irma, IrPhSD_4346 | 9 of 9 | 9 of 9 | 0.4, 0.1 | 0.2, 0.1 |
| IrPhSD_3284 | 9 of 9 | 9 of 9 | 1.5 | 1.5 |
| IP21 | 7 of 9 | 7 of 9 | 4.4 | 4.4 |
| minneola | 8 of 9 | 8 of 9 | 5.3 | 6.0 |
| HG002 v1 | 22 of 24 | 22 of 24 | 66.2 | 66.2 |
| HG002 v2 | 23 of 23 | 23 of 23 | 2.2 | 2.2 |

- minneola is 0.7 Mb worse, from three chains now placed as `identical`.
- On 24 cases with known answers (public human Hi-C), sets and groups are as right as before in every one.
- Time is 1 to 3 s a build, and 205 s on HG002 v2 with its 13,643 chains.

## 292: two blocks whose alleles and Hi-C disagree

chain0036, 0046 and 0076 (9.9 Mb) have 2.05 times the typical Hi-C with the adopted chr8, and chain0043, 0044 and 0087 (9.3 Mb) 1.99 times with the adopted chr5. No other group is over 1.20 for either. Yet the two blocks are each other's alleles, over about 5.7 Mb. So the adopted grouping follows the Hi-C, and the script follows the alleles, puts both on chr8 and warns. One explanation is a segment that is on chr5 in one haplotype and on chr8 in the other. **That has not been tested.** It needs reads or graph links across the ends of each block.

## What is still open

- 292 and IP21 chain0043, above and in RESULTS3: an allele whose partner is on another chromosome, or is unassigned.
- Ordering: a link to a chain that Hi-C hardly sees can decide the choice between links (trial44 g10 and g18). It is flagged.
- No build has been taken through the later stages with these groups.
