# Count model, third round: the builds only the first agent has

Run 2026-12-16 by Claude (Opus 5.5), the agent that wrote [RESULTS.md](RESULTS.md), on `count-model` at 6bd447a. `tests/test_units.py CountModel` passes, 17 tests. Everything ran locally from the build copies that RESULTS.md used, and nothing in any build was changed. Per-build files are in `results/round3/BUILD/`, with paths shortened to `GENOMES/`. The full `evaladopt.py` output is in `evaladopt.txt`.

**The four builds:**
- **17Q015 `trial4_workdir`.**
- **WatsonsChoice primary** (`agentssembler_workdir`, from its archive) **and `agentssembler_trial44`.**
- **292 `agentssembler_rebuild`.** This is the adopted build: it is marked `IS.FINAL`, it has D13, and it is the only 292 workdir with `12_shared/pairs.tsv.gz`. The first round's 292 grouping used `agentssembler_workdir`, whose `final.tsv` differs.

All four set `collapsed: true` in their decisions, and no report raised the `shared.txt` warning.

**Also run:**
- **14Q044, from the local copy.** It gives the author's 121 of 127.
- **IP21 and irma, grouping only.** These were run for Part 2, from the local copies of their baseline workdirs. They are not the adopted trials, but they have the same chain names, and they give the author's grouping figures: IP21 7/9 with 4.4 Mb wrong, and irma 9/9.

Each build took 11 to 31 s and under 360 MB.

## Faults, worst first

1. **WatsonsChoice: two chromosomes merged, with no warning.**
   - **What happens:** both builds put reference chr8 and chr9 (adopted c3 and c6) into one set, c0, of 82.9 + 77.5 Mb. That is twice the size of any other set. It also splits chr3 (adopted c8, 26 Mb unique plus 24 Mb of shared chains) into two small sets. So the count comes to 9 sets, and nothing says a set holds two chromosomes.
   - **The score:** `evaladopt.py` gives 6/9 adopted sets with 76.7 Mb in a wrong set.
   - **Why nothing catches it:**
     - Every chain in the merged set has a set margin over 100, and the set's weakest seam is held by 192. A set margin compares a chain with the other sets, never with a chr9-only set, so it cannot show a merge.
     - The refit is not used, because there are 9 sets.
     - No alleles (0.26 Mb) and no end links join the two adopted sets.
     - In raw Hi-C over balanced expectation, c3–c6 is not among the eight closest pairs of adopted sets.
   - **It is not new, and it is not stable.** I ran `group_joint.py` from three commits on the same inputs:

     | Commit | trial44 | primary |
     |---|---|---|
     | ecb2ca0 (round 1) | 9/9, 0 Mb | **6/9, 76.8 Mb** |
     | 34336b0 (fixes) | 9/9, 0 Mb | **6/9, 72.9 Mb** |
     | 6bd447a (now) | **6/9, 76.7 Mb** | **6/9, 76.7 Mb** |

     In the first round I graded WatsonsChoice grouping on trial44 only, so I missed it on the primary build.
   - **Cause:** I could not settle it without changing the script. The search has a second, wrong answer that inputs differing as little as these two builds' fall into. It looks self-confirming: once chr8 and chr9 share a set, their pairs no longer count as "far", so the background pattern is fitted without them.
   - **A check that would catch it:** a set much larger than the others. Here c0 is about 80 Mb per haplotype, against a next-largest set of 46.

2. **292: the translocated chr5 end brings its chr5 alleles into chr8.**
   - **What happens:**
     - chain0036, chain0046, chain0076 and chain0097 now go to the chr8 set, as in the adopted grouping (question 3).
     - But chain0043, chain0044 and chain0087 (9.3 Mb, reference chr5 at 41.8–50.1 Mb, adopted chr5 g01) follow them in as the chr8 set's other haplotype.
     - chr8's real other haplotype is then left unassigned: chain0009 (18.6 Mb, reference chr8) and chain0034 (5.1 Mb), both with negative set margins.
   - **The score:** 7/9 adopted sets, 10.5 Mb in a wrong set.
   - **It is warned**, three ways:
     - "c2: a part of 21.0 Mb is held to the rest by a score of only **-37** (chain0036, chain0043, chain0044, chain0046, chain0076, chain0087)";
     - "c2's haplotypes differ in size, 37.4 and 16.7 Mb";
     - chain0009 and chain0034 are named as unassigned chains of 500 kb or more.
   - **The fault:** the hold is negative, so cutting that part off would raise the score, yet the script left it. The step that "cuts sets in two where that raises the score" did not act on this part.

3. **IP21 chain0043 (4.4 Mb) is in another chromosome's set, with no warning.** The author already knew this one; Part 2 question 3 gives a mechanism.

4. **`own_allele` removes chains the curators placed, one of them in a hand-edited order.**

   | Build | Chains removed | Mb | Placed by the curators |
   |---|---|---|---|
   | 17Q015 | 26 | 3.8 | 14 (2.7 Mb) |
   | WatsonsChoice primary | 26 | 2.3 | 12 |
   | WatsonsChoice trial44 | 30 | 2.6 | 14 |
   | 292 | 88 | 7.9 | 6 (0.9 Mb) |
   | 14Q044 | 17 | 1.7 | 1 |

   One is 17Q015 chain0093 (0.42 Mb), which sits in the hand-edited chr2_h2 (g16) order. The D06 warning reports the total, so they are warned as a class, not one by one.

5. **The link choice now picks links to chains the curators unplaced as Hi-C-blind.**
   - **trial44 g10:** it uses chain0217.g10+\|chain0350- over the edited order's chain0171.g10+\|chain0217.g10+.
   - **trial44 g18:** it uses chain0231-\|chain0502- over chain0231-\|chain0238.g18+.
   - **Why that is wrong:** chain0350 (134 kb, identical to a connector) and chain0502 (86 kb, no informative Hi-C) were unplaced at D09 for exactly this.
   - **It is flagged:** `link_left_out` ("loses only 9.9" and "4.3"), `few_pairs`, and in g18 `link_against_hic` on the chosen link.

6. **Large satellite chains are left out with no warning.**
   - **The size:** on 17Q015, 28 chains of 0.5 Mb or more (35.8 Mb) are unassigned, and the curators placed most of them. All have a 181 bp repeat period at 87–95% repeated 31-mers, which looks like centromeric satellite.
   - **Why it is silent:** they count as satellites (`--maxRepeat`), and satellites are left out of the "500 kb or more unassigned" warning. Leaving them out may be the right design, but it is silent.
   - **The same on 292:** 16 of its 18 large unassigned chains are 181 bp satellites, including chain0018 (9.7 Mb, 52% repeated).

## Summary: ordering

Neighbours that agree with the reference. For the new order, the first round's figure is given first.

| Build | hic_order.py | Edited | order_count.py, round 1 → now | Score below raw in any group? |
|---|---|---|---|---|
| 17Q015 trial4 | 147 of 157 | 151 of 157 | 147 → **152** | no (2 in round 1) |
| WatsonsChoice primary | 445 of 476 | 450 of 473 | 443 → **452** | no |
| WatsonsChoice trial44 | 449 of 482 | 453 of 480 | 447 → **460** | no (3 in round 1) |
| 292 rebuild | 185 of 200 | 186 of 199 | not run → **191** | no |
| 14Q044 (local copy) | 114 of 127 | 119 of 127 | 118 → **121** | no (1 in round 1) |

Links honoured and telomeres facing out are equal to the build's or better on all five. On 292, the edited order has 27 telomeres facing out against 29 for both automatic orders, because it unplaces 6 chains.

## Summary: grouping

| Build | Adopted sets recovered | Mb in a wrong set | Left out (Mb) | Other haplotype (Mb) | Warned? |
|---|---|---|---|---|---|
| 17Q015 trial4 | 9/9 | 0.0 | 37.9 (mostly satellites) | 3.0 | n/a |
| WatsonsChoice primary | **6/9** | **76.7** | 17.3 | 2.4 | **no** |
| WatsonsChoice trial44 | **6/9** (9/9 in round 1) | **76.7** | 16.6 | 2.4 | **no** |
| 292 rebuild | 7/9 | 10.5 | 77.6 | 5.8 | yes |
| 14Q044 (local) | 9/9 | 0.0 | 3.4 | 4.4 | n/a |
| IP21 (local baseline) | 7/9 | 4.4 | 9.6 | 18.6 | chain0043 not |
| irma (local baseline) | 9/9 | 0.2 | 3.6 | 10.8 | n/a |

## Part 1

### 1. Link choices

All four are right now, and every group scores at or above the raw order:

| Group | Now | Hi-C over raw | Reference neighbours, new / raw |
|---|---|---|---|
| 17Q015 g15 | identical to the raw (and edited) order | 0 | same |
| 17Q015 g18 | identical to the raw (and edited) order | 0 | same |
| trial44 g01 | uses the raw order's link | 127 | 49/52 / 47/52 |
| trial44 g10 | uses the raw order's link | 56 | 26/27 / 27/27 |

- **trial44 g01:** the only difference from raw is chain0297, at confidence 0.3 and flagged `uncertain`.
- **trial44 g10:** the one reference neighbour lost is the chain0350 choice in fault 5.

No group of the four builds now scores below the raw order.

### 2. Hand-edited orders

| Build | Group | Round 1 | Now |
|---|---|---|---|
| 17Q015 trial4 | g12 chr2_h1, g16 chr2_h2 | matches | **matches** |
| WatsonsChoice primary | g16 chr7_h2, g17 chr3_h1 | matches | **matches** |
| WatsonsChoice primary | g01 chr5_h2 | keeps both edit junctions | **the same**. Differs only at chain0295, flagged `uncertain`. |
| WatsonsChoice primary | g18 chr3_h2 | differs, flagged | **differs, flagged** (`homolog_against`, `few_pairs`, `uncertain`). I still believe the edit. |
| WatsonsChoice trial44 | g02 chr5_h1 | keeps the inversion | **keeps all 3 edit junctions**. The chain0570 move is flagged `link_left_out` ("loses only 9.4"). |
| WatsonsChoice trial44 | g12 chr1_h2 | differs; I believed the new one | **differs**, 7 junctions against 6. Still 1,807 over the edit in Hi-C and 17 against 15 of 20 reference neighbours. Flagged `link_left_out`, `few_pairs`, `uncertain`. |
| WatsonsChoice trial44 | g18 chr3_h2 | differs, flagged | **differs, flagged**, 3 junctions against 2, now including the chain0502 link (fault 5). Flagged `homolog_against`, `few_pairs`, `uncertain`, `link_against_hic`, `link_left_out`. |
| 14Q044 | g13 chr4_h2 | matches | **matches** |
| 14Q044 | g14 chr4_h1, g06 chr9_h1 | keeps the edits, turns chain0099 / chain0195 | **the same** |

No group that was right in the first round is worse. No difference from an edit is without a flag.

### 3. The 292 grouping

chain0036, chain0046, chain0076 and chain0097 now go to the chr8 set (c2, group g06), as in the adopted grouping:

| Chain | Set margin | Haplotype margin | Turn margin |
|---|---|---|---|
| chain0036 | 44.2 | 74.9 | 38.6 |
| chain0046 | 53.1 | 61.6 | 29.5 |
| chain0076 | 38.3 | 41.8 | 21.9 |
| chain0097 | 33.6 | 43.9 | 25.1 |

They are right now. But their chr5 alleles come with them into the same set, as described in fault 2, and that is warned.

### 4. The 292 ordering

- **Overall:** 191 of 200 reference neighbours, against 185 raw and 186 edited. Chains, links and telomeres are the same as raw.
- **chr2 (g17 and g18) holds almost all of the difference:** 7 junctions each, 6,218 and 6,272 over raw in Hi-C, and 50/54 and 51/54 against 47/54 and 50/54 reference neighbours.
- **But some of those junctions are suspect:** several have high confidence but very few of the pairs expected across them, for example chain0119b+\|chain0252- at confidence 93.5 with 1 of 277 pairs, and chain0154-\|chain0175+ at 194.7 with 4 of 121. The `few_pairs` flags name them.
- **chr2 is also where the `pile_up` patches are:** g17 has 20 of them, 18,026 pairs set aside.
- **My view:** I believe the new order where the reference agrees, but chr2 of 292 needs a look at those junctions before it is trusted.

**Shared pairs.** I made a throwaway copy of `order_count.py` in scratch with `W[sh] = 1.0`, so that pairs between shared copies count fully, and ran the ordering again. The branch's script was not changed.

| Build | Effect of full weight |
|---|---|
| 292 | none: the orders are identical |
| 17Q015 | none: the orders are identical |
| WatsonsChoice trial44 (83 shared chains) | changes g04, g10 and g18, by 3 or 4 junctions each. Reference neighbours: 461 at full weight, 460 at a share. |

So it decided orders only on the most collapsed build, and there the reference cannot tell the two apart.

### 5. Grouping on 17Q015 and WatsonsChoice

- **17Q015 trial4:** every adopted set recovered, 0 Mb in a wrong set, 37.9 Mb left out and 3.0 Mb on the other haplotype. The 37.9 Mb is mostly the satellites of fault 6, and 3.8 Mb is `own_allele`.
- **WatsonsChoice:** not every set is recovered (fault 1). 76.7 Mb is in a wrong set on both builds, 17.3 and 16.6 Mb are left out, and 2.4 Mb is on the other haplotype. The chr3 split adds 10.8 Mb of chains placed on "another chromosome" and 10.2 Mb on "another haplotype" in the report: chain0060, chain0061, chain0090, chain0095 and chain0097, with set margins 40 to 168. None of it is warned.

### 6. The new flags and warnings

| Build | pile_up | link_left_out | link_against_hic | own_allele | D06 haplotype not known |
|---|---|---|---|---|---|
| 17Q015 trial4 | 2 | 1 | 2 | 26 (3.8 Mb) | 3 |
| WatsonsChoice primary | 2 | 1 | 3 | 26 (2.3 Mb) | 0 |
| WatsonsChoice trial44 | 0 | 4 | 4 | 30 (2.6 Mb) | 0 |
| 292 rebuild | 15 lines + 26 more | 0 | 7 | 88 (7.9 Mb) | 0 |
| 14Q044 (local) | 4 | 0 | 0 | 17 (1.7 Mb) | 2 |

- **`pile_up`: real and useful.**
  - Of the 20 named pairs, 17 are two chains that align as alleles at divergence 0.0000 or 0.0001 over 25 to 153 kb. Usually one of the two is a shared chain, as on 292 g17: chain0093.g17 with chain0225, 2,887 pairs. So the same sequence is placed twice in one group, which is worth a look at D09.
  - The three with no allele match are small (107 to 163 pairs): WatsonsChoice primary g13 chain0121/chain0178, and 14Q044 g13 chain0050/chain0098 and g17 chain0091/chain0154. Their cause is not known.
- **`link_left_out`: useful, and now few** (0 to 4 per build).
  - It names the close calls: the chain0570 move (trial44 g02, 9.4), the two links to unplaced chains in fault 5, and 17Q015 g07.
  - In 17Q015 g07 the new order's choice agreed with the reference in the first round (6/6 against 4/6).
- **`link_against_hic`: mostly noise for an agent.**
  - The curators kept 15 of the 16 flagged links in their final orders. One is certainly true: trial44 chain0310\|chain0310b, two pieces of one broken chain, with 0 pairs where 14 were expected.
  - The one not kept is chain0502-\|chain0231+, the link to a chain the curators unplaced. That one is useful.
- **`own_allele`: mixed.**
  - On 292 and 14Q044 it agrees with the curators: 6 of 88 and 1 of 17 were placed.
  - On 17Q015 and WatsonsChoice it removes about half of what they placed (fault 4).
- **D06 "which haplotype ... is not known": useful.**
  - Of the five blocks, two are phased against the adopted build: 17Q015 c5 (chain0154, adopted chr2_h1, now with chr2_h2) and 14Q044 c6 (chain0111 and chain0128, swapped).
  - The other three (17Q015 c1, 13.1 Mb; 17Q015 c6; 14Q044 c4) agree with the adopted phase. There the warning is a caution, not an error.
  - It did not fire for the WatsonsChoice chr3 split.

## Part 2

1. **irma, chain0035 and chain0040.**
   - **What the adopted phase rests on:** `hic_group.py`'s Hi-C alone. In the baseline workdir the two are in g08 and g07 exactly as `groups.tsv` has them, with no group edit. They are alleles of each other (3.6 Mb at 0.63%).
   - **The graph cannot phase them:** both leave the same end of chain0062 (g07) and reach the same end of chain0239 (unassigned), a simple bubble.
   - **The curators looked at it at D17:** "chain0035 both ends (chr03): 28 vs 17 and 228 vs 167-191 pairs, thin, and chain0035 is the 3.6 Mb allele of chain0040 in g07, so it cannot move there … no switch shown". The Hi-C at chain0035's ends leaned weakly towards the other haplotype, which is the new grouping's swap. It was not acted on because moving it would mean swapping both chains.
   - **My answer: cannot tell.** The adopted phase is not better founded than the new one, and the curators' own reading leaned the new way.
   - **Not checked:** the adopted `trial_v1layout_workdir`. The HPC gate stopped answering (a one-line `grep` timed out after 90 s).

2. **IP21, chain0009 (18.6 Mb).**
   - **The alleles:** chain0009 aligns as an allele to chain0022 over 4.24 Mb and to chain0001 over 2.30 Mb (about 1% divergence each).
   - **Each placement puts one allele on its own haplotype:**
     - The adopted build puts it with chain0022 and chain0005 (B), which keeps the 4.24 Mb allele on one haplotype.
     - The new grouping puts it with chain0001 (A), which keeps the 2.30 Mb one.
   - **The graph cannot decide either:** each end of chain0009 opens into a two-way bubble of connectors (chain8004/chain8017 and chain8002/chain8003). The new grouping puts chain8004 and chain8002 on the other haplotype from chain0009.
   - **The curators recorded this as open:** "chr5 B path chain0009 to chain0022 repeats ref 3.5-7.3 (about 4 Mb) … Either a real duplication/deletion pair or a hifiasm misjoin: review in Juicebox / with raw reads (D18)". `notes_suggestions.md` lists the check against raw ONT reads across the chain8004/8017 bubble, and it was not done.
   - **My answer: cannot tell** without those reads. If the 4 Mb repeat is a real duplication in B, the adopted side is right. If it is a misjoin, the new side may be.

3. **IP21, chain0043 (4.4 Mb).**
   - **The adopted evidence is a D05 hand edit:** "chr7 hap B; allelic to chain0048 and chain0045 (chr7 A, g01) over 3.0 Mb". It was part of a regrouping of this flat library from allele tiling and graph links. Its alleles say chr7: 2.13 Mb with chain0048 and 0.85 Mb with chain0045, at 0.5–0.6%.
   - **The new grouping sends it to set c7** (set margin 11.5, no warning), on weak Hi-C: its pairs to c7:g15 are 1.39 x balanced expectation, against 1.06 to chr7's g09 and a median of 0.94.
   - **Likely mechanism:** chain0048, its larger allele, is itself unassigned in the new grouping (set margin 1.4). So the 2.1 Mb of allele that would hold chain0043 in chr7 counts for nothing.
   - **I believe the adopted placement.**

## Part 3

Not started. It needs the user's agreement. Part 1 also found one serious fault, the silent chr8+chr9 merge on WatsonsChoice, and the brief says to go on only if there is none. If it is run anyway, **14Q044** is the build I would suggest:
- Its grouping is right (9/9, 0 Mb).
- Its ordering keeps every hand correction.
- It is on the HPC with all its files.
- Its adopted assembly is well documented to compare against.

It would show whether the finished assembly changes when the grouping is right, but not what a grouping fault does downstream.
