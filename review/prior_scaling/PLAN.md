# Plan: scale the ordering priors up with Hi-C depth, and fix stage 15 at ploidy 1

Status: revised after external review (Fable 5.2, 2026-12-12) and the soybean experiments (section 5, run locally the same day).
The rule is settled: c = 12. Built in 0.3.24 (stage 15 fix included); unlocalized scaffolds at ploidy 1 (section 8) left as they are.

Two problems were found on soy123, the first build at `ploidy: 1`:

1. **The ordering priors don't scale with the library.** `hic_order.py` maximises the Hi-C log-likelihood plus a fixed bonus per
   honoured graph link (`--linkBonus`, from `settings.link_bonus`, 20000) and per outward-facing telomere (`--telBonus`, 20000, not
   a setting). The Hi-C term grows with the number of pairs; the bonuses do not. soy123's first stage 09 left 23 telomeric ends facing
   inward in 18 of 20 groups (whole arms beyond a telomere in g03, g10, g12, g18 and g20). Two agents fixed it by multiplying both
   bonuses by 24-25: then no group had inward telomeres, and 1,254 of 1,428 links were honoured (1,228 before).
2. **Stage 15 fails at ploidy 1.** `stages/15_validate.sh:53` passes the glob `$V/sv/inv/*_vs_*.paf` to `merge_inverted.py`. With one
   haplotype per chromosome no such file exists, bash passes the pattern literally, and the script exits 1 on `open()` (reproduced).

## 1. Why depth matters

```
score = sum over inter-chain Hi-C pairs of W x log P(separation)       (W undoes subsampling above --maxPairs)
      + linkBonus x (honoured links) + telBonus x (outward telomeric ends)
```

The Hi-C part of a difference between two orders is a sum over the pairs whose separation changes, so for one genome it grows in
proportion to depth. The priors are constants, so a deeper library gives them less weight. The docs mean a confirmed link to be
"effectively a hard constraint" (SETTINGS) and a telomere to end an arm.

## 2. What the review measured on four local builds

About 2,700 searches with 0.3.23 on every chromosome of 13Q010, 17Q015, 292 and WatsonsChoice: both bonuses, and each alone, from 0
and 1/64 to 64x of 20000. Checked here: the files are in the scratchpad (`fable_prior/work/sweep.f1.tsv`).

- **Above 20000 nothing changes.** None of the 1,458 runs above 1x gave a different scaffold (order compared with its reverse) from
  20000. So the worry that a large bonus lets a wrong link outvote strong Hi-C has no instance in these builds.
- **Below 20000 orders get worse, and soon.** Each build's lower edge, where the 20000 order ties the best alternative:

  | Build | Edge (both bonuses) | 20000 / edge | Set by |
  |---|---|---|---|
  | 13Q010 | 8,500 | 2.4 | g01, telomere |
  | 17Q015 | 1,840 | 10.9 | g16, link |
  | 292 | 6,100-10,000 | 2.0-3.3 | g03 |
  | WatsonsChoice | 13,900 | 1.44 | g17, telomere (a telomere turns inward at 10,000) |

  These are real losses: the share of collinear adjacent pairs against each build's reference falls below the edge (WatsonsChoice
  0.957 at 20000, 0.932 at 10000, 0.864 at 5000) and is flat above it.
- **No ruler predicts the edge across the four.** Edge / ruler spans 4.5x for H (in the wrong rank order: 292 has the highest H but
  not the highest edge), 4x for F, 1.3-2.3x for T, and 3x for J. Four builds, each edge set by one group, cannot choose a ruler.
- **Scaling down buys nothing.** With pairs thinned to 1/2, 1/4 and 1/8, the fixed 20000 and a bonus scaled down with depth changed
  the same number of groups from full depth. The scaled-down bonus sat near the edge (WatsonsChoice at half depth: edge between
  5,000 and 10,000, scaled bonus 10,000).
- **Why H runs high on some libraries:** 67% of soy123's within-chain pairs and 72% of 292's are under 1 kb, against 20-33% in the
  other citrus builds. Without them soy123 is about 15x the citrus median, like F and T.

The window is a cliff below and flat above. **The only costly error is a bonus too small**, so the rule should scale up only and be
generous.

## 3. The soy123 failure is partly the old search

soy123's stage 09 and both bonus tests ran 0.3.14 (one order 0.3.16), before the escapes of 0.3.18 (telomere moves, link kicks) and
`--seedFrom`. The one score file kept (`diag/bonus/score/c0.tsv`, g09) shows the 480000 order beating the old order **under the
20000 objective** by 16,443: there the search, not the bonus, was at fault. So part of the 23 inward ends may need no scaling at all.
The soybean experiments below therefore start from 0.3.23 at 20000.

## 4. The rule

**`link_bonus = tel_bonus = max(20000, c x H)`**, one value per build, with H the length-weighted median within-chain density
already in `state/hic_density.json`.

- **Up only.** No build's bonus falls below 20000. At c = 12 citrus builds rise to 34,000-95,000, which gave the same scaffolds.
- **c = 12**, set on soy123 (section 5): 4x the worst edge/H on any build (2.96, WatsonsChoice; soy123 2.75). The values: 13Q010 22,620 at c = 4 or 67,860 at 12; 292 31,500 or 94,500;
  soy123 531,000 or 1,590,000; HG002 (H 925) 20000 either way. Every local value in that range gave the same scaffolds as 20000 in all
  81 groups.
- **Link and telomere use the same factor.** The telomere edge was within 2x of the link edge in all four builds. On soy123 raising
  only the telomere bonus honoured 1,222 links against 1,254 with both. `tel_bonus` is still its own setting, following `link_bonus`
  unless pinned.
- **H, not J.** J can be computed in a second from `decay.tsv`, but its value depends on the scale chosen by up to 6x (soy123 against
  citrus: 14x at 250 kb, 83x at arm scale), and `decay.tsv` is made inside stage 09. H is known from stage 06, is what fixed soy123, and
  over-states depth for libraries with many very short pairs, which is the safe direction.
- **A guard:** the stage 09 report already raises an alarm for inward telomeres; it also prints the bonus and its source. (A 4 x T
  alarm, considered after the review, would fire on every citrus build at 20000 and missed soy123's edge, so it is dropped.)
- **Per build, not per group.** A group's edge correlated only weakly with its pair density. A group far denser than its build (HG002's
  X) could take the larger of the two values, at no cost since up is free: to be tested, not assumed.

## 5. Soybean results (2026-12-12)

Run locally with 0.3.23 on soy123's stage 09 inputs (copied to `soybean/diag/prior_scaling/`; 500 searches, 25 min on 8 cores).
Pairs were split per chromosome once; the full-depth decay histogram matched the build's stored one exactly. Inward telomeric ends
are counted as the stage 09 report counts them.

| Both bonuses | Inward ends (groups) | Links honoured | | 1/4 depth | Inward ends | | 1/25 depth | Inward ends |
|---|---|---|---|---|---|---|---|---|
| 20,000 | 23 (17) | 1,559 | | 5,000 | 18 | | 1,250 | 14 |
| 60,000 | 10 (9) | 1,582 | | 10,000 | 10 | | 2,500 | 4 |
| 120,000 | 4 (3) | 1,586 | | 20,000 | 4 | | 5,000 | 2 |
| 240,000 | 2 (2) | 1,588 | | 40,000 | 2 | | 10,000 | 1 |
| 480,000 to 1,920,000 | 1 (1) | 1,588 | | 80,000 to 240,000 | 1 | | 20,000 to 80,000 | 1 |

The one end left at every bonus is g13's weak telomere call (84 copies), noted by the soybean session.

- **S1, the current search at 20000 does not fix it:** still 23 inward ends in 17 groups. In 5 groups (g03, g04, g11, g16, g17) the 20000
  search also missed an order that scores higher under its own objective, so the old search was part of it, but most of the failure is
  the bonus.
- **S2, soy123's edge:** scoring every distinct order found, the bonus at which each group's best order beats every alternative is
  370,025 at most (g21, the merged chromosome), 182,896 next (g03), and 64,352 at the median. **Edge / H = 2.75**, within the citrus
  range (0.65-2.96). By T it is 3.45 against citrus 0.98-1.31, and by F 24.7 against 3.1-12.4: **H is the ruler that holds across
  all five builds**, and T and F fail on soy123.
- **The upper side is flat or better.** From 480,000 to 1,920,000 every group honours the same links with the same telomeres. Two groups
  (g03, g21) changed order above 538,904, to orders with the same priors and better Hi-C: the lower bonuses had left the search in
  poorer local optima. A large bonus cost nothing anywhere.
- **S3, thinning moves the edge with depth:** the last avoidable inward end goes between 240,000 and 480,000 at full depth, between 40,000
  and 80,000 at 1/4, and between 5,000 and 10,000 at 1/25. **At citrus depth, 20000 works**, which confirms the premise. Thinned orders
  differ from full depth in 13 of 20 groups at every bonus above the edge: that is the information lost, not the bonus.
- **Link and telomere bonuses are both needed:** with only the link bonus at 480,000, 13 ends stay inward; with only the telomere bonus,
  1 end but 1,549 links instead of 1,588.

**c = 12.** It gives soy123 1,616,712, 4.4x its largest edge, and every value from there to 1.92M gave the same outcome. c = 4 gives
538,904, only 1.46x above g21's edge, and left g03 and g21 in poorer optima. At c = 12 the citrus builds rise above the floor (13Q010
67,860; 292 94,500; WatsonsChoice 56,268; 17Q015 33,744; 14Q044 58,000), which the review ran: the same scaffolds in all 81 groups, and
WatsonsChoice's margin over its edge grows from 1.44x to 4x. HG002 (H 925) stays at 20000.

## 5b. Experiments as planned

Soybean, in its own folder (`projects/soybean/workdir/diag/prior_scaling/`), from a snapshot of `12_shared/` taken while that build's
own session is not writing it. All with 0.3.23 and stage 09's arguments:

- **S1. 20000 on 0.3.23.** How many of the 23 inward ends and lost links remain once the search is current. Score every distinct order
  under the 20000 objective, to split search failures from bonus failures (section 3).
- **S2. Sweep:** both bonuses at 20k, 60k, 120k, 240k, 480k, 960k and 1.92M. Gives soy123's lower edge, so whether H or T is the
  better guide and what c must be, and whether the upper side is flat here too (a wrong link held by a large bonus would show).
- **S3. Thin the pairs to 1/25**, with the decay refitted: at citrus depth, 20000 should then work. A direct test of the premise.
- **S4. The chosen rule** on all 20 groups, against the build's current (480000) orders.

HG002 (this project, `workdir/diag/order_v20/in`): the rule gives 20000 there, so only a check that its X group is not near its own edge.

## 6. Regression and acceptance

- **Existing builds** (13Q010, 17Q015, 292, WatsonsChoice locally; HG002): the same scaffolds at the rule's bonus (done by the review
  for the four local builds); HG002 is at the floor, so byte-identical.
- **Edge margin:** on every build, the rule's bonus is at least 4x the lower edge. On soy123 this is the test that sets c.
- **Reference collinearity** (`eval_order.py`, builds with a reference): does not fall at the rule's bonus.
- **soy123:** no inward telomeres beyond what S1-S2 show are real, links honoured at least as at 480000.
- **Synthetic and unit identity** with explicit bonuses.
- Compare orders as scaffolds (reverse equal), since a changed bonus can write the same scaffold the other way round. Stored order
  edits (`append`, `prepend`) act on a group's end, so a build whose bonus changes must rerun them and check they still apply.

Not used as acceptance: agreement with D09 orders as a test of improvement (circular, as they were made at 20000), and a Hi-C cost
threshold (any larger bonus passes it).

## 7. Changes to make

- **Settings.** `link_bonus: auto` (new default) and `tel_bonus: auto` (follows `link_bonus`'s value). `auto` is worked out when stage
  09 starts and kept in `state/order_bonus.json`; `reset` to stage 06 or earlier clears it, as `hic_density.json`. A number pins it.
  Builds whose `hic_density.json` has no H (grouped before it existed) keep 20000. Pinning only `link_bonus` away from 20000 now moves
  the telomere bonus with it: say so in SETTINGS. Builds already past stage 09 keep 20000.
- **`stages/09_order.sh`.** Pass `--telBonus` at all four `hic_order.py` calls (search, cross-check scoring, stage 3, order-edit
  scoring); today they rely on `hic_order.py`'s default.
- **`hic_order.py`.** Leave the `--linkBonus` default at 200 (13 unit tests rely on it) but log the bonuses used per run.
- **Report (stage 09).** The bonus, its source (H and c, or pinned), the 4 x T alarm, inward telomeres.
- **Docs.** SETTINGS (`link_bonus`, `tel_bonus`, the "Not scaled" paragraph), D09, PROCESS, TESTING, RECORD.
- **Not in this change, listed in IMPROVING:** other constants on the same score scale that should follow depth too, `report.py`'s
  `RUN_MAX_LLR = -2000` and `hic_order.py --blindLLR 20`; and the decay model's floor (bins of at least 50 pairs), which moved g01's edge
  4x rather than 2x at half depth on 13Q010.

## 8. Stage 15 at ploidy 1

- Collect the PAFs with `nullglob` into an array and pass it as `${INV[@]+"${INV[@]}"}`, the idiom stage 09 uses under `set -u`.
  `merge_inverted.py` with no files writes an empty `merged.tsv` and exits 0; line 54 already skips the tests for an empty file.
- Skip the homolog-against-homolog block when no chromosome has two haplotypes.
- The report says "not applicable (one haplotype)" instead of "Inverted homolog blocks to test: 0".
- Other ploidy-1 points, read by the review but not run: unlocalized scaffolds are made only at ploidy 2 (lines 73-83), so ploidy 1
  hands over none: decide whether that is intended; `complement_genes.py` and `phase_scan.py` give trivial output; the `h*` globs in
  stages 12-13 are in collapsed-only branches and match h1. Run stage 15's script parts on a one-haplotype test set.
- Tests: the stage 15 block on a one-haplotype FASTA, and `merge_inverted.py` with no input.

## Review summary (Fable 5.2, high)

Agreed and adopted: scale up only; H with a floor of 20000; one factor for both bonuses; per build; soy123 first on 0.3.23; acceptance
by edge margin, scaffold identity and reference collinearity instead of D09 agreement and a cost threshold; the reversed-scaffold
problem for stored edits; the settings details; the stage 15 idiom and other ploidy-1 points. Settled by soy123: c = 12, and H over
T (the review's 4 x T guard is dropped).
