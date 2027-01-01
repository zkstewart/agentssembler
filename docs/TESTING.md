# Testing

**Not needed to run the pipeline.** How the code is tested, and what the regression runs showed about the driver.

Two levels. `tests/test_units.py` runs in seconds on small made-up data. `tests/regress.py` replays a saved assembly through the driver, seeding costly mappings and replaying every hand decision, and compares outputs with those of the saved run.

```bash
python3 tests/test_units.py
python3 tests/regress.py tests/specs/WatsonsChoice.yaml --saved SAVED_DIR --work WORK_DIR
```

## Regression results

**Neither spec can be replayed as of 2026-12-18**:

- **WatsonsChoice:** the saved `unitig_assembly` build is deleted.
- **13Q010:** the saved build survives in an archive, but the replay stops at stage 06. Since a2d152d (2026-11-23) stage 04 sets aside one more unitig, so the chains are numbered differently from the seeded read mapping, and the reads to remake it are gone. Since 0ece9db (2026-11-19) stage 05 also wants a Hi-C BAM.
- **What stood in:** 0.3.33 and 0.3.36 were each run from stage 09 to D12 on a copy of the adopted 14Q044 build, with default settings, and gave the same assembly byte for byte ([RECORD](RECORD.md#where-they-stand)). A spec that replays 14Q044, whose reads all exist, would restore a regression test.

The tables below are the last runs that worked.

**Both specs replay the first builds, which the connector rebuilds have since superseded.** They compare against the old `unitig_assembly` folders, with connectors off. That is still a valid test of the driver, but:

- Those folders are no longer the adopted assemblies. If they are deleted to free disk, the regressions cannot run.
- The adopted builds (both connector rebuilds, and Busk) have no spec. Specs replaying them would test the current defaults, and would be worth more than these two.
- **WatsonsChoice was rebuilt from its inputs** (2026-12, the Hi-C allele rescue on). The adopted rebuild ran on unitigs split at 2x core edges by a trial script that is not in this repository, with stages 01-06 on 0.3.10 and 07 onward on 0.3.11 ([examples](../examples/README.md)). A spec replacing `tests/specs/WatsonsChoice.yaml` would replay that work directory and would have to take the split unitigs as its inputs; it would also need a decision on the version split. That spec still names the first build's two raw BAMs (`WatsonsChoice.sup.1.bam`, `.sup.2.bam`). The rebuild used one merged BAM of the same two dorado runs (`WatsonsChoice.merged.sup.bam`). No spec has been written for it, and none has been run.

Last run after the Busk changes, with `restore_connectors: false` and `hops: 8` in both specs, since those builds predate connectors. Each reproduces the build it replays, not what the current defaults would now build.

| Genome | Compared | Same | Different |
|---|---|---|---|
| WatsonsChoice (diploid, collapsed, all 15 stages) | 34 | 33 | 1, harmless |
| 13Q010 (triploid, not collapsed, all 15 stages) | 22 | 20 | 2, both harmless |

WatsonsChoice reproduced the adopted `15_final_v3` AGP and FASTA index, and its validation telomere table, exactly. 13Q010 reproduced its scaffold AGP and FASTA and the adopted `15_final_v2` AGP and FASTA index exactly.

**Run after the D16 tangle check was added** (lost-route forks, `chain_forks.py` fix), through `11_build` only:

| Genome | Compared | Same | Different |
|---|---|---|---|
| GammaCitrus (diploid, collapsed; spec kept outside the repo, as the genome is confidential) | 32 | 30 | 2, expected |
| 13Q010 (`--missingReadsOk --to 11_build`) | 19 | 17 | 2, both the known ones below |

- **Both rebuilt the saved scaffolds exactly:** the stage 11 AGP, the scaffold FASTA and the unplaced FASTA.
- **GammaCitrus `10_groups/chain_forks.txt`:** the same 100 fork rows. Rows to chains in no group are now labelled `ungrouped`, not `same_group` or `other`, and there is a new `break_at` column.
- **GammaCitrus `12_shared/arm_usage.tsv`:** the same 112 rows in a different order.
- **The new stage 10 scan ran only on GammaCitrus,** since it needs a collapsed sample. It wrote `12_shared/chain_forks.tsv` with 12 `LOST` pairs and raised the stage 10 alarm. 13Q010 does not exercise it.
- **13Q010's inputs are mostly gone.** Its corrected reads exist only gzipped elsewhere, and its raw BAM and Hi-C reads are deleted. `init` refuses a missing input, so the run used a local copy of the spec with empty Hi-C stand-ins. That is safe because `09_hic_map/pairs.tsv.gz` is seeded, so stage 05 maps nothing. The WatsonsChoice saved build is deleted, so that spec cannot run. 13Q010's inputs were later restored, and the 2026 rebuild ran from them in full ([RECORD](RECORD.md)).

Differences understood:

- WatsonsChoice `07_chains2/restored_arms.tsv`: one arm overlaps two flanks by the same length, and the table names a different one of the pair. Nothing downstream changed.
- 13Q010 `12_shared/order_links.tsv`: one extra link (`chain0139+ chain0221- direct`), because group edits now precede link writing.
- 13Q010 `12_shared/order.tsv`: statistics columns differ; chains, orientations and the resulting scaffolds are identical.

**If a saved build's reads are gone,** `--missingReadsOk --to 11_build` stands in an empty read file and seeds the saved bridge choices. Do not read bridge choices from such a run: stage 08 chooses bridges with reads. Without seeding, an empty read file gave no read support at the 19 bridges, chose different arms and changed the scaffolds, which looked like a regression. With them seeded, 13Q010's scaffolds were identical.

## Ploidy above 2, and what has not been re-run

Three changes followed the citrus builds: `hap_first` at any ploidy, a dosage for shared chains, and depth bounds that rise with ploidy ([SETTINGS](SETTINGS.md)). **No regression has been run since.**

- **Unit tests** cover them on made-up data: `test_hap_first_any_ploidy` and `test_shared_dosage`.
- **`group_method: joint` and `order_method: count`.** What they were run on, what went wrong and what still does is in [RECORD](RECORD.md#count-based-ordering-and-joint-grouping). To test a change to either, start from [`tests/grouping/`](../tests/grouping/README.md): the saved builds first, then the answers from outside (`clone_key.py`, the trio), then the made-up genomes. For ordering, [`tests/ordering/`](../tests/ordering/README.md) cuts pieces out of saved builds and sees whether they come back.
  - **Unit tests:** `CountModel`, `CountDecisions`, `PhaseBreaks`, `PhaseMarkers`, `CloneKey`, `CutRecover` and `JoinPhase`.
  - **Joint grouping above ploidy 2:** right on 32 made-up genomes of ploidy 3, 4 and 6, and on one real build. 13Q010 recovers its 9 adopted sets, as with `hic_group.py`, and leaves out 6.6 Mb where that leaves 1.3. One triploid shows no more than that. The dosage calls have never run on real data.
  - **The checks for joins that change haplotype** (stages 04 and 05, from ploidy 2 with either method) ran through the driver on 292 with its real reads, from saved mappings.
  - **Not run:** a build made from joint groups above ploidy 2, any second genome there, a whole build with the haplotype breaks, and the read rule on real reads above ploidy 2.
- **Ploidy 2 should be unchanged.** The derived depth values are the same numbers, and `hic_group.py` gave byte-identical groups, chromosomes, shared table and log to the version before it on 60 simulated diploids (15 seeds, both grouping modes, with and without shared chains; `PYTHONHASHSEED` fixed, since rows of equal length are otherwise written in set order). A simulation is not a genome: run a diploid spec before relying on this.
- **13Q010 will differ.** At ploidy 3 the highest tail depth is now 4 x haplotype depth, not 3, and the `high` depth class starts at 3.68 x, not 2.68. Chains between those bounds can now be tail candidates. Re-run its spec and read the differences in `12_shared/tails.tsv`.
- **`min_within`** is pinned to 700 in both specs. On copies of four builds' `chain_stats.tsv`, the driver measured 727, 611, 708 and 2,984 (13Q010, WatsonsChoice, irma, Busk 2026 rebuild; 3,025 on the first; the WatsonsChoice 0.3.10 rebuild measured 610 in its own run), matching the table in [SETTINGS](SETTINGS.md). `test_hic_density` covers the arithmetic.
- **The length scale** ([SETTINGS](SETTINGS.md)) is pinned to 1 in both specs, so they replay with the fixed windows their builds used. A new citrus build measures 0.97 to 1.03: on the four builds measured, that moved at most one chain of about 1 Mb across the seed length, so expect a near match with an old build, not an exact one. A work directory already past stage 05 keeps scale 1. `test_length_scale` covers the arithmetic only.
- **Ploidy 4 and 6** grouped, gathered and chose dosage haplotypes correctly on simulated data with clean Hi-C. That shows the code does what it says, and nothing about a real autopolyploid.

## `count` as the default order method (0.3.40)

- **Old builds keep their method.** A work directory with an order made by `search`, and no `order_method` in its config or decisions, stays on `search` until stage 09 or an earlier one is reset (`cli.ordered_by_search`, `test_order_method_of_a_standing_order`). Without this, stage 10 would hold `search`'s confidences to `count`'s threshold.
- **The two regression specs** pin `order_method: search`, since the saved builds they replay were made with it.
- **Stage 01 stops** when `count` is to run and there is no C compiler.
- **Not run yet:** a build from stage 01 to D13 with 0.3.40.

## Spike-in test of `hic_crosstalk.py`

`tests/crosstalk_spikein.py` asks whether the Hi-C score in `utilities/` finds errors known to be there. It writes four spiked copies of an assembly (nothing wrong; phase switches; misjoins and one inversion; duplication, fragmentation and removal), scores each, and checks every category against the truth. `demo` does this on a simulated genome in about 20 minutes on 16 threads. `mutate` and `evaluate` do it on a real assembly, which is the stronger test: the script's help gives the commands.

```bash
python3 tests/crosstalk_spikein.py demo OUT_DIR --annotarium /path/to/annotarium.py -t 16
```

Run on simulated data (diploid, 5 chromosomes, 132 Mb, 2% divergence, 6 M pairs of 150 bp, about 27,600 scored pairs per Mb), with `hic_crosstalk.py` at its defaults. All 12 checks pass:

| Spiked | Result |
|---|---|
| Nothing (error-free assembly) | C 100%, no bin flagged |
| Renamed, reordered, reverse-complemented | Identical to the above |
| Phase switches of 0.2, 0.5, 1 and 3 Mb, and one 6.2 Mb arm | All 5 found on both haplotypes, none also called a misjoin. Blocks up to 1 Mb are flagged whole; the 3 Mb block and the arm only for 0.1-0.3 Mb at each breakpoint |
| Misjoins of 0.2, 0.5, 1 and 3 Mb | All 4 found over the whole inserted segment, and at the site each was taken from. None also called a switch |
| A 3 Mb inversion in place | Not found. Order and orientation are not scored, as the README says |
| 6 Mb duplicated as an extra backbone | D rose by 18 Mb: all three copies of the region count, not the extra one. Nothing flagged |
| One backbone cut into 3 Mb pieces, one removed | O rose by their length and U by their homologs' length, exactly. Nothing flagged |

**The first run of this test failed two checks, and the scan was changed** (`SCORE_VERSION` 2). A bin used to be flagged on one ratio: contacts with one other sequence over its own far contacts. That ratio also rises when the own far contacts are merely missing:

- **A phase switch was also reported as a misjoin.** With only switches spiked, X was 6.52% switch and 5.23% misjoin, though contacts with other chromosomes were at the noise level in those bins.
- **The flanks of a long region with no unique mapping were flagged as misjoins:** 2.9 Mb beside the 6 Mb duplicate, with no misjoin present.

A bin must now also receive more than `--fold` times the median share of its contacts from the other sequence. Both checks pass, and every spiked event is still found. **A simulated triploid** (198 Mb, 9 M pairs, switches between two of the three haplotypes) also passes all 12 checks, with D rising by all four copies of the duplicated region. Every bin flagged now was flagged before, so X can only fall. Scores under the old rule stay in `xtalk_q<mapq>/`; new ones go to `xtalk_q<mapq>.v2/`.

**Limits the test showed, which the change does not remove:**

- **X is not the length that is wrong, and how much of a long switch it covers depends on the rest of the assembly.** The baselines are the assembly's own medians, so many errors raise them. In the diploid run, with a switch on every chromosome, the median share doubled (0.068 against 0.032), and 0.1 Mb per haplotype of the 6.2 Mb arm was flagged. In the triploid run, where a third of the backbones were untouched, 3.7-4.6 Mb of it was. An assembly with more errors is therefore judged against a more lenient threshold. Report the four baseline rows of `summary.tsv` beside the scores of assemblies being compared, and count events from the run files, where one switch gives a run on each haplotype, and at each end of a long block.
- **With a fixed `--genome_size`, extra backbone sequence comes off O,** so a duplication hides an equal length of missing sequence.
- **Depth matters.** On a small trial with about 3% of the scored pairs per Mb, under the old rule, the switch scan missed one haplotype of two switches: too few bins reached `--min_hom`, and the baseline was set by the affected bins.

**What this does not show:** the simulated genome has no repeats, and its Hi-C library is clean. Real data may behave worse, which is why the real-assembly route exists. It has not been run.

## Exact speed-ups of `hic_order.py`

`tests/order_identity.py` compares this checkout's `hic_order.py` with another revision's (by default `origin/main`). Both copies get the same test-only hooks, in copies outside the repository: every accepted climb move with its score in hex, `total()` on random orders in both stages, and a round cap. The order, the log, the moves and the totals must all be byte-identical (or as below). `synth` mode uses made-up inputs built to hit the traps listed in its help. `shared` mode reruns a work directory's stored stage 09 inputs, read only.

For a change that alters scores slightly on purpose, such as summing them as integers (0.3.20), add `--scores TOL`. Then each group's order passes if it is the same scaffold as the reference's, or scores at least as well under the new code (stage 1 objective, then stage 2 when stage 1 is within TOL). Other outputs pass when their numbers are within TOL, and logs and move traces are not compared. Each changed order is listed with both scores. Once such a change is in, byte identity against it is the test again. A change to the score itself (0.3.21's tables) also needs `--totals TOL2`, a looser tolerance for totals and scores alone.

```bash
python3 tests/order_identity.py synth OUT --seeds 1 2 3 4 5
python3 tests/order_identity.py shared OUT WORK1/12_shared WORK2/12_shared -j 3
```

**0.3.16, the C kernel (`order_kernel.c`), against 0.3.15's unchanged script:**

| Inputs | Runs | Identical | What they cover |
|---|---|---|---|
| Synthetic, seeds 1-5 | 50 | 50 | 7 settings each: link bonus 200 and 20,000, `--maxPairs` 25 and 40, `--gap` 17,500 and −7,500, `--sharedPairWeight` 0.5, a memo bound small enough to be retired again and again, `--noKernel`, few restarts; plus `--scoreOrders` at weights 1 and 0.5, and `--orderIn` with `--runsOut` and `--junctionsOut` |
| Stored stage 09 inputs: 13Q010, 17Q015 and its Trial 4, 292 rebuild, WatsonsChoice trial44 (every chromosome; weight 0.5 too where there are shared copies) | 81 | 81 | 24,353 accepted moves, and 400 random totals per run. 6,894 s for the unchanged script against 1,202 s, three runs at a time; up to 15 x on the largest chromosomes (292 c6: 907 s against 61 s) |

**0.3.21, score tables, against 0.3.20** (`--scores 0.001 --totals 1000`): all 30 synthetic checks passed with the same scaffolds, and so did 80 of the 81 stored runs. The other, WatsonsChoice (archived build) c5 g13 in the half-weight cross-check search, gave an order scoring 5.5 higher on the stage 1 objective, so it passed the rule, and 319.2 lower once low-information pairs count. The runs do not exercise `--seedFrom`.

**0.3.22, moves scored by the pairs they change, against 0.3.21:** byte-identical on all 30 synthetic checks and all 81 stored runs. The kernel's scan, double reversal, LLRs and insertion also matched full rescoring on about 228,000 random comparisons up to 22 chains (`test_order_kernel_moves` is a small version). 41 deliberate errors were made in the move sums: the test catches all but one, which changes no result (it offers a swap that has already been refused in its other form). A first version of the test missed four: its scores all pointed one way, so a candidate scored too low was never noticed.

**0.3.22 on HG002** (46 groups of 10-402 chains, from scratch): the same orders as 0.3.20 on all 33 groups 0.3.20 had finished, and orders and logs identical to 0.3.21 on the six groups compared (95-227 chains). Run times are in [RECORD](RECORD.md), "An exact C kernel for the ordering search".

**0.3.33, a third group in a diploid set merged by its alleles**: the allele repair puts a phase block in the set its alleles name, but on a flat library Hi-C cannot tie it to either haplotype across a collapsed stretch, so it stayed a third group and reached the final files as an `_h3` copy (IrPhSD_3252 chr02 and chr03 in the 0.3.32 end-to-end trial; its curated build merged chr03 by hand; HG002 v2 chr1). A set with exactly one group over ploidy now merges when exactly one pair of its groups has no allele conflict, and is renumbered from 0; with no conflict-free pair (a phase mixture: IrPhSD_3252 chr02) or two or more, it stays for D05 and the warning says which. A merge must also pass `--mergeVetoes`, by default `foreign`: no seed of the smaller group mostly allelic to another set. A vetoed merge is a NOTE beside the D05 warning. Tests: `test_allele_repair_merges_extra_group`, `test_allele_repair_extra_group_two_free_pairs`, `test_allele_repair_extra_group_bridge_veto`. An external review found the first version merged when two pairs were conflict-free, could leave set keys non-contiguous for `split_sets`, named the wrong group in the warning, and that my first scoring was wrong; all four fixed. Scored exactly (each merge's two groups against the curated groups) over 135 citrus runs (11 builds, full depth and thinned/MAPQ levels) and 8 HG002 v2 runs: with no veto, every full-depth merge is into the curated haplotype (9 citrus, 2 HG002 including IrPhSD_3252 chr03 and irma chr07), and on thinned libraries 11 right, 4 wrong (citrus only), 1 unassigned. `foreign` keeps every full-depth merge, blocks 3 of the 4 wrong ones (IrPhSD_4153 at 5% thinning still merges) and loses 3 right thinned merges (2 citrus, 1 HG002). `bridge` (a chain of the third group allelic to both pieces) blocks every wrong merge but also IrPhSD_3252 chr03 and every HG002 merge, so it is off by default. Full-depth fragmentation falls (HG002 v2 193.9 to 99.0 Mb) with chimerism unchanged; thinned citrus chimerism 1150.9 to 1153.0 Mb with `foreign` (1162.5 with none). On eight further thinning seeds per level (s3 to s10, 192 thinned runs of six citrus builds, run after the default was chosen), no veto made 33 right, 16 wrong and 3 unassigned merges; `foreign` blocked 8 of the 16 wrong and 9 of the 33 right, so on thinned libraries it is a weaker filter than on the seeds that chose it, and a merge there is about one in three wrong without it. Hi-C to the group joined over the other does not tell right from wrong merges, so it is not used. Nor does the review's four-term Hi-C ratio (X_phase, IMPROVING.md): it split right from wrong at 1.55 on the first seeds and failed on s7 to s10 (right from 1.50, wrong up to 3.04). Fuzzing (60,000 random diploid builds with haplotypes in pieces, weak Hi-C and false or missing alleles, each run with no veto, `foreign` and `bridge,foreign`) found one crash, already in 0.3.32: a pair undone after the moves can leave a set at group numbers 1 and 2, and `split_sets` read 0 and 1 (KeyError, 4 of 24,000 builds). It now reads the set's own keys; `test_split_sets_after_undone_pair`, shrunk from a fuzz case. A second external review of the final diff found three more faults, all fixed: a misspelt `--mergeVetoes` silently turned every veto off (now an error; `test_merge_vetoes_option_checked`); when the allele repair relocated a part to the sibling of an undone pair, which can sit at index 1, it wrote the new group over that sibling and its chains became unassigned (pre-existing; it now takes the next free index; `test_reloc_to_unpaired_sibling_keeps_its_chains`, shrunk from fuzz seed 201621; in 24,000 fuzz builds the path ran 44 times and on 12 sampled builds that hit it the fix cut the count of impure groups in 5 and raised it in none); and EXTRA/ADDED marks were left on groups the repair had moved. The final D05 warning now gives the veto's reason. The review also proposed screening an added larger piece with `foreign` by default; on every shadow level it lost two right merges (minneola q30 at full depth, IrPhSD_3252 thinned) and blocked no wrong one, so it stays under `foreignall` (`test_allele_repair_extra_group_foreign_veto`). With these fixes the citrus scoring is unchanged: full depth 11 right, 0 wrong; thinned 32 right, 9 wrong, 3 unassigned.

**0.3.32, stale unpaired groups after `refine_chroms`**: refinement regroups, or empties, chromosomes that held unpaired groups, but those groups stayed listed as unpaired, and the allele repair then read a group that was gone (KeyError) or attached a group to its own set. A thinned copy of IrPhSD_4153's links hit it. Unpaired groups of regrouped chromosomes are now dropped, and the repair skips a group no longer alone in its set. All 13 builds give the same groups as 0.3.31, with refinement as configured and forced on.

`test_refine_then_allele_repair`.

**0.3.31, allele repair** (`allele_repair`; design and tests from two reviews, the rule reproduced from scratch; what else was tried is in [RECORD](RECORD.md#allele-repair-on-flat-libraries-what-was-tried-first)): grouping from each build's stage 06 outputs with its own settings, scored against the adopted sets (sets recovered, Mb in a minority set; 0.3.30 against 0.3.31). Groups are identical to the review tool's on all 13 builds, and outputs and logs byte-identical on 12 (its curated-label notes left out). On HG002 v2 the two sets of the split are numbered the other way round: the tool's order of the split parts followed Python's hash seed, and 0.3.31 sorts chains there, giving the same files under two hash seeds.

| Build | 0.3.30 | 0.3.31 | Final flags; does one point at the error? |
|---|---|---|---|
| 292 | 7/9, 4.1, no warning | 9/9, 0 | 0 |
| 17Q015 | 6/9, 25.2 | 9/9, 0 | 1 (a real phase conflict, c7) |
| IrPhSD_3284 | 6/9, 35.3 | 9/9, 0 | 1 (a three-group set) |
| IrPhSD_3252 | 4/9, 46.7 | 9/9, 0 | 2 (three-group sets) |
| HG002 v2 | 18/23, 163.1 | 23/23, 1.6 | 6; by set only (the chr21/chr22 split, three chains under 1 Mb) |
| irma | 6/9, 30.3 | 9/9, 1.6 | 2; yes (names chain0062) |
| IP21 | 4/9, 39.9 | 7/9, 7.9 | 5; yes (both misplaced chains, through their allele pairs) |
| IrPhSD_4346 | 4/9, 25.1 | 7/9, 8.8 | 5; partly (2 of 3 chains named) |
| IrPhSD_4153 | 8/9, 1.9 | 8/9, 1.9 | 1; yes (the translocation-tip allele pair, 8 links) |
| minneola | 9/9, 0 | 9/9, 0 | 1 (two chains the curator unassigned at D05) |
| WatsonsChoice, 13Q010 (chromosome-first, untouched), HG002 v1 | correct | correct | 0 |

- **Wrong groupings 9 to 5, every one flagged;** 292 was wrong with no warning before.
- **The fitted threshold.** Own over target Hi-C under 1.10: at 1.0 292 returns to 7/9 and IrPhSD_4346 falls to 4/9; at 1.2 IrPhSD_4346 falls to 5/9. The X thresholds (1.15-1.35, 1.1-1.3) change no score. The build-relative thresholds matter only on HG002 v2 (fixed ones: 21/23, 80.2 Mb).
- **With `refine_chroms` forced on** only IrPhSD_3284 differs (7/9, 4.8): refinement stays opt-in.
- **Not tested:** stages 08 onward with a three-group set (7 builds have one; each is a D05 warning, so the run stops for a curator there), ploidy above 2 (the repair is off), and a build run end to end on the HPC.

`test_allele_repair`, `test_allele_repair_split_and_alarm`.

**0.3.30, `refine_chroms` with an unpaired group alone in its set**: such a group's chains had no reference left once their own group was excluded, scored against 0, and moved into whichever set had any Hi-C, often the one holding their allele partners through mis-mapped reads. They are now placed as a shared chain is: the best set over the runner-up by `--refineRatio`, allele partners left out. Grouping with `refine_chroms` forced on, every HPC build from its stage 06 outputs, scored against the adopted sets (Mb in a minority set, refine off / 0.3.29 / 0.3.30):
- **Better:** IrPhSD_3252 46.7 / 94.1 / 5.8; IrPhSD_4346 47.7 / 84.1 / 25.1; IP21 39.9 / 74.6 / 39.9; HG002 v1 0 / 285.4 / 0.
- **Slightly worse than 0.3.29, still better than off:** irma 30.3 / 0 / 1.6 (9/9 sets); IrPhSD_3284 35.3 / 0 / 4.8 (9/9 to 7/9 sets).
- **As in 0.3.29:** 17Q015 25.2 / 0 / 0.
- **Unchanged:** minneola, WatsonsChoice, 13Q010, 292 and IrPhSD_4153. HG002 v2 is damaged by refinement in both versions (163.1 / 368.3 / 368.3): the 1.6 x median size test calls its largest chromosomes suspect, so `refine_chroms` stays off by default.

`test_refine_chroms_unpaired_set`.

**0.3.29, a founded set for a collapsed chromosome, and balanced scores on flat libraries** (design from the Fable 5.2 review in `review/seedless_chromosome/`): IrPhSD_4153 from its stage 06 outputs, no edits, scored against the adopted sets: 9 sets and 18 groups, every adopted set one set (5 before), 1.9 Mb in a minority set (9.6), shared chains 115.3 Mb right, 0 wrong, 2.1 Mb unassigned (66.1 / 0 / 51.3). The same with `refine_chroms`. Grouping outputs byte-identical to 0.3.28 on 17Q015, 292, WatsonsChoice and 13Q010 (flatness 1.98-3.41, no unseeded component). soy123's ploidy-2 attempt (an inbred sample): no set founded, 18 unseeded components alarmed; in haplotype-first mode 17 shared chains (14.5 Mb) placed by component, after one component attached by Hi-C. `test_found_set`.

Wider run, the same day, on every HPC build, against each build's adopted groups (`final.tsv` after D05/D06 edits):
- **Byte-identical to 0.3.28:** irma (flatness 1.73), IrPhSD_3284 (2.12), soy123 at ploidy 1 (3.37), and HG002 in both builds (1.77, 1.92).
- **Flat libraries, under the 1.7 gate, all better or equal** (adopted sets recovered, then Mb in a minority set, 0.3.28 against 0.3.29):

| Build | Flatness | Sets recovered | Minority Mb |
|---|---|---|---|
| minneola | 1.37 | 4/9 to 9/9 | 61.4 to 0.0 |
| IrPhSD_4153 | 1.40 | as above | as above |
| IrPhSD_4346 | 1.41 | 1/9 to 2/9 | 121.4 to 84.1 |
| IP21 | 1.51 | 3/9 to 4/9 | 72.3 to 39.9 |
| IrPhSD_3252 | 1.59 | 4/9 to 4/9 | 53.5 to 46.7 (shared 1.2 Mb wrong to 0) |

- **The gate.** Balanced scores forced on with a higher gate:
  - better on irma (6/9 to 9/9, 30.3 to 0 Mb) and 292 (7/9 to 9/9, 4.1 to 0 Mb);
  - unchanged on HG002 v1, 13Q010 and WatsonsChoice;
  - worse on IrPhSD_3284 (35.3 to 37.6 Mb), 17Q015 (25.2 to 53.7 Mb) and HG002 v2 (18/23 to 15/23, 163 to 206 Mb).

  With HG002 v2 at 1.92 and irma at 1.73 there is no clean cut above 1.7, so the gate stays at 1.7.
- **IrPhSD_4153 trial on the HPC:** a copy of the build reset to stage 07, with its group and order edits cleared and D05-D07 recorded unchanged, run through stage 09. Ordering was 145/149 adjacent pairs collinear against the reference, against 162/163 for the hand-curated build. Chromosome 7, from the founded set, was 18/18 on both haplotypes, in the same chain order as the adopted build. The other differences:
  - chromosome 2's second haplotype is out of order around the 850 kb core (chain0034/chain0038);
  - the 09+02 component's shared chains are left for D14;
  - one pair each sits at the t(3;8) and t(5;9) breakpoints.

  The trial then ran stages 10-15 on 0.3.29 with every decision accepted unchanged (no tails, joins, breaks or phase switches) and stopped at D12/D13. Against the hand-curated build: 597.2 against 609.1 Mb, 24 against 15 gaps, contig N50 25.9 against 28.7 Mb, telomeric ends 21 against 23 of 36, compleasm complete 94.4/92.4% against 97.7/98.6%, gene copies short of two 307 (137 absent) against 106 (27). Most of the 12 Mb is the 4.9 Mb of shared chains in the component joining chromosomes 9 and 2 (chain0068, chain0076, chain0117, chain0130 and others, carrying at least 66 short genes), which appear on both haplotypes once placed; the rest is the 2.16 Mb of tails accepted at D16. Stage 15 took about 4 h (read mapping about 1 h per haplotype), not the 1.5 h its banner gives.

  **The improvements do not remove hand curation.** 0.3.28-0.3.29 recover the chromosome sets and most shared chains on a flat library, but by design they leave everything a wrong call would duplicate or misjoin: a component that spans two sets, tails, and gap edges. On this build that was about 2% of the sequence and 3-6% of the genes. What placed it by hand, beyond what D14 and D16 already describe:
  - **Across the t(5;9) translocation** (D14, `shared_in`): chain0124 has graph links to a chain of each group (der5 and normal 9). chain0076 and chain0068 have none to a group, but pairwise O/E 2.0-2.4 to chain0124 and to each other, and a 2-hop link between them, so they follow chain0124 into the same two groups. Placing a shared chain by Hi-C to *another shared chain already placed*, not to a set, is the step 0.3.29 does not take.
  - **The chromosome 2 shared chains** (18 chains): 1-3 hop graph links plus pairwise O/E 1.8-4.3 to chains of that chromosome, checked against the alleles of its arms.
  - **Gap edges (stage 13 alarms):** q20 read tails from both a chr8_h1 and a chr9_h1 gap enter unplaced chain0294, and from a chr4 gap enter chain0084 and chain0234. Candidates for D11, each to be tested against the graph path, the homolog and Hi-C; not acted on in the trial.

**0.3.28, shared chains placed by the graph:** grouping rerun on four citrus builds, scored against each build's reference by aligned bp. IrPhSD_4153 (flat Hi-C): 0 to 67.1 of 121.2 Mb placed, none wrong. 17Q015 and 292: no change. WatsonsChoice: 46.3 to 48.3 Mb, no new wrong call. `test_shared_graph_walk`.

**0.3.27, emptied chromosome set:** stage 09 no longer stops when a group edit empties a chromosome set (`test_order_empty_chromosome`).

**0.3.26, warnings for an inbred sample at ploidy 2:** on the four citrus builds, no new alarm (0-4% of long-unitig sequence collapsed, 0-4% of seed bp shared). On soy123's ploidy 2 attempt, rebuilt from its archived files, stage 04 alarms at 85% collapsed and stage 06 at 99% of seed bp shared. `test_inbred_warnings` covers all three, and found `hic_group.py` failing when only one chromosome had haplotype-specific seeds: fixed.

**0.3.25, report LLR thresholds from Hi-C depth:** run LLRs for the four citrus builds' search orders and for soy123 at three depths (`soybean/diag/prior_scaling/llr_audit`). Raised by max(1, H / 4,831), the run-flip alarm gives the same counts on the citrus builds (2, 1, 0, 2) and none on soy123 at full depth or at 1/25, where the fixed value gave 2 and 0. Blind counts moved by at most one run on citrus; on soy123 102 to 115, the count at 1/25 depth.

**0.3.24, order bonuses from Hi-C depth** (review/prior_scaling): at max(20000, 12 x H) the four local citrus builds keep the same scaffolds in all 81 groups (4 written the other way round); HG002 stays at 20000. On soy123, run locally on its stage 09 inputs with 0.3.23: 23 inward telomeric ends in 17 groups at 20000, 1 (a weak telomere call) at 480,000 and above, links honoured 1,559 against 1,588. Thinned to 1/4 and 1/25 of the pairs, the bonus needed fell to 40,000-80,000 and 5,000-10,000. Stage 15's homolog block now runs at ploidy 1 (`test_validate_one_haplotype`).

**0.3.23, fixes and speed-ups from an external review (Fable 5.2), against 0.3.22:** orders, scores, accepted moves and random totals byte-identical on all 30 synthetic checks and all 81 stored runs. Logs differ only in the margin, which 0.3.23 redefines, and in a new warning when score tables outgrow `--memoGB`. With the old definition 33 of 164 groups logged a margin of 0; with the new one none do, so every one of those ties came from low-information chains. The C and Python margins agree on 320 random inputs; about 3% differed before. WatsonsChoice c8 (62 + 61 chains) went from 70 s to 21 s.

**Mutants.** Eight deliberate errors were made in the kernel, and all eight were caught. Five were caught by `test_order_kernel_identical`, which checks the kernel against its own Python path in seconds: rounding ties up, an unmirrored memo key, the wrong link-bonus end, accepting a move that does not improve, and stage 1 counting low-information pairs. The other three were caught only by `order_identity.py synth`:
- adding the telomere terms one at a time, and skipping one candidate too many, were caught by the hex traces;
- summing pairs in reverse order failed the kernel's own check against `total_py`, so the run fell back to Python and said so in its log.

A ninth mutant, a retired memo table left uncleared, makes the run hang, and it was stopped.

## Unitig cuts (0.3.38)

Unit tests cover the cut (`split_unitigs.py`, PAF cutting exact on both strands, checked on 3,867 random alignments in review), cut links in each reader, the cut units (`chainlib.core_units`, `test_rescue_cut_units` with a misjoin piece beyond the unit), the rescue's rounds after the unit pass, and the stage 11 tail-cut alarm. Builds replayed with the branch: 292 from stage 06 with no inside row (byte-identical to the base, but with `hub_cores.py` and the rescue reverted: plumbing only); 292 from 05 and from 07 with automatic hub breaks (292 has no inside cut: its breaks fall between unitigs); IrPhSD_3252 from 07 with 15 inside cuts (HPC); minneola to D13 with inside cuts (adopted); and 292 end to end from 07 after the rebase onto 0.3.37 (`group_method: cluster`, `order_method: search`, D10's `overlap:N` rows taken: the four overlaps joined, no changed chromosome call wrong by the reference). Only minneola and IrPhSD_3252 had a cut inside a unitig, and both ran on the branch before the rebase. Results in [RECORD](RECORD.md#unitig-cuts-at-collapsed-hubs-minneola-292-irphsd_3252-0338-2026-12).

**Without a cut** the branch still changes stage 07, through `hub_cores.py` and the rescue's rules. Stage 06's hub-core step and stage 07 replayed on copies of four saved builds, with 0.3.37 and with 0.3.38 (same decisions and edits; `group_method: cluster`):

| Build | Hub table 0.3.37 / 0.3.38 (rows) | Hi-C groups | Chromosome changed | Placed by 0.3.38 only / 0.3.37 only | Other haplotype | Reference check of changed calls |
|---|---|---|---|---|---|---|
| 17Q015 | 17 no / 9 share, 7 check, 2 yes | identical | 0 | 6 (0.89 Mb) / 11 (2.36 Mb) | 17 chains, 3.34 Mb | 1 new call right, 8 gone, 52 relabelled or swapped on the right chromosome |
| WatsonsChoice | 7 no / 5 yes, 1 share, 3 no | identical | 0 | 4 (0.41 Mb) / 6 (1.02 Mb) | 41 chains, 4.67 Mb | 2 new right, 13 gone, 59 on the right chromosome |
| 292 (hand cuts, no inside) | 13 no / 8 share, 5 yes, 1 no | identical | 0 | 8 (1.15 Mb) / 10 (2.10 Mb) | 19 chains, 3.84 Mb | 8 new right, 4 gone, 51 on the right chromosome; 1 shared core (chain0101b) newly given its chromosome, right |
| 13Q010 (ploidy 3) | none / none | identical | 0 | 0 / 0 | 0 | unchanged |

- Every chain that changed haplotype is a coin flip in 0.3.38 (`arbitrary`, `allele_of_arbitrary`, `graph_of_arbitrary`). Of their 0.3.37 calls, 0.6-1.8 Mb per build were `graph`, `allele` or (292, 0.24 Mb, chain0101 at 2.08 times the next group's score against 2.01) `hic`: evidence that ran through a chain D14 shares (no longer a rescue candidate) or through a coin flip. The reference is haploid, so which haplotype was right is not known.
- Chains placed by 0.3.37 only are mostly hub-core chains the new table calls `yes` or `share` (now `collapsed`, for D04 and D14) and chains the D14 edits share. On a saved build those decisions predate the table: with 0.3.37's table, 0.3.38's own rules leave out 0.4-0.7 Mb against 0.1 Mb. A `share` row that D14 does not act on leaves its chain unplaced.
- Scored against the adopted groups (`scripts/review/evaladopt.py`): every adopted set recovered by both; left out 0.1 to 2.1 Mb (17Q015), 0.1 to 0.9 Mb (WatsonsChoice), 5.8 to 6.6 Mb (292); other haplotype 28.8 to 31.1, 0.1 to 4.6 and 4.1 to 5.4 Mb. The adopted groups came from 0.3.37's rules, so the other-haplotype figure measures agreement with its coin flips as much as error.
- A first version of the cut units made every shared chain a unit of its own, broken or not, and gave it its graph component's chromosome (`cut_unit_graph`): 9 more shared cores and 7 more chains on 292, all on the reference's chromosome, but not what a cut unit is for. A unit now needs a piece next to a core.

**Are the new hub rows collapsed cores?** The rows 0.3.38's hub test calls `yes`, `share` or `check` where 0.3.37's said `no`: 37 (17Q015 18, WatsonsChoice 6, 292 13). For each, the run's median unique-read depth over haplotype depth, and the fraction of the run covered by allele blocks (`10_groups/alleles.blocks.tsv`, either side). A collapsed core holds both haplotypes, so it should read 2x unique with no allele partner; 1x sequence reads at most 1x and usually has one. Controls are stretches of the same lengths at random places, seed 1, in chains classed specific with no hub row: (a) drawn uniformly over all specific sequence, (b) in a chain of 0.5-2x the hub chain's length.

| Build | Rows (yes / share / check) | Unique / haplotype depth, median (min) | Allele cover, median; rows over half | Control a: unique, cover; over half | Control b: unique, cover; over half |
|---|---|---|---|---|---|
| 17Q015 | 18 (2 / 9 / 7) | 2.04 (1.66) | 0.00; 0 | 0.87, 1.00; 15 | 0.02, 0.98; 14 |
| WatsonsChoice | 6 (5 / 1 / 0) | 1.98 (1.71) | 0.01; 1 | 0.66, 0.61; 3 | 0.39, 0.82; 4 |
| 292 | 13 (5 / 8 / 0) | 1.86 (1.70) | 0.00; 0 | 0.65, 0.94; 9 | 0.00, 1.00; 11 |

No control stretch reads 1.5x unique or more; no new row reads under 1.5x. Rows that fail:
- WatsonsChoice chain0068 (`yes`, 50 kb at 1.71x): allele blocks cover all of it (de 0.07-0.09 to chain0084 and chain0111), and the chain is 54% repeat. Probably a repeat both haplotypes share, not a hub; it needs a look at D04 before its cut is taken.
- Two WatsonsChoice runs read 9.5x and 9.9x unique (chain0042 50 kb, chain0051 180 kb, `yes` before the bound): a high-copy collapse, not two haplotypes. `hub_cores.py --sharedHi` (the shared class's upper bound, 2.68x haploid at ploidy 2; stages 05 and 06 pass it) now calls such a run `no`. On the other three builds no row was over it, nor on IrPhSD_3252's table (highest run 133, under the bound for any haplotype depth that its lowest run, 96, allows).

**IrPhSD_3252 on 0.3.38, stages 07 to 15, three ways (2026-12-22).** The cut-unit run's work directory (stages 05 and 06, the hub table and `split_unitigs.py`, from the branch before the rebase: 9 unitigs cut into 22 pieces, 13 cut links) was reset to 07 and run to D13 with 0.3.38 as `cluster`/`search`, `joint`/`search` and `cluster`/`count`, decisions recorded unchanged except D10. Full numbers in RECORD.
- **First attempt confounded by carried group edits.** The cut-unit run's hand D05/D06 rows were written against its own groups; under 0.3.38's grouping two `group with:chain0025` rows and a `pair with:chain0004` row put chr09 chains into a chr03 group and filed it under chr09 (one chr03 haplotype, three chr09; compleasm h2 S 84.8%). A local stage 07 replay plus `apply_group_edits.py` reproduced the run's groups exactly; with the 14 stale rows commented out, and for cluster two new D06 rows for chr02 chains that 0.3.38's clustering put with chr05 (flagged by its own group review and D06 warning), every set is one reference chromosome twice. The two rows are wrong under joint, which already places those chains: carried `with:` rows are grouping-specific too (TRAPS T24).
- **`group_method: cluster`, `order_method: search`:** at trial_unit's level (14 gaps, compleasm S 97.47/97.65, 99 gene copies short against 103). 13 of 13 cut links joined; no tail alarm.
- **`order_method: count`:** validate measures identical to cluster's although some groups are ordered differently; 13 of 13 cut links joined. Its one homolog proposal (not accepted) was right: it turned the 60 kb core `chain0046d` round in g13, the haplotype that lacks the piece `chain0046c` between it and `chain0046b`.
- **`group_method: joint`:** 12 of 13 cut links joined; the miss, `chain0047+|chain0047b-`, comes from the stale row below. Joint's other differences (24 gaps, h2 copies 11-16% short on five chromosomes, 42 2x specific chains) are spread over the genome, not at the cuts.
- **D10 `overlap:N`:** IrPhSD_3252 has none, so still untested next to a cut.

**Two faults these runs showed, fixed after them.** Both fixes have since been through a full build (below).
- **A row written before the cut now names a core.** The D13 row `chain0047 group with:chain0001` was for a 3.16 Mb 1x arm. D04 cut that chain into six pieces, and `chain0047` is now the first, an 840 kb core at 118x (class `shared`, 81% of windows at 2x). The row held it on one haplotype in the cut-unit run and in all three 0.3.38 runs (it heads their 2x lists), and under joint it parted the core from its arm `chain0047b`. `apply_group_edits.py` now lists such rows in `10_groups/final.edit_cores.tsv` (`unshared`, `cut_apart` with `--cutLinks`), and stage 08 raises them. On the saved edits of these builds it flags that row alone; minneola and 292 none. Without the row every cut link has a group in common, under cluster and joint.
- **Nothing tied the pieces either side of one the haplotype lacks.** Cut links are between neighbours, so where a 1x piece sits in the other haplotype its two neighbours had no link: `chain0046d` was written backwards in all three runs, `chain0047c` misplaced on chr08. `make_order_links.py` now links the neighbours (`cut_skip`), an order only: `build_scaffolds.py` leaves its gap there. minneola and 292 get the same links as before, to the byte.
- **Replayed** at stage 09 on chr07 and chr08 (cluster/search, cluster/count, joint/search; the old code gives the runs' orders exactly). With both fixes all present pieces of every cut unitig are in order, and the three agree on chr08 h1. There `chain0012` (11.1 Mb) turns round, and the core `chain0001b` moves to its other end, against the runs' order, which the cut-unit run has too. For the new direction: the reference, the other haplotype, and the pairs of the two chains only h1 holds (`chain0012`'s left tenth has 177 pairs to the 5 Mb of `chain0002` it now faces, its right tenth 76). Against: the search's whole Hi-C score still prefers the old direction by about 1,700, links aside, probably through the shared cores' pairs, whose haplotype is not known.

**Built with both fixes** (IrPhSD_3252, `cluster`/`search`, from stage 07 to D13 without the `chain0047` row, on the code from before the merge with `main`; numbers in RECORD).
- **The fixes do what the replays said.** `final.edit_cores.tsv` has no rows, the three `cut_skip` links are there and leave their gaps, 13 of 13 cut links are joined. Orders differ from the run without the fixes only on chr08_h1 and in the direction of `chain0046d` in g13. Both haplotypes of chr07's shared run and of chr08's now have the same order; the cross-check no longer disputes chr08_h1, 4 junctions contradict a homolog against 6, and adjacent pairs collinear with the reference go from 189 of 196 to 191 of 197.
- **Only chr08_h1 changes in size or gaps:** 0.9 Mb longer, still 4 gaps. `chain0047` is on both haplotypes and off the 2x list, and 11 more gene copies are placed (88 short against 99; compleasm S h1 97.86% against 97.47%). The gain widens a length difference that was there: chr08_h2 is now 2.9 Mb (7%) shorter than h1, enough for the length alarm, with telomeres at both ends and no gap.
- **`chain0012`'s new direction holds.** Tested on the unique pairs between it and `chain0002`, in 100 kb bins weighted by each bin's contacts with other chromosomes, distance decay taken from the other scaffolds. Of the four layouts (either direction, `chain0001b` between them or on the far side) the new one is best, by a log likelihood of 148 over the old and 57 over the next. Contacts per unit weight rise all along `chain0012` towards the end that now faces `chain0002` (0.30 to 0.78), as in the same stretch of h2 (0.50 to 1.53). The same test gave the built direction for 84 of 85 blocks of that length on the other scaffolds (overlapping, so not independent). The signal per pair is weaker than most of theirs: 20 per 1,000 pairs, against a median of 91 and a tenth percentile of 45. No read crosses the gaps at either end, so this rests on Hi-C, the reference and h2.
- **The whole Hi-C score's preference for the old direction** (about 1,700) is not borne out by the unique pairs. Why it prefers it was not traced; the shared cores' pairs are the likely cause.

**Still to test.**
- Stages 05 and 06 on 0.3.38 with inside cuts (the side rule for `yes` rows, `--sharedHi`, `split_unitigs.py` after the rebase): IrPhSD_3252 from stage 05.
- D10 `overlap:N` rows next to a cut.
- **The other builds with inside cores** (HG002 10, 17Q015 13, IP21 8, WatsonsChoice 4) have been replayed at stage 07 only, without a cut.

**Merged with the haplotype checks of `main` (0.3.39, 2026-12-22).** `main` brought joint grouping at any ploidy, its review tables, the phase scripts, a reworked `choose_bridges.py` and the checks for joins that change haplotype ([RECORD](RECORD.md#joins-that-change-haplotype-before-d04)).

- **Without a cut nothing moves.** `group_joint.py` with every option stage 07 gives it writes `main`'s files byte for byte on 14Q044, IrPhSD_4346, IP21 and human_v2 (25 phase rows), and without `--cutLinks` on 292, IrPhSD_3252 and minneola.
- **With cuts, joint grouping** gives this branch's groups on IrPhSD_3252 (13 cut links) and minneola (4). On 292, 15 chains (32.9 Mb) differ, all from `main`'s own changes: the cut links move no chain there.
- **Stages 07 to 09 through the driver** on a copy of the 292 inside-cuts trial, with its reads. `cluster`/`search`: 150 of 151 files as before the merge, the bridges among them, two of which cross a cut; the other, `chain_forks.txt`, has the same rows, in an order that changes from run to run on either side. `joint`/`count` runs through.
- **Phase tables next to a cut.** They stopped with a `KeyError` or lost the D04 position where a cut unitig's piece borders a join. Fixed (`chainlib.UnitigCuts`): all 1,094 joins of the minneola and 292 layouts go back to their D04 position, 4 of them beside a piece. Unit test `test_inside_cut_on_the_same_chain` runs stage 06's steps on a chain with a phase break and an inside cut.
- **Cut cores above ploidy 2**, joint grouping, 120 made-up genomes of ploidy 3 and 4: 1,072 of 1,080 cores on the right haplotypes with the cut links, 1,056 without. 7 of the 8 wrong ones are called `arbitrary`, and every such call is marked for review. Stage 06 still refuses inside breaks there: `hic_group.py` does not see the links, and no real build has tried it.
- **A hand link from before a cut** can name the wrong piece, as a group edit can. In that trial `edits/order_links.tsv` joins `chain0097-` to `chain0076+`, which is now the cut edge of the first piece. The 85 kb graph link the row describes is at `chain0076c+`, the old chain's right end. The hand link wins over the cut link. Stage 09 now lists such rows (`review/hand_links.py`, `12_shared/hand_links.tsv`) and the report raises an alarm: it names `chain0076c+` on that trial, and gives nothing on the local builds of eight samples that have hand links. It changes no link.
- **Second check of the merge,** by the author of the cuts. IrPhSD_3252 with both fixes of 0.3.38: stage 09 on two chromosomes a run (`cluster`/`search`, `cluster`/`count`, `joint`/`search`) gives the orders and links of before the merge byte for byte, `cut_skip` links among them. 292's 15 chains all change chromosome set: chain0036, 46, 76c and 97 now go to chr8, where the curated build has them, and `joint` has 15.3 Mb elsewhere than `cluster`, 27.3 before.
- **A phase break and an inside cut on real data.** 292, with its reads: `join_phase.py` and `phase_trial.py` propose two breaks (chain0054, chain0121). With those, one made up on chain0076 at the unitig junction next to its inside cuts, and one row given twice, stage 06's cutting steps give every piece the sequence of its stretch of the old chain (4 chains, 10 pieces), all 3 cut links, and all 445 joins go back to their D04 position.
- **Not run:** stage 10 onward on the merged code, and the mappings of stage 06 and what follows with both kinds of break.

## An inbred sample at ploidy 1, and joint grouping on deep Hi-C (0.3.42, 2026-12-22)

What the changes are for is in [RECORD](RECORD.md#an-inbred-soybean-both-alleles-in-one-scaffold-soy123-2026-12). 230 unit tests.

- **Joint grouping, 14 saved builds** (`tests/grouping/real_builds.py`, against 0.3.39). The adopted sets recovered are the same on all, and so are the Mb in a wrong set and on the other haplotype, or lower. Left out: 12.3 Mb for 16.5 on IrPhSD_4346, 15.3 for 16.1 on WatsonsChoice, 38.1 for 37.9 on 17Q015, the rest the same. 13Q010 and 14Q044 keep their group tables byte for byte. Applied to every pair of chains instead, the same limit took WatsonsChoice from 2 to 136 Mb on the other haplotype, IP21 from 19 to 71 and 292 from 6 to 22: that version was dropped.
- **Made-up polyploids** (`polyploid_cases.py`): 32 of 32 right before and after, line for line.
- **The rule for satellite chains** acts at ploidy 1 only: 11 citrus builds at ploidy 2 and 3 are byte-identical with and without it. No made-up genome tried shows the chr14 fault; the unit test holds the limit itself, and soy123 is the evidence that it matters.
- **`allele_clip`:** off, `allele_table.py` writes soy123's three tables byte for byte as the finished build has them; on, as the patch it came from. What it does to grouping is in [IMPROVING](IMPROVING.md).
- **Whole-unitig trims** (`readfill.py`): the depth check on soy123's four refused gaps reads 0.97, 1.19, 0.99 and 1.98 copies, and 0.81 and 0.94 at two more in a trial's layout. The 1.98 is the join raw reads had shown to be wrong. No other saved build has a refused trim. The unit test runs `readfill.py` with minimap2 on a made-up overlap at one and two copies' depth, and without depth.
- **`review/placed_copies.py`** gives its author's table for the finished build byte for byte.

## The mode trial's fixes (0.3.43)

What was changed, and why, is in [RECORD](RECORD.md#the-mode-trials-issue-log-0343-2026-12). The unit suite has 478 tests, and all pass.

**How.** Thirteen packages, each built by one agent and tested by one or two others, who wrote their own cases; what they found was mended, and the gap filling and the unplaced components were checked once more. The inputs were saved tables of up to 15 finished builds and of the trial's runs. **Scripts were run one by one on those tables, seldom as stages.** Six of the citrus builds are one clone, so 12 citrus builds are fewer than 12 votes.

### One genome made again: IP21, stages 01 to 11

On commit 6618918. Nothing after it touches stages 01 to 11, so the run stands for 0.3.43. Same decisions as in the trial's shared start, then the three raw runs, with no edit after stage 06.

| | A (`cluster`, `search`) | B (`cluster`, `count`) | C (`joint`, `count`) |
|---|---|---|---|
| Placed, 0.3.42 / 0.3.43 | 601.16 / 601.16 Mb | 601.16 / 601.16 | 637.66 / 636.28 |
| Gaps | 12 / 12 | 12 / 12 | 26 / 24 |
| Unplaced | 86.07 / 86.2 Mb | 86.07 / 86.2 | 47.1 / 48.79 |
| In the wrong set or haplotype, by the published Murcott | 16.3 / 16.3 Mb | 16.3 / 16.3 | 31.9 / 28.4 |
| Same sequence on both sides of a gap | 2 / 2 places | 2 / 2 | 4 / 2 |
| Alarms from stage 07 on | 19 / 26 | 27 / 33 | 34 / 37 |

IP21 is a mixture of two cell populations, and the published Murcott is a plant without their exchanges. About 12.8 Mb of the "wrong" sequence (`chain0022`, 8.4 Mb, and `chain0043`, 4.4 Mb) is probably right for the majority of the cells. It is the same in every arm and both versions, so the comparison stands.

- **Chains:** 285 of 287 are the same, unitig for unitig. The false link is gone, so `utg000019l` now joins `utg000030l`, by an exact 95 kb overlap (3.5 Mb). One chain of 168 kb (`utg000355l`) stays in by a rounding of depth: 122.7 against a cut of 121.5, where the old mapping gave 121.4.
- **A and B:** no chain moved. Two bridge arms changed in each, both by the rule on arms few reads carry: chr05_h1 from an arm at 17x to one at 58x, chr07_h2 from 2x to 39x. The second is the junction of issue 79.
- **C:** an old 3.5 Mb chain of chr07 is right now. A 2.5 Mb one is left out, by a rule that did not change ([IMPROVING](IMPROVING.md#not-yet-tried), row 98 of the log). Bridge chains of 1.9 Mb on chr07_h1, 1.2 Mb of it written in the old build, are unplaced now too.
- **The unplaced parts.** `cluster` leaves them out as before, but the 07 report of A and B now names them: 84 chains, 32.1 Mb, and 30 chains, 6.9 Mb, with ready rows for all 12 hubs, all on one chromosome set, chromosome 2. In the published Murcott the best hit of each of the 114 chains is on chromosome 2. Two satellite chains (7.6 Mb) have only about half their length there, the rest on unplaced sequence, and one of 178 kb is split with chromosome 7.
- **The ready rows alone.** A copy of B with the 13 hub rows of its own stage 07 report as group edits, no other judgement, stages 08 to 11 with the real reads: 627.51 Mb placed for 601.16, 11 gaps for 12, 58.76 Mb unplaced for 86.2, the same two places with sequence on both sides of a gap, and the same 16.3 Mb wrong by the key. The key can say little about the 26 Mb: the two haplotypes are nearly identical there. The order inside was not checked.
- **Pieces cut out and put back** (`cut_recover.py`, three sets), 0.3.42 / 0.3.43: 117 / 118 of 162 with `count` on the groups of `cluster`, 122 / 117 of 180 on those of `joint`; `search` 103 / 103 and 102 / 100. The groups of `joint` changed, so its pieces are not the same ones.
- **What it does not test:** the rule on restored arms (IP21 keeps its two), and stages 12 to 15.

### Three more raw reruns: 14Q044, IrPhSD_3252 and minneola, stages 07 to 11

On 0.3.43, from copies of the trial's finished stages 01 to 06, with no curation. The tables of stages 01 to 06 are therefore 0.3.42's, and the changes to those stages are not in this test.

| 0.3.42 / 0.3.43 | Placed, Mb | Gaps | Unplaced, Mb | Written twice, kb | Same sequence at a gap |
|---|---|---|---|---|---|
| 14Q044 A | 613.13 / 613.13 | 32 / 32 | 16.97 / 16.97 | 557 / 557 | 10 / 10 |
| 14Q044 B | 613.17 / 613.16 | 32 / 32 | 16.97 / 16.97 | 538 / 538 | 10 / 10 |
| 14Q044 C | 616.21 / 616.25 | 35 / 35 | 13.25 / 13.25 | 610 / 536 | 10 / 10 |
| IrPhSD_3252 A | 633.34 / 633.34 | 11 / 11 | 50.62 / 50.76 | 0 / 0 | 0 / 0 |
| IrPhSD_3252 B | 633.34 / 633.34 | 11 / 11 | 50.62 / 50.76 | 105 / 105 | 1 / 1 |
| IrPhSD_3252 C | 632.75 / 632.75 | 15 / 15 | 49.84 / 49.91 | 105 / 105 | 1 / 1 |
| minneola A | 597.34 / 597.34 | 27 / 27 | 110.88 / 110.69 | 0 / 0 | 0 / 0 |
| minneola B | 597.34 / 597.34 | 27 / 27 | 110.88 / 110.69 | 0 / 0 | 0 / 0 |
| minneola C | 638.03 / 638.39 | 224 / 225 | 66.39 / 66.03 | 26 / 26 | 2 / 2 |

- **Order, where it changed, against the trial's curated builds.** Better: on IrPhSD_3252 C 2.15 Mb of chr04 goes from the wrong end to the right one, the right way round. On minneola B chr05_h1 stands in the curated order and direction throughout, where 10.4 Mb was turned and out of order; chr05_h2 likewise for 1.8 Mb. On minneola C chr05_h1 is in the curated order and direction too (14 Mb was not), though it still mixes the two haplotypes, and 1.5 Mb of chr05_h2 is in its place, still turned. Worse: on 14Q044 C 4.6 Mb near the start of chr02_h1 is turned. The old order was wrong there too (2.7 Mb), the older adopted build has a third order, and the report flags the new junctions as uncertain (confidence 4.1). The curated builds are no independent truth: agents made them, with Hi-C among the evidence.
- **Not in the right place in either version:** 1.7 Mb of chr05 on minneola B's chr04. One repeat chain of 0.36 Mb of chr05 is newly placed on minneola C's chr02_h1, wrongly.
- **Bridge arms.** Four junctions changed by the rule on arms few reads carry. The old arms have reads at 15x and 18x (IrPhSD_3252 chr03_h2 and chr09_h1; the new ones 100x and 111x, two copies) and at 11x and 21x (minneola chr03_h2; now 56x and 62x). At the fourth, 14Q044 chr06, the reads at the arm's two ends go from 20 and 3 to 39 and 27. At three of the four the trial's curated build still holds the arm with fewer reads. **Little hangs on it at three:** on IrPhSD_3252 and minneola old and new arm are the same sequence (0, 3 and 3 bases differ over 62, 71 and 189 kb), and on minneola raw reads fit the old arm about as well. Only at 14Q044 do the two differ, by 3.6%. So the depth of an arm in corrected reads does not show that its sequence is wrong: where two arms are nearly identical, the mapper and the correction share the reads out between them.
- **Pieces cut out and put back, `count`:** 860 of 1,224 right for 871, the four genomes and both groupings together. Piece by piece, where both versions had the same piece, 30 were won and 33 lost (p 0.80); wrong at confidence 10 or more, 17 of 475 for 18 of 468. **So the gain on the twelve saved builds is not seen here, and no loss either.** `search` gives the same answer on every piece of the three genomes, as it should: nothing in it changed.
- **The confident wrong junction on IrPhSD_3252** (g15 of its adopted groups, [RECORD](RECORD.md#what-changes-a-default-outcome)) does not turn up in these three runs.

### What each package was tested on

| Package | On what, and the result |
|---|---|
| Joins (3, 5 to 7, 10, 67) | 15 builds. Chains of two chromosomes joined on purpose are raised at 8 of 24 on minneola and 9 of 25 on IrPhSD_4346. Of joins that leave the longer overlap, 13 of 13 with trio truth change haplotype. `join_phase.py` with reads on 292 only |
| Graph links (95) | 34,210 links of eight whole graphs: 1 fails, the known one. 27,098 between chain ends of seven more: 0. Six kinds of made-up false link: 6 of 6 fail. Made-up true overlaps in arrays: 2 of 80 fail, both 1% different |
| Hubs and depth (4, 11, 12, 17, 41, 50, 56, 78, 79) | Ten to 15 builds. Class and shared candidates as before on 15; groups as before on WatsonsChoice, stages 06 and 07 whole. The arm rule: 4,654 junctions, 11 change |
| Hub table and rescue (41) | Ten citrus diploids, the rescue with the old and the new table: 4 rows change, no call and no group |
| Short hubs (12) | 40 runs of stage 07 (ten builds, both groupings, rescue off and on): every group table as before. 264 of 275 calls on the reference's chromosome |
| Rescue and foreign chains (54, 59, 61, 64, 70) | 66 runs of stage 07, human and soybean among them: groups and placements identical |
| Unplaced components, copies, `drop` (17, 81 to 88) | Stages 07 to 10 on 21 runs with an empty read mapping: 17 identical, and the 4 others trace to a58a61b, whose move is no default any more. Without it raw B of IP21 was built again through stage 11 (above), and the groups of irma and IrPhSD_4346 are the old ones; their stages 08 to 10 were not run again |
| `count` (36, 71) | Cut and recover, 6,048 pieces of 12 builds: 4,496 to 4,564 right. Wrong at confidence 10 or more: 113 of 2,454 to 107 of 2,515, no clear fall. rDNA proposals: 15 of 16 right on cut chains, but 10 of 222 false pairs are proposed too |
| Doubled sequence (19, 22, 28, 48, 49, 97) | 15 finished builds and 21 of the trial's. Surplus by corrected reads: 64 of 68 rows on citrus, 81 of 146 on human_v2, 39 of 39 on soybean |
| Left-out twins (92) | 16 builds: 5 chains at 4 gaps. Of the three pairs of the known case two are named |
| Raw-read checks (20, 31, 42, 72, 77) | Arms: 468 rows on 20 builds, no false conflict; 26 of 26 arms exchanged on purpose found, and of 28 with one side exchanged none is confirmed. End joins: 358 of 360 cuts in unique and 285 of 360 in low-MAPQ sequence recovered, none false. Join audit: 28 of 28 made-up misjoins keep their flag |
| Pinned names (74) | Names of one order used on another, three genomes: 775 of 824 turned rows are turned back. Saved builds: no name or flip changes on 15 |

### Gap filling

**The pass mark,** fixed before the last repair. First half: on made-up arrays no more than 2% of the gaps closed wrongly, by `readfill.py` and by `gap_consensus.py`. Second half: on places cut out of real scaffolds no wrong closure, and at least 85% of the right closures of 1e7578c kept.

- **First half: met.** 0 wrong of 673 gaps with corrected reads, 0 of 564 with a second haplotype, a shared flank or the missing piece as unplaced sequence added, and 0 of 250 with raw reads. The recheck then found a design that failed (an array that fills all but 3 kb between two other gaps, 7 of 18 wrong). After 9eea54e: 0 of 72 on that design with corrected reads and 0 of 72 with raw, and 0 of 361 on four of the older sets.
- **Second half: MISSED.** No closure is wrong, but too many right ones are lost. `readfill.py` keeps 34 of 42 (81%) and `gap_consensus.py` 39 of 48 (81%); at 9 to 45 kb from another gap `readfill.py` keeps 30 of 39 (77%). 85% was asked. 8 of those 9 losses are on WatsonsChoice. The cost is gaps left open, not errors, and the rule was not loosened. Away from other gaps, with corrected reads on 292, 58 of 59 are kept.
- **Outside the pass mark, and failed:** where the whole missing piece stands on another placed chromosome, 10 of 204 made-up gaps are closed wrongly with corrected reads and 7 of 99 with raw reads. Of 88 made-up gaps with reads of two haplotypes 13 are closed wrongly, all where only the other haplotype's reads are there and the flanks do not differ (measured on c92901d).
- **The saved gaps of the trial's four genomes:** 15 closures at stage 12, for 12 by 0.3.42. These data hold only reads that touch a gap, and the rule wants all within 60 kb, so a run can differ.
- **By hand:** the manual fill of IrPhSD_3252 (10,707 bp) comes out the same to the base, and stage 14 gives that build's AGP again. Its row needs a new md5.
- **Time and memory:** a stage 13 fill on 4 threads went from 27 to 127 s on WatsonsChoice h1 and from 11 to 94 s on 292 h1, both with gaps in satellite. The homolog search came after that: IrPhSD_3252 h1, with 7 closures, went from 73 to 153 s on 3 threads. One search used up to about 1.6 GB, so a fill runs at most four at once (9eea54e). The peak of a whole fill was not measured.

A closure in or beside a repeat, or with another gap within about 50 kb, still needs a look ([D11](decisions/D11_gap_closures.md)).

### Not run

- **Stages 13 to 15 whole through the driver, on a second real build.** They have run on one, minneola's curated build, from stage 10 on; the gap-fill package ran them on made-up builds of ploidy 1 to 3. What came out on minneola (2026-12-31, 24 cpus):
  - **Stage 12:** 4 min and 1.4 GB from finished mappings. 6 of 15 gaps closed, one more than with 0.3.42 (338 bp, 6 of 6 reads). The closure inside ribosomal DNA that had been undone by hand is not made.
  - **Stage 13:** one more gap closed from raw reads, on an overlap of 7,309 bp with 18 clean reads across. No read fits both flanks, which its note says. All 7 closures pass the audit. With the raw mapping made anew, and D11 before it, 2 h 13 min and 14.1 GB.
  - **Stages 14 and 15:** 2 h 8 min and 10.8 GB. 8 gaps are left, for 10 in the build of 0.3.42; 16 of 18 scaffolds are the same component for component, and gene copies short (16 of 5,610), telomeric ends (25 of 36) and SV candidates are unchanged. The user adopted it.
  - **Stage 15 raises two alarms that 0.3.42 did not:** merged joins with under 3 corrected reads across. Both joins are in the older build too. One rests on a graph overlap of 72 kb with 9 raw reads across, the other on 63 raw reads.
- **A build whose `count` orders changed, past stage 11,** or one with fewer restored arms, past stage 04.
- **The homolog rule of the gap filling with more than two haplotypes.** It also needs scaffold names that end in `_hN`.
- `cutfill.py`, one of the pass mark's two real sets, at all; `cut2.py` after c92901d. The last commit, 9eea54e, was run on the saved gaps and the array sets only: not on the cut-out places, nor on the finished builds, where the code before it closes 3 gaps at stage 13 on ten builds (1e7578c closed 9).
- `raw_depth_early` on a real genome. (`place_cores` has since gone to stage 15 on IP21: [0.3.45](#the-fourth-and-fifth-rounds-0345).)
- The ready rows of the 07 report with real reads on another genome than IP21: the four builds of the package had an empty read mapping.
- Ploidy above 2 beyond single scripts on 13Q010's saved tables; collapsed builds above ploidy 2 on made-up data only.
- The ribosomal DNA search on plants other than citrus and soybean. Its motifs say nothing about animals.
- Whether the joins, ends and small inversions that the new alarms name are real: few were tested with reads.

## The third round (0.3.44)

What was changed, and why, is in [RECORD](RECORD.md#third-round-of-the-trials-issue-log-0344-2026-12). Three packages, each built by one agent and tested by others; the merged branch was checked by two more. The unit suite has 513 tests, and all pass.

- **Joins (105),** counted by `join_bases.py`, joins off / joins compared in finished builds: 13Q010 16/1,195, 17Q015 21/502, 292 22/709, WatsonsChoice 23/820, minneola 16/824, soybean 220/6,761. Stage 04 made again from the saved inputs of five of them (not minneola): 0 off of 1,032, 266, 461, 192 and 3,793, with 0 to 20 that cannot be told; the same unitigs, order and names. Builder on saved chains, six builds: placement as before. Made-up overlaps with an indel of 21 to 290 bp near the end: 240 of 240 right.
- **Where it can still go wrong:** in arrays of near-identical units (1 to 2% apart) an edge near an indel can move by one unit: 24 of 4,500 made-up cases newly wrong for 1,798 newly right. `join_bases.py` cannot see those.
- **Short links (103):** 27 rows on human_v2, 0 to 9 on each of 14 other builds. All 27 on HG002 are joined so in the separate human build. On uncurated orders 5 of 18 pairs are not neighbours in the finished build, so nothing is joined by default.
- **Orders (98, 104):** on 12 adopted builds `count` gives the same order on all, and other chains pass its limit on one (IrPhSD_3284).
- **Joint (102):** ten diploids and 13Q010: 9 chains of 11 builds are left out more. minneola's g04 and g05 change numbers.
- **Gap filling (106):** no rule changed; 152 gap rows on five genomes have the same outcome. Made-up triploid gaps: 214 closed of 360, 0 wrong.
- **The merged branch** gives the builder's output of the joins package byte for byte on 22 sets of inputs. A made-up diploid went through stages 04 and 07 to 11 by the driver, with and without edits and after resets.
- **One real genome from stage 04 to 15** (commit 35c1d0f; only documents changed after it): 13Q010, a triploid, with `cluster` and `count`, the breaks of the trial's shared start and no other edit, beside the same build on 0.3.43 to stage 11. 6 h 9 min on 24 cpus, 27.9 GB, no error.
  - **The same build:** 401 chains with the same unitigs in the same order, the same 28 groups, the same order and status of every chain, 27 scaffolds, 938.36 Mb, 36 gaps. 11 of 1,308 chain rows of stage 04 are cut a few bases elsewhere.
  - **Joins:** of 1,195 none loses or repeats bases, and one cannot be told; the adopted build of an older version has 16.
  - **Alarms** of stages 07 to 11: the same, but for one more at stage 09, on neighbours joined by a short graph link.
  - It shows that the version runs whole and changes nothing it should not. Its rules for faint chains (98), for chains taken out by hand (104) and for `joint` (102) had nothing to act on here.
- **Not run:** joint grouping on a second genome above ploidy 2; the new cutting on 14Q044, IP21 and the four IrPhSD builds. Row 107 of the log (a direct link taken before the path that the reads prefer) is open.

## The fourth and fifth rounds (0.3.45)

What was changed, and why, is in [RECORD](RECORD.md#fourth-and-fifth-rounds-of-the-trials-issue-log-0345-2027-01). Four packages, each built by one agent, tested by one or two others and mended. The unit suite has 574 tests, and all pass.

**Shared hubs at a fork (`place_cores: forks`),** stages 07 to 09 on the trial's four diploids, from the trial's shared start and from the best-effort build's. Neighbours that the best-effort build has too, before and after:

| Methods | Trial start (of 663) | Best start (of 678) |
|---|---|---|
| joint, count | 449, 479 | 468, 508 |
| joint, search | 437, 467 | 458, 498 |
| cluster, count | 373, 395 | 376, 402 |
| cluster, search | 366, 387 | 373, 398 |

- The 18 chains it shares in these runs are all in the right groups, and no neighbour that was right is lost.
- **Costs:** with `cluster` about 4 Mb more wrong sequence that nothing flags (4.4 with `count`, 3.8 with `search`); with `joint` less (0.4 to 0.6 with `count`, 16 to 20 with `search`). Chains flagged without a fault rise by 19 with joint and count. A few chains come out worse, among them one of 388 kb on IP21, held by its link to a shared one.
- Compare such runs in one Python environment only: another numpy changed the order's confidence, and with it which chains pass the limit.

**The rule on and off, with reads, from stage 07 to 15:** IP21, a collapsed diploid, `joint` and `count`, no edit after stage 06.

| | off | on |
|---|---|---|
| On scaffolds, Mb | 636.3 | 638.5 |
| Gaps | 23 | 22 |
| Gene copies short, of 5,610 | 323 | 309 |
| Telomeric ends, of 36 | 26 | 26 |
| Written twice at a gap | 3 places, 235 kb | the same 3 |
| Joins that lose or repeat bases | 16 of 552 | 17 of 568 |

Five chains are shared, each on the two haplotypes of one chromosome. The joins come from chains made by 0.3.42, before exact joins.

The same with `cluster` and `count`: one chain is shared instead of none (chain0122, 345 kb, its core at the depth of two copies), on both haplotypes of chromosome 2. On scaffolds 601.6 Mb against 601.2, gene copies short 498 against 507, and the same 11 gaps, 22 of 38 telomeric ends, 7 joins that lose or repeat bases and 3 places written twice. Nothing else in the final AGP differs. Depth speaks for the second copy; the adopted build has this chain once, and neither place was tested with reads.

**The arm of a bubble (110):** between three passes of 13Q010 on the same reads the first path changes at 2, 1 and 3 of 30 or 31 junctions; under the old rule at 10, 8 and 9. Arms 10 to 49 bases apart changed in 0 of 29 path pairs, those 4 to 9 apart in 3 of 36, those 1 apart in 16 of 119: hence the limit of 10. **Not mended:** where another junction can take the same arm, the seams still decide (10 of 21 junctions with rivals on 14Q044, 0 of 46 on 13Q010), so chance still does too.

**`gap_consensus.py`, false closures of made-up gaps, before and after:** 223 and 223 of 816, 18 and 18 of 720, 9 and 9 of 288; right ones 131 and 134, 190 and 215, 73 and 88. On 27 sites cut into 13Q010 none is false, and 3 are closed right instead of 1. The sets were built to be hard, so 223 of 816 is no rate for real builds.

**Two real genomes from stage 05 to 15** (ba06e3d; after it only documents changed, and `reset`), with the breaks of the trial's shared start and no other edit:

- **13Q010,** a triploid, `cluster` and `count`, beside 0.3.44: 3 h 18 min on 24 cpus, 12.0 GB. The same groups and order, 27 scaffolds, 938.4 Mb, 36 gaps, 48 of 54 telomeric ends, 59 of 8,415 gene copies short, and the same one join of 1,194 that cannot be told. At D04 `join_skips.py` names two joins, 5,325 and 1,811 bp short; both had been found by hand and proved by raw reads. `ring_chains.tsv` names one chain, which a check of the curated build had just shown to stand in the wrong place. It also lists ten stretches that stand twice at gaps (six before), that ring among them, and 161 unplaced unitigs that look like an organelle.
- **IP21,** `joint` and `count`, beside the run above with the rule on: 5 h 58 min, 14.3 GB. The final AGP is the same line for line, so the fifth round changed no sequence here; it adds the lists of arms and organelles.

**Not run:** the new ranking of arms on a build where it changes a large insert, past stage 08; the second round of `gap_consensus.py` on a real gap that it closes, past stage 13; ploidy 4 and above.

## What the regressions do not show

- **Seeded mappings.** Mappings were copied from saved runs, so `map_paf` was exercised on only a few mappings. On 13Q010, `06_chains` was also seeded, because the saved run predates a `build_chains.py` fix (567 chains against 568).
- **Decisions were replayed, not made.** The regressions show the driver does what the hand-made edits did. They say nothing about whether an agent following the guides would reach the same decisions. Busk is the first such test: see `examples/`.
- **Not run in regression:** compleasm through the driver, which only the Busk run exercised, and any Juicebox review route.

- **Connectors are not regressed.** Both specs turn them off, so only the Busk run exercised them.

Two genomes reproduced is not a proof of generality. Thresholds derive from `hap_depth`, and were only tried at about 28x until Busk (62x). Busk has no earlier graph-first build to compare with, so it shows the process runs and what an agent decided, not that the result is correct.
