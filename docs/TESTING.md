# Testing

**Not needed to run the pipeline.** How the code is tested, and what the regression runs showed about the driver.

Two levels. `tests/test_units.py` runs in seconds on small made-up data. `tests/regress.py` replays a saved assembly through the driver, seeding costly mappings and replaying every hand decision, and compares outputs with those of the saved run.

```bash
python3 tests/test_units.py
python3 tests/regress.py tests/specs/WatsonsChoice.yaml --saved SAVED_DIR --work WORK_DIR
```

## Regression results

**Neither spec can be replayed as of 2026-12-18** ([round 13 of the count-model review](../review/count_model/RESULTS13.md)):

- **WatsonsChoice:** the saved `unitig_assembly` build is deleted.
- **13Q010:** the saved build survives in an archive, but the replay stops at stage 06. Since a2d152d (2026-11-23) stage 04 sets aside one more unitig, so the chains are numbered differently from the seeded read mapping, and the reads to remake it are gone. Since 0ece9db (2026-11-19) stage 05 also wants a Hi-C BAM.
- **What stood in:** `main` and `count-model` were each run from stage 09 to D12 on a copy of the adopted 14Q044 build, with default settings. A spec that replays 14Q044, whose reads all exist, would restore a regression test.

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
- **`group_method: joint` above ploidy 2** has been run on made-up genomes and one real build. On the made-up ones, 32 of ploidy 3, 4 and 6, every group is one haplotype of one chromosome ([round 15 of the count-model review](../review/count_model/RESULTS15.md); unit tests `test_joint_many_haplotypes`, `test_joint_dosage`, `test_joint_many_parts`). At ploidy 1 and 2 its output is byte-identical to before on nine made-up genomes. The saved 13Q010 build is the only real test. Until round 20 it gave 27 groups in 9 sets with 8 chains (31.9 Mb) at the build's translocations with their alleles, against their Hi-C. With round 20's check all 9 adopted sets come out, as with `hic_group.py`, and 6.6 Mb is left out where `hic_group.py` leaves 1.3 ([round 20](../review/count_model/RESULTS20.md)). One triploid shows no more than that. The dosage calls have never run on real data.
- **A chain that is a whole chromosome** was unassigned or joined another chromosome's set under `group_method: joint`, at ploidy 1 and 2. Fixed on made-up genomes ([round 16](../review/count_model/RESULTS16.md), and [round 17](../review/count_model/RESULTS17.md) where such chains are most of the genome; unit test `test_joint_whole_chromosome_chain`): 108 ordinary ones keep the same groups. **On the 12 saved diploid builds the first version changed 3** (WatsonsChoice, human, human_v2), by a rule since narrowed ([round 18](../review/count_model/RESULTS18.md)); the narrowed one has not been replayed. The narrowed rule then gave `main`'s files on all 12, and fired on none. 13Q010 at ploidy 3 gives 27 groups in 9 sets and differs from its adopted groups on 67 chains: it followed the alleles against the Hi-C at the build's translocation calls ([round 19](../review/count_model/RESULTS19.md)). The first check for that (round 19) named nothing on 13Q010 and left all 8 chains where they were; on the 12 diploid builds it changed 292 and human, by 5 chains and 1. It is replaced ([round 20](../review/count_model/RESULTS20.md); unit test `test_joint_translocation`), and the replacement was run on all 13 saved builds:
  - **13Q010:** 7 blocks named, 5 of them at 5 of the build's 7 translocation calls (the other 2 calls lie inside one chain each); the 8 chains are in their adopted groups.
  - **12 of the 13 diploid builds** give `main`'s groups byte for byte, each on its adopted build. 9 blocks are named on 4 of the 13, each adopted with the chains it lies beside.
  - **292 differs, by 24 chains (51.1 Mb), and is not right.** Left out falls from 77.0 to 56.4 Mb; two blocks of 10 Mb that are each other's alleles change places as the one that is against its Hi-C, and the build's reads put one of them where the grouping does not.
  - **As first written it failed** 2 of 148 unit tests and named blocks on WatsonsChoice and HG002 v2 that are not displaced. Three faults were found in what it saw on the builds and fixed; a made-up control with whole haplotypes named is in `test_group_joint_split_chromosome`.
  - **Tried and turned down:** counting two places along one long chain for two pairs of chains. It changes no group on 11 of 14 builds and makes IrPhSD_4346 worse (7 of 9 adopted sets for 9). It is not in the code.
  - **[Round 31](../review/count_model/RESULTS31.md)** adds the haplotype checks of stages 04 and 05 (`join_phase.py`, `phase_trial.py`; unit tests `JoinPhase`), which act from ploidy 2 whatever the `group_method`. Scored against the trio on human_v2 and against the hand edits of 11 citrus builds. Both stages ran through the driver on 292 with its real reads, from saved mappings. **Not run:** a whole build with these breaks, and the read rule on real reads above ploidy 2.
  - **[Round 30](../review/count_model/RESULTS30.md)** compares reads against the 12 current and alternative human_v2 junctions, checks exact marker links on each molecule and tests sensitivity to overlap trimming. Run `python3 review/count_model/results/round30/test_round30.py` for the focused tests without assembly data.
  - **[Round 29](../review/count_model/RESULTS29.md)** compares reciprocal phase alternatives using the original ONT mappings and local marker coordinates. An isolated six-cut replay restores connector unitigs and tests which paths reach the stage 08 candidate list. It stops before read remapping or ordering.
  - **[Round 28](../review/count_model/RESULTS28.md)** audits phase changes at individual joins, counts reads outside restored overlaps and compares two regroupings of a split layout. The isolated trial uses `break_chain.py --layoutOnly` with a fresh directory and an indexed unitig FASTA. It cannot replace stage 06.
  - **[Round 27](../review/count_model/RESULTS27.md)** checks phase within chains using unique sequence markers from a second assembly of the same sample. The joint review warning uses only graph joins and positional Hi-C. Run `python3 review/count_model/results/round27/simulate.py` to test that warning on diploid and triploid contacts. The exchange panel lacks positional pairs.
  - **[Round 26](../review/count_model/RESULTS26.md)** tests whether a late phase depends on a branched link. Use `review/count_model/phase_contacts.py` for retrospective checks on a saved build and `review/count_model/results/round26/forks.py` for sparse diploid and triploid repeats with known phase. The 432 earlier simulations retained the round 25 workload. The targeted stress tests expose both missed errors and extra review.
  - **[Round 25](../review/count_model/RESULTS25.md)** adds reciprocal phase blocks, a repeat sensitivity stress test and an overlap-aware bridge audit. Run `python3 review/count_model/block_audit.py BUILDS.tsv PRIOR NOW` on round 24 and current replay directories to check proposals, earlier warnings, queue coverage and archived bridge counts. From the repository root, `bash review/count_model/results/round25/stage08.sh` exercises stage 08 and its cache with minimap2 and seqkit on PATH. Only 292 had the original reads available for a real remap.
  - **[Round 24](../review/count_model/RESULTS24.md)** tests late placements that rely on one allele partner. After the real build replay, run `python3 review/count_model/adjudicate.py BUILDS PANEL AUDIT` to compare stage 07 junction evidence with edited assignments, ordered ends and ranked bridge alignments. Keep the output directories outside the saved builds.
  - **[Round 23](../review/count_model/RESULTS23.md)** checks how much of an assembly needs review after an iteration limit. Run `python3 review/count_model/results/round22/accepted.py 8 --workload` for the original 240 exchanges and 192 additional simulations. Compare accepted errors, reviewed chains, bp, individual cases and queue entries separately. The script accepts `--script PATH` to test an older decision-producing checkout.
  - **[Round 22](../review/count_model/RESULTS22.md) supersedes the historical checks above for the current joint and count modes.** Run `review/count_model/real_builds.py BUILDS.tsv FRESH_OUT --code d00a6f0=CHECKOUT` with a baseline supporting the panel's ploidies. A failed or unsupported baseline stops the comparison. The output separates raw file comparisons, adopted-group discrepancies by decision status and per-chain aligned bases within graded calls. Breakpoint read counts may refer to a position inside a unitig. Check the reads across each physical join separately.
  - Run `python3 review/count_model/results/round22/accepted.py` for simulated coverage, wrong and unmatched accepted bp, omissions and review cases. The historical wrong-copy estimates in round 21 are library diagnostics. Locally concentrated errors and multiple changed ends limit their interpretation.
  - **Not run:** a build made from these groups, and any second genome above ploidy 2.
- **Ploidy 2 should be unchanged.** The derived depth values are the same numbers, and `hic_group.py` gave byte-identical groups, chromosomes, shared table and log to the version before it on 60 simulated diploids (15 seeds, both grouping modes, with and without shared chains; `PYTHONHASHSEED` fixed, since rows of equal length are otherwise written in set order). A simulation is not a genome: run a diploid spec before relying on this.
- **13Q010 will differ.** At ploidy 3 the highest tail depth is now 4 x haplotype depth, not 3, and the `high` depth class starts at 3.68 x, not 2.68. Chains between those bounds can now be tail candidates. Re-run its spec and read the differences in `12_shared/tails.tsv`.
- **`min_within`** is pinned to 700 in both specs. On copies of four builds' `chain_stats.tsv`, the driver measured 727, 611, 708 and 2,984 (13Q010, WatsonsChoice, irma, Busk 2026 rebuild; 3,025 on the first; the WatsonsChoice 0.3.10 rebuild measured 610 in its own run), matching the table in [SETTINGS](SETTINGS.md). `test_hic_density` covers the arithmetic.
- **The length scale** ([SETTINGS](SETTINGS.md)) is pinned to 1 in both specs, so they replay with the fixed windows their builds used. A new citrus build measures 0.97 to 1.03: on the four builds measured, that moved at most one chain of about 1 Mb across the seed length, so expect a near match with an old build, not an exact one. A work directory already past stage 05 keeps scale 1. `test_length_scale` covers the arithmetic only.
- **Ploidy 4 and 6** grouped, gathered and chose dosage haplotypes correctly on simulated data with clean Hi-C. That shows the code does what it says, and nothing about a real autopolyploid.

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

**0.3.33, a third group in a diploid set merged by its alleles**: the allele repair puts a phase block in the set its alleles name, but on a flat library Hi-C cannot tie it to either haplotype across a collapsed stretch, so it stayed a third group and reached the final files as an `_h3` copy (IrPhSD_3252 chr02 and chr03 in the 0.3.32 end-to-end trial; its curated build merged chr03 by hand; HG002 v2 chr1). A set with exactly one group over ploidy now merges when exactly one pair of its groups has no allele conflict, and is renumbered from 0; with no conflict-free pair (a phase mixture: IrPhSD_3252 chr02) or two or more, it stays for D05 and the warning says which. A merge must also pass `--mergeVetoes`, by default `foreign`: no seed of the smaller group mostly allelic to another set. A vetoed merge is a NOTE beside the D05 warning. Tests: `test_allele_repair_merges_extra_group`, `test_allele_repair_extra_group_two_free_pairs`, `test_allele_repair_extra_group_bridge_veto`. An external review (review/flat_grouping/CARBON_REVIEW_0333.md) found the first version merged when two pairs were conflict-free, could leave set keys non-contiguous for `split_sets`, named the wrong group in the warning, and that my first scoring was wrong; all four fixed. Scored exactly (each merge's two groups against the curated groups) over 135 citrus runs (11 builds, full depth and thinned/MAPQ levels) and 8 HG002 v2 runs: with no veto, every full-depth merge is into the curated haplotype (9 citrus, 2 HG002 including IrPhSD_3252 chr03 and irma chr07), and on thinned libraries 11 right, 4 wrong (citrus only), 1 unassigned. `foreign` keeps every full-depth merge, blocks 3 of the 4 wrong ones (IrPhSD_4153 at 5% thinning still merges) and loses 3 right thinned merges (2 citrus, 1 HG002). `bridge` (a chain of the third group allelic to both pieces) blocks every wrong merge but also IrPhSD_3252 chr03 and every HG002 merge, so it is off by default. Full-depth fragmentation falls (HG002 v2 193.9 to 99.0 Mb) with chimerism unchanged; thinned citrus chimerism 1150.9 to 1153.0 Mb with `foreign` (1162.5 with none). On eight further thinning seeds per level (s3 to s10, 192 thinned runs of six citrus builds, run after the default was chosen), no veto made 33 right, 16 wrong and 3 unassigned merges; `foreign` blocked 8 of the 16 wrong and 9 of the 33 right, so on thinned libraries it is a weaker filter than on the seeds that chose it, and a merge there is about one in three wrong without it. Hi-C to the group joined over the other does not tell right from wrong merges, so it is not used. Nor does the review's four-term Hi-C ratio (X_phase, IMPROVING.md): it split right from wrong at 1.55 on the first seeds and failed on s7 to s10 (right from 1.50, wrong up to 3.04). Fuzzing (60,000 random diploid builds with haplotypes in pieces, weak Hi-C and false or missing alleles, each run with no veto, `foreign` and `bridge,foreign`) found one crash, already in 0.3.32: a pair undone after the moves can leave a set at group numbers 1 and 2, and `split_sets` read 0 and 1 (KeyError, 4 of 24,000 builds). It now reads the set's own keys; `test_split_sets_after_undone_pair`, shrunk from a fuzz case. A second external review of the final diff (review/flat_grouping/CARBON_REVIEW_0333_FINAL.md) found three more faults, all fixed: a misspelt `--mergeVetoes` silently turned every veto off (now an error; `test_merge_vetoes_option_checked`); when the allele repair relocated a part to the sibling of an undone pair, which can sit at index 1, it wrote the new group over that sibling and its chains became unassigned (pre-existing; it now takes the next free index; `test_reloc_to_unpaired_sibling_keeps_its_chains`, shrunk from fuzz seed 201621; in 24,000 fuzz builds the path ran 44 times and on 12 sampled builds that hit it the fix cut the count of impure groups in 5 and raised it in none); and EXTRA/ADDED marks were left on groups the repair had moved. The final D05 warning now gives the veto's reason. The review also proposed screening an added larger piece with `foreign` by default; on every shadow level it lost two right merges (minneola q30 at full depth, IrPhSD_3252 thinned) and blocked no wrong one, so it stays under `foreignall` (`test_allele_repair_extra_group_foreign_veto`). With these fixes the citrus scoring is unchanged: full depth 11 right, 0 wrong; thinned 32 right, 9 wrong, 3 unassigned.

**0.3.32, stale unpaired groups after `refine_chroms`**: refinement regroups, or empties, chromosomes that held unpaired groups, but those groups stayed listed as unpaired, and the allele repair then read a group that was gone (KeyError) or attached a group to its own set. A thinned copy of IrPhSD_4153's links hit it (`review/flat_grouping/THIN_SERIES.md`). Unpaired groups of regrouped chromosomes are now dropped, and the repair skips a group no longer alone in its set. All 13 builds give the same groups as 0.3.31, with refinement as configured and forced on.

`test_refine_then_allele_repair`.

**0.3.31, allele repair** (`allele_repair`; design and tests from the Fable 5.2 and Gemini reviews in `review/flat_grouping/`, the rule reproduced from scratch): grouping from each build's stage 06 outputs with its own settings, scored against the adopted sets (sets recovered, Mb in a minority set; 0.3.30 against 0.3.31). Groups are identical to the review tool's on all 13 builds, and outputs and logs byte-identical on 12 (its curated-label notes left out). On HG002 v2 the two sets of the split are numbered the other way round: the tool's order of the split parts followed Python's hash seed, and 0.3.31 sorts chains there, giving the same files under two hash seeds.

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

**0.3.30, `refine_chroms` with an unpaired group alone in its set** (review in `review/flat_grouping/`): such a group's chains had no reference left once their own group was excluded, scored against 0, and moved into whichever set had any Hi-C, often the one holding their allele partners through mis-mapped reads. They are now placed as a shared chain is: the best set over the runner-up by `--refineRatio`, allele partners left out. Grouping with `refine_chroms` forced on, every HPC build from its stage 06 outputs, scored against the adopted sets (Mb in a minority set, refine off / 0.3.29 / 0.3.30):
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

**Two faults these runs showed, fixed after them.** Neither fix has been through a full build.
- **A row written before the cut now names a core.** The D13 row `chain0047 group with:chain0001` was for a 3.16 Mb 1x arm. D04 cut that chain into six pieces, and `chain0047` is now the first, an 840 kb core at 118x (class `shared`, 81% of windows at 2x). The row held it on one haplotype in the cut-unit run and in all three 0.3.38 runs (it heads their 2x lists), and under joint it parted the core from its arm `chain0047b`. `apply_group_edits.py` now lists such rows in `10_groups/final.edit_cores.tsv` (`unshared`, `cut_apart` with `--cutLinks`), and stage 08 raises them. On the saved edits of these builds it flags that row alone; minneola and 292 none. Without the row every cut link has a group in common, under cluster and joint.
- **Nothing tied the pieces either side of one the haplotype lacks.** Cut links are between neighbours, so where a 1x piece sits in the other haplotype its two neighbours had no link: `chain0046d` was written backwards in all three runs, `chain0047c` misplaced on chr08. `make_order_links.py` now links the neighbours (`cut_skip`), an order only: `build_scaffolds.py` leaves its gap there. minneola and 292 get the same links as before, to the byte.
- **Replayed** at stage 09 on chr07 and chr08 (cluster/search, cluster/count, joint/search; the old code gives the runs' orders exactly). With both fixes all present pieces of every cut unitig are in order, and the three agree on chr08 h1. There `chain0012` (11.1 Mb) turns round, and the core `chain0001b` moves to its other end, against the runs' order, which the cut-unit run has too. For the new direction: the reference, the other haplotype, and the pairs of the two chains only h1 holds (`chain0012`'s left tenth has 177 pairs to the 5 Mb of `chain0002` it now faces, its right tenth 76). Against: the search's whole Hi-C score still prefers the old direction by about 1,700, links aside, probably through the shared cores' pairs, whose haplotype is not known. Check it on the contact map of the next build.

**Still to test.**
- Stages 05 and 06 on 0.3.38 with inside cuts (the side rule for `yes` rows, `--sharedHi`, `split_unitigs.py` after the rebase): IrPhSD_3252 from stage 05.
- A build with both fixes: IrPhSD_3252 from stage 08, without the `chain0047` row; gaps, gene copies and the chr08 h1 contact map.
- D10 `overlap:N` rows next to a cut.
- **The other builds with inside cores** (HG002 10, 17Q015 13, IP21 8, WatsonsChoice 4) have been replayed at stage 07 only, without a cut.

**Merged with the haplotype checks of `main` (0.3.39, 2026-12-22).** `main` brought joint grouping at any ploidy, its review tables, the phase scripts, a reworked `choose_bridges.py` and the checks for joins that change haplotype ([round 31](../review/count_model/RESULTS31.md)).

- **Without a cut nothing moves.** `group_joint.py` with every option stage 07 gives it writes `main`'s files byte for byte on 14Q044, IrPhSD_4346, IP21 and human_v2 (25 phase rows), and without `--cutLinks` on 292, IrPhSD_3252 and minneola.
- **With cuts, joint grouping** gives this branch's groups on IrPhSD_3252 (13 cut links) and minneola (4). On 292, 15 chains (32.9 Mb) differ, all from `main`'s own changes: the cut links move no chain there.
- **Stages 07 to 09 through the driver** on a copy of the 292 inside-cuts trial, with its reads. `cluster`/`search`: 150 of 151 files as before the merge, the bridges among them, two of which cross a cut; the other, `chain_forks.txt`, has the same rows, in an order that changes from run to run on either side. `joint`/`count` runs through.
- **Phase tables next to a cut.** They stopped with a `KeyError` or lost the D04 position where a cut unitig's piece borders a join. Fixed (`chainlib.UnitigCuts`): all 1,094 joins of the minneola and 292 layouts go back to their D04 position, 4 of them beside a piece. Unit test `test_inside_cut_on_the_same_chain` runs stage 06's steps on a chain with a phase break and an inside cut.
- **Cut cores above ploidy 2**, joint grouping, 120 made-up genomes of ploidy 3 and 4: 1,072 of 1,080 cores on the right haplotypes with the cut links, 1,056 without. 7 of the 8 wrong ones are called `arbitrary`, and every such call is marked for review. Stage 06 still refuses inside breaks there: `hic_group.py` does not see the links, and no real build has tried it.
- **A hand link from before a cut** can name the wrong piece, as a group edit can. In that trial `edits/order_links.tsv` joins `chain0097-` to `chain0076+`, which is now the cut edge of the first piece. The 85 kb graph link the row describes is at `chain0076c+`, the old chain's right end. The hand link wins over the cut link. Stage 09 now lists such rows (`review/hand_links.py`, `12_shared/hand_links.tsv`) and the report raises an alarm: it names `chain0076c+` on that trial, and gives nothing on the local builds of eight samples that have hand links. It changes no link.
- **Second check of the merge,** by the author of the cuts. IrPhSD_3252 with both fixes of 0.3.38: stage 09 on two chromosomes a run (`cluster`/`search`, `cluster`/`count`, `joint`/`search`) gives the orders and links of before the merge byte for byte, `cut_skip` links among them. 292's 15 chains all change chromosome set: chain0036, 46, 76c and 97 now go to chr8, where the curated build has them, and `joint` has 15.3 Mb elsewhere than `cluster`, 27.3 before.
- **A phase break and an inside cut on real data.** 292, with its reads: `join_phase.py` and `phase_trial.py` propose two breaks (chain0054, chain0121). With those, one made up on chain0076 at the unitig junction next to its inside cuts, and one row given twice, stage 06's cutting steps give every piece the sequence of its stretch of the old chain (4 chains, 10 pieces), all 3 cut links, and all 445 joins go back to their D04 position.
- **Not run:** stage 10 onward on the merged code, and the mappings of stage 06 and what follows with both kinds of break.

## What the regressions do not show

- **Seeded mappings.** Mappings were copied from saved runs, so `map_paf` was exercised on only a few mappings. On 13Q010, `06_chains` was also seeded, because the saved run predates a `build_chains.py` fix (567 chains against 568).
- **Decisions were replayed, not made.** The regressions show the driver does what the hand-made edits did. They say nothing about whether an agent following the guides would reach the same decisions. Busk is the first such test: see `examples/`.
- **Not run in regression:** compleasm through the driver, which only the Busk run exercised, and any Juicebox review route.

- **Connectors are not regressed.** Both specs turn them off, so only the Busk run exercised them.

Two genomes reproduced is not a proof of generality. Thresholds derive from `hap_depth`, and were only tried at about 28x until Busk (62x). Busk has no earlier graph-first build to compare with, so it shows the process runs and what an agent decided, not that the result is correct.
