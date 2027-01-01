# Ideas

**Not needed to run the pipeline.** What comes next and what is ruled out: ideas not yet tested, open questions, and one line for each idea already tested. Evidence goes to [RECORD](RECORD.md) once a test is run.

## Out of scope

The user's decisions, so that nobody re-proposes them as next steps:

- **Base accuracy and polishing.** Beyond what this process should cover. Assemblies here are structural, so say that QV was not measured.
- **Telomere-bearing raw reads at bare ends.** Refinement best left to manual effort after the assembly. Note the bare ends in the hand-over.

## Not yet tried

**None of these has been tested**, so each is a hypothesis with a test. **The process is already large: an idea joins it only if a test shows a gain worth the added size.** A test that says no is a good result, and it goes under "Not worth repeating".

| Idea | Would improve | Cost |
|---|---|---|
| Reads under 5 kb, and local assembly at gaps | A few more closures | Medium |
| hifiasm's `r_utg` graph at gap ends | A few more closures | Low |
| Homolog blocks from split alignments | Inversions inside one long homolog alignment found without a reference | Low |
| Tails that leave a fork inside a chain, or pass through a unitig in no chain | Telomeric arms at bare scaffold ends | Medium |
| A rescued chain placed by Hi-C alone holding a link end, checked by re-scoring without it | Runs locked backwards by a copy's graph link (14Q044 chr4) found before D13 | Low |
| Weighing each graph link in joint grouping by whether its overlap tells the haplotypes apart | Chains pulled onto the wrong haplotype by a link that either haplotype fits | Low |
| Two-colouring the allele-conflict graph of a set with four or more groups | `_h3`/`_h4` copies of a diploid set merged when the alleles decide | Low |
| A search at stage 05 for a one-copy end on a shared chain, with a break for D04 (48) | An arm written on both haplotypes (IrPhSD_3252 chr04, 198 kb) prevented; now D16 only catches it | Low |
| An alarm, or a rule, for a bridge without reads that puts a one-copy chain on both haplotypes | The largest harm of `place_cores: all` (IP21 `chain0081`, 784 kb) | Low |
| Before a gap closes, looking for the missing piece on other placed chromosomes | The false closures that are left: 10 of 204 made-up gaps of that kind | 40 s or more and over 1 GB a gap |
| Small unplaced parts whose graph contacts are all with one chromosome, as unlocalized sequence | 0.5 to 3.4 Mb a build | Low; needs gene counts with and without on two genomes |

Numbers in brackets, here and below, are rows of the mode trial's issue log ([RECORD](RECORD.md#the-mode-trials-issue-log-0343-2026-12)).

### Weighing each link by its overlap

`group_joint.py` gives every graph link the same weight, 3.5 (`--linkOdds`): 97 in 100 stay on one haplotype. On human_v2 that is right for links whose overlap differs from the other haplotype at 3 or more sites (none of 597 wrong), and far off for those with no site (109 of 184 wrong), whose weight should be near 0. The links between chain ends are of both kinds. `join_phase.py` reads any table of unitig joins, so it can grade them, and the grouping would take a weight per link in place of the constant ([RECORD](RECORD.md#joins-that-change-haplotype-before-d04)).

**Test:** regroup human_v2 and the citrus builds with graded links and count the Mb on the wrong haplotype by trio, and the chains that leave the adopted groups. The human score after the round 31 breaks (17.5 Mb wrong) is the figure to beat.

### Two-colouring a diploid set with four or more groups

0.3.33 merges a set with exactly three groups when one pair of them has no allele conflict (`merge_extra`). The same idea extends to any number of groups: make each group a node and each allele conflict an edge, then colour the nodes with two colours so that no edge joins two nodes of one colour. If the graph is connected and two-colourable, the colouring is unique up to swapping the colours, and each colour is one haplotype: merge each colour's groups. An odd cycle means one conflict is false (a paralog) or one group is a phase mixture, so the set stays for D05; a graph in pieces means the alleles do not decide how the pieces pair, so it stays too. The three-group rule is this case: three nodes, two edges, connected.

Only 2 of 143 shadow runs had a four-group set (IrPhSD_3252 thinned to 10% and to 50%, both on chr03), and in both the set held two chromosome pairs (curated g10/g13 and g14/g15): a two-colouring there would join haplotypes of different chromosomes into one group. So the gate must also check that the set is one chromosome, for example by the foreign test on every group.

**Test:** on a build or shadow run with four-group sets, two-colour each and count merges into the curated haplotype against merges across chromosomes, with and without the foreign test on every group. Worth doing only if such sets turn up at full depth.

### A rescued chain placed by Hi-C alone holding a link end

On 14Q044 chr4 (2026-12), chain0118, rescued into g14 by Hi-C alone (call `hic`, ratio 2.85 to the next group) and near-identical to chain0115 over 450 kb, held a bridge to chain0110's end; the search kept a 13 Mb run backwards around it. Moving it to g13 (and chain0115 to g14) let the unchanged search find the right g14 order. The run-orientation alarm (D09) now names such a chain, but nothing tests it.

**Test:** for each run alarm whose unhonoured link is held by a rescued chain, re-run the group's search without that chain, and count orders fixed against orders changed where the alarm did not fire, on 14Q044, WatsonsChoice and 17Q015.

### Reads under 5 kb, and local assembly at gaps

Reads under 5 kb are never mapped (WatsonsChoice: 13.3 of 42.7 Gb, and on 13Q010 8.8 of 39.3 Gb). They cannot span by the anchor rule, but they may extend a flank, or tile across a gap with longer reads. A local assembly of all reads near each gap, with hifiasm or Flye, would use that, and it needs the tool to be installed. At `no_span` gaps few reads overhang the edge, so expect little.

**Test:** assemble raw reads around the 10 `no_span` gaps with the most edge reads. Accept nothing that fails the same audit as any other join ([D18](decisions/D18_raw_read_joins.md)).

### hifiasm's raw-unitig graph at gap ends

The process uses the processed `p_utg` graph. hifiasm's `r_utg` graph keeps bubbles that `p_utg` pops, so gap ends may connect there. It costs one minimap2 run of chain ends against `r_utg` and a graph walk. Any path found needs read support like any other.

### Homolog blocks from split alignments

The homolog block caller missed a 0.96 Mb inversion on 17Q015 chr2_h2 (14.87-15.83 Mb, inside one unitig) because minimap2 aligned the two haplotypes as one 20 Mb `+` alignment through it. A realignment of the region alone gives `+`/`-`/`+`, and so does a default asm10 run on 1.5 Mb windows. Only the reference candidates found it. RECORD: "17Q015 (2026-11)", #7.

**Test:** align homologs in overlapping windows (or with a lower `-z`), call blocks from the pieces, and check that it finds chr2_h2 14.87-15.83 and adds no calls on Busk and 13Q010 that the reference contradicts.

### Tails that leave a fork inside a chain, or pass through a unitig in no chain

`make_tails.py` walks from scaffold ends through unassigned chains. On 17Q015 the graph continues chr2_h1's bare start into a 1 Mb telomeric satellite chain (chain0062, or equally chain0063), but the path leaves from a fork one unitig inside chain0041 and passes through utg000068l (80 kb), which is in no chain, so no tail was offered. **Expect little:** on that case, raw reads could not choose between the branches and the two satellite chains are 98.4% identical (RECORD: "Raw reads across a fork at a bare scaffold end"), so such tails would mostly be arbitrary.

**Test:** list scaffold ends without an outward telomere where such a path reaches a telomeric chain, on every genome run so far, and count how many any evidence decides.

## Tooling suggested by 17Q020

Small changes from the first build run through hportalc ([RECORD](RECORD.md#17q020-2026-11)). None changes results, so none needs a regression build, only a check that reports and outputs stay the same.

- **Honour `AS_THREADS` from the environment** in `stage_env`, over `compute.threads`, so a driver job for a light stretch (08, 09, 10, the D01 report) can ask for fewer cpus. Today the config value overwrites it.
- **Write the parallel stage 01-02 jobs** (`agentssembler hpc-jobs W`, say): four job bodies and the held driver job, with the stage's own `map_paf` arguments, so they can't drift from `02_map_unitigs.sh`.
- **`agentssembler trial SRC NEW --from STAGE`:** copy or link exactly what a reset from STAGE keeps, including early outputs that live in later stages' folders (`16_validate/telomeres.chains.tsv`, `13_scaffold/bridges/`).
- **Stage 09 should print a failing per-chromosome log** (`12_shared/by_chrom/cN.log`); the stage log showed only the step name.
- **Stage 15's Java call:** pass `-Djava.io.tmpdir="${TMPDIR:-...}"` to `juicer_tools`, so it does not depend on the environment.
- **D01 report:** a table of long unitigs (100 kb or more) by median primary and class depth with GFA degree per end, and the Mb of windows at 1.6-2.5x. The "about 2x in both" list missed what D01 asks about class depth.
- **D03 report:** joins under 10 reads and long-overlap joins with few MAPQ >= 20 reads, each with chain length and flank depth.
- **`group_profile.py`:** partly done, after 14Q046. Shared chains are no longer a target. Group size counts only chains with pairs, and own density is measured against the rest of the group. A flag needs a group above the others' background. On 17Q015 that took `OTHER_CHROM` from 101 chains (561 Mb) to 3 near-ties (32 Mb); 13Q010 was unchanged. Still open: a target group whose density comes from one promiscuous satellite member (RECORD 17Q020 #3). Leaving members below `min_within` out of targets would cover it. Since 0.3.43 flags rest on observed over expected pairs, and `--alleles` asks that a flag stand without a chain's own alleles (93); it still misses 22 of 84 chains put on the homolog on purpose.
- **Per-scaffold end telomere calls** in stage 12, printed beside the D11 "shorter homolog" alarms that ask to check them.

## Tooling suggested by HG002

Low priority; nothing changes results ([RECORD](RECORD.md#hg002-2026-12)).

- **Stage 09, one process per group.** A chromosome's groups are searched one after the other in one process. They are independent, so they could run as separate processes, each loading the whole file (the same pair subsample) and climbing one group, merged afterwards in group order. On HG002 that halves the wall time of the largest chromosome (3.7 h + 4.5 h for c0) at twice the loading memory. A tested copy (`HO_ONLYGROUP` and a merge script) was byte-identical to whole-chromosome runs on 8 two-group chromosomes and on HG002 c20 and c21, but is not in the stage.
- **Stage 05 in chunks.** HG002's Hi-C was split and mapped as parallel jobs by hand ([PROCESS](PROCESS.md), stage 05). The stage could do this itself above a library size, or `agentssembler hpc-jobs` (above) could write the chunk and merge jobs.

## Waiting for a regression build

**Agreed or built, but each changes results, so it needs a full build compared with the current code on the same sample.** The next new assembly will be that test, together with the `shared-pairs` branch. Run both builds from the same edits, compare with `agentssembler compare`, `utilities/agp_compare.py` and `utilities/hic_crosstalk.py compare`, and explain each difference at its site before adopting.

| Change | Where | What to compare |
|---|---|---|
| **`shared-pairs` branch**: rescued pairs shared by two alleles go to one group by a stable hash, not always to the first | `make_shared_copies.py`, `project_rescued.py` (branch only) | Orders of shared and rescued chains; Hi-C gaps; `hic_score` |
| **Allele blocks cut to a trimmed overlap** (built, off: `settings.allele_clip`). Grouping alone, run on saved stage 06 outputs. *soy123, ploidy 1:* 410 blocks return; `cluster` separates the 8 largest of the 14 allele pairs the build placed together, but leaves out 20 more chains at 0.7 copies or more with no placed allele (3.9 Mb); `joint` separates 12 and leaves out 4 (0.4 Mb). *11 citrus builds:* `cluster` hardly changes (one build gets a tenth set). `joint` gains on three (IP21: 18.6 to 8.8 Mb on the other haplotype, 12.7 to 7.7 left out) and loses on two: a 13.5 Mb chain of IrPhSD_3284 follows a restored 1.25 Mb allele block to another chromosome, and one near-tied phase of 292 turns over (26.7 Mb, with a D06 warning). *human_v2 by the trio:* `cluster` 72.7 to 57.7 Mb on the wrong haplotype but 21 of 23 sets whole (23 before), `joint` 55.0 to 68.4 | `allele_table.py` | First: why one allele block outweighs a long chain's Hi-C in `group_joint.py`. Then groups, and full-depth chains newly unassigned |
| **Ordering search**: the 200-round cap on `climb()` (on HG002 it stopped 15 of 46 groups with improving moves left, and every restart, so restarts never beat the greedy start. Elsewhere only restarts reached it: 9 climbs on 292 c6 and 27 on WatsonsChoice c0, c6 and c8, none on 13Q010 or 17Q015. With the cap lifted, those 8 runs (w=1 and 0.5) gave byte-identical orders, the restarts finishing in at most 435 rounds without beating greedy, so a higher cap would not have changed these results; only HG002's greedy climbs are held back by it), how the link bonus scales, and when low-information chains join the backbone. The C kernel (0.3.16) made the search faster, not different. 0.3.18 scales the cap with group size and replaces random restarts with escapes after convergence (telomeric chain to an end, double in-place reversal, unhonoured-link kicks): the same orders on all 54 runs of four past genomes, 2.9x faster. 0.3.19 also climbs from stage 09's half-weight cross-check order (`--seedFrom`), which reached both orders WatsonsChoice's search had missed. 0.3.20 sums scores as integers in millionths, so C and Python agree in any order of addition. 0.3.21 reads pair scores from tables instead of a memo, after HG002 timings showed most of the search's time went on recomputing memo entries. 0.3.22 scores moves by the pairs they change. On HG002 that took all 46 groups from days to 16 minutes, with the same orders (RECORD). A start from a bonus-free search is the reviewed idea not yet built (`review/hic_order_cap/`). Delta scoring: built in 0.3.22 | `hic_order.py`, `order_kernel.c` | Orders (D09), orientation LLRs, time per chromosome |
| **Read filling**: sturdier cut points, faster all-vs-all, excision in collapsed builds. (Trims over several components: built, with a depth check; only soy123 of 14 saved builds has such gaps) | `readfill.py` | Gaps filled, fill audits (D11, D18), validation |
| **Raw-read `--minIdentity` for stage 13 fills** | `readfill.py` via stage 13 | Fills gained against wrong fills (D18 audit) |
| **Allele conflict as a fraction of the shorter chain** (built, on main since 97fbaa1; both chains had to pass before) | `hic_group.py` | Groups. On the 292 rebuild's inputs, 3 of 490 chains move before the rescue: chain0107 joins g10 (the side the D13 swap took it from), chain0194 and chain0228 become unassigned. The review-v2 trial ran with it; `hic_order` orders on the rebuild's inputs are unchanged |
| **`hic_group.py` agglomeration below O(N^2)** | `hic_group.py` | Groups identical; time on a genome with many more chains |
| **One unmasked raw-read pass to pick reads near gaps** | stage 13 | `neargap` reads, fills and audits identical; time |
| **`homolog_order` on by default** (stage 3 of `hic_order.py`, 0.3.10): proposals for D09 where Hi-C cannot see a junction or a run | `hic_order.py`, `hic_calibrate.py`, `apply_order_edits.py`, `09_order.sh` | Done for one diploid: 17Q015 Trial 4 (RECORD: "Homolog-guided ordering at Hi-C-blind junctions"). On 13Q010 only stage 09 was run: no proposals, orders identical. Each new genome: proposals, contradicted junctions, and the build after accepting them |
| **`raw_phase_early` on by default** (built, off; on two 292 builds it matched stage 13 on 16 of 16 arms, including both conflicts; see RECORD) | stage 10 | Whether an early conflict changes a D15 choice on a new genome, and the time (about 2.7 h on 292, repeated on every reset to stage 10) |
| **Fewer restored arms** (in since 0.3.43) | `restore_arms.py` | Placed bases and genes on a genome that loses some: WatsonsChoice (6 arms) or IrPhSD_4346 (3). Nothing past stage 04 has been built with it |
| **`raw_depth_early` on by default** (built, off; 50) | stage 03 | That it calls the same chains two copies as stage 13 does, on IrPhSD_3252 and minneola; time and disk |
| **`place_cores: all` by default** (12). Hubs at a fork of the graph are shared since 0.3.45; this is about the others | stage 07 | Stages 07 to 15 on two collapsed diploids, `forks` against `all`: genes on fewer than two haplotypes, chains marked `over`, raw depth over the new copies, gaps. No build may be worse |
| **`hops` 16** (62) | stage 08 | IP21, IrPhSD_4346, irma: reads through the whole of the long paths chosen, new arm conflicts, doubled genes |

Decided not to do (owner, 2026-11-24): projecting the stage 02 read mapping onto chains instead of mapping again ("not worth the risk of bugs or behaviour non-identical to a real mapping run"). Splitting chains inside a unitig, MILP ordering and three-way swaps stay deferred until a genome needs them. (A consensus for raw-read fills was deferred here too; stage 13 has one since 0.3.43.)

## Open questions

- **A count-based Hi-C likelihood for ordering.** `hic_order.py` scores only the pairs present, so a shorter order always scores better whether or not the pair counts fit adjacency. On 17Q015 chr2 this made the wrong order look 722 and 220 better than the right one. An expected-count term (with a background) would remove the bias at its source; it changes every order, so it needs the regression builds of "Waiting for a regression build". **Written, and the default since 0.3.40:** `order_count.py` (`order_method: count`, [SETTINGS](SETTINGS.md)), with `group_joint.py` beside it for grouping, off by default. One full build so far, 14Q044; what it was tried on, and where it is still weaker (ordering with very sparse Hi-C; and one condition of the pass mark in [cut and recover](RECORD.md#chains-hi-c-hardly-sees-put-in-last), missed on one build), is in [RECORD](RECORD.md#count-based-ordering-and-joint-grouping). If both become the defaults, `hic_order.py`, `order_kernel.c`, `order_kernel.py`, `hic_calibrate.py`, `score_orders.py`, `review/order_crosscheck.py` and `review/run_contrib.py` can go, with their parts of stage 09 and the settings they alone read. `hic_group.py` has to stay while `joint` is a trial above ploidy 2.
- **Should `refine_chroms` be on by default?** It changed nothing on the five builds with no suspect group and fixed both that had one (RECORD: "Chromosome refinement for collapsed samples"). That is two positive cases, both collapsed citrus. Run it on each new build with suspect groups, compare with the hand grouping, and turn it on when no build has been made worse. Also open: the 1.6 x median cut (on IrPhSD_3252 both chr8 groups were flagged only because split chromosomes pulled the median down; harmless, their chains stayed) and what a D05 user should use to merge a leftover set.
- **Allele repair's open points** (0.3.31, `allele_repair`; [RECORD](RECORD.md#allele-repair-on-flat-libraries-what-was-tried-first)). The own-over-target cut of 1.10 is fitted on one build's window (IrPhSD_4346: right moves at 1.01 and 1.10, wrong at 1.12 and 1.13), and a wrong move inside it is silent; check each new flat build's `# allele relocation` lines against its curated groups. Small chains on flat libraries where Hi-C prefers the wrong set (IP21, IrPhSD_4346) are flagged, not fixed: the same evidence is a correct placement on minneola and 292. A graph tie-break fixed one of them, but rests on that one case. Three-group sets have not been run through stages 08 onward. Ploidy above 2 is untested, so the repair is off there.
- **Does the cross-check alarm fire too often?** On WatsonsChoice it fires on g13 (Hi-C alone +226, one stage-3 contradiction), which was never examined. Count alarms on each new build, and whether each held an error.
- **Is the run-orientation alarm's threshold right?** The report alarms on runs of 1 Mb or more with `hic_orientation_llr` below −2,000 ([D09](decisions/D09_order.md), "Runs Hi-C would flip"). It was fitted to 14Q044, where it caught chr4 (both haplotypes) and chr9, and the values scale with pair depth: 14Q044 chr6_h1 g17 run 4, kept as built, is at −1,141. It also fires on 17Q015's first build at chr2_h2 g16 run 3 (−2,233, 4.7 Mb), the run stage 3 later flipped in place (RECORD, "Homolog-guided ordering"), only 12% past the cut. Nothing alarms on WatsonsChoice, 13Q010 or 292 (their large negative runs end in an outward telomere and are skipped). A cut per Mb, or relative to the library's within-chain density, may travel better; count alarms, and whether each is right, on each new build.
- **Is `--maxInformative 0.25` right?** Stage 3 never moves a run with 25% or more of its bp in unique informative chains. The value was chosen, not fitted: the runs it moved on 17Q015 have 0-10%, the synthetic inversions it must protect 100%, and 0.25 and 0.5 gave identical results on both genomes tested. A genome with a real blind-run case between those will set it.
- **Why did chr2's 2x depth windows halve after the reorder?** In 17Q015 Trial 4, 2x windows fell from 62 to 27 on chr2 (33 to 16 on h1, 29 to 11 on h2), identical elsewhere, and shared sequence on chr2_h2 rose from 2.28 to 2.63 Mb. Not explained; possibly shared copies trimmed differently at the new adjacencies. If misorders raise 2x depth, depth could flag them.
- **Are a gap locus's own reads rare, or do they go to a cleaner sibling copy?** See "Why reads stop at gaps" in [RECORD](RECORD.md).
- **Is collapsed handling sound above ploidy 2?** Only ploidy 2 has been run. Above it, a shared chain gets a dosage and goes to that many haplotypes ([D14](decisions/D14_shared_chains.md)), and arm and tail targets rise to the ploidy. Unit tests on made-up data cover this. Whether Hi-C, alleles and graph links choose the right haplotypes on a real autotetraploid, with its short chains, is not known.
- **Does anything work outside heterozygous citrus?** An inbred soybean at `ploidy: 1` does ([RECORD](RECORD.md#an-inbred-soybean-both-alleles-in-one-scaffold-soy123-2026-12)), one genome. Allopolyploids and mostly collapsed genomes above ploidy 2 have config recipes ([SETTINGS](SETTINGS.md)) and no run behind them.
- **Should grouping take graph must-links?** Chains joined by a graph path, with no allele conflict, would be joined before Hi-C merging. That would have prevented the 17Q015 chr7 phasing error, but it is a hard rule, and many genomes grouped correctly without it, so the user chose an alarm and a procedure instead: group edits are checked against alleles, and [D05](decisions/D05_group_count.md) gives the steps. Revisit if the alarm fires on another genome. RECORD: "17Q015 (2026-11)".
- **Juicebox edits:** the route back into the AGP has not been exercised.

**From the mode trial's issue log (0.3.43):**

- **Is `count` right at ribosomal DNA?** (71) It proposes joins across an array, and does not make them: it was right in 15 of 16 cut chains, but also proposed 10 of 222 false pairs. IrPhSD_3252 chr08 stays unexplained. And should stage 04 stop making joins inside rDNA without a graph link or a unique read? Only minneola `chain0022` is shown wrong; IrPhSD_3284 `chain0045` at 2,132,856 and IrPhSD_3252 `chain0148` at 198,435 would have to be tested.
- **What to do with a rescue call that only follows its allele** (54, 82). After `joint` 21 of 58 are on another chromosome, after `cluster` 4 of 39. Leaving them out under `joint` would lose about as many right ones. Where the graph led only elsewhere it was right in 3 of 3, all on one genome.
- **Should `joint` set another organism's chains aside?** (59, 64) It needs a second genome that has them.
- **Unplaced parts where Hi-C is clear and one graph link disagrees** (17, 87) get no ready row: 20.1 Mb on the adopted IP21 build. Hi-C may not overrule the graph by rule: of 26 such parts it was right in 4.
- **How many reads should a long fill need?** `readfill.py` closes a gap outside repeats on 2 agreeing reads, `gap_consensus.py` asks for 3 corrected or 5 raw. The two 77.9 kb fills of minneola rest on 2, and raw reads bear them out. A raw fill from 2 reads had 10.7 errors per kb.
- **Right closures lost beside other gaps** (77% kept, 85% asked). Most are on WatsonsChoice, where the flank may be at fault. Do not loosen the rule before that is known.
- **`array_depth` in the join audit** still adds up both mappings of a collapsed build, so it can fire at half the depth it was meant for. The limit would have to be set again.
- **Joins of two chromosomes where Hi-C is thin** (67): more than half of the made-up ones are still not raised on minneola, IrPhSD_4346 and IrPhSD_4153. **Haplotype changes at joins on a triploid** (16): no test by single reads passed its controls.
- **Left-out twins** (92): the third pair of the known case is not named, at 1.46 copies against a limit of 1.5.
- **How much is enough for `collapsed: true`?** (14) No build has been run both ways.
- **Finished builds to look at again:** sequence twice at a gap, 4 to 12 places a citrus build, and 20 stretches of 270 kb or more on human_v2, where both copies have reads; IrPhSD_3284 chr02_h1, the gaps at 4,880,026 and 5,706,651 (97 of 97 raw reads join them); WatsonsChoice chr9_h1:17,606,090-17,617,078 (about 20 raw reads jump back 11 kb); IrPhSD_3252 chr08_h1:43,899,391 (no corrected read across); IP21 `chain0122`, a collapse or not (85).

**From the third round (0.3.44):**

- **Joining short graph links by default** (103): right on HG002 (27 of 27), but 5 of 18 pairs of uncurated orders are not neighbours in the finished build. It would need stages 09 to 15 on two genomes, with and without.
- **A direct link of 5 kb or more is taken before the path stage 08 ranked first** (107). Counted since 0.3.45: 17 pairs on 15 finished builds, the reads for the path at 8, for the link at 1. To change the order of the two tests, stages 08 to 15 on some of the five genomes that have such pairs, with and without.
- **An audit that sees arrays too short:** `audit_joins.py` passes a closure in an array when reads cross it, also where several kb of each read are left over (106). A check for reads clipped inside an array near the join would have caught the known one. Count its rows first.
- **A higher limit for `count` on chains of few pairs:** between 20 and 200 32 of 114 cut pieces were right, from 200 on 9 of 10, and with inf 70 of 70.
- **A genome with nothing unplaced:** stages 10 and 12 no longer stop on the empty file; stage 15 with one was not run.
- **Bases lost or doubled at joins of the finished builds** (105): the count is in [TESTING](TESTING.md#the-third-round-0344). Mending one means building it again from stage 04.

**From the fourth and fifth rounds (0.3.45):**

- **Junctions that share an arm, solved together in samples that are not collapsed** (110), as `assign_arms2.py` does in collapsed ones. Today both homologs can take one arm: 14 chains on 14Q044's build are used more than once. The place is stage 10. It needs a full run on 14Q044 and one more genome, with fewer chains used twice and no arm forced in that next to no read holds.
- **An automatic break where `join_skips.py` says `dropped`** (111). A run on 13Q010 and one more genome would have to show that the unitig comes back, is the path at stage 08 and leaves no new gap, with grouping and order the same.
- **Another haplotype's sequence in a gap whose homologs lack the place:** in made-up sets built to be hard, `gap_consensus.py` closes 223 of 816 gaps falsely, mostly where the gap's own reads are missing or thin. Asking for `homolog_open` in the first round and in `readfill.py` would stop many, and cost right closures too. How often it happens in real builds is not known.
- **The length proof refuses a right fill** at 13Q010 chr05_h1:5,519,500 (9,188 bp), because of a place 52.8 kb away in the flank.
- **An animal's mitochondrion** is not labelled without a FASTA in `inputs.organelles`.

## Tested, and what it showed

One line each: what was decided. The numbers are in [RECORD](RECORD.md), under the section named.

- **Ordering without the Hi-C pairs that the allele rescue brings in** (`pairs.rescue_order.tsv.gz` left out of stage 09; four citrus diploids against their best-effort builds): not taken. On the right groups nothing changes on three genomes and `count` gets a little worse on the fourth (0.2 Mb put right, 2.8 made wrong). On automatic groups `count` gets better on some and worse on others (14Q044 with `cluster` 3.3 to 16.3, IP21 with `joint` 13.9 to 3.3). The gain on IP21 is in groups that hold a 3.5 Mb chain which the rescue had put on the wrong chromosome.
- **Order bonuses scaled down for shallow libraries:** no gain when pairs were thinned to 1/2, 1/4 and 1/8 on four citrus builds, and closer to the edge where orders break. 0.3.24 scales them up only. The report's run-flip alarm and `--blindLLR` follow depth since 0.3.25 (SETTINGS). Not done: the decay model's 50-pair floor per bin, which may make LLRs fall slightly faster than depth (0.21 at 1/4, 0.033 at 1/25 on soy123).

- **Shared-shared Hi-C pairs at 1/ploidy weight in ordering:** no better than weight 1 on three builds and clearly worse on 292 (10 of 223 junctions). Kept as the cross-check, now with an alarm. RECORD: "The order cross-check's disagreements".
- **A Hi-C cross-ratio to check a third-group merge (X_phase, from the 0.3.33 review):** links(E,H)·links(O_E,O_H) over links(E,O_H)·links(H,O_E), the third group split by which piece each chain is allelic to. It separated right from wrong merges at 1.55 on the first thinning seeds and failed on new ones (right from 1.50, wrong up to 3.04): not used. TESTING: 0.3.33.
- **Observed/expected Hi-C for grouping:** the score already normalises; what fixed a collapsed sample was scoring suspect groups' chains against whole chromosomes with shared chains included. Built as `refine_chroms`. RECORD: "Chromosome refinement for collapsed samples".

- **Why reads stop at gaps:** nothing physically stops them. Flanks have near-identical copies elsewhere, so read length is the likely limit; no longer library has been tried. RECORD: "Why reads stop at gaps".
- **Phasing arms with reads:** possible at a minority of junctions. Built as a report, `review/phase_reads.py`, in stage 13 ([D15](decisions/D15_arm_phase.md)). RECORD: "Phasing arms".
- **TTT on small tangles with boundaries:** a gain on GammaCitrus, so it is part of D16's tangle check ([TANGLES](TANGLES.md)). RECORD: "TTT on graph tangles".
- **Homolog-guided ordering where Hi-C is blind (stage 3):** on 17Q015 it proposed only the two chr2 orders found by hand. Accepted at D09, the rebuild differs from the old build only on chr2 (same lengths), with the four chr2 inverted homolog blocks gone. No proposals on 13Q010. On by default from 0.3.10; see "Waiting for a regression build". RECORD: "Homolog-guided ordering at Hi-C-blind junctions".
- **Raw reads across a fork at a bare scaffold end:** in the old build 11 of 17 raw read tails at X's outer edge pointed into chain0062, but the scaffold tip shares 37.5 kb with that chain's end at 99.98%, so tails were bound to land there. Reads that start in X and cross the branch point: 2 against 3-5, too few. Before counting read tails as support, check whether the edge shares sequence with the destination. RECORD: "Raw reads across a fork at a bare scaffold end".
- **Hi-C allele rescue for Hi-C-blind chains:** a gain in genes placed on 292, at the cost of Hi-C gaps and arbitrary haplotype calls. Built as the `hic_allele_rescue` setting, decided at [D04](decisions/D04_chimeric_chains.md). RECORD: "Hi-C allele rescue and collapsed hubs (292)".
- **Delta scoring in `hic_order.py`'s kernel** (score a candidate move by the pair terms it changes, instead of summing all pairs): first judged not worth building (0.3.20), then built (0.3.22). The first measurement took each candidate on its own: about half of all pairs change, so at most 2.2x fewer lookups. It missed that neighbouring candidates share those changes: with sums carried from one block size to the next, a candidate costs about n lookups instead of n^2 / 2. In a full scan that is 23x fewer at 62 chains, 37x at 100 and about 150x at 402. The lesson: measure the best algorithm, not the first one.

## Not worth repeating

The numbers are in [RECORD](RECORD.md) where a section is named; the others are small enough to stand here.

- **Placing unplaced satellite in gaps by its Hi-C order and raw-read tails:** on 17Q020 the reads at the new junctions did not support the order (4 of 20 with any q20 spanner), so it adds uncertain sequence for no gene. RECORD: "17Q020 (2026-11)", #5.
- **Loosening `readfill.py`:** `--minIdentity 0.95 --maxTrim 15000` gained 1 gap and lost 2.
- **Fewer or more hops than 12:** 3 missed a real path on one genome, and 8 missed one on another once connectors were in the graph. 16 found the same as 12 on 10 of 15 finished builds; on the others see "Waiting for a regression build".
- **Raw reads to place unplaced sequence:** one q20 link in total on 13Q010. The evidence there is Hi-C or nothing. minneola is an exception: raw reads at MAPQ 5 and up join six satellite chains to scaffold ends and gaps, which stage 13 lists since 0.3.43 (`end_joins.py`).
- **Allele-aware Hi-C for unplaced chains and arms:** near-identical copies are near-identical in Hi-C reads too; the few reads with a margin spread over all chromosomes. RECORD: "Allele-aware Hi-C for hard unplaced chains", "Phasing arms".
- **TTT as an early stage, before chains:** planned for after D01 on GammaCitrus, and not built. Its one gain came from one small tangle. The largest tangle (254 unitigs) was beyond it, and most other output confirmed the baseline or was bubble alleles that chains cannot express. RECORD: "TTT on graph tangles (GammaCitrus)".
- **TTT on a large tangle or one with dead ends:** no valid path, as every route needs banned connections, and the MILP grew by about 340 MB a minute. RECORD: "TTT on graph tangles (GammaCitrus)".
- **TTT on a subtelomeric satellite bubble chain** (WatsonsChoice chr4, 40 unitigs, 4.76 Mb, with dead ends beyond): no valid path, at the D01 coverage scale and at the tangle's own half-depth scale. 10 banned connections at two cross-linked bubble regions. No GraphAligner read crossed more than one junction, so no read phases one bubble against the next. RECORD: "WatsonsChoice rebuilt with 0.3.10".
- **hifiasm's `rd:i` as TTT coverage:** it dropped real alleles to multiplicity 0. Use stage 03's corrected-read depth.
- **A homolog synteny term in ordering:** a small bonus for junctions whose alleles are adjacent on a homolog had no effect over four rounds. Removed from the code. RECORD: "A homolog synteny term in ordering: no effect". Stage 3 of ordering is a different thing: it acts only where Hi-C cannot see the junctions or the runs, uses only the homologs' graph-joined runs, and proposes for D09. RECORD: "Homolog-guided ordering at Hi-C-blind junctions".
- **`--decayNorm` (length-normalised Hi-C decay) as the ordering default:** the curve it gives is right (it matches the contact gradient of a confirmed neighbour; the raw curve falls far too steeply past 10 Mb), but on 17Q015 and 13Q010 it changed only placements Hi-C cannot see (41 of 45 groups identical; of the 4 others, by the reference check one better, one worse, two neutral) and no stage 3 proposal. It stays an option.
- **A Hi-C veto on stage 3 moves:** the moved runs' own pairs, scored conditional on their count with background and per-copy coverage terms. Once moves were limited to runs Hi-C cannot see, it never decided a case, real or synthetic, and it carried most of the parameters and both review rounds' bugs. Removed. Synthetic inversions of informative runs are kept by the informativeness rule instead (28 of 28 on 17Q015 and 13Q010). Review record: `review/17Q015_chr2/`.
