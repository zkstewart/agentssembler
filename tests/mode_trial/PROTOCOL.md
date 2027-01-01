# Trial of grouping and ordering modes: protocol

For the orchestrator, and for each agent running a build. **Status: approved by the user, 2026-12-22.** What is measured, and the pass marks, are in [SCORING.md](SCORING.md). Once a genome has started, neither file changes for it.

## The question

| Arm | `group_method` | `order_method` | What it is |
|---|---|---|---|
| A | `cluster` | `search` | The default before 0.3.40 |
| B | `cluster` | `count` | The default now |
| C | `joint` | `count` | The candidate |

B against A tests ordering. C against B tests grouping. A against C tests nothing by itself.

| Genome | Ploidy, chromosomes | Reads | Role |
|---|---|---|---|
| 14Q044 | 2, 9 | ONT, raw ONT | Pilot, then comparison. Arm B is run by two agents |
| IrPhSD_3252 | 2, 9 | ONT, raw ONT | Comparison |
| minneola | 2, 9 | ONT, raw ONT | Comparison; very sparse Hi-C |
| IP21 | 2, 9 | ONT, raw ONT | Comparison; has an answer key; `joint`'s weakest build so far |
| 13Q010 | 3, 9 | ONT, raw ONT | Development |
| Potato, Otava | 4, 12 | HiFi | Development; has an answer key |
| Jerusalem artichoke | 6, 17 | HiFi | Development; has an answer key; last, if it fits |

**Only diploids decide a default.** Above ploidy 2 the aim is to find what breaks. No pass mark applies there.

**Of these diploids only IP21 has an answer key.** So grouping is also scored, at the raw level only, on finished builds that have one: 292, irma, IP21, IrPhSD_3284, IrPhSD_4153 and IrPhSD_4346 (Murcott, one genotype), and human_v2 (HG002). That costs minutes.

## Three levels

| Level | Who | Curation after stage 06 |
|---|---|---|
| 1. Raw | `raw_run.py`, no agent | None. Every decision is recorded as "none taken". Ends at stage 11 |
| 2. Guided | One agent for each arm | Only where the pipeline raises something (below). Ends at D13 |
| 3. Best effort | One agent for each genome, after the scores are locked | Anything the guides and the evidence support. Ends at D13, for the user |

A level 3 build is never the truth another build is scored by.

## Steps for each genome

1. **Freeze the code.** One commit for every arm of a genome, stamped as [HPORTALC](../../docs/HPORTALC.md) says. **0.3.42 from D01 on, for every genome** (the user, 2026-12-22): it changes how `joint` counts shared chains, and read filling. The opening mappings (stages 01 to 03) ran on 0.3.41, whose stages 01 to 04 are the same. `allele_clip` stays off in every arm.
2. **Shared start.** One agent takes `shared/` through stage 06 and decides D01, D03 and D04 by the guides, `hic_allele_rescue` among them. It stops there: `agentssembler run shared --to 06_evidence`. It never sees an arm.
3. **Fork.** Copy `shared/` whole for each run: `raw_A`, `raw_B`, `raw_C`, `A`, `B`, `C`. In each copy's `config.yaml` set both methods, the default ones too. Copy, never link: a stage may write into a file it finds.
4. **Raw.** `python3 tests/mode_trial/raw_run.py raw_A`, and the same for the others. Score them.
5. **Guided.** One agent for each arm, all started from the same brief.
6. **Lock the scores.** Fill the sheet, settle the disputes ([SCORING](SCORING.md#disputes)), commit both.
7. **Best effort.** Continue a copy of the guided arm with the fewest gene copies short; within the noise between agents, the fewest gaps; then B.
8. **The user** decides D13 on the level 3 build.

**What may overlap** (the user, 2026-12-22):

| Phase | What | When |
|---|---|---|
| 1 | Stages 01 to 03, to D01, for every genome. For artichoke only the two mappings of its go/no-go test | At once, beside the pilot. Nothing here is judged, and no arm differs |
| 2 | Step 2, one agent for each of IrPhSD_3252, minneola, IP21 and 13Q010 | Together, once the pilot's shared start is through stage 06 without a fault |
| 3 | Steps 3 to 8 for those four, in that order | One genome at a time, once the pilot is through all eight |
| 4 | Steps 2 to 8 for potato, then artichoke | One genome at a time, after phase 3 |

The next genome starts when the last one's level 3 build has reached D13; the user's decision on it need not have been made. If the pilot changes the code of stages 01 to 06, phases 1 and 2 are run again from the first stage changed. Changes to this protocol after the pilot are listed at the end, and the pilot's scores are then not pooled with the rest.

## Rules for a guided agent

1. **What may start an edit.** An alarm in `reports/STAGE.md`; a `# WARNING` line of the stage's log that the report raises; a case in `10_groups/groups.queue.tsv`; a ready-made row (`order_proposals.edits.tsv`, `overlap_joins.edits.tsv`, `order_crosscheck.edits.tsv`); a tail the D16 guide says to test. Nothing else does, whatever you notice. Write what you noticed in `NOTES.md` for level 3.
2. **What may not.** An alarm that rests on the reference (`eval_order`, `eval_groups`, `dosage`, `sv_candidates`), and browsing contact maps for more.
3. **What an edit needs.** Evidence of level 1 to 4 (AGENTS.md), as the decision's guide asks. The reason in the `edits/` row starts with its trigger: `[07 alarm 3]`, `[queue J0012]`, `[proposal g05]`.
4. **How much.** Everything raised is looked at and answered, as in a real run: every alarm, every case of `groups.queue.tsv`, every row of `order_flags.tsv`, every proposal. Leaving one as it is, with a reason, is an answer. **Potato and artichoke only:** every alarm, then the first 150 of the rest at each stop, in the order the files give; write down how many were left.
   What to expect, from the builds so far: 14 to 55 alarms from stage 07 on for a citrus genome and 23 at most at one stop, 68 and 49 for soybean; 1 to 33 queue cases for citrus with `joint`, 126 for human_v2; 5 to 134 flags for citrus with `count`, 605 for human_v2.
5. **Going back.** Once to `07_group`, twice to `09_order`, once to `10_arms_tails` or later. Never before stage 07, which the arms share: note it for level 3.
6. **Unsure means unplaced.** No tail, chain or join is taken on for completeness alone. This stands in for the risk choices the user makes at D13.
7. **Stop at D13.** Do not record it. Hand over what D13 lists, and `NOTES.md`.
8. **What not to read.** Other arms; any earlier build of this genome, here or on the HPC; `docs/RECORD.md`, `docs/TESTING.md`, `docs/LESSONS.md`; the memory notes. They hold answers for these genomes. The guides hold a few as well, 14Q044's among them. That cannot be helped and is the same for every arm: a guide's example is not evidence.
9. **A bug.** Do not work around it in one arm. Stop, and tell the orchestrator. The fix goes into the repository, and every arm of the genome is run again from the first stage it touches.

**`NOTES.md`**, kept as you go: each stop, what was raised, what you looked at, what you did, what you left, and the time.

## The orchestrator

- **Agents:** Opus 5.6 at medium effort, a new one for each run. An arm's agent is told its folder and this file, not what is expected of its arm. The method names cannot be hidden: the logs give them.
- **HPC:** everything of the trial lies in `projects/<p>/workdir/modes_trial/`. Older work directories there are not touched. At most 5 jobs of a project at once (the gate's limit). From minneola on, three arms of a genome may be in a mapping stage together, which leaves two jobs for reviews, and driver jobs run at 24 cpus with `compute.threads: 24` (the user, 2026-12-28; two arms and 12 cpus before).
- **Waiting for jobs** is the orchestrator's: an agent hands over the job IDs and is called again.
- **Check an agent's report** against its files before relying on it.
- **`issues.tsv`:** every failure, wrong message or gap in a guide, whatever the ploidy: genome, arm, stage, what happened, what fixed it.

## Before particular genomes

| Genome | First |
|---|---|
| Potato | `clone_key.py` for more than two haplotypes. The [Otava assembly](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8920897/). A look at D01: unitig N50 is 0.2 Mb, and only 1.2 of 3.4 Gb is in unitigs of 1 Mb or more, so grouping may have few seeds |
| Artichoke | Code of 0.3.41 or later: before it, minimap2 split a target over 8 Gb and gave each read a primary alignment in every part ([TRAPS](../../docs/TRAPS.md) T25). Then the test below, before anything else |
| Artichoke | Its six haplotypes come from a tetraploid and a diploid parent ([the genome paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10943552/)), so they may not be alike. `ploidy: 6` is entered as D05's allele count then shows; if sets come out as four and two, that is a finding, not an error to force |
| HiFi genomes | No raw reads: stage 13 is skipped. `read_preset: lr:hq` |
| HiFi genomes | Their Hi-C runs are joined into one pair of files each (`data/hic/<p>_hic_1.fq.gz`, `_2`; the user, 2026-12-22): about 1,500 M pairs of 2 x 150 bp for potato and 2,100 M for artichoke, estimated from a sample. At HG002's rate ([RESOURCES](../../docs/RESOURCES.md)) that is about 27 and 38 h of `bwa mem` at 24 cpus as one job, so map them in chunks ([PROCESS](../../docs/PROCESS.md), stage 05) |
| HiFi genomes | Started without a reference. One can be added before stage 04 if the user names one; never the published assembly the genome is scored by |

## Artichoke: what the jobs need

Inputs: 210,771 unitigs, 23.8 Gb; 240 GB of HiFi and 289 GB of Hi-C, gzipped. Estimates, scaled from HG002 ([RESOURCES](../../docs/RESOURCES.md): 6.06 Gb of unitigs) and from the minimap2 index of a 0.61 Gb citrus genome measured here (4.3 GB per Gb with `lr:hq`, 6.9 with `asm20`). None is measured at this size.

| Job | Expected peak | Request |
|---|---|---|
| 01 compleasm on the unitigs | 230 GB (HG002: 59) | 24 cpus, 340G |
| 02 reads to unitigs, one index | 120 GB | 48 cpus, 200G |
| 02 unitigs to themselves, one index | 164 GB, and 1.8 for each thread: 250 GB | 48 cpus, 380G, 48 h |
| 05 bwa index | 35 GB, about 11 h, one thread | 4 cpus, 64G |
| 05 bwa mem, in about 20 chunks | 75 GB each | 24 cpus, 110G |
| Everything else | up to 140 GB (HG002: 35) | 24 cpus, 220G |

**The gate allows 48 cpus and 400 GB since 2026-12-22, for this. Every other genome stays within 24 cpus and 220 GB**, unless a measured peak says it cannot. The self-alignment is the job most likely to pass 48 h. If it does, it can be cut by query and run in parts against the one index.

**Go or no go:** the two mappings of stage 02 first, alone. If either fails at these limits, stop and report before anything else is run.

## Changes after the pilot

- **2026-12-28, the user, from minneola on:** three arms in a mapping stage together and 24 cpus for each driver job, the same for every arm. This changes how long a build waits and runs, not what it does, so the scores of 14Q044 and IrPhSD_3252 are pooled with the rest. Core-hours are not compared across the change.
- **2026-12-30, the user: genomes after IP21 run on the version with the trial's own fixes.** 0.3.42 stays the version of the raw and guided builds of 14Q044, IrPhSD_3252, minneola and IP21, whose scores are pooled with each other as before. From 13Q010 on, each genome runs on one frozen commit of the fixed version, the same for its shared start and every arm, so its arms stay comparable. No score is pooled across the two versions. 13Q010's shared start is made again from stage 04, with D03 and D04 decided anew, since the fixes change stages 04 to 06. The opening mappings (stages 01 to 03) of potato and artichoke stay.
- **2026-12-30, the user: the raw builds of the four diploids are made again on the fixed version** (A, B, C; `raw_run.py`, no agent), once it has passed its tests. Written before any of them ran:
  - **Start.** From each genome's finished shared start, copied, at stage 07. Tables that stages 04 to 06 of the fixed version add or change are missing or old there, and that is said beside the scores. IP21 is made again from stage 04, with the same decisions at D03 and D04, and is also the fixes' test on a whole genome.
  - **Scores.** The raw rows of [SCORING](SCORING.md), marked with the version, kept apart from the locked ones, which do not change. New with old, arm by arm: placed Mb, gaps, sequence written twice, pieces put back, Mb wrong and silent on IP21, chains placed or lost. A result that got worse is looked into before the version is used on the next genome.
  - **What it can say.** Whether a difference between arms seen on 0.3.42 is still there without curation: above all the 27.6 Mb of IP21 that `joint` placed and `cluster` left out. **What it cannot:** how a curated build would come out, since the new alarms and ready-made rows help an agent and do nothing in a raw run. For the hubs of IP21, count the ready-made rows that name them as well.
  - **The pass marks** are judged on the locked scores of 0.3.42. If the rerun turns a difference round that decided one of them, the default is put to the user with both results.
- **2026-12-30:** IP21's best-effort build may be rebuilt on the fixed version, since the scores are locked before it begins and level 3 compares nothing.
- **2026-12-31: IP21's level 3 rows** are of its best-effort build on 0.3.43, made again from stage 06 with C's edits carried over. Four independent checks of its first version found two places to mend (43 kb with two genes on chr02_h1, a chain of 617 kb on chr08_h2); the rows are of the build with both. One of its four resets repeated another after a failed upload. The two cell populations are not separated: the build follows the majority, and a table beside it says where the minority differs.
- **`hic_crosstalk.py`** (SCORING, level 3 only, decides nothing) has not been run on any level 3 build.
- **2026-12-31: minneola's level 3 rows are of the build the user adopted:** the best-effort build of 0.3.42, taken from stage 10 again on 0.3.43 for its gap filling. Two gaps were closed (8 left, 10 before) and one arm was exchanged for a copy of the same sequence; 16 of 18 scaffolds are unchanged. Level 3 compares nothing, so no comparison is touched. Its raw and guided rows stay on 0.3.42.
- **IP21, two departures, the same for all three arms.** (1) The app copies the user's latest message into every agent it starts or calls again. So from D15 on for A, and from the second round of stages 08 and 09 for B and C, the agents had read that the user suspects a mixture of tissue layers in this plant, and that C may differ from A and B for it. (2) They are shown the index of the coordinator's memory notes, one line of which says that two cell populations and 12 events were found. All three were told in the same words that this is background: no edit may start from it, and no note may be opened. No edit names it as a reason. The blind judge was started on the same terms.
- **IP21:** the agent of C ran two small scripts over read alignments on the login node, which should have been jobs. No effect on the build.
- **IP21, its reference is also its key.** The reference of all three arms is haplotype 1 of the published Murcott, against which the groups are scored. It names chromosomes, and the 07 report has a table against it, so a curated build may be nearer to the key than it would have been with another reference. The same for the three arms; the raw runs read no report.
- **References of potato and artichoke** (the user, 2026-12-30: not the published genome of the same reads). Potato: DM 1-3 516 R44 v6.1. Artichoke: none for the arms; the only relative with chromosomes found is annual sunflower, which the artichoke paper reports to differ by large translocations, so it only names chromosomes at the end. The published assemblies of both are for scoring after the lock, and no agent is given them.
- **13Q010, on 0.3.43 throughout** (commit 24fa36c). Above ploidy 2 nothing passes or fails and no disputes are judged. Three things to know beside its scores, the same for all three arms:
  - **Two guides still told of this genome.** The reading copy kept the D04 guide's worked example and rescue section, and a passage of the D06 guide on a triploid with a satellite stack, both of which are 13Q010. The agent of the shared start saw the first, that of A the second. Nobody names either as a reason for an edit.
  - **The agents took different roads to the same chain more than once** (`chain0185`, `chain0269`): the difference lay in the tests they chose, not in the methods they ran.
  - **All three spent resets on one fault** of 0.3.43, exact graph overlaps under 5 kb left as gaps (row 103 of the log), so the gaps of the arms are nearer to each other than their raw runs were.
- **13Q010's best-effort build is made on 0.3.44,** from stage 04 on, with the shared start's decisions and C's edits carried over: C has the fewest gaps (27, 28 in B, 29 in A) at gene copies short that are level (50, 50, 51). Level 3 compares nothing.
- **13Q010's level 3 rows are of the build the user adopted (2027-01-01),** the third pass. Two rounds of checks by fresh agents each found faults that were worth going back to stage 06 for: a wrong join and wrong versions in the first, a ring-like chain of 1.45 Mb with a place on chr07_h1 in the second. The third round refuted no structure. `genes_over_ploidy` counts genes (105); the building agent's 153 counts copies. Its tokens leave out the checkers' (three workflows), and its core-hours leave out the orchestrator's checks.
