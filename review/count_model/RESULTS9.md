# Count model, ninth round: the 14Q044 trial rebuilt with connectors out of the groups

Run 2026-12-17 by Claude (Opus 5.5) in `GENOMES/14Q044` on the HPC, as agreed with the user. It follows [RESULTS8.md](RESULTS8.md). I rebuilt the trial `trial_count_model_workdir` from stage 07 with agentssembler f89baae (0.3.34). **The adopted build `agentssembler_workdir` is still the current build and nothing in it changed**: I only read it. The trial stops before D13, which is the user's.

**In short.** RESULTS8's predictions hold for duplicated genes: 41 in the trial against 40 in the adopted build (round 7 had 55). Gene copies short of 2 are 28, not the predicted 22, but every one of the 28 is also short in the adopted build, which has 34. One gene is duplicated in the trial alone. It traces to a new kind of double copy: **103 kb on chr1_h2 held twice, which `written_twice.tsv` cannot see** because the two chain ends share no graph link. The trial is still 1.2 Mb larger than the adopted build, but this is no longer sequence held twice. The excess is chains the trial places and the adopted build leaves out.

## What was done

1. **Edits.** I removed the chain8071 row from `edits/group_edits.tsv`. I removed the chain8097 and g04 `order` rows from `edits/order_edits.tsv`. The other group edits and the chain0099 link stay ([trial_edits/](results/round9/trial_edits/)).
2. **Code.** I uploaded f89baae to `workdir/tools/agentssembler_f89baae/`. Stages 01-06 keep 158ed75; `state/versions.tsv` records both commits.
3. **Run.**
   - I ran `agentssembler reset WORK 07_group` (round 7's outputs went to `archive/20261217_181235`), then `run` through stage 15 in eight jobs.
   - Stage 09 ran twice: once to get the new proposal file, and once after I added the g03 row. The first run is in `archive/20261217_183649`.
   - `12_shared/build_args.txt` still has `--minConf 20` ([build_args.txt](results/round9/build_args.txt)).
4. **Decisions.**
   - D05, D06, D07, D09, D10, D16, D11, D18 and D12 were made again from the new reports ([trial_decisions/](results/round9/trial_decisions/)). **D13 is not recorded.**
   - The trial's `README.md` is updated ([trial_README.md](results/round9/trial_README.md)).

## Checks the brief asked for

- **Stage 07: "97 connectors left for the bridges".** That line is in `10_groups/hic_group.log`, and no chain8xxx is in a group ([group.hic_group.log](results/round9/group.hic_group.log), [groups.trial.tsv](results/round9/groups.trial.tsv)).
  - Four chains with graph links alone are left unassigned, among them chain0180, which links to chains of both chr1 haplotypes.
  - Apart from the connectors, the groups are round 7's with three pairs of numbers swapped (g03/g04, g07/g08, g11/g12) and five small chains changed:
    - chain0173 (172 kb) is unassigned, as in the adopted build.
    - chain0180 and chain0196 are unassigned.
    - chain0215 (14 kb, no Hi-C) is unassigned.
    - chain0174 (166 kb) joins g16 through the graph rescue. Its identical allele chain0196 was in that group before. This change matters: see the chr1_h2 copy below.
- **D09, the chain0195 proposal: taken again.** `order_proposals.edits.tsv` holds the same order as round 7's row, now under g03. I added it from this round's file, not by copying the old row.
  - Homolog-supported junctions go from 1 to 2. It resolves the `homolog_against` flag at chain0161+|chain0195-. Hi-C loses 2.7, and the new junction chain0195+|chain0120+ has 70 pairs where 23 are expected.
  - As in round 7, the row sets chain0195's confidence to 0, so the builder leaves it out (0.11 Mb). The raw order would have placed it, turned the other way, at confidence 89.6. The choice is between a 109 kb chain that is probably the wrong way round and leaving it unplaced. I chose unplaced.
- **`written_twice.tsv`: one row, as predicted.** It reads g04 chain0100+|chain0075+, 19 kb, with chain0135 (390 kb) between ([written_twice.trial.tsv](results/round9/written_twice.trial.tsv)).
  - chain0135 is identical (de 0.0001) to 153 kb of chain0100, which is why 667 pairs pile up between them. chain0100+ reaches chain0075- through connector chain8086, which is itself identical to chain0135.
  - D09's guide allows this to be right where a repeat lies on both sides of the chain between, so I left it. The adopted build also holds chain0135 here.
  - Stage 13 cannot decide it. chain0100+|chain0135+ is a Hi-C gap with no raw spanner, and its 4 read tails scatter over 4 scaffolds. chain0135+|chain0075+ is a direct 57 kb overlap.
- **Flags: 30 in round 7, 15 now** ([order_flags.trial.tsv](results/round9/order_flags.trial.tsv)).
  - `link_left_out` went from 11 to 0. `uncertain` went from 9 to 4, which matches RESULTS8's "20 to 4" for the two together.
  - `uncertain_turn` is raised for 2 runs: chain0060 (3.10 Mb, as before) and now also chain0067 (2.72 Mb, on chr2).
  - `homolog_against` is raised 3 times: g03 (resolved by the proposal), g11 chain0003|chain0024 (as before), and a new one at g04 chain0038b-|chain0039-. The new one is a bridge that the adopted build shares; round 7 had connector chain8081 in the group between those two chains.
- **The orders** differ from round 7 in four ways:
  - Connectors no longer sit in the orders; they come back as bridges at stage 11.
  - The chains above that left or joined a group.
  - chain0203 and chain0204 are now `unplaced_in_group`: unseen dead ends no longer take a chain end.
  - On chr2_h1 the satellite block chain0135, chain0075, chain0107 now follows chain0100, where the adopted build also has it, not chain0044.
- **Stage 11:** 32 gaps before filling (31 Hi-C gaps and 1 read junction), against 33 in RESULTS8's run. Only chain0195 is left out.

## The two builds

[compare.txt](results/round9/compare.txt) is from `agentssembler compare`. The adopted build's gap and junction counts are its round-7 recount, made with the same scripts ([round7/reads/](results/round7/reads/)). I counted the trial's junctions again with `junction_reads.py` ([reads/](results/round9/reads/)). Its gap counts are from its own stage 13, which uses the same `compare_reads.py` as the recount.

| | Trial, round 9 | Trial, round 7 | Adopted |
|---|---|---|---|
| compleasm duplicated, h1 + h2 (predicted about 40) | **18 + 23 = 41** | 30 + 25 = 55 | 21 + 19 = 40 |
| Genes duplicated in either haplotype | 30 | 44 | 30 |
| Duplicated in the trial and in neither haplotype of the adopted build | **1** | 16 | |
| Gene copies short of 2 (predicted about 22) | **28, in 19 genes** | 30, in 21 genes | 34, in 25 genes |
| compleasm single, h1 / h2 | 98.93% / 98.61% | 98.43% / 98.54% | 98.68% / 98.68% |
| Complete per haplotype | 99.57%, 99.43% | 99.50%, 99.43% | 99.43%, 99.36% |
| Size | 616.2 Mb | 616.2 Mb | 615.0 Mb |
| Gaps | 32 | 42 | 30 |
| Contig N50 | 21.67 Mb | 18.32 Mb | 22.44 Mb |
| Unplaced | 93 sequences, 12.17 Mb | 97 sequences, 13.03 Mb | 99 sequences, 13.80 Mb |
| Telomeric ends | 35 of 36 | 35 of 36 | 35 of 36 |
| Inverted homolog blocks | 3 | 3 | 4 |
| Gap sites with a raw q20 spanner | 3 of 32 | 5 of 44 | 2 of 30 |
| Junctions: supported / contradicted / all | 43 / 2 / 157 | 56 / 3 / 195 | 39 / 2 / 139 |

- **Gene copies short.** The trial's 19 short genes are all among the adopted build's 25 ([gene trace](results/round9/genes/)). The six that the trial makes whole are:
  - four on chr9_h1 from chain0120 (335416, 912862, 710676 and 910284 at71240). chain0120 is placed on Hi-C alone at confidence 132.
  - two on chr6_h2 from chain0175 (835414, 830037), one of the linked pieces placed at confidence 41.

  These genes are some evidence that those chains belong in the assembly, though not that they sit in the right place. The prediction of 22 was 6 too low. RESULTS8 corrected its estimate for compleasm calls on the unitigs; that correction is the likely source of the error.
- **Size: still 1.2 Mb larger, for other reasons now.** Per chromosome, summed over both haplotypes, against the adopted build:

  | Chromosome | Trial minus adopted | Why |
  |---|---|---|
  | chr4 | +1.05 Mb | chain0095, a 1.09 Mb satellite. The trial places it by grouping; the user left it unplaced at the adopted D13 (a curation target). |
  | chr6 | +0.60 Mb | chain0156 and the linked pieces chain0176+chain0172+chain0144+chain0175 on h2. |
  | chr9 | +0.51 Mb | chain0120. |
  | chr8 | +0.16 Mb | chain0160. |
  | chr1 | +0.07 Mb | Includes the 103 kb copy below. |
  | chr2 | −1.10 Mb | chain0101, a 1.03 Mb satellite in the unplaced tangle. |

  So the trial places more and holds almost nothing twice. The written-twice overlaps went from 1.15 Mb to 19 kb, plus the chr1_h2 copy. The size stayed at 616.2 Mb for two reasons. The connectors are bridges on both haplotypes again. And chain0150 and chain0182, which round 7 left out, are now placed on chr1_h1.
- **Gaps: 32, against 30 in the adopted build** (42 in round 7). The two round-7 read joins, on chr3_h2 and chr8_h1, are now graph bridges through connectors that are free again.
- **Raw reads.** The trial's two contradicted junctions are now the same two as the adopted build's: the chr7 Hi-C gaps, where read tails go to every chromosome. Round 7's third contradiction, at chr1_h2 chain0030+|chain8091+, is gone.

## The gene duplicated only in the trial: 103 kb held twice on chr1_h2

compleasm 299899at71240 is duplicated on chr1_h2 of the trial, at 11,218,952 (chain0174, 73-78 kb) and at 11,322,253 (chain0137, 25-30 kb). In the adopted build it is single on both haplotypes. Where the copy comes from ([gene_trace.r9_vs_adopted.txt](results/round9/genes/gene_trace.r9_vs_adopted.txt), [chr1_copies.self.paf](results/round9/genes/chr1_copies.self.paf)):

- chain0137 and chain0174 begin with the same 103 kb (minimap2: chain0137 0-103,194 against chain0174 0-103,187, reverse strand, 103,080 matching bases).
- chr1 is homozygous here, so a family of identical chains carries this sequence:
  - chain0196, identical to chain0174 over 96 kb;
  - chain0150, identical to chain0137 over 256 kb;
  - connectors chain8037, chain8077, chain8091 and chain8047.
- **Adopted build:** chr1_h1 runs chain0174 (0-104 kb), chain8037, then chain0150 from 63.5 kb. chr1_h2 runs chain0196, chain8091, then chain0137 from 46 kb. Both are graph paths with their overlaps trimmed.
- **Trial:** chr1_h1 runs chain0196, chain8091, chain8077, then chain0150, a graph path. chr1_h2 has chain0174 written − so that it ends with its first 104 kb. Then comes a Hi-C gap at 11,297,380, and chain0137 written + from its first base. The 103 kb is written once on each side of the gap.
- **The cause** is in grouping. chain0174's only graph links are to connectors, and Hi-C cannot phase it (haplotype margin 1.5). The graph rescue at stage 07 put it in g16 (chr1_h2), which is the opposite of the adopted build. With chain0174 on h2 and chain0196 on h1, neither haplotype can be built as one graph path.
- **Why the alarm misses it.** `written_twice.py` looks for overlaps between facing ends in `end_links.tsv`, directly or through one short chain. chain0174's − end and chain0137's − end are identical, but no graph link joins them, so the check cannot see it. Round 7 did not have this copy: chain0174 was unassigned then, and chain8091 joined chain0137 to chain0030.

I have not changed it, because the brief was to trace these genes. The fix is in [curation_targets.tsv](results/round9/trial_tables/curation_targets.tsv):
- group edits `chain0174 group with:chain0150` and `chain0196 group with:chain0137`;
- then `reset 08_bridges`, which reruns stages 08-15, about 5 h.

I expect that to give the adopted build's paths and remove the copy. For the code there are two possible fixes. `written_twice.py` could also test facing ends against `alleles.pairs.tsv` (identical sequence at both ends) and not only graph links. Or the stage 07 rescue could leave a chain unassigned when it has graph links only to connectors plus an identical allele, the way f89baae already treats chains with graph links alone.

## D09 to D18 and D12

All are in [trial_decisions/](results/round9/trial_decisions/); the reason texts give the numbers. Points that differ from round 7:

- **D16.** The report raises a new alarm: 2 Hi-C gaps would close if homologs swapped (chr5_h1, chain0021b/chain0028 and chain0028b/chain0021). These chains come from the adopted build's phase-switch breaks. The adopted build's D16 lists the same two swaps and keeps them unswapped, as did its D13, so the trial keeps them unswapped too.
- **D11.** C.murc_hap1_01_h2 is now 1.4 Mb (5%) shorter than chr1_h1, which trips the alarm. The adopted build has 1.3 Mb (4.8%), just under it. chr1_h1 grew by chain0150 and chain0182. chain0111 and chain0128, identical copies whose phase is not known, sit on the opposite haplotypes from the adopted build.
- **D12.** [sv_calls.tsv](results/round9/trial_tables/sv_calls.tsv) has 11 rows and [curation_targets.tsv](results/round9/trial_tables/curation_targets.tsv) has 11; both were re-tested, not copied.
  - The calls are as in round 7, except that the chr2_h1 satellite block moves with chain0067 (from 2.20-2.26 to 5.82-5.88).
  - The chr3_h2 homolog flag is gone, since that junction is a bridge with 82 raw spanners.
  - There is a new not-supported row at chr2_h1 16.65 (chain0038b|chain0039).
  - New curation targets: the chr1_h2 copy, the chr2_h1 satellite stretch, chain0120 placed on Hi-C alone, and the chr5 rescue swaps.

## Juicebox files

Stage 15 rebuilt the trial's `16_validate/juicebox/out_JBAT.{hic,assembly}`. The adopted build's files are unchanged: their md5 matches round 7's copy. Both sets are on the user's machine in `GENOMES/14Q044/diag/count_model/r9/juicebox/{trial,adopted}/` (69 MB each, not in the repo).

[juicebox/](results/round9/juicebox/) gives the JBAT coordinates of the regions worth viewing in each build:
- the chr1_h2 copy and the same locus on chr1_h1;
- the chr2_h1 satellite stretch;
- chain0120 and chain0060 on chr9_h1;
- both chr6 ends.

## Time and memory

| Job | Stages | Wall time | Peak memory |
|---|---|---|---|
| cm9_d05 | 07 | 22 s | 57 MB |
| cm9_d07 | 08 | 2 min 9 s | 8.7 GB |
| cm9_d09 (×2) | 09 | 18 s each | 350 MB |
| cm9_d16 | 10 | 13 s | 0.8 GB |
| cm9_d11 | 11-12 | 47 min | 4.9 GB |
| cm9_d18 | 13 | 2 h 4 min | 13.7 GB |
| cm9_d12 | 14-15 | 1 h 56 min | 9.1 GB |
| cm9_reads | junction recount, trial only | 43 s | 50 MB |

## What could not be checked

- **Raw reads here are aligned near gaps only.** `17_raw_reads/raw_vs_target.paf.gz` is built that way, so 112 of the trial's 157 junctions are `weak` (too few reads to call either way), chain0100|chain0135 among them. The same is true of the adopted build.
- **The chr1_h2 fix is untested.** I have not run the group edits proposed above.
- **The chr2_h1 satellite stretch and the chr6 end phase are still undecided.** Neither Hi-C, the graph nor raw reads decides between the two builds there.
- **A build with 0.3.34 and both settings at their defaults** (RESULTS8, "What to run next" 4) has not been run.
