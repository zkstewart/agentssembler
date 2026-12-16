# Count model, fifth round: a trial build of 14Q044 with `group_method: joint` and `order_method: count`

Run 2026-12-16 and 17 by Claude (Opus 5.5) in `GENOMES/14Q044` on the HPC, as agreed with the user: one trial build in a second work directory, `trial_count_model_workdir`, beside the adopted build `agentssembler_workdir`. **The adopted build is still the current one.** Only its `README.md` changed, with one line that names the trial. The trial stops before D13, which is the user's. Small files are in [results/round5/](results/round5/).

## Setup

- **Code.** The trial ran agentssembler 0.3.33 (count-model branch, 158ed75) for every stage. The adopted build was made by 0.3.11 (7e8ae38), also for every stage. So every stage's code differs between the two builds, not only stages 07 and 09.
- **Config.** The adopted config with `group_method: joint` and `order_method: count` added. The `reference` line points at a copy of the reference: the restored `data/` copy of `murcott_hap1.fasta` has CRLF line endings, 60 bp lines and 15 extra scaffolds. I rewrote its 9 chromosomes as single-line LF sequence, which reproduces the adopted reference's md5 exactly. The reference is used only to name and orient scaffolds and in D12.
- **Shared inputs.** The unitig mappings were linked from the adopted build after checking that their targets match (unitig FASTA md5 209f714e), and `01_genes/` was copied. D01, D03, D04 and the six chain breaks were applied again.
- **Chains.** `08_final_chains/chains.fasta` is byte-identical to the adopted build's (md5 3e7ab641), and so are `joins.verify.tsv` and the `12_broken` chains, AGP and links. Only then were the Hi-C pairs linked.
- **Not copied.** No group, order, link or tail edit was taken from the adopted build. Each was decided again from this build's reports.

## The two builds

`agentssembler compare` output: [compare.txt](results/round5/compare.txt). Raw-read junction counts come from my diagnostic [tools/junction_reads.py](results/round5/tools/junction_reads.py) on each build's own `17_raw_reads/raw_vs_target.paf.gz`. It counts reads at MAPQ ≥ 20 with matching bases ≥ 0.75 of the block, crossing 2 kb on each side of a junction. A junction is "contradicted" when no read crosses it and 3 or more reads are clipped there by 5 kb or more. The identity filter matters: without it, 5 alignments with 2-23% matching bases seemed to support the adopted build's chain0067|chain0077 junction.

| | Trial (joint + count) | Adopted |
|---|---|---|
| Hand-edit rows | 8: 5 group, 2 order, 1 unplace (plus the 6 chain breaks) | 31: 8 group, 3 order, 1 link, 1 tail, 18 names (plus the 6 chain breaks) |
| Size, scaffolds | 613.0 Mb, 18 | 615.0 Mb, 18 |
| Gaps | 37 | 30 |
| Contig N50, scaffold N50 | 18.32, 35.81 Mb | 22.44, 35.81 Mb |
| Telomeric ends | 35 of 36; 17 of 18 telomere to telomere | 35 of 36; 17 of 18 |
| Unplaced | 106 sequences, 16.26 Mb | 99 sequences, 13.80 Mb |
| compleasm h1, single | 98.29% (D 1.07%, M 0.50%) | 98.68% (D 0.75%, M 0.43%) |
| compleasm h2, single | 98.29% (D 0.78%, M 0.68%) | 98.68% (D 0.68%, M 0.46%) |
| Complete per haplotype | 99.36%, 99.07% | 99.43%, 99.36% |
| Gene copies short of 2 | 44 (34 genes) | 34 (25 genes) |
| Chain junctions | 184 | 139 |
| Raw reads support (≥ 3 cross) | 55 | 39 |
| Raw reads contradict | 3 | 2 |
| Gap sites with a raw q20 spanner (stage 13) | 8 of 39 | 6 of 30 |
| Stage 13 read joins | 2, both pass | 0 |

- **Contradicted junctions.**
  - Both builds have the two chr7 satellite edges: chain0001|chain0035 and chain0008|chain0094, about 3,000 clipped reads each.
  - The trial adds chr1_h2 chain0030|chain8091 (3 clipped reads). Its read tails go into a family of identical repeat chains at MAPQ 0, not a join.
- **Where the trial loses.** Gaps, unplaced sequence and compleasm are worse in the trial. Most of the loss is the fault in build_scaffolds described below, not the order.
- **Where the trial gains.** It has more junctions, mostly because the order puts small connector chains (the `chain8xxx`) in line as direct graph joins, where the adopted build used bridges.

## Where the layouts differ

On chains placed in both builds, 116 of 126 junctions are the same ([orderdiff.final.txt](results/round5/orderdiff.final.txt)). The reference only showed where to look and decided nothing. In the table, "trial" and "adopted" name the build each kind of evidence supports.

| Where | Difference | Graph | Raw reads | Hi-C |
|---|---|---|---|---|
| chr2_h1 (g03), 1.8-12.4 Mb | Arrangement of chain0067, chain0077, chain0044, chain0107 and chain0135; chain0067 turned. The adopted build also places chain0101, a 1.03 Mb satellite whose alleles are in this same group | No link decides it | No q20 read at any of the 8 junctions in either build | Trial, by 69.5 (unique pairs 15.3) |
| chr9_h1 (g04), chain0060 | + in the trial, - in the adopted | None | None, in either build | Blind on all pairs; unique pairs prefer + (trial) by 10 |
| chr1_h1 (g15), chain0056 | + in the trial, held by connector chain8012; - in the adopted, between Hi-C-only gaps (the adopted D12's low inversion candidate) | **Trial**: chain8012-\|chain0056+ overlap 64 kb | **Trial**: 12 reads cross chain8012-\|chain0056+ | Mixed. Adopted D12: end contacts and order scores favour the adopted, the block test does not |
| chr6 end (g17/g18), from 21.5 Mb | Phase. chain0168, 0157, 0152, 0171 and 0151 are on h1 in the trial and on h2 in the adopted; chain0190 and chain0156 the other way. The block chain0139-chain0154-chain0091 is reversed (the adopted D12's other low inversion candidate) | Both builds keep the path chain0168-chain0152. The bridges that attach it to h1 or h2 decide nothing | 150 reads cross the shared path; none cross the deciding bridges | Trial: haplotype margins chain0152 9.0 and chain0157 8.1 toward h1, chain0156 19.2 and chain0190 8.6 toward h2 |
| chr5_h1 at 31.8 Mb | Bubble arm. Trial chain0147+chain0148 (chain0155 grouped to h2, then unplaced: too few pairs); adopted chain0155 | Both arms are graph paths | Both: trial 8, 62 and 5 reads; adopted 133 on chain0155-\|chain0045- | chain0155 haplotype margin 10.9 toward h2 (trial) |
| chr4 (g09/g10) | Same order on common chains. The trial places chain0095 (1.09 Mb satellite; the user left it out at the adopted D13). The build leaves out chain0099 (1.04 Mb, 6 genes), which my D09 edit had placed where the adopted build has it | chain0095: link to chain0070 | None | chain0099 at background |
| chr6_h2 (g18), chain0175 | Turned | — | — | Moot: the trial build leaves chain0175 out |

**Not decided by the evidence:**
- **chr2_h1:** only Hi-C chooses, and it chooses the trial.
- **chain0060:** nothing decides its orientation in either build.
- **chr1_h1:** the trial's orientation rests on a graph overlap with reads across it, and it removes one of the adopted build's two low inversion candidates.
- **chr6 end:** the trial's phase follows the Hi-C margins, but no read or link decides it.

All of these are listed for D13 in the trial's `curation_targets.tsv`.

## Hand edits

| Adopted build's edit | In the trial |
|---|---|
| chain0145, chain0163, chain0066 to their groups (D06, telomeric moves) | **Not needed**: placed by grouping. Every group has two telomeric ends except g17 (chr6_h1), which is bare in the adopted build too |
| chain0130 group edit and the chain0103-\|chain0130+ order link (D07 tip) | **Not needed**: grouped, and its 11-read link is in `end_links.tsv` |
| Accepted tail chain0106+ → chain0161 (D16) | **Not needed**: placed by ordering (graph overlap 107 kb) |
| g13 order (chr4_h2: chain0118 added, D13) | **Not needed**: the order matches unaided |
| 18 name rows (D13 labels and flips) | **Not made**: automatic names; only chr4's h1/h2 labels are swapped against the adopted build |
| chain0115/chain0118 swap (D13, user) | **Made again** from this build's graph links (3 honoured against 2) |
| chain0121, chain0167 unassigned (D06 group copies) | **Made again** (`group_copies.tsv`) |
| g06 order (chr9_h1 block, D09 at the user's request) | **Made again, in part**: the script's own homolog proposal for g04. It matches the adopted build except chain0060 |
| g14 order (chr4_h1, chain0099 position, D13) | **Made again** for g10: chain0099 by the homolog allele order with strands. This also restores the h1 path chain0143-chain8042-chain0141 |
| — | **New**: chain8071 unassigned (a copy of connector chain8003); chain8097 unplaced (a competing connector arm) |

Not copied, because the user decided them at the adopted D13:
- chain0095 unassigned;
- chain0101 placed on chr2_h1.

The trial places chain0095 and leaves chain0101 out. Both are curation targets.

## D05, D09, D18, D12

- **D05:** 9 sets and 18 groups. No warning that two sets look like one chromosome, so no stop was needed.
  - Against the adopted groups: 9 of 9 sets, 0.0 Mb in a wrong set, 1.4 Mb left out, 5.4 Mb on the other haplotype.
  - No chain marked `identical` reaches 200 kb (the largest: chain8030 118 kb, chain0195 109 kb), so none needed checking against the graph.
- **D09:** 50 flags, each checked ([order_flags.trial.tsv](results/round5/order_flags.trial.tsv)):

  | Flag | Count | Useful or noise |
  |---|---|---|
  | `homolog_against` | 3 | Useful. g04 led to the proposal I accepted; g12 chain0003\|chain0024 and g14 chain0007\|chain0033 went to D12 (undetermined, and not an SV) |
  | `pile_up` | 1 | Useful: chain0100 and chain0135 share 152 kb at de 0.0001 (a duplicated array) |
  | `few_pairs` | 1 | Useful: pointed at g03, the main open difference |
  | `uncertain` | 11 | 4 useful (acted on in g04 and g10); 7 noise, at satellites or connector bubbles where Hi-C is blind |
  | `telomere_against_hic` | 5 | Pointers only: telomeric chains are at both ends in all five; two are the chr4 pair settled at the adopted D13 |
  | `link_against_hic` | 19 | **All noise**: in every one, one of the two chains has no unique Hi-C (17 connectors, chain0147, chain0189, chain0186) |
  | `link_left_out` | 10 | Noise: other arms of connector bubbles |

- **D18:** both read joins pass, with 83 and 62 clean q20 reads through. Raw reads have no MAPQ ≥ 20 spanners at any junction where the builds differ.
- **D12:** [sv_calls.tsv](results/round5/trial_edits/sv_calls.tsv) has 10 rows; [curation_targets.tsv](results/round5/trial_edits/curation_targets.tsv) has 9.
  - Same as the adopted build: chr5_h2 inversion (high) and chr1_h2 inversion (medium).
  - New in the trial, not supported: a merged homolog block on chr2 (a satellite array inside chain0067, at about 7% matching bases).
  - Absent from the trial: the adopted build's two low inversion candidates (chr1_h1, the chr6_h1 end). Both are now colinear with the homolog.

## Faults found (scripts not changed)

1. **build_scaffolds drops chains placed by the count order.**
   - **What happens.** `--minLLR 500` is on hic_order's position-LLR scale, where bonuses run 20,000-58,000. order_count's confidences are on another scale: 18 of 220 trial chains reach 500, against 152 of 162 in the adopted build. Chains with within-density under 700 and no telomere become `unplaced:hic_not_decisive`.
   - **Effect.** 13 chains (3.86 Mb) here, against 5 (1.22 Mb) in the adopted build. They include chain0099 (1.04 Mb, 6 genes), which the D09 order edit had placed. This explains most of the trial's loss in unplaced Mb, gene copies and compleasm.
   - **Evidence.** `11_build/build.log` and `13_scaffold/14Q044.graph.placement.tsv`; D16 in [trial_decisions](results/round5/trial_decisions/).
2. **`link_against_hic` is noise when a chain is invisible to Hi-C.** All 19 were on chains with no unique pairs. The flag should not fire when either chain has no unique Hi-C.
3. **Orientation of Hi-C-blind chains.** order_count orients them without saying it cannot tell. chain0060 and the g03 chains carry `uncertain` only where the confidence is under 5.

Faults of mine, not of the scripts:
- Stage 07 first failed because my code upload's `--exclude review` also left out `scripts/review/`.
- My first stage 09 edit run failed because an order row must name every placed chain once (chain8097 was missing).

## Time and memory

| Stage | Trial | Adopted |
|---|---|---|
| 07 group | 8.25 s, 20 MB RSS (job 38 s, 43 MB) | 18 s (last run; memory not recorded) |
| 09 order | 11.3 s, 322 MB (first run 11.8 s, 346 MB) | 32 s (last run; its 08-09 job 3.5 min, 8.5 GB) |
| 04 chains | 1 h 49 min, 20.5 GB | — |
| 06 evidence | 44 min, 5.5 GB | — |
| 11-12 build, fill | 41 min, 5.3 GB | — |
| 13 raw reads | 1 h 58 min, 13.6 GB | 2 h 6 min, 14.3 GB |
| 14-15 validate | 3 h 3 min, 8.7 GB | — |

## What could not be checked

- **Juicebox maps.** I did not view them, for either build. The g03 arrangement, the chr6-end phase and the chain0060 orientation are where a visual check would help.
- **Raw reads at the differences.** They say nothing at the junctions where the layouts differ: at most of them no MAPQ ≥ 20 alignment exists even 10-20 kb away.
- **The adopted D13 against the new code.** The adopted build's stage times and memory for 04-06 and 14-15 were not recorded in a form I could compare. Its results come from 0.3.11, so differences outside stages 07 and 09 may come from other code changes. The chains being identical rules this out only up to stage 06.
- **D13** is the user's and was not recorded.
