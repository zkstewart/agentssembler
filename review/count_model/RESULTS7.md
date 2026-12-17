# Count model, seventh round: the 14Q044 trial rebuilt with the fixes

Run 2026-12-17 by Claude (Opus 5.5) in `GENOMES/14Q044` on the HPC, as agreed with the user. It follows [RESULTS6.md](RESULTS6.md). The trial `trial_count_model_workdir` was rebuilt from stage 09 with agentssembler 367aa03. **The adopted build `agentssembler_workdir` is still the current one, and nothing in it changed**: it was only read, for the recount and the maps. The trial stops before D13, which is the user's. Small files are in [results/round7/](results/round7/).

## What was done

1. **Edits.** I removed the g10 `order` row from `edits/order_edits.tsv` and kept the g04 row and the chain8097 `unplace` row. I added `chain0055-  chain0099+  curated  homolog allele order` to `edits/order_links.tsv` ([trial_edits/](results/round7/trial_edits/)). The chain8097 row's reason text still mentions the removed order row; I left it as it was.
2. **Code.** 367aa03 was uploaded to `workdir/tools/agentssembler_367aa03/`. Stages 01-08 keep 158ed75; `state/versions.tsv` records both commits. Both commits call themselves 0.3.33, so `agentssembler status` shows two commits under one version number.
3. **Run.** `agentssembler reset WORK 09_order` (the round-5 outputs went to `archive/20261217_101644`), then `run` through stage 15 in five jobs. `12_shared/build_args.txt` contains `--minConf 20` ([build_args.txt](results/round7/build_args.txt)).
4. **Decisions.** D09, D10, D16, D11, D18 and D12 were made again from the new reports ([trial_decisions/](results/round7/trial_decisions/)). **D13 is not recorded.** The trial's `README.md` is updated ([trial_README.md](results/round7/trial_README.md)). The adopted build's README still names itself as the current build.

## Checks the brief asked for

- **g10 order: the same as before.** The order is `chain0006+ … chain0055- chain0099- chain0066+`, and chain0099 is placed. Its position confidence is now `inf` (held by the link), where the round-5 order row had set it to 0. Every other group's order is also unchanged: columns 1-4 of `12_shared/order.tsv` are identical to round 5.
- **Left out as `hic_not_decisive`: exactly chain0150, chain0182, chain0195 and chain0196** (0.62 Mb), as RESULTS6 predicted. chain0099, chain0120 and chain0156 are now placed, and so are the linked pieces chain0132+0160 and chain0144+0172+0175+0176 ([placement.trial.tsv](results/round7/placement.trial.tsv)).
- **Flags: 50 in round 5, 30 now** ([order_flags.trial.tsv](results/round7/order_flags.trial.tsv)).
  - `link_against_hic` went from 19 to 0.
  - The one useful `few_pairs` (g03 chain0077|chain0067) is still there.
  - `uncertain_turn` is new and names one run: chain0060 (3.10 Mb, loses 7.1 if turned round).
  - The g10 `telomere_against_hic` is gone (4, was 5).
  - `link_left_out` is 11, was 10. The new one is g10 chain0143+|chain8097+; chain8097 is unplaced on purpose.

## The two builds

[compare.txt](results/round7/compare.txt) is from `agentssembler compare`. I recounted raw reads for both builds with the same tools on each build's own `17_raw_reads/raw_vs_target.paf.gz` ([reads/](results/round7/reads/)):
- **gaps:** `compare_reads.py` from 367aa03 (MAPQ ≥ 20 and ≥ 60% matching bases);
- **junctions:** my diagnostic `junction_reads.py` from round 5 (MAPQ ≥ 20, ≥ 75% matching bases, 2 kb each side). This is the same as round 5, so the adopted build's junction counts did not change.

| | Trial, round 7 | Trial, round 5 | Adopted |
|---|---|---|---|
| Hand-edit rows | 8: 5 group, 1 order, 1 unplace, 1 link | 8: 5 group, 2 order, 1 unplace | 31: 8 group, 3 order, 1 link, 1 tail, 18 names |
| Size, scaffolds | 616.2 Mb, 18 | 613.0 Mb, 18 | 615.0 Mb, 18 |
| Gaps | 42 | 37 | 30 |
| Contig N50, scaffold N50 | 18.32, 35.81 Mb | 18.32, 35.81 Mb | 22.44, 35.81 Mb |
| Telomeric ends | 35 of 36; 17 of 18 T2T | 35 of 36 | 35 of 36 |
| Unplaced | 97 sequences, **13.03 Mb** | 106, 16.26 Mb | 99, 13.80 Mb |
| compleasm single, h1 / h2 | 98.43% / 98.54% | 98.29% / 98.29% | 98.68% / 98.68% |
| compleasm duplicated, h1 / h2 | 1.07% / 0.89% | 1.07% / 0.78% | 0.75% / 0.68% |
| Complete per haplotype | 99.50%, 99.43% | 99.36%, 99.07% | 99.43%, 99.36% |
| Gene copies short of 2 | **30 (21 genes)** | 44 (34 genes) | 34 (25 genes) |
| Inverted homolog blocks | 3 | 3 | 4 |
| Chain junctions | 195 | 184 | 139 |
| Raw reads support (≥ 3 cross) | 56 | 55 | 39 |
| Raw reads contradict | 3 | 3 | 2 |
| Gap sites with a raw q20 spanner (60% identity) | 5 of 44 | (8 of 39, no identity filter) | 2 of 30 (its stage 13 said 6) |

- **The trial now places more than the adopted build**, by 1.2 Mb, and has 0.77 Mb less unplaced. It also has fewer gene copies short of 2.
- **Where the adopted build is still better:**
  - Single-copy compleasm: 98.43/98.54% against 98.68/98.68%. The trial has more duplicated genes (D 1.07/0.89% against 0.75/0.68%), not more missing ones (M 0.36/0.39% against 0.43/0.46%).
  - Gaps and contig N50: 12 more gaps. 5 of them sit beside the newly placed chains ([gapdiff.round5_vs_round7.txt](results/round7/gapdiff.round5_vs_round7.txt)); the rest come from the round-5 layout.
- **Contradicted junctions** are the same three as round 5:
  - the two chr7 satellite edges, which the adopted build has too;
  - chr1_h2 chain0030|chain8091, the edge of the identical repeat family.
- **The adopted build's stage-13 gap count falls from 6 to 2 under the 60% filter.** Its 4 removed spanners were the low-identity alignments RESULTS6 describes.

### Raw reads at the junctions of the newly placed chains

| Junction (trial) | Kind | q20 spanners | Depth 10-20 kb away | Call |
|---|---|---|---|---|
| chr4_h2 chain0066-\|chain0099+ | Hi-C gap | 0 | 0 | weak |
| chr4_h2 chain0099+\|chain0055+ (the hand-made link) | Hi-C gap | 0 | 0 | weak |
| chr9_h1 chain0161+\|chain0120+ | Hi-C gap | 0 | 0 | weak |
| chr9_h1 chain0120+\|chain0096- | Hi-C gap | 0 | 0 | weak |
| chr8_h2 chain0024+\|chain0160- | Hi-C gap | 0 | 0 | weak |
| chr8_h2 chain0160-\|chain0132+ | direct, 94 kb overlap | 0 | 0 | weak |
| chr8_h2 chain0132+\|chain0112+ | Hi-C gap | 0 | 0 | weak |
| chr6_h2 chain0190-\|chain0156- | Hi-C gap | 0 | 0 | weak |
| chr6_h2 chain0156-\|chain0176- | Hi-C gap | 3 | 1 | **support** |
| chr6_h2 chain0176-\|chain0172+ | direct, 82 kb | 7 | 16 | **support** |
| chr6_h2 chain0172+\|chain0144- | bridge | 0 | 0 | weak |
| chr6_h2 chain0144-\|chain0175- | bridge | 0 | 0 | weak |
| chr6_h2 chain0175-\|chain8055+ | direct, 71 kb | 0 | 0 | weak |

None are contradicted. At 11 of the 13 there is no MAPQ ≥ 20 alignment within 20 kb, so raw reads cannot speak there. These chains are satellites, or have identical alleles. Stage 13 also counts 2 raw q20 spanners at the chain0156-|chain0176- gap, too few to close it.

## Where the layouts differ

On chains placed in both builds, the order is the round-5 one, so the differences from round 5 still stand (see RESULTS5): g03 on chr2_h1, chain0060, chr1_h1 chain0056, the chr6-end phase, and the chr5_h1 bubble. The newly placed chains add these:

| Where | Difference | Graph | Raw reads | Hi-C |
|---|---|---|---|---|
| chr4 chain0099 | **None**: the same place in both builds (chr4_h2 here, chr4_h1 there, because the labels are swapped) | No link; the place comes from the homolog allele order | Nothing within 20 kb at MAPQ ≥ 20, in either build | At background |
| chr9_h1 chain0120 (0.51 Mb) | Placed here between chain0161 and chain0096; unplaced in the adopted build | No link | None (depth 0) | Only Hi-C places it (position confidence 132; within-density low) |
| chr8 chain0132/chain0133 (390 kb, de 0.0000) | The builds swap these identical alleles between h1 and h2. The h1 path chain0025-chain0162-chain0132/0133-chain8051-chain0113 is the same in both. The trial also puts chain0160, an identical copy of chain0162 (224 kb, de 0.0000), on h2 (+0.32 Mb on chr8_h2) | Both follow graph paths | 3 q20 reads cross chain0025+ into chain0162- in both builds | chain0132 margin 11.7 toward the trial's h2 group |
| chr6_h2 end | chain0156, 0176, 0172, 0144 and 0175 placed on h2 here. The adopted build has chain0156, 0144, 0172 and 0176 on h1, and leaves chain0175 out | Direct joins chain0176-chain0172 and chain0175-chain8055; the rest are Hi-C gaps or bridges | 3 and 7 spanners at chain0156\|chain0176 and chain0176\|chain0172; none at the joins that decide the haplotype | The haplotype margins (chain0156 19.2 toward h2): this is the same chr6 phase question as round 5 |

The chr8 swap changes no sequence. The chr6 rows are the open phase question, now with more chains in it. chain0120 rests on Hi-C alone.

## Juicebox maps for the user

Zoomed maps of both builds are in [results/round7/maps/](results/round7/maps/). They are drawn from each build's `16_validate/pairs.scaffold.tsv.gz` (25 kb bins, log counts), with chain boundaries marked:
- `chr2_h1_g03`: the g03 stretch;
- `chr9_h1_chain0060`: chain0060 with 2.5 Mb on each side;
- `chr6_end_both_haps`: the last 3 Mb or more of both chr6 haplotypes side by side, so the phase can be compared.

`*.regions.jbat.tsv` gives each region's position in that build's `16_validate/juicebox/out_JBAT.hic` and `.assembly`. Those two files are 69 MB each, so they are not committed; I downloaded both builds' copies to `GENOMES/14Q044/diag/count_model/r7/juicebox/{trial,adopted}/`. The script is [tools/region_maps.py](results/round7/tools/region_maps.py).

What the maps show (my reading, for the user to check):
- **chr2_h1.** Both builds keep the Hi-C-dense blocks chain0077 and chain0044 next to each other, and the map is continuous there in both. The difference is where the satellite run goes (chain0101, chain0107, chain0075, chain0135, and chain0067 itself):
  - adopted: between chain0100 and chain0077;
  - trial: chain0067 between chain0100 and chain0077, and chain0107-chain0075-chain0135 after chain0044.

  These satellites are nearly blank in both maps (almost no unique pairs), so the map cannot place them in either build. Only the order score of 69.5 prefers the trial.
- **chain0060.** Both ends are blind, with only the diagonal over a few hundred kb. Contacts from chain0060 to chain0009 and chain0036 are sparse and even. The map does not decide its orientation, which agrees with `uncertain_turn`.
- **chr6 ends.** Most of the small end chains (chain0166, 0168, 0152, 0171, 0151, 0156, 0176, 0172, 0144, 0175) have almost no pairs in `pairs.scaffold`. Only chain0157 and chain0154 show contacts, and both have contacts to both haplotypes' bodies. The phase evidence is the haplotype-specific pair margins from grouping, which these maps do not show. A visual check will not settle the phase.

## Hand edits

The same as RESULTS5, except one row:

| Adopted build's edit | In the trial, round 7 |
|---|---|
| g14 order (chr4_h1, chain0099 position, D13) | **Made again, as a link**: `chain0055- chain0099+ curated` in place of an order row. The search then gives the round-5 order unaided, and the builder keeps chain0099 |

All the others are as in round 5:
- **No longer needed:** the three telomeric group moves, the chain0130 edits, the accepted tail, the g13 order, and the 18 name rows.
- **Made again:** the chain0115/chain0118 swap, chain0121 and chain0167 unassigned, and in part the chr9_h1 order (the g04 homolog proposal).
- **New:** chain8071 unassigned and chain8097 unplaced.
- **Not copied** (decided by the user at the adopted D13): chain0095 unassigned and chain0101 placed. Both are curation targets.

## D09-D18, D12

- **D09/D10.** The order is the same, with the link in place of the order row. The flags are listed above.
  - Useful: `homolog_against` 3, `pile_up` 1, `few_pairs` 1, and the new `uncertain_turn` 1, which names the chain0060 question I had to work out by hand in round 5.
  - Pointers only: `telomere_against_hic` 4.
  - Noise: `uncertain` 9, of which 2 are acted on by the g04 proposal and the rest are Hi-C-blind satellite or bubble junctions. Also `link_left_out` 11.
- **D16.** 0 tail candidates. The tangle check is as in round 5. Unplaced chains carrying genes: 3 chains with 3 genes, down from 9 chains with 19 genes.
- **D11.** 42 gaps, 2 closed by reads.
  - The chr4_h2 short-scaffold alarm is gone, because chain0099 is placed.
  - The chr8_h2 and chr9_h2 short alarms remain, as in the adopted build.
  - The chain0188 gap tail is again a repeat family at MAPQ 0, not a join.
- **D18.** Both read joins pass (83 and 62 clean reads), as in round 5.
  - 5 of 44 gap sites have raw q20 spanners. One is the chr6 tandem array, now at C.murc_hap1_06_h2:24016154 (571 spanners): left as a gap.
  - New: 4 read tails at MAPQ about 1 run from the chain0152+ end (chr6_h1) into chain0156/chain0176 on chr6_h2. Too ambiguous to use. Noted for the phase question.
- **D12.** The round-5 rows were retested and written as new tables, not copied: [sv_calls.tsv](results/round7/trial_edits/sv_calls.tsv) has 10 rows and [curation_targets.tsv](results/round7/trial_edits/curation_targets.tsv) has 9.
  - The candidates, coordinates and test numbers are unchanged except on chr9_h1, which shifts by 0.51 Mb (chain0120).
  - Curation targets updated: chain0099 (now placed, for the user to confirm); chain0060 (new coordinates and the `uncertain_turn` flag); the chr6 phase (with the newly placed h2 chains); the tandem-array gap at its new position.

## Time and memory

| Job | Wall | Max RSS |
|---|---|---|
| Stage 09, whole job (driver plus order_count) | 19 s | 365 MB |
| Stage 10, whole job | 14 s | 834 MB |
| Stages 11-12 | 41 min 36 s | 5.5 GB |
| Stage 13 | 2 h 2 min | 14.3 GB |
| Stages 14-15 | 2 h 2 min | 9.1 GB (round 5: 3 h 3 min) |
| Raw-read recount, both builds | 6 min | 9.7 GB (whole job) |

Stage 07 was not re-run.

## What could not be checked

- **The visual judgement is the user's.** I made the maps and described them, but the user has not seen them yet.
- **Raw reads at the differences** still say nothing. At most of the junctions where the builds differ, and at 11 of the 13 new ones, no MAPQ ≥ 20 alignment exists nearby.
- **chain0120** rests on Hi-C alone. No graph link, homolog block (its allele chain0088 covers only 57 kb) or read evidence was found for its place.
- **Code version.** The adopted build was made by 0.3.11 and the trial by 0.3.33. As RESULTS6 says, a 0.3.33 build with both settings at their defaults would be needed to separate the two settings from other code changes. That build was not part of this round.
- **D13** is the user's and was not recorded.
