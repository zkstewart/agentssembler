# Worked examples

Real hand decisions from 13Q010, WatsonsChoice, Busk, 17Q015 and HG002, to show the form and the depth of reasoning expected. **Chain names apply to one run only: never copy these into another sample.**

## 13Q010 (triploid, 9 chromosomes, 27x per haplotype)

The 2026 rebuild with 0.3.7, and the regression test for ploidy above 2: 27 scaffolds, 937.6 Mb placed, 32 gaps, 59 contigs, contig N50 24.68 Mb, telomeric ends 50 of 54, compleasm complete per set (best numbering, across the translocations) 99.22%, 99.50%, 99.47%. Gaps and contig N50 match the earlier adopted build; chain names and haplotype numbers do not. Where each build exposed problems in the process is in [RECORD](../docs/RECORD.md).

| Decision | Outcome | File |
|---|---|---|
| D01 | `hap_depth` 27, `repeat_depth` 120, `collapsed` false | |
| D03 | The weak-join rule removed 1 of 1,033 joins and missed the worst, which D04 broke | |
| D04 | `chain0011 15784630`: two signals agreed (the earlier build's break). Hi-C allele rescue left off: 0.9% of chain sequence | `13Q010/chain_breaks.txt` |
| D05, D06 | 27 groups, three per chromosome, chromosome-first; no edits. The reference alarm (chr5 in four groups) is the chr2/chr5 translocation | |
| D07 | chain0221 telomere tip attached by graph; a 1.29 Mb graph-only tip path (chain0135, chain0182, MAPQ 0 throughout) left for the user, who chose at D13 to place it, as in the earlier build | `13Q010/group_edits.tsv`, `13Q010/order_links.tsv` |
| D09 | A satellite chain with no graph link, placed on 15 Hi-C pairs between two gaps, unplaced | `13Q010/order_edits.tsv` |
| D10 | No hand links: the earlier build's link `chain0129+ chain0081+` is a graph bridge through a connector | |
| D16 | 3 candidates, none placed: none carries a short gene; one the user chose to leave unplaced | |
| D18 | 2 raw-read joins audited, both kept, one with trim cover 1.0 at 99.05% | |
| D12 | 7 translocations, 4 haplotype-specific inversions, a chr8 rearrangement against the reference shared by all three haplotypes; every call of the earlier build reproduced | `13Q010/sv_calls.tsv` |
| D13 | The user adopted the build, placed the chr5_h2 start path, and left one tail unplaced | |
| | Sites for the human review | `13Q010/curation_targets.tsv` |

## WatsonsChoice (diploid, 9 chromosomes, 28x per haplotype)

The adopted build (the user's decision, 2026-12-04), run locally with the Hi-C allele rescue on. Two things set it apart from a plain run:
- **Its unitigs were split first.** It is D13 proposal 4.4: 11 hifiasm unitigs were cut at the edges of 2x unique-read cores (1,027 to 1,047 unitigs), so the cores could be broken out at D04 and shared at D14. The cutting script was trial code and is not in this repository; a rebuild needs the split unitigs as its inputs.
- **Versions:** stages 01-06 ran on 0.3.10 and stages 07 onward on 0.3.11. 0.3.11 misphased one chr2 bubble, fixed here by two group edits and a curated link; 0.3.13 makes the same layout without them ([RECORD](../docs/RECORD.md), "The 0.3.11 allele fraction across rescue rounds").

**Results:**
- 18 scaffolds, 681.8 Mb placed.
- 53 gaps, 71 contigs, contig N50 15.28 Mb, scaffold N50 41.38 Mb.
- Telomeric ends 30 of 36; telomere to telomere 12 of 18.
- compleasm single-copy 98.93% on h1 and 99.14% on h2; 17 gene copies short of 2, in 10 genes.

**Against the 0.3.10 rebuild without split unitigs** (reached D13 on 2026-12-02, not adopted):
- That build had 49 gaps and contig N50 16.38 Mb, but 22 gene copies short in 15 genes. The splits freed 5 genes on the broken-out cores. All 4 extra gaps come from the splits: the same inputs on 0.3.10 have the same 4.
- The three D18 rejections and the chr8, chr2 and chr5 inversion blocks reproduced.
- Where each build exposed problems in the process is in [RECORD](../docs/RECORD.md) ("WatsonsChoice rebuilt with 0.3.10").

| Decision | Outcome | File |
|---|---|---|
| D01 | `hap_depth` 28, `repeat_depth` 123, `collapsed` true (as in the earlier builds). The split core pieces read 46-60x unique | |
| D03 | 1 of 208 joins broken by rule; the split pieces add 0M joins, which chaining rejoins | |
| D04 | No chimeras. 6 breakable hub cores in 5 chains, all broken at their edges (11 breaks). Hi-C allele rescue on: 231 Hi-C-blind chains, 28.4 Mb, 4.3% | `WatsonsChoice/chain_breaks.txt` |
| D05 | `hap_first`, 18 groups. Merge-score cliff 118.0 to 40.5 at the target | |
| D06, D14 | Group edits, each with a reason. 13 hub cores shared on `hub_depth` (interior at least 15 kb at about 2x). One surplus telomeric end unassigned, one bubble arm moved. After D13 review: a 2x chain placed once made shared, and a 1x arm cut off a shared core placed (each had lost a gene); the chr2 bubble's two arms swapped | `WatsonsChoice/group_edits.tsv` |
| D09, D10 | 3 order rows and 3 unplace rows (below). Two curated links under the 5 kb order threshold: a 0M cut point between split pieces, and the 150 bp chr2 bubble overlap | `WatsonsChoice/order_edits.tsv`, `WatsonsChoice/order_links.tsv` |
| D16 | 8 of 11 tails; 3 rejected (a copy on the receiver, and two into the chr4 satellite tangle) | |
| D11 | 16 fills (14 `reads_overlap`, 2 `reads`); `maxTrim` alarms left, as before | |
| D18 | 3 chr8 joins rejected: two tandem arrays, and one trim with no copy in the kept flank, as in the earlier builds. The 150 bp chr2 trim is kept: `-x sr` aligns it 150/150 | `WatsonsChoice/rejected_joins.tsv` |
| D12 | 16 rows: 6 high, 3 medium, 1 low, 3 undetermined, 3 not supported (one a layout error, resolved by the g02 order edit) | `WatsonsChoice/sv_calls.tsv` |
| | Sites for the human review, written on the 0.3.10 rebuild: coordinates are on its scaffolds. The adopted build adds a read-tail site at chr9_h2:16.65 Mb, a thin join at chr3_h2:6.55 Mb, 4 chains used by both haplotypes at about 1x, and 2 hub cores still about 2x | `WatsonsChoice/curation_targets.tsv` |

**The D09 order edits:**
- g02: a block reversed (chr5_h1 19.27-20.64 Mb), which the split pieces had put between two Hi-C-only gaps. D12 had found it inverted against its homolog; the reversal keeps every graph link.
- g12: the stage 3 proposal accepted.
- g18: chain0095 reversed, on a graph path through the homolog, against Hi-C alone (to curation).
- 3 rescued chains unplaced (no evidence for a position).

## Busk (diploid, 9 chromosomes, 62x per haplotype)

The first genome decided by following the guides, not by replaying earlier decisions. This is the 2026 rebuild with 0.3.7: 12 gaps, 30 contigs, contig N50 33.12 Mb, 616.1 Mb placed, compleasm complete per haplotype 99.68%. The first build had 7 gaps and contig N50 34.47 Mb; where each build exposed problems in the process is in [RECORD](../docs/RECORD.md).

| Decision | Outcome | File |
|---|---|---|
| D01 | `hap_depth` 62, `repeat_depth` 273, `collapsed` true | |
| D03 | 2 of 522 joins broken by rule, 3 weak joins kept | |
| D04 | No chimeras; 1 hub break, seen in `hub_cores.d04.tsv` before grouping. Hi-C allele rescue on | `Busk/chain_breaks.txt` |
| D06, D14 | Group edits, each with a reason: three telomeric satellites, five short hubs shared, and the user's placements from D13 | `Busk/group_edits.tsv` |
| D09, D10 | A chain's two shared copies unplaced; three `overlap:N` links, two graph overlaps under the 5 kb cut and one identical overlap outside the graph | `Busk/order_edits.tsv`, `Busk/order_links.tsv` |
| D16 | 5 candidates, none placed; TTT found no solution for the chr7_h2 tangle | |
| D11, D18 | 0 fills from corrected reads; no raw-read join needed | |
| D12 | A rearrangement on chr8 against the reference, on both haplotypes (high); 2 candidates not supported; 2 size differences | `Busk/sv_calls.tsv` |
| D13 | The user adopted the rebuild with a code fix (identical end overlaps are graph links), placed chain0099, and closed a chr4_h1 gap through a homozygous path | |
| | Sites for the human review | `Busk/curation_targets.tsv` |

## 17Q015 (diploid hybrid, 9 chromosomes, 70x per haplotype)

The first build with 0.3.9, adopted as rebuilt with 0.3.10: 18 scaffolds, 621.5 Mb placed, 30 gaps, 48 contigs, contig N50 29.70 Mb, telomeric ends 27 of 36, compleasm complete per set 98.79%, 97.90%. Two problems shaped it: Hi-C phased chr7 wrongly, and chr2's first 9 Mb were misordered on both haplotypes at Hi-C-blind junctions. Both are in [RECORD](../docs/RECORD.md) ("17Q015 (2026-11)", "Homolog-guided ordering at Hi-C-blind junctions").

| Decision | Outcome | File |
|---|---|---|
| D01 | `hap_depth` 70, `repeat_depth` 308, `collapsed` true | |
| D03 | No breaks; 267 joins, the weakest (6 reads) in line with local depth | |
| D04 | No chimeras; two collapsed hubs broken, each checked in the depth windows. Hi-C allele rescue on (3.7% of chain sequence Hi-C-blind and allele-paired) | `17Q015/chain_breaks.txt` |
| D05, D06 | Forced to 18 groups from 20 natural clusters: a whole chr6 haplotype had merged into a chr1 group, and chr7 had split. The first chr7 fix was wrong (it put chain0013 with its own allele) and survived to D11; the right edits follow the alleles. A third hub broken after a remap | `17Q015/group_edits.tsv` |
| D09 | Stage 3 proposed the two chr2 orders (C between D and B on h1; A and D C B flipped on h2): every junction broken had 0 Hi-C cross pairs and no spanning read. Accepted as `order` rows | `17Q015/order_edits.tsv` |
| D14 | Seven short hubs shared on interior depth; a freed hub core kept on one haplotype to keep its path | `17Q015/group_edits.tsv` |
| D16, D17 | Two tails kept; one, after the reorder, fills the new C-B gap on chr2_h1 by a graph path. No phase switch | `17Q015/accepted_tails.tsv` |
| D11, D18 | A gap at a tandem-array end closed by `fill_retry` with `maxTrim=25000` (reads leave the flank 19 kb early); 92 raw q20 reads pass it | `17Q015/fill_retry.tsv` |
| D12 | 2 high and 4 medium haplotype-specific inversions; one (chr2_h2, 0.96 Mb) inside one homolog alignment, found only from the reference candidates. The chr2 block order resolved; the four homolog-set junctions undetermined for SVs | `17Q015/sv_calls.tsv` |
| D13 | The user adopted the 0.3.10 rebuild as built. chain0062, a telomeric satellite at the bare chr2_h1 start, left unplaced: raw reads could not choose it | |
| | Sites for the human review | `17Q015/curation_targets.tsv` |

## HG002 (human, diploid, XY, 23 chromosomes, 22x per haplotype)

Built with 0.3.10 on an HPC through hportalc, and adopted: 46 scaffolds (22 pairs, one X, one Y), 5,951.9 Mb placed, 30 gaps, 76 contigs, contig N50 134.0 Mb, telomere to telomere 41 of 46, compleasm (primates_odb12) single-copy 99.29% on h1 and 96.67% on h2 (h2 has no X). **The unitigs were Verkko contigs split at their gaps, not hifiasm unitigs**, and there were no raw reads. The build was blinded to the published HG002 assembly; the comparison made afterwards is in [RECORD](../docs/RECORD.md) ("HG002 (2026-12)").

| Decision | Outcome | File |
|---|---|---|
| D01 | `hap_depth` 22 (one peak), `repeat_depth` 97, `collapsed` true | |
| D03 | The join rule broke 40 of 91 joins, dovetails converted from Verkko's graph that no read spans; no further breaks | |
| D04 | No chimeras. Hi-C allele rescue left off: only 2.7% of pairs unique, but just 8 chains (1.6 Mb) Hi-C-blind | |
| D05, D06 | 46 groups is right for a male (22 pairs, X, Y), but grouping split X in two and merged chr17 with a chr22. Edits join X's halves and its PAR-like chain, move the chain the forced merge misplaced (chain0048, followed by chain0066) to the group X vacated, and pair it with its allele. X and Y each one unpaired group. The `hemizygous_density` rule (0.3.12) now reaches these groups by itself | `HG002/group_edits.tsv` |
| D14 | Automatic calls kept, including chain0079 (885 kb), shared on both chr14 homologs | |
| D07, D09, D10 | No tips attached; orders accepted; no hand links. No graph bridges: every gap between chains is one Verkko also left | |
| D16, D17, D15 | chain0080 appended to chr1_h1: its missing telomeric end, 832 kb with 19 genes otherwise short. No tails, no arms, no homolog links | `HG002/order_edits.tsv` |
| D11 | A `fill_retry` at MAPQ 1 on the four scaffolds whose gaps had 7-8 low-MAPQ spanning reads: chr20_h2 accepted (8 of 8 reads agree), the other three left open. No raw reads, so no D18 audit | `HG002/fill_retry.tsv` |
| D12 | Haplotype-specific inversions: 3 medium (chr8 5.8 Mb, chr17, chr7), 6 low, 4 not supported, 2 undetermined on the chr14 short arm; differences from GRCh38 shared by both haplotypes reported, not corrected | `HG002/sv_calls.tsv` |
| D13 | The user adopted the build as recommended: unlocalized scaffolds included, the riskier tips, tails and gap trims left out, the chr20_h2 retry kept | |
| | Sites for the human review | `HG002/curation_targets.tsv` |
