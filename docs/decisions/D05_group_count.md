# D05. Why not the expected number of groups?

**Read:** `10_groups/hic_group.log`, the merge scores it prints, and `reports/07_group.md`.

**Do not force the count.** Look at what blocks the merge.

**Causes seen, and their fixes:**

| Signal | Cause | Fix |
|---|---|---|
| One group too many, or a chromosome with too few haplotypes | Satellite chains' alignments look like allelic conflicts and block merges | Built in: held out of seeding (`--stats`), conflicts ignored above repeat fraction 0.5 (`--repeat`). Check `min_within` in `reports/06_evidence.md`: it follows the library's Hi-C density ([SETTINGS](../SETTINGS.md)). The repeat cut-off (fraction 0.5, `hic_group.py --maxRepeat`) is fixed, not a setting |
| Two chromosomes merged and another split | A point of thousands of pairs between two chains: organelle reads on nuclear insertions, with the organelle missing from the target | Stage 05 maps with decoys to prevent this ([RECORD](../RECORD.md#organelle-hi-c-on-nuclear-insertions-13q010)). Check `09_hic_map/decoys.txt` holds the organelle, and look for such a point in `pairs.tsv.gz` |
| One chromosome split by haplotype and two others merged | Divergent homologs: Hi-C between them is as weak as between chromosomes | `hap_first: true` clusters directly to chromosomes x ploidy, then gathers the groups into chromosomes, `ploidy` at a time, by allele alignment weighted by identity. It is the default at ploidy 2. **Above ploidy 2 it is off by default and has not been run on real data:** set it in `settings` when chromosome-first grouping shows this signal |

| A group about twice a haplotype's size, unpaired groups, and no merge-score cliff at the target | A heavily collapsed sample with thin Hi-C: a haplotype's own chains are separated by shared stretches and link to each other at close to background, so one early wrong merge holds several chromosomes in one group, and clustering cannot undo it | `refine_chroms: true` (below) |

**Alarms in `reports/07_group.md`** (from 0.3.12), read from the numbers in `hic_group.log`: the merge scores falling (to 0.4 or less of the merge before) above the target, so that the last merges were forced; a pair with alleles over under 5% of its smaller group; a pair whose next best group holds more than a quarter of its own allelic bp; and unpaired groups. They read the `pair` lines, so apply with `hap_first` at ploidy 2; above it only `set` lines with fewer haplotypes than ploidy are reported. On the builds tried they fired on HG002 (all four), 17Q015 and 292, each of which needed a group edit, and on none of the six that did not. 17Q015's merge-score drop (0.42) was just above the cliff cut; its other alarms caught it.

**Suspect groups and `refine_chroms`** (from 0.3.15). Every `hap_first` run prints a `# suspect groups` line: groups over 1.6 x the median group bp, and groups of a chromosome with other than `ploidy` haplotypes, with the merge-score ratio at the target (the score of the last merge to the target over the next; under about 1.1 means no cliff). When there are any, the report raises an alarm. With `refine_chroms: true` (record D05 with `--set refine_chroms=true`, then `reset 07_group --keepDecision`), only the chains of suspect groups are re-scored against every chromosome by observed/expected Hi-C, shared chains counted as members of their chromosome, and each chain's own group left out: inside a mixed group a chromosome's chains link to each other and hold it together. A chain whose set is its own group alone (an unpaired group with no shared chain) has nothing left to score against, so it is placed as a shared chain is: it moves only when the best set beats the runner-up by `--refineRatio`, with its allele partners left out (from 0.3.30; before, such groups were moved whole into whichever set had any Hi-C). Chromosomes that changed are re-clustered into haplotypes under the allele constraint; their pairing is then their group count, not a `pair` line. Chromosome sets are never merged: if more sets than chromosomes remain, the log prints `# WARNING (D05)` with the smallest, for you to merge from alleles or graph links. On IrPhSD_3252 two chr3 sets had none of either, so any merge would have been a guess. The `# refine chroms` line gives the moves and the suspect groups left; the `pair` and unpaired lines above it describe the groups before refinement.

| Build | Suspect groups | Merge-score ratio at target | Chromosome / haplotype purity, off | With `refine_chroms` |
|---|---|---|---|---|
| IrPhSD_3252 (about 20% collapsed, 7.2 M Hi-C pairs) | 5 (one of 74 Mb, two unpaired) | 1.02 | 0.869 / 0.869 | 0.998 / 0.992; 21 groups, chr3 left as two sets with a warning |
| 17Q015 | 3 (one of 53 Mb, two unpaired) | 1.02 | 0.959 / 0.938 | 1.000 / 0.979 |
| 292, WatsonsChoice, 14Q044, 17Q020 | none | 1.19, 2.91, 1.65, 2.39 | 0.993 to 1.000 | identical (nothing runs) |

Purity is against each build's adopted groups. Re-scoring every group, not only suspect ones (leave-one-out), moved 4.1 Mb of 292 to the wrong chromosome, which is why the step is limited to suspect groups. A missing cliff alone does not trigger it: 292's ratio is weak (1.19) and it grouped correctly. After refinement, read each regrouped chromosome's groups as you would any D05 result: the haplotype split inside it is a new clustering.

**A collapsed chromosome with no seed** (from 0.3.29). Haplotype-first grouping seeds only on haplotype-specific chains, so a chromosome that is nearly all shared has none, and the groups split another chromosome to reach the target (IrPhSD_4153: chromosome 7, 78% shared). The unitig graph still holds it together: grouping looks for chain-graph components with no seed and prints `# WARNING (component)` for each one whose Hi-C names no set, and the 07 report raises it. With `found_sets` (on by default for collapsed diploids) the component becomes a set of its own, on its largest allele pair. Check that set: its two groups hold only the pair until shared chains and ordering fill them, so read its shared chains in `groups.shared.tsv` (call `component`) and order it at D09. A component Hi-C places on a set (`# unseeded component ... Hi-C places it with ...`) is part of that chromosome, not a missing one. On a flat library (the `# flatness index` line under `flat_gate`) `refine_chroms` made IrPhSD_4153 worse (16 to 31 Mb in a wrong set): prefer `found_sets` and the balanced scores. Translocations show as components that join two sets; their shared chains are left for D14.

**Independent support to report:**

- With `hap_first`, a cliff in merge scores right after the target (WatsonsChoice: 117.6 to 39.8 on the 0.3.10 rebuild, 114.8 to 38.9 on the first build). Groups pair clearly by allelic bp (7.4-30.7 Mb against at most 0.1 Mb for the next group).
- The cliff can be absent. On Busk (`...22:17.1 21:16.9 20:16.6 19:9.3 18:6.6 17:6.5`) the drop came at 20 to 19, and the last merge, to 18 groups, scored no better than the next (6.6 against 6.5), while pairing still left no doubt (16.3-30.3 Mb allelic against at most 0.3 Mb for the next group). A missing cliff is a reason to look, and the allele pairing is the stronger test.
- Bridges and links falling within one group (13Q010: 128/128 bridges and 31/35 graph links between grouped chains; the 4 others join homologs, or a chain where paths meet).
- No group with more than 2 telomeric ends.
- With `hap_first` above ploidy 2, the log prints `set` lines in place of `pair` lines: the allelic bp of the weakest pair inside each set, and the best to any group outside it. A `WARNING` on a set means it holds fewer haplotypes than `ploidy`.

**An allopolyploid entered as twice the chromosomes at ploidy 2** ([SETTINGS](../SETTINGS.md)) has homeologs that also align. Pairing counts each alignment's bp times (1 - divergence)^10, so a homolog at 1% outranks a homeolog at 8% of the same length by about two to one. Check the `next best for either` figure on each `pair` line: if it is close to the pair's own, the subgenomes are too similar for this to separate, and the pairs need another test before ordering.

**A chromosome in three clusters** is the cause when the merge scores fall just above the target, not at it, and the forced merges join chromosomes. See the section below.

**The expected number itself may be wrong.** Chromosome number from a reference is an assumption. If the data keep disagreeing, tell the user.

**Changing settings:** edit `settings` in `WORK/config.yaml`, then `reset 07_group`.

## Genes in the groups, and the rescue preview

`10_groups/genes_placed.txt` (with genes on the unitigs) counts genes short of a full set of copies in the groups, and those an unassigned chain carries. With `hic_allele_rescue` off, `10_groups/rescue_preview.txt` and the same file say what the rescue would place and how many short genes it would make whole. If that is many and D04 did not consider it, turn it on now: record D05 with `--set hic_allele_rescue=true` and `agentssembler reset WORK 07_group --keepDecision`. Stages 05-06 have already made its pairs.

## A chromosome with no homolog (sex chromosomes)

In a heterogametic sample (XY, ZW), X or Z outside the PAR has no homolog. Its Hi-C reads never tie with a homolog at MAPQ 0, so nearly all are kept, and its Hi-C depth per Mb can be tens of times the rest. Grouping divides links by that depth, so before 0.3.12 the pieces of X scored as unrelated. On HG002 the scores fell at 47 groups, above the target of 46; the forced merge joined chr17 with a chr22, and the two halves of X were then "paired" with each other on 0.0 Mb of alleles.

Since 0.3.12 a seed at 5 x the median Hi-C depth per Mb or more, with alleles over under 10% of its length, at under 1.5 x haplotype depth and not shared, is scored with the geometric mean of its own depth and the median depth for its length (`hemizygous_density`, [SETTINGS](../SETTINGS.md)). That cancels its excess of unique reads in every score. `10_groups/groups.hemizygous.tsv` lists every seed's figures, and the stage 07 report names the chains called. On HG002 this called only the two X chains (26 and 25 x, depth 1.0 x) and gave the groups the D05 hand edits had made, with the merge scores falling right after the target (69.1 at 47 groups, then 21.8). Collapsed sequence also has dense Hi-C and no allele partner, which is why shared and 2x chains are never called: on WatsonsChoice six such chains passed the Hi-C and allele tests.

**What is still yours to check:**
- X (or Z) and Y (or W) usually each end up as an **unpaired group**: expected, and the report says so. When the PAR lies on seed chains of both, the two can instead be paired on a small allelic bp, which raises the low-allele pair alarm. Name them from the reference at the end, as for any chromosome. In an XY sample, the PAR is in both; a PAR chain has an allele on the other sex chromosome.
- Later stages do not know these groups have no homolog. Homolog order and direction, inversion and SV calls between homologs, and "much shorter than its homolog" all have nothing valid to compare against for them: say so in the hand-over rather than acting on those outputs.
- In an X0 sample the group target is one too many (see SETTINGS, Known limits): set `chromosomes` so that the target fits, and say so in the hand-over.
- The density test has been run on one XY sample. In a more heterozygous species fewer autosomal reads tie, so X stands out less. If the report shows a chromosome-sized unpaired group, or a pair with almost no alleles, and no chain was called, look at `groups.hemizygous.tsv`: a chain just under the cut with no alleles and 1 x depth is the case, and `hemizygous_density` can be lowered with `reset 07_group`.

## A chromosome in three clusters

Grouping never puts a chain in a group that holds its allele. So when Hi-C puts one large chain with the wrong haplotype, its allele on that haplotype has nowhere to go and stays alone. Hi-C then reaches one cluster more than the target. Forcing the target merges the cheapest pair left, which can be two chromosomes. On 17Q015, Hi-C put chr7's chain0019 (13 Mb) with the wrong haplotype. Its allele chain0013 (16.7 Mb) then conflicted with both chr7 clusters, so the merge scores fell from 184 to 76.6 at 19 clusters. The forced merge joined chain0008, which is all of chr6_h2 in one chain, to a chr1 group at background Hi-C. Moving chain0008 back was right. Joining the orphan to the cluster it had most Hi-C with was wrong: I did that first, and it built a chr7_h1 with a 16.7 Mb block reversed and a chr7_h2 holding 0.9 Mb of both haplotypes ([RECORD](../RECORD.md#17q015-2026-11)).

**Signals:**
- `hic_group.log`: one chromosome in three clusters, a pair line whose `next best for either` is close to its own allelic bp (chr7: 7.6 against 8.4 Mb), and `WARNING: unpaired group` lines.
- Later, the same fault shows as a scaffold inverted against its homolog over a large block, a Hi-C junction between two chains that are alleles, or gap-edge reads running into the homolog's scaffold.

**Find the misphased chain from the alleles and the graph, not from Hi-C counts.** Hi-C between near-identical alleles is muddied: on 17Q015 one count (chain0019 to chain0031, 521 against 88 to chain0030) put chain0019 on the wrong haplotype, while every allele and graph signal agreed on the other.

1. **Tile the orphan's alleles.** List its allele blocks along the orphan (`10_groups/alleles.blocks.tsv`, sorted by position on it). The other haplotype then reads off end to end. Along chain0013: chain0030's end (0-0.94 Mb), all of chain0043 (0.94-3.40 Mb), chain0019 (3.47-16.3 Mb) and chain0061 (16.4-16.7 Mb). Each chain that tiles the orphan belongs to the opposite haplotype from it, and from each other chain's allele.
2. **Tile the neighbours the same way.** Two chains that each align to one stretch of a third, meeting end to end, are consecutive on one haplotype. chain0031 covers chain0030 from 0 to 4.37 Mb and chain0013 covers it from 4.30 Mb, so chain0031 and chain0013 are one haplotype and chain0030 is the other.
3. **Follow the graph between the chromosome's chain ends,** including through connector chains (`chain8xxx`, `12_broken/connector_chains.tsv`) and bubbles of two unitigs. `10_groups/end_links.tsv` lists only direct links, so read the GFA `L` lines for the end unitigs. On 17Q015 every join of the true haplotype was a graph path: chain0030 to chain0043 through the bubble utg000255l/utg000665l, chain0043 to chain0019 through utg000870l/utg000716l, and chain0019 to chain0061 through a bubble. chain0013's start and chain0031's start had no links, the expected Hi-C gap.
4. **Write the phasing that breaks no allele conflict and keeps every graph path within one haplotype,** then move the chains that make it, even large ones. On 17Q015 these were chain0019 and chain0061 to chain0030's group, and chain0013 and chain0077 to chain0031's. chain0043 stayed where Hi-C had put it.
5. **Check before running.** `08_bridges` writes `10_groups/final.edit_conflicts.tsv` and raises an alarm when an edit puts a chain with its own allele. After the edit, the graph links of step 3 should be in-group bridges (`12_shared/graph.bridges.tsv`), the homolog direction should agree, and the reference should no longer show the block. The reference only says where to look, and here it agreed only after the fix.

A graph path between two chains does not decide their haplotype alone: in near-identical haplotypes both alleles can link. It decides here because it agrees with the allele tiling. If the two disagree, take the case to the user at D13 rather than editing.
