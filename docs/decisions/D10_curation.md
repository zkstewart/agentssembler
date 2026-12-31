# D10. Should a junction be set by hand?

**Almost always no.** Record `--reason "No junction needs a hand-set link."` when that is so.

**Curate only when** Hi-C is near a tie **and** a higher-ranked or homolog signal decides it. Never because the reference disagrees.

**Example:** on one build, the scaffold audit showed a large inversion. Hi-C barely decided between layouts (454 of about 166,000 in log-likelihood, with the first 1.5 Mb of one chain unmappable). A link between two chain ends, taken from the alleles' homolog positions gave a scaffold colinear with both homologs, with telomeres at both ends.

**Lesson from that example:** the fix was right, and my explanation was wrong. I recorded a real 5 Mb inversion, and it does not exist. Test a biological story separately from the fix ([D12](D12_sv_calls.md)).

**Example:** Busk chain0193 and chain0080, described under [D09](D09_order.md).

**Edit:** `edits/order_links.tsv`: `<chain>+<TAB><chain>+<TAB>curated<TAB>reason`. Then `reset 09_order --keepDecision`. Use the same chain names as in `12_shared/groups.tsv`, including `.gNN` for shared copies.

**Link both ends of a chain you place, or check the end you did not.** A link holds one end. The search still places what lies beyond the other, and where Hi-C is near a tie that block can turn over: once, linking one end of a chain turned the two chains behind it round. After the reset, compare the order on both sides of the link with the one before, and add the second link if evidence for it exists.

**A link sets order and orientation only.** The builder merges sequence only where the graph has an overlap of at least 5 kb between the two ends; anywhere else the junction is a Hi-C gap. If the two ends overlap outside the graph (an identical dovetail in `10_groups/alleles.dovetails.tsv`), a `curated` link leaves that overlap on both sides of the gap, as a duplicate. Give the type as `overlap:N` instead, with N the overlap in bp, measured end to end on the chain sequences (minimap2 `-x asm5` of the two ends: one block, no gaps). The build checks the N bp at both ends and joins them with no gap at 99.8% identity or more (an indel counts once per 100 bp); otherwise `13_scaffold/build.log` says so and the junction stays a gap. Busk: `chain0148+<TAB>chain0131+<TAB>overlap:40154`, a 40 kb identical overlap of two chains on a homozygous stretch whose only graph link runs through the other haplotype's copy. As `curated` it left the 40 kb on both sides of a gap. The same `reset 09_order --keepDecision` applies.

**Ready-made rows.** `12_shared/overlap_joins.edits.tsv` has an `overlap:N` row for every pair of neighbours whose facing ends are the same sequence with no graph link between them, and the stage 09 report lists them. Nothing is joined until you copy a row into `edits/order_links.tsv`. A row replaces a `curated` row for the same two ends. Builds differ: 33 rows in one of HG002, 7 in a citrus build, none in some others. For 51 of 56 pairs checked, the reference holds the stretch once; the other 5 are repeats or segmental duplications, where the join would delete a real copy. **A graph link under 5 kb** between two neighbours gets a row as well (`12_shared/short_links.tsv` has the figures). The builder does not merge such links by itself, because most lead elsewhere: on 12 builds, 19 of 224 joined two chains that the order had put side by side. Those 19 fitted without a difference, or with a few. Checked against sequence from elsewhere, all 27 in one of HG002 were joined there exactly so; in citrus, a relative's reference had 13 of 21 so, and had other sequence or none at the other 8. Those were finished orders. An order that nobody has curated yet can put two chains side by side wrongly: of 18 pairs listed on such orders of 8 genomes, 10 were neighbours in the finished build, 5 lay 3 to 54 places apart, and 3 were not both placed in one chromosome. So check first that the two belong side by side (Hi-C, homolog), then the overlap. The row's reason says what speaks for it and against:
- *FOR: a chain runs through this join.* Another chain holds both sides in one piece. This alone does not prove the place: 4 of the 5 pairs that lay apart had such a chain. If it is unplaced, stage 10 would offer it as a tail, which would write both sides again: join the two chains instead.
- *AGAINST: an end also joins another chain,* which does not run through. Ask whether that one is the true neighbour.
- *AGAINST: broken at stage 04 (D03).* These two ends were joined, and the reads or your row in `edits/join_breaks.txt` took them apart. Do not join them again unless you know better than that.
- *Reads* are named only if some have 5 kb on each of the two chains, which is rare at a graph link even where 20 or 30 reads cross. No number means that they were not looked at.
- *AGAINST: the overlap is repeat of these ends.* Do not copy such a row unless something else holds it. In a tandem array the length of an overlap is not known. One such row, all repeat and with no chain running through, was a join that the user of that build had taken out again.

Copy these rows at this stop: after stage 10 they cost a reset to `09_order`. A new join can also place a chain that was left out for want of Hi-C, and a tail at that gap has nowhere to go any more.

For each row:
- Is the order there sound? The join is only as good as the two chains being neighbours (pairs across the junction, flags, D09).
- Does the chain of the other haplotype hold the stretch once? If it runs through with a single copy, join. If it has two, or if either chain is mostly repeat (`10_groups/chain_repeat.tsv`) and nothing spans it, leave the gap.
- The reference may show where to look, not what to do.

After the build, the stage 11 report says how many rows joined, and `13_scaffold/build.log` has a `curated overlap` line for each. The overlap is written once, from the row's first chain; turn the row round to write the other chain's copy. Where the copies differ, the stage 10 report says which one the reads fit ([D09](D09_order.md)). A few stray bases at either chain's end, outside the overlap, are left out (once, 207 bp of a high-copy repeat that no read through the join held).

**Reads at a join.** With raw reads, stage 13 counts them at every such join (`17_raw_reads/overlap_join_reads.tsv`, in its report):
- *Through:* reads that cross the whole overlap. Any is good evidence. None is usual for an overlap longer than the reads, and proves nothing.
- *Turn away:* reads aligned into the overlap that stop at one of its edges with 1 kb or more left over. Had each chain held a copy of its own, reads from the far side of either copy would do this. On one build, 0 to 2 turned at each of 14 edges where 77 to 130 passed. Five or more, or three that are a fifth of those passing, raise an alarm: look at where the left-over parts of those reads map, and take the row out if they agree with each other.
- Each count is of molecules. Up to 0.3.42 the stage 13 table of a collapsed build held most reads twice, so halve its counts; and a join made in a chain both haplotypes share could be listed, and counted, on the haplotype where it was not made.
- Stage 15 counts corrected reads through each overlap too. Corrected reads end where the chains end, because the graph was built from them, so they cannot turn away: only raw reads test an edge. Its report gives stage 13's raw count beside each corrected one, and `No corrected read reaches across` is no fault where raw reads do.
