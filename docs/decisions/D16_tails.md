# D16. Should a tail be placed?

A tail is a graph path leaving one flank and stopping before the other. It goes beside the flank it links to, with the gap beyond. **The default is not to place.** Nothing is placed without a row in `edits/accepted_tails.tsv`.

**First, the tangle check** ([TANGLES](../TANGLES.md)). Do it before choosing any tail, because what it finds replaces tails:

1. **Lost-route forks** (collapsed samples): read the `LOST` rows of `12_shared/chain_forks.tsv`. Break where the lost chain is the allele of a reused arm (`over` in `12_shared/arm_usage.tsv`), or leads on to more unplaced 1x or telomeric chains. A break gains only what the build does not hold already: leave a row whose lost chain every haplotype holds whole (`on_scaffolds` near 1.00, `not_held` empty; the report gives both), and where a part is not held, look what is in it first ([TANGLES](../TANGLES.md)). Leave a bubble arm that rejoins the same chain. `BUBBLE` rows (the chain reads under 2x over the hub) need nothing. A break goes in `edits/chain_breaks.txt` at `break_at`, then `reset 06_evidence --remap`.
2. **Small tangles:** a group end with no telomere, whose tails stop inside a small tangle short of unplaced telomeric chains. Use TTT ([TANGLES](../TANGLES.md)), then reset from the earliest stage its edits touch.

Record the check in the reason even when nothing is done, for example: `Tangle check: 3 LOST rows, 1 broken (chain0073 -> chain0081, reused arm); TTT on chr5 (17 unitigs), both ends now telomeric; 2 left as bubbles.` After a reset you return here on a new pre-build, and choose tails then.

**Read:** `12_shared/tails.tsv`, `12_shared/tail_report.tsv`, `12_shared/tail_checks.tsv`.

**`make_tails.py` labels are not safety checks.** It tests a path's copy limit, repeat class and chromosome, per chain. On a triploid, one chain was labelled `only`, and all three haplotypes of its chromosome already hold a copy of it (`tail_checks.tsv`: `copy_on_receiver,no_free_slot`). Placing it would make a fourth copy in a triploid.

**Run these tests on each arm** (`tail_checks.tsv` holds the first three):

1. **Is it already placed?** A near-exact copy on the receiving scaffold is a false duplication (one had a full copy on the scaffold it would join, `copy_on_receiver` 1.0). Copies on every haplotype of the chromosome mean no free slot.
2. **Is the budget shared?** Near-identical candidates draw on one budget. Sum their depths and compare with haplotype depth. Two telomeric tips of a triploid were 99.8% identical over all of the shorter one and summed to about one copy (9.4 and 16.7x at 27x).
3. **Is it an allele?** In a set, alleles align with each other at the sample's usual divergence over most of their length. Arms identical over most of their length are the same sequence, unless summed depth shows more than one copy.
4. **Do reads cross the join?** Measured after placement (`16_validate/tail_joins.tsv`). No MAPQ >= 20 reads means the join rests on the graph link alone.
5. **Does it add anything?** Count genes missing from the receiving haplotype, as well as genes on the arm.

**A full set with unknown assignment.** If as many arms as the ploidy match one chromosome and pass tests 1-3, place them, labelled arbitrary: the chromosome-level content is right whichever arm goes where. Where the flank is collapsed, there was no phase information to lose. Record it, and end haplotype blocks there.

**Does its far end repeat the chain across the gap?** `tail_checks.tsv` columns `across` and `far_end_bp`, and `far_end_repeats_next_chain` in `suggest`. The copy tests ask how much of the *whole* tail is elsewhere, so a tail of 276 kb whose last 55 kb start the next chain passed them, and the build held those 55 kb twice (seen on one build). Such a tail reaches the chain across the gap. If the haplotype fits, it closes the gap: put it in the order as a chain, with an `overlap:N` row for the far end ([D10](D10_curation.md)). Otherwise leave it out. Do not accept it as a tail.

**Risks to weigh, besides mosaicism:**

- False duplication inflates length and duplicated gene counts, and can look like copy-number variation. This is the largest.
- Thin position evidence: one overlap, often little Hi-C (on one build 2 of 3 tails have no Hi-C pair, the third 4).
- An arbitrary placement looks as trustworthy as a phased one downstream, so haplotype comparisons can report assignment choices as differences.
- No gain: on one build the 3 tails carry no genes, and in the first builds none of the 7 genes on tails was missing from the haplotype that would receive it.

**A chain that stage 10 shows to be spare** (its sequence written twice, or a tail that repeats two neighbours) is taken out at D09, by the edit that says what you mean: `unplace` if only the order is wrong, `unassigned` if it may still be the path between two chains ([D09](D09_order.md), "Which edit takes a chain out"). Both cost a reset, and the first 09 report after it says whether another chain lost its place.

**This is the user's call when in doubt.** On one genome, the user chose not to place the six that passed in the first builds, to minimise assembly risk, and on the 0.3.7 rebuild left the one that passed unplaced (no genes, 2 q20 read tails into it from a gap, and a second graph link to another chromosome's tip path). On the first WatsonsChoice build, 47 were placed (7.06 Mb distinct, 27 arbitrary), none had a copy of 30% or more on its own scaffold within 2 Mb, and all joins had reads, 7 of them with none at q20. The 0.3.10 rebuild had 10 candidates, because the Hi-C allele rescue had already placed most of those arms as chains. 7 were accepted: 2 as a full set labelled arbitrary, and 5 `only` tails, each with no copy on the receiver. 3 were rejected: 1 had a copy on the receiver, and 2 ran through one 0.64x chain into the chr4 satellite tangle.

**Edit:** copy accepted rows from `12_shared/tails.tsv` to `edits/accepted_tails.tsv` unchanged, and give the reasoning in the decision. Then `run`.

**A tail through a tangle the check resolved is superseded.** On GammaCitrus chr5, tails reached into the tangle, and TTT later carried both haplotypes through it to their telomeres. Accept the TTT rows, not those tails.

**Beyond tails:** placing them changes every coordinate downstream, so decide before mapping in `12_fill`.

**Rescue swaps** (`12_shared/rescue_swaps.tsv`, with `hic_allele_rescue`): Hi-C gaps in the pre-build that would close if two chains swapped homologs, because the graph links the pair the other way from the rescue's Hi-C call. Neither side is proof in near-identical haplotypes, so the choice is the user's. **Ask the user now, at D16, not at D13**: before the build a swap costs a group edit and `reset 08_bridges` (stages 08-10, minutes); after it, the same swap also reruns stages 11-15 (fill, raw reads and validation, about 4 h on 292). For each row give: which links are direct graph overlaps and which pass through a connector, the junction reads on each side, and the rescue's call and ratio. On 292 the chr3_h1 swap was deferred to D13, and the user then made it, at the cost of a second build. Record the answer, quoted, in D16; if the user defers, carry the row to D13.

## Genes on tails

`12_shared/tail_genes.tsv` (with genes on the unitigs) gives each tail's genes, and how many have no full set of placed copies elsewhere (`short`). A tail with short genes is worth testing; the genes do not pass it. On 292 the user chose the five gene-carrying tails at D13 for completeness; two had strong raw-read support (134 and 104 reads at q20) and three little or none. A tail left unplaced keeps its genes in the assembly as unlocalized sequence only if stage 15 can name its chromosome: ploidy 2, and an unplaced component of 300 kb or more whose graph contacts are all with one chromosome. Then the gain from placing it is position, not genes. A smaller one stays in the unplaced file, and its genes are lost to the haplotypes (on one build a chain of 276 kb, with two genes that haplotype lacks). After stage 15, `16_validate/unloc/*.unloc.skipped.tsv` gives the reason for every sequence left out.

`12_shared/unplaced_genes.tsv` does the same for every chain left unplaced and on no tail, sorted by `short`, with `lost_from` naming the placed chain whose LOST fork leads to it. Use it in the tangle check: a LOST row or tangle whose chains carry short genes is worth the work, one carrying none rarely is. On the 292 rebuild, 54 of 99 such chains carried genes (178 short); the one LOST target, chain0266, carried 1.

## Sequence written twice at a gap

`12_shared/gap_copies.tsv` (stage 10, `review/gap_copies.py`, any ploidy) lists sequence of 10 kb or more that one scaffold of the pre-build holds twice, both times at a gap or scaffold end. The report raises it as an alarm. Fix it here: stage 11 repeats the check with the tails (`13_scaffold/gap_copies.tsv`) but does not stop, and stage 12 maps the reads. Stage 15 lists what is left.

- **`same`:** one overlap, written on both sides. If the two chains are neighbours there, join them with an `overlap:N` row ([D10](D10_curation.md)); stage 09 writes the row where it can (`12_shared/overlap_joins.edits.tsv`).
- **`alike`:** more differences, up to about 2.5% (beyond that the check finds nothing). Usually the two arms of a bubble, one after the other. Leave out the arm whose neighbours reach each other without it, or break the shared chain it sits on (D04).
- **`array`:** two ends that agree inside a repeat, or at more than one length. Not an alarm, because equal ends need not be one copy there. `lengths` says at how many lengths they agree: with more than 1, nothing follows. With 1, the two ends may be one stretch: after stage 13, ask the reads that cross it, `gap_consensus.py --reads raw` ([D18](D18_raw_read_joins.md#a-fill-made-by-hand)). On 14 finished or trial builds the table had 45 `array` rows, 15 of them with one length.
- **`ring`:** a run between gaps or scaffold ends begins and ends with the same stretch. If it is one chain with one copy's reads, it is a ring in the graph ([D09](D09_order.md)): unplace it, unless something holds it there. Two copies' reads are a real repeat at both ends, and a run of several chains is no ring by itself: the report lists both without an alarm.
- **`diff`** is how far apart the copies are, in percent. **`depth_says`** adds up the reads of both: `one_copy`, `two_copies` or `not_told`. In a repeat corrected reads never show one copy, since correction loses them there, so only `raw_a` and `raw_b` can: they are filled at stage 15, and before that with `settings.raw_depth_early`.
- **`reads_a`, `reads_b`** are in haplotypes. Two halves are one copy. Two full copies can still be one too many, if the homolog holds the sequence as well: count it there. If it does not, both haplotypes' copies may be on this scaffold, and one belongs on the homolog; or the copy is real.

- **`written`, `reads_all`:** how often the stretch stands on this scaffold and its homologs, and the reads on all of them. **`odd`** names the copy to take out where it is written once too often and that copy is the homolog's allele (`homolog_a`, `homolog_b`: how alike each is to the homolog's). The chain then usually changes haplotype near its end, often inside a unitig. `cut` is what to leave out: for each chain, from where to where (to within about 2 kb), or `whole`, which needs no break. `break_at` gives the same places on the unbroken chains of stage 08, as `edits/chain_breaks.txt` counts them ([D04](D04_chimeric_chains.md)). Check them with reads, break there (`inside`, which is for ploidy 2 only) and leave the piece out. The break costs a `reset 06_evidence --remap`. The verdict rests on depth, and three true copies can read as two where corrected reads run low (satellite, thin coverage): the alarm calls such a row weak. An `alike` row with no `odd` is not cleared: the depth or the homolog did not decide.

How often a row is one copy written twice depends on the genome. Counted by corrected reads over every chain that holds the sequence, on finished builds made before this check:

| Build | `same` and `alike` rows | written more often than read | as often as read | between |
|---|---|---|---|---|
| 12 citrus | 68 | 64 | 4 | 0 |
| soybean, ploidy 1 | 39 | 39 | 0 | 0 |
| human_v2 | 146 | 81 | 52 | 13 |

The second kind is usually both haplotypes' copies on one scaffold: so are all 20 rows of 270 kb or more on human_v2, up to 3.3 Mb. So look at every row, and count before leaving anything out: there, dropping a copy loses a haplotype's sequence. The check sees copies of up to about 8 Mb, but not one that is mostly repeat.

**Direction, at this stop:** the report flags a pre-build scaffold written in reverse against its homolog (`12_shared/homolog_direction.tsv`). List it in `edits/flip.txt` now: this is the last stop before stage 12 maps reads ([D12](D12_sv_calls.md)).
