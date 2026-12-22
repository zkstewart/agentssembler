# D04. Is a chain chimeric?

**Read:** the stage report, which crosses the two signals, then `10_groups/chain_breaks.tsv`. For candidates use `scripts/chain_profile.py` and `07_chains2/joins.verify.tsv`.

**A break needs at least two independent signals:**

1. Different Hi-C partners on each side (`partner_cos` well below 1), **and**
2. Weak reads across the join: few at MAPQ >= 20, with low local depth.

**Do not act on `cross_ratio` alone.** It is 0 at many satellite positions, whose flanks have no mappable Hi-C. It is also 0 where a tail of unique-looking sequence is near-identical to a sibling, so that Hi-C reads there get MAPQ 0. Read the `trans` counts on both sides first.

**Examples:**

- **Broken.** 13Q010 chain0011 at 15.78 Mb (chain0010 in the first builds): `partner_cos` 0.48 with 8,376 and 9,524 `trans` pairs, no MAPQ >= 20 reads (8 at any MAPQ), flank depth 10-12x against 27x, and the two sides contact different chromosomes. The 1.65 Mb chain0011b was a chr9 piece on a chr6 chain.
- **Not broken.** 13Q010 chain0055 has `cross_ratio` 0 at 14 joins and chain0117 at 7, but they are satellite (repeat fraction 0.85 and 0.72). chain0117 even passed both signals at 1.08 Mb (`partner_cos` 0.796, 3 of 11 reads at MAPQ >= 20): with 26-324 `trans` per side and `partner_cos` 0.72-0.85 at every join, its Hi-C is thin along the whole chain, with no change of partners at one point. On WatsonsChoice six chains showed `cross_ratio` 0 with a 100-170 kb tail, and no break was justified.

- **Not broken.** In the first Busk build (the 2026 rebuild had no candidates): chain0037 at 5.06 and 5.16 Mb: `partner_cos` 0.43-0.48 with plenty of `trans`, but 46-54 reads at MAPQ >= 20. Reads overrule Hi-C. Busk chain0021 at 5.91 Mb had 44 reads, 2 at MAPQ >= 20, `partner_cos` 0.71, and no clear change of partner, so no break either.

**A chain can be right and still need breaking.** The two-signal test is for chimeras. A different fault is a chain running through a fork, because a dropped unitig left the link looking one-to-one. It cannot be seen until groups exist, so `07_group` runs `scripts/review/chain_forks.py` for D06. Busk chain0061 had 705 kb at 1x then 839 kb at 2x, with Hi-C tied between homologs and the other exit leading to a chain on the homolog. Its reads are fine, since one haplotype does run that way. Break between arm and hub, then make the hub shared under D14. On the 2026 Busk rebuild `10_groups/hub_cores.d04.tsv` showed this hub at D04 already, so the break went in before grouping; the first build found it only at D06. Do not act on a fork that rejoins its own group: that is an ordinary bubble. The scan's `break_at` column gives the position. The same fault with chains in no group shows only after placement: stage 10 repeats the scan as `12_shared/chain_forks.tsv` for D16's tangle check. There, GammaCitrus's chain0073 ran through hub utg000537l, and the other exit was the route to its unplaced 779 kb allele ([TANGLES](../TANGLES.md)).

## Returning from a phase switch in joint grouping

After stage 07, read `10_groups/groups.phase_breaks.tsv` alongside the `phase_switch` rows in `groups.review.tsv`. A change of haplotype can join two arms of the same chromosome. The two sides may still have similar chromosome contacts. Check the following before proposing a break.

1. **Locate the boundary.** `cut_bp` is on the current stage 06 chain. Only `d04_chain` and `d04_bp` address the original `08_final_chains/chains.agp` used by `edits/chain_breaks.txt`. The translation matches oriented unitig ends and their retained coordinates. If it is missing, resolve the layout first. An earlier break can change both the name and the offset. Check all `other_cuts` on the current chain.
2. **Check the adjacent unitigs.** The original warning compares entire sides. `adjacent_left` and `adjacent_right` repeat the same test against the same rival on just the two bordering components. `localized=0` means this narrower test failed. Even `localized=1` only supports a candidate boundary. Inspect sparse middles, repeats, depth, competing alleles and shared sequence.
3. **Check physical support.** `graph_edge` records a link in the original graph before inferred dovetails. `restore_bp` is the overlap restored at the start of the right piece. `nominal` counts distinct primary reads mapped at least 2 kb either side of the current cut. `outer` requires a further `restore_bp` on the left. The `_q20` columns restrict these counts to MAPQ 20–254. Three such outer spans raise `read_support` for inspection. Check the alignments, unique sequence on both sides and the available read lengths. Sparse spans alone cannot distinguish a wrong join from an overlap longer than the reads.
4. **Review paired alternatives together.** For `check_pair`, inspect the peer's row as well. Each proposed route traverses one omitted unitig. The signs on `via_left` and `via_right` are entry ends. `peer_side_for_left` indicates which half the left route reaches. `original` and `peer_original` count Hi-C within the two current joins. `reroute_left` and `reroute_right` count the two alternatives, using equally wide windows outside the competing overlaps. Check both paths for repetitive or unavailable sequence. The counts reuse the Hi-C library and cannot establish a rearrangement independently.
5. **Compare the two routes.** `10_groups/groups.phase_routes.tsv` gives two rows per `check_pair` pair, starting at the alphabetically first chain. `side` and `peer_side` identify the pieces to connect. `entry` is the end of the connector unitig facing the first piece. Entering its minus end means following it forward. Read `gap_bp` as connector length minus both terminal overlaps. A negative value means the overlaps intersect. Check that the sequence agrees before trimming. Exchanging the existing suffixes can change the spacing, since breaking restores sequence to each right piece.
6. **Separate local sequence from physical linkage.** `via_spans` counts read names with a primary alignment across the connector middle. `pair_original_spans` is a shared denominator over both original joins, repeated on both rows. Compare `fewer_edits_via`, `ties` and `fewer_edits_original` only within `compared`. Positive `median_edits_saved` favors the connector. Check `both_q20` and inspect long gaps anywhere in the matched intervals. Even a read with fewer edits may only distinguish one side of the join. Compare `longest_via_read_bp` with `connector_bp` plus the required outer flanks. Verify both paths competitively against the current joins with unique anchors outside the overlaps before acting. See [round 29](../../review/count_model/RESULTS29.md) for the matching rules, missing evidence and a replay.

For a competitive remap, include the original paths alongside the alternatives. Identify the same flanking sequence on each path after restoring overlaps. Distinguish reads connecting phase markers within a connector from reads anchored beyond both of its terminal overlaps. Even an exact read can receive low MAPQ when the competitors share long stretches. Test long control reads from each path and check marker spacing against the available read lengths before interpreting zero spans. See the [human_v2 example](../../review/count_model/RESULTS30.md).

Neither table writes edits. Preserve all existing D04 breaks when adding a supported cut. Record the evidence, check for renumbered pieces in later edits and reset from `06_evidence --remap` before regrouping. Recheck group and bridge evidence at the exposed ends.

**Edit:** `edits/chain_breaks.txt`, one per line: `chain position reason`, split by whitespace, for example `chain0056 2852659 D06 HUB: utg000239l 2x, other exit to the homolog`. The position is the 1-based last base of the left part. The code reads the first two fields only, so the reason is for the record, but give it on every row. The left part keeps its name; the right becomes `<chain>b`. A chain can take several rows, each position on the unbroken chain: the parts are `<chain>`, `<chain>b`, `<chain>c`, ... from left to right, so a hub can be cut out from both sides. An empty file is a valid outcome, and it was the outcome on WatsonsChoice.

**After:** `run` applies the breaks without remapping Hi-C.

## Also at D04: joins that change haplotype

**From ploidy 2.** Where two unitigs overlap in sequence that both haplotypes share, the graph cannot tell which haplotype continues, and a chain can start on one and end on the other. Grouping puts a whole chain on one haplotype, so one side is then wrong whatever the grouping does. Neither signal of the chimera test sees it: the reads span well, and both sides contact the same chromosome. Stage 04 finds the joins its overlap and the reads leave open ([D03](D03_weak_joins.md)). Stage 05 breaks all of them on a scratch layout, groups the pieces, and keeps nothing but the comparison.

**Read** the stage report, then `10_groups/phase_breaks.d04.tsv`. The last column is the call:

- `break`: the two sides went to the two haplotypes of one chromosome, each side is 100 kb or more, and the Hi-C of each side prefers its own haplotype clearly, with its busiest partner left out. **This is the only proposal.** On human_v2, all 97 with trio truth were real changes, those broken by the read rule included. On 11 citrus builds there were 6: 4 had been broken by hand at the same positions after grouping, joint grouping's own warning had named the fifth, and the last (14Q044 `chain0056`) is new and unchecked.
- `lean`: the same, but the Hi-C of a side prefers its own haplotype less clearly. Not proposed, but worth a look: all 14 with truth on human_v2 were real. Up to 6 on a citrus build. Start with those whose shorter side is long: on 14Q044, `chain0028` at 5.56 Mb, with 2.4 Mb beyond it, is next to a join that was broken by hand.
- `thin`, `between`, `no_call`: not enough to say. `same`: the sides went together. `other_set`: two chromosomes, so read the chimera table first.

**Check each `break`:**

1. `left_hic` and `right_hic` give the pairs to the left side's group and to the right side's. Each side should prefer its own, as in `8077/2213` and `765/6336`. If both prefer the same group, or the counts are in the tens, leave it.
2. Is one side mostly satellite (`10_groups/chain_repeat.d04.tsv`) or a collapsed 2x core (the hubs below)? Its Hi-C is then not its own. Break the hub first.
3. Look for its other half. Changes often come in pairs, where two chains have swapped ends. The same two groups in the opposite order on another chain support both.

**Accept** by adding the lines to the edit file. `10_groups/phase_breaks.d04.txt` holds the `break` rows ready to use, each with its evidence as the reason. To take all of them:

```bash
grep -v '^#' 10_groups/phase_breaks.d04.txt >> edits/chain_breaks.txt
```

Now they cost nothing. At D06 the same breaks cost a `reset 06_evidence --remap`. A wrong break costs little: the graph link between the two pieces stays, and grouping and ordering can put them back.

**It does not find every change.** On human_v2 it and the read rule found 97 of the 126 known; pieces under 100 kb and pieces Hi-C hardly sees are missed. With `group_method: joint`, `10_groups/groups.phase_breaks.tsv` still looks for the rest after grouping (above).

## Also at D04: collapsed hubs

`10_groups/hub_cores.d04.tsv` (collapsed samples) lists chains with a run of 2x unique-read depth inside 1x arms: hifiasm collapsed both haplotypes there. Break the `breakable` ones now, at `break_left` and `break_right`, together with any chimera breaks, after checking each edge against `07_chains2/depth.windows.tsv`. Give "D04 hub" as the reason. At D06 the same breaks cost a `reset 06_evidence --remap`. On the 292 rebuild, the hubs surfaced over two such rounds, while this table found them all before D04. Mark each freed core shared at D14. A core is not breakable when it lies inside one unitig, or when the piece the breaks would free carries long 1x arms (`core_2x_frac` under 0.75); stage 06 lists those again for D06 and D14.

## Also at D04: the Hi-C allele rescue

**Diploids only.** Above ploidy 2 leave it off, whatever the signal: since 0.3.8 `decide --set` and `run` refuse it there, and the reports no longer suggest it. On 13Q010 (triploid) its chromosome calls held, but 10 of 19 haplotype calls were wrong and the build gained no gene ([RECORD](../RECORD.md#13q010-rebuilt-with-037-2026-11)). Two of three haplotypes are often identical over a stretch, so exclusion leaves two groups and arbitrary balance picks one. A chain that continues into such a stretch reads as its allele. A bubble arm links two chains of one group and goes there by `graph`.

Read `09_hic_map/rescue_signal.txt`. Its Hi-C-blind chains have an allele partner, almost no unique Hi-C, and many pairs with an allele-ambiguous end: grouping will leave them unassigned however good the rest is. When they are a large share (the report's alarm: 1% of chain sequence or more), or carry many genes, record D04 with `--set hic_allele_rescue=true` and say why. This is the cheapest point: the setting acts in stages 06-08.

- Repeat chains are Hi-C-blind too (chain0091 on 292: 74% repeat). The rescue leaves chains over half repeat alone, so they do not count for it.
- The rescue knows which chromosome, rarely which haplotype: most of its haplotype calls are `arbitrary` or `allele_of_arbitrary`. Where Hi-C does not decide and the chain has a graph link to one haplotype's chains only, that link decides (`graph`): a tie-break, never set against a Hi-C call, since near-identical alleles can both link. It also brings orientation risk in the rescued region: on 292 inverted homolog blocks rose from 9 to 13, mostly in rescued chr2 sequence ([RECORD](../RECORD.md)). Say so at D13 and hand those regions over for Juicebox.
- **Identical end overlaps are graph links, not alleles.** `allele_table.py` sets apart blocks at de 0.002 or less that sit at an end of both chains, end to start, covering under 80% of either (`10_groups/alleles.dovetails.tsv`). Read as alleles, they had pushed a chain into the haplotype opposite the one it continues: on Busk, six rescue calls were moved by hand at D06 for this before the fix. Dovetails vote in the `graph` call and still count towards `redundant`. A dovetail into an end that another chain of that group already continues votes for nothing. Two calls come from them:
  - `bubble_arm`: such a dovetail, where the chain is also identical to part of the chain already there. It is that chain's other-haplotype arm, rejoining the same path, so it goes to the other group (Busk chain0166).
  - `fork` (left unassigned): a chain that links to every group of its chromosome, so it sits where the haplotypes meet. Tested again after the last round, since chains go longest first and a shorter one placed later can be the second link (Busk chain0210, whose `graph` call had cost a chr4_h2 bridge).
- It leaves these kinds of chain unassigned, each named in `10_groups/groups.rescued.tsv`:
  - `allele_in_every_group`: an allele of 50 kb or more in every group of the chromosome.
  - `redundant`: allele blocks of any length cover half the chain or more in every group. 292's chain0288 was a 105 kb near-copy whose copies were each under 50 kb. Placed, it fell between a chain and its telomeric tip.
  - `fork`: see above.
  - `copy`: identical (de 0.002 or less) over 80% or more of its length to one placed chain, and the two read under 1.25x haplotype depth together over that stretch (`11_ont_chains/depth.windows.tsv`): one haplotype's sequence twice. Summed near 2x it is a homozygous stretch and the allele call stands. On Busk three de-0 copies summed 1.55-1.85x (alleles, rightly) and one 0.79x (chain0181, a copy).
  - `collapsed`: a breakable 2x unique-read core (`10_groups/hub_cores.tsv`), so the chain holds both haplotypes there. That is for D06 to break; no haplotype call fits. A core inside one unitig cannot be broken off, so its chain is placed as usual.
  Collapsed and redundant chains still count towards their chromosome, so chains rescued in later rounds can anchor on them.
- Turned on later, it costs `reset 07_group` (from D05) or more.
