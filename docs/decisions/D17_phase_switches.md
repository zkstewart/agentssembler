# D17. Is a gap end a phase switch?

**Only for `collapsed: true`. Asked after `10_arms_tails`,** because `cross_links.py` needs the junction table written there.

**Read:** `scripts/review/cross_links.py 12_shared/order.tsv 12_shared/pre/SAMPLE.junctions.tsv 12_shared/end_links.tsv 10_groups/final.chroms.tsv 12_broken/links.tsv` (the last is the Hi-C link table, not read pairs), then `scripts/validate/phase_scan.py` (`15_validate` writes `phase_scan.txt`).

**Links can run through one ungrouped chain.** `cross_links.py` also lists links through a connector chain or a two-unitig bubble, marked `via`. Most are bubbles between small homolog chains, with no Hi-C on either side. An end marked `ALT` has at least as much Hi-C to the alternative as to its current neighbour, and the last line counts them: read those first. On 17Q015 the only real phase switch was such a row, chain0030+ ~ chain0043+ via chain8017,chain8034 (Hi-C 826 against 731). Direct links alone had missed it. It came from grouping, so the fix was [D05](D05_group_count.md#a-chromosome-in-three-clusters)'s, not an order edit.

**Links between homologs are normally overlap at divergent ends,** not phase switches. On the first WatsonsChoice build `cross_links.py` found 21 such links, and Hi-C to current neighbours usually beat the alternative by 5x or more. The 0.3.10 rebuild, with the Hi-C allele rescue on, found 126 (97 through one ungrouped chain) and 8 `ALT` ends, all thin or tied.

**How to decide:** compare Hi-C to the current neighbour with Hi-C to the alternative, then scan the ratio of homolog to far own contacts along the scaffold.

**Act only on** a clear and contiguous excess. Otherwise add the region to `16_validate/curation_targets.tsv` for the human review. The weakest WatsonsChoice cases were left as ordered and listed there: chain0003 (1.2x) and chain0302 (ambiguous) on the first build. On the 0.3.10 rebuild the largest was chain0013+ ~ chain0021c+, 440 pairs against 451 to the current neighbour. That is a tie at the collapsed chain0021 hub broken at D04, where arm phase across the core cannot be known.

**At this stage the question is mostly a check.** Record `--reason "cross_links: N links; weakest ...; no switch shown."`. If a chain moves between haplotypes, it is a group edit: `reset 08_bridges`. Leave out `--keepDecision`: it would keep D07, and the telomeric tips can change with the groups.
