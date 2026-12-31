# D07. Should a telomeric tip be attached?

**Read:** `12_shared/graph.tips.tsv`, `16_validate/telomeres.chains.tsv`, `scripts/review/tel_ends.py`, `scripts/review/gap_walks.py`.

**Attach when** a short telomeric chain has a graph link to an assigned chain's end, in a group lacking a telomere there, and no group ends up with more than 2 telomeric ends.

**The report names the telomeric tips**: paths whose last chain has a telomere at its free end, with the ends they start from. Most builds have none to six such chains among 15 to 250 tips. One reached from the ends of two haplotypes can go to one of them only.

**Leave unplaced when** the link is weak or conflicting, or when competing tips remain unresolved.

**Ask the user when** every read at the junction is MAPQ 0, because the tip is near-identical to another placed copy. The placement then rests on the graph alone and may be mosaic ([D13](D13_user_decisions.md)). On one genome the user chose, in two builds, to place one such path (two chains, 1.29 Mb with a connector): it carries 19 genes otherwise short of three copies and gives the scaffold its second telomere.

**Examples:**

- **Accepted.** One telomeric tip on an end of a group that lacked a telomere there.
- **Left unplaced.** The competing tip on the same end: it lies inside the accepted one at 0.19% divergence, and their depths sum to one haplotype (9.4 and 16.7x), so it is one tip assembled twice. A third tip links an end that already carries a telomere (surplus).
- **Competing tips with Hi-C.** On the first WatsonsChoice build, chain0530 and chain0539 both linked to chain0305 with a telomere at the far end. Each went to a haplotype on 7 pairs. Report how thin that is. The 0.3.10 rebuild found no telomeric tip path at all (25 tips, none with a telomere call).
- **Surplus.** A WatsonsChoice chain would be a third telomeric end in g14, so it was unplaced: chain0563 on the first build, chain0561 (50 kb, repeat 0.77, no links) on the 0.3.10 rebuild, where the D06 group edit unassigned it.

**Edit:**

1. `edits/group_edits.tsv`: `<tip><TAB>group<TAB>with:<chain><TAB>reason`. `with:` names the group by a chain in it; a bare `g16` shifts when groups are renumbered (T19).
2. `edits/order_links.tsv`: `<chain>+<TAB><tip>-<TAB>telomere_tip<TAB>reason`

Then `agentssembler reset WORK 08_bridges --keepDecision`, because group edits are applied in that stage.

## Paths past the limit

`12_shared/graph.beyond.tsv` lists pairs of ends that only a path of up to 4 more chains than `hops` connects. No stage uses them, so each stays a gap; the report raises those within one group where one end or both (`free_ends`) have no link or bridge to another chain of the group. Five of 15 finished builds had 1 or 2. Pairs with `free_ends` 0 are in the table only: both ends are joined already, and a longer path would only add a rival. If the report says the search was `not searched in full`, the graph is too tangled there to try every path, and pairs can be missing. If the two ends belong together, set `hops` higher with this decision and `reset 08_bridges --keepDecision`, or join them at D09.

## A group edit that joins a chain with its allele

The stage 08 report raises this, with the depth of both chains where they align. Either the edit moved the wrong chain, or the haplotype holds the stretch twice. Two copies at one haplotype's depth each, with Hi-C and the graph running on from one chain into the other, are a duplication: keep the edit. Read [D05](D05_group_count.md#a-duplication-inside-one-haplotype).

## Checking a bridge between two placed ends

With joint grouping or count ordering, stage 08 also writes `13_scaffold/bridges/outer/anchors.tsv`. This check covers paths through unassigned chains between two ends in the same group. One-ended tips still need the checks above.

1. Find the oriented ends and compare all paths. `ranked=1` identifies the winner in `bridges/choices.tsv` used as evidence by stage 10. `expanded_best=1` applies the same ranking (below) to the wider targets. A different winner indicates sensitivity to the target panel or read recruitment. Verify the eventual arm choice in `12_shared/choices.tsv` when available. To set the arm yourself, give the junction a row in `edits/arms.tsv` (`end_a`, `end_b`, `path`, `reason`; stage 10 reads it, and refuses a path that is not a candidate there: [D15](D15_arm_phase.md)). This table names a shared chain without its copy (`chain7+`). That is enough where one junction only fits; where both haplotypes have the junction, stage 10 stops and lists the copies' names (`chain7.g03+`, the one in group g03). The report raises an alarm for a different winner only where some path has a qualifying outer read; the others are counted, since no read can settle them.
2. Check `graph` and `possible`. The remap includes up to 30 kb beyond each terminal overlap. `left_bp` and `right_bp` measure available sequence outside those overlaps. Unknown or overlong overlaps and flanks shorter than 5 kb prevent a test. Investigate inconsistent graph edges against the broken chains.
3. `left_reads`, `right_reads` and `full_reads` count primary alignments across the splice points with at least 2 kb on either side. A splice can be inside repeated overlap sequence. `outer_reads` counts distinct primary reads with at least 5 kb aligned outside **each** overlap in one alignment, MAPQ 20–254 and no insertion, deletion or skipped interval of 5 kb or more. A read qualifying on competing paths at this junction counts for neither.
   **Seam counts are partly chance.** The seams mostly lie in sequence that all paths share, and a read there falls to any of them. They no longer decide the rank (below).
4. Inspect alternatives with outer support even if the ranking holds. MAPQ measures competition within the mapped targets. Check other genomic placements independently. Zero outer reads can reflect read length, low coverage or missing flank sequence. Keep uncertain paths open for review.

### How paths are ranked

Two paths are compared by the reads over the places where their sequences differ, 2 kb on both sides, and by no others (`scripts/bubble_arms.py`).

- **10 bases or more apart:** the path with more reads there comes first. A long insert counts by the mean of its two edges.
- **Fewer:** the path with 3 reads or more and twice the other's. Otherwise, and where the sequences are the same, the first by unitig name, so that a rerun gives the same path. So the path with fewer reads can be taken knowingly, at a cost of 9 bases at most.
- **An arm that another junction can take too:** by the weaker seam, as up to 0.3.44. This is mostly the junction of the homolog. Only reads that reach an outer chain tell which haplotype an arm goes with; those inside the arms do not, and both haplotypes would get the same arm. Two such junctions can still take one arm, and the choice between near-identical arms can still change in a rerun. If a large chain is in two scaffolds and its rival in none, look here.
- **More than 24 paths** at one junction, a tangle: by the weaker seam, as up to 0.3.44. Do not lean on the choice there.

The old rule took the path with more reads at its weaker seam. Over three runs of stage 08 on one build it changed its mind at 8 to 10 of 30 junctions, once for an insert of 10.9 kb that a quarter of the reads have. The new one changed at 1 to 3, all by a few bases.

**Paths that differ by an insert** are in `13_scaffold/bridges/arms.tsv`, each against the first: bases that only one has, and the reads for each. The report lists those of 1 kb or more. Both versions can be true: two haplotypes above ploidy 2, two cell populations, or a copy elsewhere. So the commoner one is the default, not a proof. To take the other:

- **Not collapsed:** give a chain that only the taken path has a `drop` row in `edits/group_edits.tsv` ([D06](D06_wrong_group.md)), then `reset 08_bridges`. No other junction can use that chain then. If all chains of the taken path are in the other path too, no such row exists: the path cannot be exchanged with an edit, and the report says so. Where `favours` is `shared`, another junction can take the same arm: some of the reads may be its own, and there is no alarm. Do not drop a chain there before you know that the other haplotype does not need it.
- **Collapsed:** a row in `edits/arms.tsv`. Stage 10 chooses the arms there, and its report raises an arm with half the other's reads or fewer ([D15](D15_arm_phase.md)).

The second pass uses extra mapping time and temporary space. It leaves the original ranking and the stage 10 inputs intact. For an older build, run the second pass alone, with `OUT` a new directory outside the build. `WORK/12_shared/base.bridges.tsv` stands in for `graph.bridges.tsv` where it exists:

```bash
python3 scripts/choose_bridges.py WORK/12_shared/graph.bridges.tsv WORK/10_groups/end_links.tsv WORK/12_broken/chains.fasta WORK/11_ont_chains/ont_vs_chains.paf.gz READS OUT --preset lr:hq --threads 11 --agp WORK/12_broken/chains.agp --auditChoices WORK/13_scaffold/bridges/choices.tsv
```
