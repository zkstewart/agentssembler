# Count model, eighth round: overlaps written twice in the 14Q044 trial

Written 2026-12-17 by Claude (Fable 5.2), the author of both scripts, after checking [RESULTS7.md](RESULTS7.md). It began with the one thing that round left open: why the trial has more duplicated genes. **The fault is in `group_joint.py`, and it makes the trial look more complete than it is. Do not adopt the trial as built.**

## What is wrong with the trial

21 duplicated genes are in the trial alone (55 in all; the adopted build has 40). 16 of them lie in runs of neighbouring genes that repeat 50-95 kb further on, where two chains meet. At each place the two chains end and begin with the same sequence, by a graph overlap, and the trial holds it on both sides of a gap:

| | Overlaps written twice | kb |
|---|---|---|
| Adopted build | 0 | 0 |
| Trial, rounds 5 and 7 | 30 | 1,152 |
| Trial's inputs with this round's code | 1 | 19 |

(Graph overlaps only. Ends that match without a graph link were not seen until [RESULTS10.md](RESULTS10.md), and the adopted build has seven.)

So nearly all of the 1.2 Mb by which the trial is larger than the adopted build is sequence held twice, and many of its extra gaps are at these places.

**Cause 1, 26 of the 30.** A connector is a short chain restored as a possible bridge (`chain8xxx`), and one can serve both haplotypes. `hic_group.py` never groups them. `group_joint.py` did: 49 of 97 here, with no Hi-C, from graph links, and from an overlap that reads as an allele when it covers most of a short chain. The haplotype that did not get the connector lost its bridge, and where both arms of a bubble were in one group, both were placed, one after the other. My comparisons of groupings did not show this, since the adopted groupings have no connectors to compare with.

**Cause 2, the other four.** A chain that Hi-C does not see, linked at one end only, could take a chain end from a true link (`order_count.py`); and a chain with graph links alone was grouped, though it serves both haplotypes as a connector does (chain0180). One case is left, at a satellite array (chain0100, chain0135, chain0075), which the new alarm names.

## Changes

- `group_joint.py --connectors`: connectors are in no group, nor are chains whose only evidence is graph links. Stage 08 can then use them as bridges on both haplotypes.
- `order_count.py`: an unseen dead end no longer competes with a link between two other chains.
- **A new check for either order method**, `12_shared/written_twice.tsv`, raised as an alarm at stage 09. It finds 0 or 1 on most builds. It also finds 11 (349 kb) in `irma/trial_v1layout_workdir`, 3 (135 kb) in `IP21/trial_ttt_workdir` and 29 (780 kb) in HG002 v2, all made by the standard scripts: worth a look if those are in use.
- The version is now 0.3.34.

Grouping, all 14 builds: no chromosome set is gained or lost on any, and haplotype disagreement with the adopted groups is the same or lower. A little more is left unassigned (up to 5 Mb, on Minneola). Orders, 11 builds in their adopted groups: 9 are unchanged. IP21 loses one dead end. Minneola changes in two groups, both of chr5, where Hi-C expects 0-2 pairs at most junctions: old and new agree with the adopted order about equally (78 of 96 and 76 of 93 junctions).

**Minneola chr5 is a weak spot of `order_count.py`, old and new.** Over the whole build, neighbours run along the reference in 143 of 185 cases with the old code and 131 of 182 with the new, against 161 of 189 for `hic_order.py`'s own order and 186 of 189 after hand edits. The long arm is in blocks that are turned or swapped. Nearly every junction there is flagged `uncertain`, so the order says that it does not know, but a build like this still needs its order settled by hand or from the homologs.

## The trial with the fixes

Run here from stage 07 to the builder, on the trial's own files and hand edits. The old code gives the trial's groups exactly. 12 bridge paths were taken from the graph without the read check.

| | Trial, old code | Trial, new code | Adopted |
|---|---|---|---|
| Placed, before gap filling | 616.4 Mb | 616.4 Mb | |
| Gaps, before gap filling | 45 | 33 | |
| Left out as `hic_not_decisive` | 3 chains | 0 | |
| `link_left_out` + `uncertain` flags | 20 | 4 | |
| Duplicated genes, both haplotypes | 55 (real) | about 40 (predicted) | 40 (real) |
| Gene copies short | 30 (real) | about 22 (predicted) | 34 (real) |

The predictions carry compleasm's calls on the unitigs through each AGP. On the two real builds that counts 6-7 duplicates and 31 copies too many, alike in both, and the figures here are corrected by that. They are estimates until the rebuild is done.

## RESULTS7's other points

- **Identical alleles.** Agreed. The stage 07 report now lists pairs that are identical and on different haplotypes: 11 on the new grouping.
- **Chains placed on Hi-C alone.** Agreed. The build log and stage 11 report name them. Here: chain0120, chain0156, chain0195, chain0099 (its hand-made link), and chain0176+0172+0144+0175.
- **Haplotype-specific maps, and region maps in stage 15.** Not done. `groups.margins.tsv` holds that evidence as numbers, and maps can wait until someone needs them to decide something.
- **Contig N50 and gap count as a point for the adopted build.** Real in round 7, but mostly this fault.

## What to run next

1. Rebuild the trial from stage 07 (`reset WORK 07_group`) with this code. Edits: remove the chain8097 and chain8071 rows (connectors are in no group now). **Group numbers change:** the g04 `order` row belongs to g03 in my run, so take it again from the new `order_proposals.edits.tsv` rather than copying it. Keep the chain0099 link.
2. Check that `written_twice.tsv` has one row, g04 chain0100+|chain0075+, and that no connector is in a group.
3. Compare again: duplicated genes first, then copies short, gaps and size.
4. Only if that is good, and the choice of defaults depends on it: a build with 0.3.34 and both settings at their defaults, to tell the settings from other changes since 0.3.11.
