# Round 24. What evidence can settle a disputed grouping?

All 14 saved builds were replayed from stage 06. The audit covers every input chain, including accepted decisions, and compares alternative connections before looking at later edits. The [per-build table](results/round24/panel.tsv) gives counts and bp. Edited groups are a comparison, not independent truth. The panel helped select the rule and is not a held-out test.

## One allele partner can dominate the set score

All six accepted chromosome disagreements on the previous panel were late placements on human_v2. They ranged from 86,550 to 107,906 bp. After excluding disputed or unplaced core chains, each had one allele partner in the proposed set and no other supporting neighbor there. One had no inter-chain Hi-C at all. Its margin against another set was still 16.4 in the original proposal.

I tried withholding each retained, linked core neighbor of the proposed set in turn, holding the fitted background and group assignments fixed. The broad check would have sent 311 previously accepted late placements to review for losing their set margin, including 25 phase disagreements. Losing the only long physical neighbor on a fragmented chromosome is also possible when the placement is sound.

The narrower change checks for **one allele partner without independent physical corroboration in the retained core of that set**. It applies after the previous dependency check. A distinct positive Hi-C contact to another retained chain or a qualifying direct link in the set excludes a chain from this particular alarm. This is a narrow test for a missing source of support. One stray contact can defeat it. It does not measure how persuasive that contact is.

The fixed proposal is rescored with that partner removed. An ineligible proposal or set margin below the existing minimum gets `sole_allele`. The partner remains visible as context, without being flagged by association. The fit, assignment, unplaced list, margins and dosage are unchanged. There is no new automatic move.

| Measure | Round 23 | Round 24 |
|---|---:|---:|
| Accepted chains | 3,701 | 3,639 |
| Review chains | 6,310 | 6,372 |
| Unplaced chains | 10,013 | 10,013 |
| Individual cases | 1,050 | 1,112 |
| Queue entries | 382 | 393 |
| Accepted bp | 12,212,999,031 | 12,206,664,169 |
| Accepted bp in another adopted set | 587,391 | 0 |
| Accepted bp in another adopted haplotype of the same set | 30,007,874 | 30,007,874 |
| Accepted bp outside the comparable labels | 461,275,781 | 457,235,983 |

Of the 62 new cases, six disagree on the chromosome, ten agree on both labels (1,707,673 bp), and 46 have no comparable adopted single-copy assignment (4,039,798 bp). Eleven builds have a new checklist. The change transfers uncertainty to the reviewer. It cannot establish the correct destination of these chains.

## Stage 07 evidence

For each physical end, compare terminal Hi-C contacts with the three adjacent cells of a two-by-two grid. Bands are the smaller of 250 kb and a quarter of that chain. Drop the densest terminal quarter on either side and require the remainder to beat each control and every competing end on both sides. This deliberately conservative comparison reuses the fitted library. Counts are raw and end windows vary in width across chains. The check is a sensitivity diagnostic without a calibrated significance threshold.

A separate scan of stage 06 chain alignments retains primary mappings with MAPQ 20–254, at least 5 kb of separate query anchor on each side and at most 5 kb of end slack. The gap estimate accounts for unaligned end sequence. Multiple conflicting gaps for one read on the same pair are discarded. Different pairs can reuse the same read. These mappings are proxies for junction support. Genome-wide sequence uniqueness remains unverified.

The review table shows qualifying graph routes, filtered split reads and direct links with three or more raw reads. It includes one strongest terminal contact per end and placement relation among placed chains, and all orientations of displaced, rejected and historical alternatives. Graph routes require overlaps of at least 5 kb, opposite-end traversal and at most ten unplaced intermediates. Branches are marked, including branches at the destination. A single shortest route is displayed. This exploratory search is broader than the placement alarms.

- Of 171 surviving peaks, 64 joined incompatible proposals. Of those, 63 had an allele alignment in the input and 56 aligned over at least 40% of the shorter chain. Only one had an unbranched graph route. Only that pair also appeared with those exact facing ends in edited order. The edited order was conditional on edited groups.
- Among 85 accepted phase disagreements, 63 had a competing branched route to the other phase. So did 1,825 accepted chains agreeing with both edited labels. The broad graph test would create substantial extra work. A peak against another phase identified two of the 85, both ends of one pair, and also occurred on 43 agreeing chains.
- No pair in conflict had three filtered stage 06 gap observations. Long overlaps and intervening chains limit this test. Absence of a span cannot reject a route.

## What the later targets can test

Stage 08 ranks paths already permitted by the edited grouping. The replay reconstructs the two target joins from the actual candidate path and checks that the original full-span count is reproduced. The first 30 kb flank includes any terminal overlap with the first intermediate chain. The last flank starts after trimming the overlap. An outer-anchor check requires the target alignment to extend 5 kb before the **start** of the first overlap and 5 kb beyond the last join. It uses distinct primary reads with MAPQ 20–254 against the candidate targets. This checks alignment extent, without proving unique sequence or continuous matching through the junction.

Of 5,369 ranked winners, 2,330 had at least one reported full span and 1,279 retained a distinct high-MAPQ full span. Only 495 targets had enough sequence for the outer-anchor check and 79 of those had a reported full span. Three had an alignment passing the stricter check. The low count mainly exposes limits of the targets and read length. It does not invalidate the other bridges. Separate reads can support individual joins. Later arm assignment may also select a different path.

## Examples to inspect

| Build | Observation | Decision |
|---|---|---|
| 292 | `chain0005+` to `chain0036+` through `chain8056+` has 78 terminal pairs, 53 after deletion, neighboring controls 23, 31 and 26, and rival 5. The 86,842 bp connector minus 54,195 and 54,390 bp of overlap predicts −21,743 bp. The ranked target has eight distinct high-MAPQ full spans. Its left flank lies entirely within the first overlap. | Inspect this end first. The connection alone cannot place the whole rejected block or rule out a split inside a neighbor. Keep the case open. |
| IP21 | `chain0019+` to `chain0043+` has a branched two-intermediate route, zero terminal contacts and zero full spans. | Retain the path and crossing alarms. |
| IrPhSD_3284 | `chain0018-` to `chain0052+` has no terminal pairs and no eligible route through unplaced interiors. Some intermediates of the later route already have proposed groups. Stage 08 ranked a ten-intermediate path with 7/1/0 left/right/full reads. Stage 10 chose a different seven-intermediate path with 12/0/0. | Neither the reported breakpoint reads inside a chain nor a long alternative route certifies the disputed placement. |
| minneola | The 10 versus 9 set discrepancy persists. All five conflicting peaks are phase differences with allele alignments. | Keep the global count alarm. |
| human_v2 | 26,503,487 bp of the remaining accepted phase differences occur here. Thirteen chains in proposed set c12 account for 13,385,507 bp. The one accepted phase-disagreement pair with a peak, `chain001245+` and `chain001300+`, aligns over 1,115,059 bp. | A block-level phase check against alternative neighbors merits study. Joining two strongly allelic chains on the strength of a local peak is unsafe. |

The highest-value follow-up is to compare alternative **phase blocks** with independent anchors. For junctions like 292, test reads against alternative paths with flanks long enough to include sequence outside the overlaps. Keep reads supporting only one boundary separate from evidence linking the two outer chains. The single real triploid still cannot validate general polyploid dosage.

## Reproduction

Use the same tab-separated build list as `real_builds.py`, with original stage 06 inputs, saved edited groups, order, ranked bridge targets and read alignments. PANEL and AUDIT are fresh output directories outside the builds. BASE is a round 23 working copy.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 tests/test_units.py
python3 review/count_model/real_builds.py "$BUILDS" "$PANEL"
python3 review/count_model/adjudicate.py "$BUILDS" "$PANEL" "$AUDIT" > panel.tsv
python3 review/count_model/results/round22/accepted.py 8 --workload > workload.tsv
cmp workload.tsv review/count_model/results/round23/workload.tsv
python3 review/count_model/results/round20/earlier_cases.py "$BASE/scripts/group_joint.py"
~~~

Per build, `groups.junctions.tsv` uses stage 07 inputs only. In `audit.tsv`, the two labels are compared with reciprocal strict length majorities among mutually placed single-copy chains. Proposal-only, adopted-only, neither and unmatched labels are separate. Split and copy indicators are prompts to inspect crossing evidence, contradictory unbranched ends or proposed sharing. They do not diagnose a break or a duplication. The compact junction entries show end pair, relation, graph class and peak. The ordered peers and ranked full spans use later data. In `bridges.tsv` check `possible`, `ordered` and `later_path` separately. Matching uses exact signed IDs, without assigning copied chains to an original haplotype.

The 432 exchange simulations reproduced the round 23 workload table byte for byte, with zero wrong or unmatched accepted bp under that scorer. The 477 no-exchange controls retained byte-identical proposal tables. These simulations did not exercise the newly flagged cases. The unit suite includes a constructed placement supported by a single allele partner.
