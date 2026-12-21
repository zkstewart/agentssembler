# Count model, round 22. Which decisions can pass without inspection?

**Keep the count engines as proposal generators. Keep the existing stage gates and production defaults.** The review rules concentrate disagreements but still pass some of them. They also send entire groups or builds to review in some cases. A defensible threshold for unattended use needs independent validation and a target for both mistakes and workload.

## What changed

- Mask Hi-C across all disputed boundaries before restoring any supporting pairs. Preserve graph scores in both matrices. Evaluate each local collection of contacts against the pair, length and count requirements before choosing among targets. Multiple passing targets or tied localizations require review.
- A fitted hypothesis needs its whole part and its contact endpoints in one set, with a strict majority of its target's length there. An allele check uses all informative non-shared allele bp. Withdrawing the last mask triggers a clean replay. Reciprocal displaced copies can suppress each other's votes, so a retained mask still needs review. The saved state separates masks actually used from proposals for another round. Check again after the final pooled merge.
- Compare against a fit with no masks at the same starting point. Check graph and read links independently of displacement, including paths through up to three unplaced chains with unbranched interiors. Repeat the later chain placements without disputed core anchors at fixed rates. A lost margin links a chain to the affected case. This sensitivity check cannot capture every change from refitting the whole model.
- See [D05](../../docs/decisions/D05_group_count.md) and [D09](../../docs/decisions/D09_order.md) for the decision tables. They describe proposals before edits, and before rescue for grouping. Review flags preserve candidate placements for inspection and hand editing. They do not change the accepted stage decisions or remove rows from the proposed assemblies.

## Real grouping runs

[Raw comparisons](results/round22/summary.tsv) use d00a6f0 as baseline throughout. All 14 builds retain the same group assignments, sets and shared carrier memberships. Thirteen match all three files byte for byte. On 292 the shared table has differences in carrier ordering and scores. Margins differ on 13Q010, 292 and human_v2. The triploid still recovers 9/9 adopted sets with six applied blocks. It has no shared chains, so the real panel cannot validate polyploid dosage.

[Acceptance](results/round22/acceptance.tsv) counts input chain bp once per chain, including connectors under unplaced. Labels match by reciprocal strict length majority on mutually placed non-shared chains. Cases group overlapping affected chains. One large case can require much more work than many small ones.

| Provisional status | Total Gb | Other adopted set Mb | Other adopted haplotype Mb | Unscored Mb |
|---|---:|---:|---:|---:|
| Accepted | 12.213 | 0.59 | 30.01 | 461.28 |
| Review | 6.998 | 88.73 | 98.46 | 239.43 |
| Unplaced | 1.356 | — | — | — |

The automatic subset covers 59.4% of input bp. Among comparable placements, 0.26% of accepted bp and 2.77% of review bp differ from the adopted groups. These are pooled discrepancies. The two large human runs dominate the totals and the builds need not be independent. The 1,050 cases include 747 on human_v2. The whole minneola proposal goes to review because it has ten sets for nine chromosomes.

[Call details](results/round22/calls.tsv) count aligned bases inside each interval, using unions per chain and scaffold. Compare only chains with at least half their aligned length inside. Use a strict majority among placed, uniquely mapped chains wholly outside the interval as the comparator. Partial chains, multiple scaffolds, shared material and points are separate. Agreement can still hide a wrong merge. Coordinates in the build's source calls are rounded. Totals across calls can reuse sequence.

- On 292 all seven other-set chains at chr08_h2 are in review, including the smaller chains carried along by provisional core anchors. Their in-call aligned length is 9.68 Mb. The older 10.65 Mb figure counted full chain envelopes. Chain0036 alone supplies one touching pair and 48.08% of its three-chain block. Both gates fail. Even a previous window trial that admitted the block withdrew it on the next fit. The graph path from chain0005 through chain8056 to chain0036 survives in the review record. The adopted choices table records eight full-path reads. The 29 breakpoint reads refer to a different position inside chain0036.
- On IrPhSD_3284 all three other-set chains are in review, with 1.82 Mb aligned inside the call. Chain0052 passes coverage but has just one touching pair. The adopted bridge has zero recorded full-path reads. Its 29 breakpoint reads are within chain0018. Neither example was automatically moved. Raw read uniqueness was not rechecked.
- On IP21 the path between chain0043 and chain0019 crosses two unplaced chains and has competition at one end. Keep that alternative visible. The later adopted bridge choice was excluded from the grouping inputs.
- The crossing scan now counts each position once and reports physical cut ranges. It lists 39 chains, down from 54. Chain-name agreement with a call does not measure localization or precision.

## Simulated exchanges

All 477 earlier no-exchange controls match d00a6f0 byte for byte, including margins. Both children must succeed and the output file sets must agree. [Exchange results](results/round22/exchanges.tsv) cover diploids and triploids with two breakpoint layouts. The historical whole-run score allows less than 2% unassigned with six sets and no wrong placement. Decision-level scoring independently maps sets and haplotypes by reciprocal majority and counts unmatched labels separately.

| Seeds | Misplaced ends | Whole-run passes | Accepted bp share |
|---|---:|---:|---:|
| 1–6 | 0.5% | 24/24 | 56.2% |
| 1–6 | 1% | 24/24 | 59.0% |
| 1–6 | 2% | 21/24 | 41.3% |
| 1–6 | 5% | 17/24 | 40.5% |
| 7–18 | 0% | 48/48 | 62.4% |
| 7–18 | 0.5% | 47/48 | 63.3% |
| 7–18 | 1% | 48/48 | 59.7% |

Of 108 Gb simulated, 61.31 Gb passed automatically with zero wrong or unmatched bp by this scorer. **53 of 240 runs accepted nothing.** The earlier whole-run scores on seeds 1–6 were 24, 23, 22 and 18. On extra seeds one triploid now leaves 14 Mb unplaced and fails the omission limit. The previous result was 144/144. During development, dropping every vanished mask hurt reciprocal exchanges. Checking the target majority prevented a local contact with a small detached fragment from validating the whole destination.

These are development cases using the same simulator. Wrong-copy estimates in rounds 20–21 are proxies. Both ends can switch copy, partner selection can bias the estimate and errors may cluster. No upper bound or real-world error rate follows.

## Ordering on saved inputs

[Oriented joins](results/round22/order-summary.tsv) include links inside runs. Each proposed adjacency occurs exactly once in the decisions table. The three order outputs match the previous count outputs byte for byte. On 13Q010, 292 and IrPhSD_3284 respectively, 0/96, 2/41 and 4/113 accepted joins are absent from their edited orders. The corresponding review figures are 2/44, 24/188 and 34/89. That is 60 of the 66 differences flagged, with 321 of 571 joins to inspect. Chain inclusion changes can also change adjacency. These comparisons reuse each build's groups and links. No new end-to-end assembly was built.

## Reproduction

Use fresh output directories, a compatible checkout of d00a6f0 in BASE and a private tab-separated list of build names and absolute work directories in BUILDS. The run used single-threaded BLAS. The unit suite passed 158 tests with seqkit available.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 tests/test_units.py
python3 review/count_model/real_builds.py "$BUILDS" "$OUT/panel" --code "d00a6f0=$BASE"
python3 review/count_model/results/round20/earlier_cases.py "$BASE/scripts/group_joint.py"
python3 review/count_model/results/round22/accepted.py 8 > "$OUT/exchanges.tsv"
python3 scripts/review/compare_models.py "$WORK" "$OUT/order" --only order --threads 2
```

Repeat the last command for each saved work directory with a distinct destination. The next useful evaluation would freeze these rules, test independent collapsed polyploids and compare both reciprocal placements and oriented junctions with independent graph and spanning-read evidence.
