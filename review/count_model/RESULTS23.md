# Round 23. Why 53 assemblies went entirely to review

A single alarm used to put every placed chain in review. Three causes account for all 53 runs. Each count below is for the original 240 simulated exchanges.

| Reason | Entire runs before | Entire runs now | Diagnosis |
|---|---:|---:|---|
| `base_limit` | 38 | 0 | The unmasked comparison hit eight rounds. The proposed grouping settled in all 38. |
| `fit_limit` | 11 | 2 | In nine, the final three core partitions agreed. In two, membership or phase kept changing. |
| `set_count` | 4 | 4 | The wrong chromosome count still blocks acceptance throughout the assembly. |

The six remaining runs all contained wrong placements or unmatched labels by the simulator's decision scorer. None of the 47 released runs became fully automatic. Local concerns in those assemblies remain visible.

## What kept the fits running

The fit checks for changes in displacement masks, a large chain-level background correction, an overall background shift and changes in estimated contact rates. These quantities can keep changing when assignments are stable.

In 25 of the 38 comparison fits the last three core partitions were identical. The background estimator draws a random subspace and noise control anew. As a diagnostic, I reused the first background estimate for identical between-set pair masks within an unmasked fit. I kept consuming the normal random draws. This removed the comparison limit in 31 of 38 runs, including all 25 with stable final partitions. The other seven still hit the limit. This experiment shows sensitivity to repeated background estimation. It does not establish which alternative is correct. Production fitting still uses fresh draws.

Among the 11 main fits, eight alternated between displacement masks while the partition, overall shift and rate summaries were stable at the limit. The detector excludes previously displaced chains from allele votes. A changed mask can therefore change the next hypothesis without changing the inferred groups. In another run the rate change was still above tolerance. The final two had changing partitions.

[Diagnostic traces](results/round23/diagnostics.tsv) use local IDs for successive core partitions and applied masks. A repeated digit means the same state within one run. The partition trace refers to the fit that hit the limit. Shift and log-rate changes are rounded. The cached-background experiment left the primary grouping, chromosome and margin files byte-identical in all 53 replays.

## Decision rule

The proposal algorithm and its eight-round limit are unchanged. A limit can exempt a complete core chromosome only if its chain membership and partition into haplotypes are identical across both fits' final three rounds and final states. Numeric set and haplotype labels can permute. A merge, split or single changed phase invalidates that chromosome's exemption. Current and pending displacement blocks, targets and allele context, plus blocks and targets recorded in the withdrawal history, remain under review. Later placements have no such trajectory and stay in review.

The global alarm remains for a wrong set count, an unstable capped primary partition, a recent large chain-level correction, or insufficient comparison history. The exemption removes only the iteration-limit reason. Independent graph, dosage, crossing, margin and other concerns still apply. Three rounds is a conservative design choice that checks for short cycles. Agreement across correlated fits cannot establish biological correctness.

## Paired evaluation

[Round 22 baseline replay](results/round23/baseline.tsv) and [current results](results/round23/workload.tsv) use the same simulated inputs. The additional panel uses seeds 19–30, both ploidies and breakpoint layouts, and 0.5%, 1%, 2% and 5% misplaced ends. It is an extension of the same simulator.

| Measure | Original 240 before | Original 240 now | Additional 192 before | Additional 192 now |
|---|---:|---:|---:|---:|
| Whole runs with zero accepted bp | 53 | 6 | 63 | 23 |
| Accepted share of input bp | 56.77% | 66.21% | 47.27% | 59.86% |
| Wrong or unmatched accepted bp | 0 | 0 | 0 | 0 |
| Review Gb | 46.62 | 36.42 | 45.36 | 34.49 |
| Chains in review | 12,339 | 9,879 | 11,883 | 9,289 |
| Individual cases | 2,239 | 2,336 | 1,629 | 1,724 |
| Evidence rows | 7,443 | 7,443 | 5,682 | 5,682 |
| Whole-run passes under the previous scorer | 229 | 229 | 168 | 168 |

The original replay reproduced every published [round 22 simulation](results/round22/exchanges.tsv). Paired group, chromosome and margin files matched byte for byte on all 432 runs. Every newly accepted chain previously carried only an iteration-limit warning. All 477 no-exchange controls also retained the earlier proposal files, including margins and shared tables where present. The unit suite passed 161 tests.

**Review workload depends on what consumes time.** The original panel has 21.9% fewer bp and 19.9% fewer chains to review. The individual case count rose because one broad alarm previously connected unrelated cases. The number of evidence rows stayed constant. The experiment measured neither elapsed review time nor reviewer accuracy.

## Saved builds

None of the 14 builds had an iteration-limit alarm. All pre-existing group tables, individual decisions and evidence files remained byte-identical. The minneola set-count discrepancy still requires global review. These replays cannot validate new automatic acceptances on a real assembly.

The new [review queue](../../docs/decisions/D05_group_count.md) groups phase-link cases for inspection on the same pair of groups. Every case has a separate ID and remains individually reviewable. The [14-build counts](results/round23/real-queue.tsv) show 1,050 cases in 382 queue entries. Most of the consolidation is on human_v2, with 747 cases in 121 entries. Outside human_v2 the count is 303 cases in 261 entries. All 6,310 chains in review and all 4,273 evidence rows are accounted for. No production defaults or review gates changed.

## Reproduction

Use a copy of the round 22 code in BASE, the private build list in BUILDS and a fresh OUT. The baseline requires the previous decision-producing code, which includes the local work following d00a6f0. The study used single-threaded BLAS and seqkit on the test path.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 tests/test_units.py
python3 review/count_model/results/round22/accepted.py 8 --workload --script "$BASE/scripts/group_joint.py" > baseline.tsv
python3 review/count_model/results/round22/accepted.py 8 --workload > workload.tsv
python3 review/count_model/results/round20/earlier_cases.py "$BASE/scripts/group_joint.py"
python3 review/count_model/real_builds.py "$BUILDS" "$OUT"
```
