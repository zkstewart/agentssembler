# Round 26. Late repeats and ambiguous graph links

**Keep the two proposed repeat phases in human_v2 c12 open to validation. Review late placements whose phase depends on a branched direct link.** This round changes the review decision only. It makes no automatic group edits. The panel uses the same reciprocal label matching as [round 25](RESULTS25.md). The edited builds are comparators and can themselves contain arbitrary phase choices.

## Why the c12 discrepancies do not justify a blanket repeat rule

Of 65 previously accepted human_v2 phase disagreements (23,985,176 bp), 13 are in c12. Eleven of these span 9,807,130 bp, have repeated 31-mer fractions of 0.672–0.860 and share a reported top period of five. The joint grouping puts these eleven in g24. The adopted build puts them in g25, which matches proposed g20 by reciprocal length majorities. It also puts the nine comparable period-five repeats on the other side in g25. The two groups in the proposal therefore deserve an explicit test.

The [chain audit](results/round26/human_v2.tsv) uses stage 06 unique Hi-C pairs. It excludes self contacts, shared and nonaccepted partners, other sets, every reported allele pair and every direct end link. Partners must remain accepted after the new check. The two late placements in a late-to-late pair are each scored against core chains only. Their mutual count still affects the balancing totals, and the same library and core labels underlie both placements.

| Contacts from the eleven c12 chains | Proposed g24 | Rival g20 |
|---|---:|---:|
| Retained core | 119 | 8 |
| Other accepted late chains | 777 | 85 |
| Late chains after deleting the largest same-phase peer per query | 428 | 85 |
| Late chains after deleting the busiest same-phase quarter per query | 429 | 85 |
| Late chains with repeat fraction at most 0.5 | 31 | 0 |
| Only late chains agreeing with the adopted phase | 9 | 85 |
| Agreeing late chains with repeat fraction at most 0.5 | 9 | 0 |
| Only core chains agreeing with the adopted phase | 114 | 8 |

Each query favors g24 among late peers even after either deletion separately. Sums count contacts from each query, so a pair within the eleven can appear twice. The strongest example, `chain000098`, has 301 versus 28 late contacts, including 16 versus zero to lower-repeat peers. Ten of the eleven reach at least one lower-repeat late peer. Zero opposing contacts is a sparse observation, with 11 eligible lower-repeat late chains in g24 and ten in g20 before pair exclusions. It does not establish perfect specificity.

**The choice of peers matters.** Requiring agreement with the adopted build removes all eleven from the g24 repeat comparison while retaining ten g20 repeats. This reverses the pooled late comparison. The lower-repeat subset then carries just nine observations, four from `chain000098`. Much of the apparent confirmation concerns relative phase within a repeat block. There is no independent parental phase test here. These counts do not establish that the adopted build is wrong or validate an automatic switch.

Two other c12 disagreements remain. Core `chain000136` (3,290,484 bp) has 79 versus 79 filtered core contacts and 8 versus 16 late contacts. The model weights individual partners by expected contact, so these totals do not reproduce the score. Its phase remains unresolved. Late `chain005085` has three versus zero core contacts and no eligible late contacts. Its historical rescue call was arbitrary. Across the 65 disagreements, 14 had an `arbitrary` rescue and eight an `allele_of_arbitrary` rescue (3,975,792 bp combined). These are historical calls, which can precede further edits.

## A distinct failure at a graph fork

The c3 repeat `chain005695` has a 14,091 bp overlap to `chain002443` in the proposed phase. The same end can instead follow `chain81080` and `chain82296` to `chain002427` on the rival phase. The first competing overlap is 47,044 bp. Eleven filtered core contacts go to the rival, none to the proposed phase. A direct graph link counts positively for the proposed phase and negatively for the rival. At default settings its contribution to the difference is 7. The retained phase margin falls from 6.73 to −0.27 without it. Nearby `chain006025` has a reciprocal ambiguity and a margin falling from 4.87 to −2.13. It lacks a comparable adopted placement. Both now go to review.

The graph audit uses the existing overlap or read support filter, including qualifying connectors when counting competing ends. It deduplicates signed edges and retains a chain pair if any direct edge between them has no alternative at either endpoint. For each previously accepted late single-copy placement with an occupied rival, the audit withholds only ambiguous direct link scores to retained single-copy core partners in that set. Hi-C, alleles, fitted rates and the proposal are fixed. A phase margin below the existing `--minMargin` after withholding gets `branched_phase`. The report compares both margins against the same rival, names one fork and lists the withheld anchors. The anchors keep their own decisions. The test does not adjudicate core placements or prove that a competing route is viable.

## Workload and errors

The [14-build replay](results/round26/panel.tsv) preserved all proposals, margins, available dosage and shared files byte for byte. All earlier review reasons and evidence rows survived. Of 3,595 accepted chains, 71 (14,972,083 bp) moved to review. Eight disagree with an adopted phase, 20 agree and 43 have no comparable adopted single-copy assignment. Cases rose from 1,121 to 1,192. Batching the new checks by reason raised queue entries from 402 to 411. The workload still includes all 71 individual judgments.

Accepted comparable phase disagreements fell from 26,284,485 to 24,779,230 bp across the panel. Comparable other-set disagreements remained zero. On human_v2 the check added 42 cases (5,713,464 bp), including six phase disagreements (1,189,206 bp). **59 disagreements spanning 22,795,970 bp remain accepted.** These figures measure selection for review. The proposals are unchanged.

In the [targeted simulations](results/round26/forks.tsv) each row adds 100 late 30 kb repeats. Each has a direct core link, a competing connector and one to five contacts, each drawn from the generating phase with probability 0.85 and the next phase otherwise. The first 16 seeds deliberately use 50% wrong direct links. Fresh seeds 17–32 vary the phase and use 10% wrong links. Triploid errors and stray contacts both point to the next phase. Each condition has 1,600 candidates. The table counts accepted placements only.

| Ploidy | Wrong direct links | Correct before | Wrong before | Correct after | Wrong after |
|---|---:|---:|---:|---:|---:|
| 2 | 50% | 799 | 562 | 473 | 5 |
| 2 | 10% | 1,434 | 113 | 817 | 1 |
| 3 | 10% | 1,435 | 114 | 820 | 1 |

The cost is high when nearly every graph link branches and unique contacts are scarce. Restoring cases where the proposed phase has a raw majority of contacts would restore 238, 429 and 430 correct acceptances in those rows, plus 29, eight and eight wrong ones. We kept the conservative check. The artificial rates cannot estimate the incidence of false links in a real graph. The 432 existing exchange simulation workload rows and the 16-seed round 25 repeat stress table were unchanged. No full assembly or real polyploid dosage validation was performed.

## Reproduction

Use a round 25 source copy BASE, its `real_builds.py` output PRIOR, the original build list BUILDS, and a new output directory NOW. WORK is the adopted human_v2 work directory. Run from the repository root with the stage 06 tables available.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -Wignore tests/test_units.py
python3 review/count_model/real_builds.py "$BUILDS" "$NOW"
python3 review/count_model/block_audit.py "$BUILDS" "$PRIOR" "$NOW" > panel.tsv
python3 review/count_model/phase_contacts.py "$WORK" "$PRIOR/human_v2/now/groups" \
  "$NOW/human_v2/now/groups" > human_v2.tsv
python3 review/count_model/results/round26/forks.py "$BASE/scripts/group_joint.py" > forks.tsv
for f in panel.tsv human_v2.tsv forks.tsv; do cmp "$f" "review/count_model/results/round26/$f"; done
python3 review/count_model/results/round22/accepted.py 8 --workload > workload.tsv
python3 review/count_model/results/round25/repeats.py > repeats.tsv
cmp repeats.tsv review/count_model/results/round25/repeats.tsv
~~~

Compare `workload.tsv` with the saved round 25 workload. The contacts table selects earlier accepted phase disagreements, repeat sensitivity rows and newly reviewed chains. It prints a row per rival. `same` and `rival` in the counts refer to the proposal. `agreed` restricts partners to those with comparable, matching adopted labels. `repeat_tested` denotes inclusion in the earlier repeat advisory. Only rows with `stage=after` have late-to-late evidence.
