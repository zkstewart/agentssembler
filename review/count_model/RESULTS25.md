# Round 25. Phase exchanges and bridge evidence outside graph overlaps

**Keep the joint grouping proposals. Send weak reciprocal phase exchanges to D05/D06. Use the repeat sensitivity and wider bridge mappings as review evidence only.** The extra checks identify some discrepancies with edited builds, at a measurable cost in review. Those edits are an imperfect comparator. We have no independent phase truth for this panel.

## What changed in grouping

Two chains can be individually expensive to move because they support each other's relative phase. Exchanging both leaves their mutual score unchanged. On human_v2, `chain001245` and `chain001300` in c22 have individual haplotype margins of 30.3 and 28.3. Their joint margin is 6.82 with the core present and 1.95 after withholding disputed and unplaced core chains. Both are now under review.

The extra search holds the original core review mask fixed. Within a set it tests pairs of occupied haplotypes on the remaining single-copy core. It reuses the existing tree of strongest agreements. Both haplotypes must occur inside and outside the candidate block. The loss is the signed sum of same-phase minus different-phase weights across the cut. Edges to a third haplotype cancel. Each exchange is represented by the smaller side in bp. A loss below the existing `--minMargin` of 3 triggers `phase_block`. The evidence includes the loss for the same swap with the withheld chains restored and up to five of its strongest supporting withheld anchors.

This is a limited search with fixed fitted rates. It cannot rule out arbitrary exchanges, multiway switches or dosage errors. Overlapping exchanges are alternatives. No exchange changes a group automatically. The initial late-placement check runs before adding blocks, then remaining placements are tested again if the mask changed. Removing a negative contribution can increase a margin. A prototype using only the final mask silently cleared the earlier `depends_on_core` warning for human_v2 `chain005529`.

## Review cost on saved builds

The [per-build table](results/round25/panel.tsv) compares 14 round 24 and round 25 replays. Labels use reciprocal strict length majorities among mutually assigned single-copy chains, separately for sets and haplotypes. All grouping, chromosome, margin, shared and available dosage files matched byte for byte. Every earlier warning reason and evidence row survived, allowing for case renumbering. Each case occurs once in the queue.

| Before rescue and edits | Round 24 | Round 25 |
|---|---:|---:|
| Accepted chains | 3,639 | 3,595 |
| Chains for review | 6,372 | 6,416 |
| Unplaced chains | 10,013 | 10,013 |
| Cases | 1,112 | 1,121 |
| Queue entries | 393 | 402 |
| Accepted bp in another comparable set | 0 | 0 |
| Accepted bp in another comparable phase of the same set | 30,007,874 | 26,284,485 |

Of 44 additional placements for review, 33 belong to a block and 11 are dependent placements. Seven differ in phase from the edited build (3,723,389 bp), 29 agree (44,759,756 bp) and eight lack an adopted single-copy assignment (2,348,943 bp). These counts measure a change in coverage. The actual correction rate is unknown. Another 454,887,040 accepted bp in the full panel lack a scored comparison. Counts can include reused sequence.

The main residual discrepancy is human_v2. Thirteen accepted c12 chains differ in phase across 13,385,507 bp. Eleven have a repeat fraction above 0.5. For `chain000098` the margin drops from 14.43 to 2.71 using only 19 observed partners. Finding independent phase evidence for these repeats remains open. The panel still contains only one triploid and cannot establish polyploid dosage accuracy.

### Why repeat sensitivity stays advisory

For accepted late repeats with a rival haplotype, `groups.repeat_phase.tsv` compares the retained anchors with only partners having positive Hi-C or a qualifying direct link in that set. Removing entire partners can remove allele evidence too. Nineteen of 144 placements fell below threshold (31,052,429 bp). Two differ in phase, eight agree and nine lack an adopted single-copy comparison. Enabling this report left decisions, review and queue files byte-identical to the block-only replay.

In a [stress case](results/round25/repeats.tsv), each of 16 diploid seeds has 100 added 30 kb repeats of known phase, with one to eight contacts to distinct peers in that phase and at most one rival peer. Counts per peer range from one to seven. All 738 accepted repeats agreed with the generating phase. A veto on reduced support would send 389 of those to review. This constructed case shows the cost of ignoring absent contacts. It cannot estimate the real error rate.

### Existing simulations

Of 432 exchange simulations, only two workload rows changed against the [round 23 table](results/round23/workload.tsv), also reproduced in round 24. Both are diploid at mismap 0.05 (overhang 0 seed 5 and overhang 1 seed 4). Six correctly placed chains totaling 26,361,765 bp moved to review in two new cases. All 192 extension rows were identical. The original 240 still contain six runs with nothing accepted. Across 432 runs the scorer found zero wrong or unmatched accepted bp in both versions. The 477 no-exchange controls matched the older grouping, chromosome, shared and margin tables byte for byte. Neither suite supplies repeat data.

## What wider bridge targets establish

The original 30 kb left flank can lie entirely inside the first overlap. An alignment spanning both splice positions then says little about the sequence before that overlap. Stage 08 now separately recruits and maps reads across both terminal overlaps plus up to 30 kb outside each one for joint grouping or count ordering. The right recruitment window includes the overlap trimmed from the right sequence. The two overlap intervals can intersect. [D07](../../docs/decisions/D07_telomere_tips.md) gives the read filters and interpretation.

Archived primary alignments reproduced the saved stage 08 `choices.tsv` files byte for byte across the panel, including counts for alternatives. Among 7,333 paths and 5,369 ranked winners, geometry permits a 5 kb anchor on each side for 495 original winners and 5,365 extended winners. Three right flanks remain too short. One WatsonsChoice overlap of 52,362 bp exceeds the 52,218 bp broken chain `chain0310`. These figures measure available sequence only.

**Only 292 had accessible corrected reads for remapping.** The original run reproduced its read IDs, targets and choices byte for byte. With 114 paths at 89 junctions, the wider run recruited 74,240 reads versus 43,252. On this machine minimap2 2.31 with 11 threads took 164 seconds for the additional mapping versus 54 seconds for the original, excluding extraction. The wider temporary FASTA used about 1.8 GiB. Of 89 ranked paths, 88 were testable and three had qualifying outer reads (four read counts in total). At `chain0005+` to `chain0036+` via `chain8056+`, eight alignments still span both splice points and none meet the outer test. Keep the disputed placement open. Read length, coverage and competition among targets limit this test. Panel MAPQ cannot establish genomic uniqueness.

Applying the original seam ranking to the wider mapping changed nine stage 08 winners. An experimental stage 10 replay used those expanded seam counts for all paths with the saved order, graph, depth settings and groups. Original counts reproduced the adopted arm choices exactly. With expanded counts one of 77 paths changed, at `chain0012b.g12-` to `chain0017+`, from `chain8140+` (supported) to `chain8069+` (arbitrary). Confidence labels also changed at other junctions. This is why the production code keeps the mappings separate and leaves stage 10 on the original counts. No full assembly was rebuilt.

## Reproduction

Use a tab-separated build name and work directory list as in [round 24](RESULTS24.md). PRIOR is the round 24 replay directory, NOW a fresh directory outside the builds. The comparison also needs the saved stage 08 candidates, choices, read IDs and mapped PAFs. Run from the repository root.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -Wignore tests/test_units.py
python3 review/count_model/real_builds.py "$BUILDS" "$NOW"
python3 review/count_model/block_audit.py "$BUILDS" "$PRIOR" "$NOW" > panel.tsv
cmp panel.tsv review/count_model/results/round25/panel.tsv
python3 review/count_model/results/round25/repeats.py > repeats.tsv
cmp repeats.tsv review/count_model/results/round25/repeats.tsv
python3 review/count_model/results/round22/accepted.py 9 --workload > workload.tsv
diff -u review/count_model/results/round23/workload.tsv workload.tsv
python3 review/count_model/results/round20/earlier_cases.py "$ROUND24/scripts/group_joint.py"
bash review/count_model/results/round25/stage08.sh
~~~

The workload diff should show the two changes above. ROUND24 is a source copy. The stage smoke test needs minimap2 and seqkit on PATH. It maps two reads over 35 kb overlaps, requires two full spans and one outer read, and exercises a cached rerun.

For a standalone audit use a fresh OUT outside WORK. Set READS to the original read file, use the original mapping preset and choose the same base or graph bridge file as stage 08. For 292 the preset was `lr:hq`.

~~~bash
B="$WORK/12_shared/base.bridges.tsv"
if [ ! -s "$B" ]; then B="$WORK/12_shared/graph.bridges.tsv"; fi
python3 scripts/choose_bridges.py "$B" "$WORK/10_groups/end_links.tsv" \
  "$WORK/12_broken/chains.fasta" "$WORK/11_ont_chains/ont_vs_chains.paf.gz" \
  "$READS" "$OUT" --preset lr:hq --threads 11 \
  --auditChoices "$WORK/13_scaffold/bridges/choices.tsv"
~~~

Match `ranked` against `expanded_best` in `OUT/anchors.tsv`. Inspect `possible` before interpreting `outer_reads`. To repeat the original ranking separately, omit `--auditChoices` and its value and choose another fresh output directory.
