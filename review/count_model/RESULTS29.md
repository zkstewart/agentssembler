# Round 29. Three reciprocal phase switches in human_v2

**Review `chain000413` at 1,665,689 together with `chain000452` at 1,631,906.** These are also the original D04 positions on this build. Both new paths agree with the local Hi-C contacts, the assembly graph and the older trio-labelled sequence. The evidence narrows the choice of boundaries. It does not yet verify both physical joins. Keep all three pairs under review. No adopted build, automatic placement, break or acceptance rule was changed.

## Which boundaries and which paths?

For the first pair, broad Hi-C preferences change across two candidate boundaries on `chain000413` and three on `chain000452`. The [graph search](results/round29/alternatives.tsv) tested all four end combinations for every pair of candidate positions, using one unused unitig per path and excluding inferred dovetails. Only the first boundary on each chain gives both paths. The later combination at 1,921,767 and 1,838,894 gives one path via `utg016502l`. None of the other four combinations gives either path. More complicated paths remain possible.

At the first cuts, 250 kb windows outside both overlaps give 12 and 7 Hi-C pairs on the proposed paths and zero on both original joins. The adjacent right component of `chain000413` has a weak Hi-C margin of 1.47. Its [adjacent marker windows](results/round28/adjacent.tsv) support the opposite phase to the left component in all 16 occupied windows at both word lengths. This places the phase change before the second boundary. The corresponding first right component of `chain000452` has 13 and 12 occupied windows, all supporting its new phase. The [other two pairs](results/round28/human_v2.tsv) have 9 and 9 versus 1 and 0 local contacts, and 22 and 19 versus 1 and 3.

Here each path goes from a left piece to a right piece. The connector sign in this table denotes **traversal**. The [route file](results/round29/routes.tsv) instead starts both searches on the lexically first chain and names the **entry end**. Traversal from a minus entry is forward. Reverse a path when starting at its opposite end.

| Left piece of | Right piece of | Connector traversal | Graph gap (bp) | Marker gap minus graph (bp), 31 / 21 | Graph length minus suffix swap (bp) |
|---|---|---|---:|---:|---:|
| chain000413 | chain000452 | utg007327l+ | −14,225 | 6 / 11.25 | −248 |
| chain000452 | chain000413 | utg015189l− | −13,639 | 34 / 22.75 | +248 |
| chain000563 | chain000574 | utg014321l− | −22,807 | 33.5 / 34.25 | +2,017 |
| chain000574 | chain000563 | utg009904l+ | −28,318 | 9 / 11 | −2,017 |
| chain001035 | chain001047 | utg015847l− | −1,996 | 13.5 / 14 | −1,001 |
| chain001047 | chain001035 | utg008074l− | −3,073 | 11 / 10.5 | +1,001 |

The graph gap is connector length minus both terminal overlaps. All six overlaps intersect on the connector. The predicted length change relative to exchanging the existing suffixes is the gap plus the overlap that breaking restores to the destination right piece. Reciprocal errors cancel in total assembly length. A plausible total length could conceal a deletion on one haplotype and a duplication on the other. Check the actual sequence at both splices.

### Checking distance independently of the grouping score

The [marker fit](results/round29/markers.tsv) uses the two sampled singleton scans from [round 27](RESULTS27.md), without either assembly's scaffold order. Project whole words to one original component of the older HG002 Verkko build. Exclude both overlaps in the query. Measure positions relative to the left piece's end or the restored right piece's beginning. Take the ten nearest occupied 10 kb bins per side. Require a strict component majority within a bin and across bins, with at least five winning bins. Choose the strand with lower median absolute deviation of the per-bin median offsets between panel and query. Subtract the left median offset from the right in the common orientation. Fractional bases reflect medians. They do not describe measurement precision.

All six paths land on the same component and strand across the join at both marker lengths. Each original join instead connects different components with opposite haplotype labels. The first pair resolves to `haplotype2-0001893_p1` and `haplotype1-0000028`. The closest retained markers can be over 70 kb from the anchor, so this measures local spacing by extrapolation. A positive residual on every path cautions against treating graph overlaps as exact sequence coordinates. Both scans use the same assemblies. The labels and assemblies can share errors, and these six chains were selected following earlier marker checks.

## What the reads can resolve

Stage 07 joint grouping now writes `groups.phase_routes.tsv` with `--phaseBreaks`. It scans additional mappings only for `check_pair` candidates. [D04](../../docs/decisions/D04_chimeric_chains.md#returning-from-a-phase-switch-in-joint-grouping) explains how to read it. The report flags large gaps for inspection. The table is advisory.

| Chain pair | Original spans across either join | Comparable intervals | Fewer edits on connector / tie / fewer on original | MAPQ ≥20 in both | Large gaps on original / connector |
|---|---:|---:|---:|---:|---:|
| 413 and 452 | 16 | 15 | 8 / 7 / 0 | 1 | 0 / 0 |
| 563 and 574 | 6 | 5 | 5 / 0 / 0 | 0 | 0 / 0 |
| 1035 and 1047 | 31 | 30 | 30 / 0 / 0 | 14 | 16 / 0 |

The comparison uses the same ONT duplex input in two archived minimap2 2.29 `lr:hq -c` mappings. `02_ont_map` targeted all unitigs including unused connectors. `07_chains2` targeted the earlier chains and suppressed secondaries. Identify the earlier join by its two oriented unitig ends. For example, `chain001035` and `chain001047` match `chain001036` and `chain001048` at that stage. These counts differ from the [round 28](RESULTS28.md) post-break mapping against a different target set.

* Count primary alignments with at least 2 kb of aligned bases on each side of the original overlap or the connector middle. The middle is the intersection of the overlaps or the intervening interval if disjoint. Insertions and deletions cannot supply anchor bases. Spans count distinct names. Remove names spanning multiple candidate routes from the connector counts.
* Compare a single qualifying connector hit to a single qualifying hit across either original join for the same name, read length, query start, query end and relative strand. Count edit differences from `NM`. `both_q20` excludes MAPQ 255. Large gaps are individual CIGAR insertions, deletions or skips of at least 2 kb anywhere in the alignment. The original span count is repeated across the two routes and must only be counted once.
* `no_comparison` means there were no comparable intervals. `missing_inputs` means an archived mapping, join table or index was absent. `unmapped_join` means the old join could not be identified uniquely. `invalid_overlap` means a terminal overlap was out of range. Missing comparisons carry no vote.

For the first two pairs, the median improvement on each route is at most one edit. For `utg008074l`, 16 of 23 matched intervals have a roughly 6 kb deletion on the earlier `chain001036` alignment. Inspection of the saved CIGARs found ten 6,095 bp and six 6,060 bp deletions ending 4,577 bp before the boundary, just outside the 4,074 bp overlap. The large edit difference identifies nearby sequence variation. It cannot pinpoint a break.

Selection on a connector primary hit favors that sequence. The two mappings have different competitors. Even the longest observed spanning read for each connector is shorter than the connector itself. For `chain000413` and `chain000452` the maxima are 54,430 and 68,104 bp against connectors of 60,152 and 88,131 bp. No connector-only mapping can show both outer anchors. These data cannot justify automatic rejoining. The next decisive test would be a competitive remap to both full original and alternative paths with unique flanks, or independent phased molecules covering those flanks.

## Can grouping pass the candidates to ordering?

An [isolated replay](results/round29/replay.py) split only these six chains on the already broken layout. It reran connector restoration at the build's repeat threshold of 97, preserving all 2,962 connectors and recovering exactly the six proposed unitigs. Existing names were preserved. It rebuilt allele blocks and graph links, retained original graph edges and lifted existing outer read links. It inherited repeat and shared classifications and lacked new read links and Hi-C mappings to the restored connectors. The raw unitig and read paths point to unavailable scratch storage. Only the indexed lengths were needed for the layout trial. This stops at graph bridge enumeration, before read ranking, ordering or assembly.

* Of [12 pieces](results/round29/outcome.tsv), 11 receive the expected phase after reciprocal length-majority label matching. Three are accepted, eight require review and one is unplaced. Both routes for `chain000413` and `chain000452` appear in the same-group bridge list. All four pieces still have `direct_phase` conflicts with the retained original edges.
* Five of six proposed paths reach that list. `chain000563b` leans to `g14` with phase margin 27.7 but stays unplaced under `own_allele`. Of its 184,126 bases, 118,370 align to the longer `chain004377` in that group at divergence 0.0176. A closer alignment covers 148,762 bases against `chain000574b` at 0.0017. The stronger match to the other haplotype does not rule out a duplicated locus or a misplaced longer chain. The bridge search can use the unplaced piece as an intermediate on another path. Inspect copy number and `chain004377` before overriding this exclusion.
* All 2,288 previously accepted single-copy controls retain their proposed phase, with six moving to review. Among [other status changes](results/round29/controls.tsv), 13 reviewed chains and one unplaced chain become accepted. Both frozen marker scans support ten, one scan supports another and three lack a comparison. The replay does not establish a safe reduction in review workload.

For the ordinary unsplit [14-build regression](results/round29/panel.tsv), all 124 pre-existing `groups*.tsv` outputs matched round 28 byte for byte. Only human_v2 produced route rows. This is a regression check, with no independent replication of the reciprocal switches on another genome or at higher ploidy.

## Reproduction

Run from the repository root. Set `WORK` to the human_v2 adopted work directory, `PANEL` to the older human work directory, `HITS` to the round 27 sampled hit and call directory, `BUILDS` to the build list and `R28` to the round 28 replay root. Use fresh paths for `NOW` and `TRIAL`. The original ONT mappings need primary records with `cg` and `NM` tags. Set `SEQKIT` if needed.

~~~bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
M=review/count_model
V=$M/results/round29
python3 -Wignore tests/test_units.py
python3 "$M/real_builds.py" "$BUILDS" "$NOW"
python3 "$M/block_audit.py" "$BUILDS" "$R28" "$NOW" > "$NOW/panel.tsv"
cmp "$V/panel.tsv" "$NOW/panel.tsv"
for f in "$R28"/*/now/groups*.tsv; do
    build=$(basename "$(dirname "$(dirname "$f")")")
    cmp "$f" "$NOW/$build/now/$(basename "$f")"
done
P=$NOW/human_v2/now/groups
cmp "$V/routes.tsv" "$P.phase_routes.tsv"
python3 "$V/alternatives.py" "$WORK" "$P" | cmp "$V/alternatives.tsv" -
python3 "$V/markers.py" "$P" "$PANEL/12_broken/chains.agp" "$HITS/31.tsv.gz" "$HITS/21.tsv.gz" | cmp "$V/markers.tsv" -
python3 "$V/replay.py" "$WORK" "$P" "$TRIAL"
python3 "$V/outcome.py" "$P" "$TRIAL" "$HITS" "$TRIAL/controls.tsv" | cmp "$V/outcome.tsv" -
cmp "$V/controls.tsv" "$TRIAL/controls.tsv"
~~~

With a matching round 28 prefix, `python3 scripts/phase_routes.py "$WORK" "$P"` prints the route file alone. The unit suite includes reciprocal orientation, negative and positive gaps, renumbering, aligned flank length, query matching, ambiguous names, unavailable evidence and stale reports.
