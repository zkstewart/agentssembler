# Round 28. Where a phase change justifies inspecting a chain break

**Keep phase breaks under D04 review.** In a split-layout replay of 25 human_v2 chains, the model put both halves of 23 chains in the phases supported by the broad marker scan. Two right pieces remained unplaced. Local sequence evidence supports 19 of the 25 proposed boundaries. Several nearby cuts can produce the same change in broad phase preference. There is insufficient evidence to split all 25 automatically.

## From a warning to a candidate boundary

Joint stage 07 now writes `groups.phase_breaks.tsv` from stage 06 evidence. Compare [human_v2](results/round28/human_v2.tsv) and [irma](results/round28/irma.tsv). No external panel enters this step. The report calls out reciprocal alternatives for joint inspection. The [D04 guide](../../docs/decisions/D04_chimeric_chains.md#returning-from-a-phase-switch-in-joint-grouping) explains the columns and how to act on them. Earlier breaks may have restored an overlap, so adding the current coordinate to a previous cut can give the wrong answer. The original chain and cut come from matching the oriented boundary in the original AGP, with ambiguous matches left blank as `.`.

[Round 27](RESULTS27.md) compared the entire chain on each side of a join. Its 25 warnings all agreed with broad phase changes at both marker lengths. For nine of them, multiple cut positions pass the original Hi-C test. For the new localization check, limit each side to the component touching that join. Keep the same retained peers, rival, direction, allele exclusions, largest-supporting-peer removal and minimum margin. The test is advisory and does not choose a different cut.

[Local marker comparison](results/round28/adjacent.tsv) uses only whole 10 kb bins confined to each bordering component including the marker length. Each side needs five occupied bins and 80% agreement, at both 31 and 21 bases. Label provenance and limitations are as in round 27.

| Support in adjacent components | Marker directions agree | Insufficient markers | Conflicting markers |
|---|---:|---:|---:|
| Both Hi-C margins pass | 17 | 0 | 0 |
| One or both fail | 2 | 6 | 0 |

The two additional marker-supported joins, `chain000413` and `chain001047`, have reciprocal graph alternatives. Six other chains have sparse evidence in at least one bordering component. A change between distant markers does not locate the switch within the intervening sequence. The sample was selected for strong broad phase changes. These counts cannot estimate predictive accuracy on new assemblies.

## Physical evidence

Use the post-break primary ONT mappings against `12_broken/chains.fasta`. Do not mix their coordinates or counts with the earlier `07_chains2/joins.verify.tsv` mappings. In assembly order, the right unitig may have lost an overlap of length O from its beginning. Compare the usual 2 kb anchor on either side of the boundary p with an interval from p − O − 2 kb to p + 2 kb in zero-based half-open coordinates. Read names count once per join. High quality here means MAPQ 20 through 254. This test uses target alignment extents and cannot check uninterrupted alignment, phase-specific variants or local sequence uniqueness.

[Across 700 joins](results/round28/reads.tsv) in previously accepted single-copy chains, the number with at least three high-quality spans was as follows. Marker-only rows can be additional candidate positions on a warned chain.

| Joins | Count | Usual anchors | Outside overlap |
|---|---:|---:|---:|
| Hi-C warning | 25 | 3 | 0 |
| Other broad marker candidate | 27 | 2 | 2 |
| Remaining joins | 648 | 94 | 11 |

Median all-MAPQ support at the 25 warnings fell from 19 to three. At the other 648 joins it fell from 18 to zero. Long overlaps and ambiguous mappings make absent spans commonplace. Those 648 joins are a comparison group without established truth. **Do not infer a break from missing spans.** The new counts do not alter the existing stage 04 rule.

## Three pairs to review together

Fifteen warnings sit on original graph edges and ten on inferred dovetails alone. To test for a reciprocal exchange, look for a pair of warned chains on the same two phases, with one path from each exposed end to the proposed same-phase half of the other chain. Each path must traverse a single absent unitig from one end to the other using original graph edges with positive overlaps. Reject multiple such paths, shared intermediates or ambiguous partners. Longer routes and competing paths through kept components need manual inspection.

Count local Hi-C outside the original and competing overlaps, using a common window of at most 250 kb limited by the shortest available flank. Both alternatives need at least three pairs and more pairs than either original join to prioritize the pair. Three high-quality outer spans on either chain, or an unresolved original coordinate, prevent this priority. This is a review heuristic on the same Hi-C library. The graph routes have not been verified by remapping reads to alternative paths.

| Original chains | D04 cut positions | Window bp | Current contacts | Alternative contacts |
|---|---|---:|---|---|
| chain000413 and chain000452 | 1,665,689 and 1,631,906 | 250,000 | 0 and 0 | 12 and 7 |
| chain000563 and chain000574 | 1,769,896 and 1,784,648 | 123,954 | 1 and 0 | 9 and 9 |
| chain001035 and chain001047 | 1,026,804 and 1,020,568 | 250,000 | 1 and 3 | 22 and 19 |

Start with the first pair. The candidate routes traverse `utg007327l` and `utg015189l`. The short right side of `chain000563` remains unplaced after splitting, and `chain001035` and `chain001047` have two and one high-quality outer spans respectively. Verify both ends of each proposed path before editing. The three pairs account for six warnings. The other 19 comprise 13 individual checks and six uncertain positions. On irma the single warning at `chain0040` has two possible positions and a weak adjacent left margin. There is no external phase check there.

## What happens after splitting

The [trial](results/round28/trial.py) replays all 25 warnings together against the **current** broken layout in a fresh scratch directory. `break_chain.py --layoutOnly` uses the unitig FASTA index to restore trimmed bases in the AGP and lift the original Hi-C coordinates. It creates lengths, links and pairs without inventing FASTA sequence. The 527,148 bp restored to the 25 right pieces are previously trimmed overlaps. They do not represent new sequence. Rebuild the allele table from the saved unitig alignments. Keep the previous repeat fractions, shared chains, connector membership and external read links. Recover original graph edges at newly exposed ends from the stage 04 graph without inferred dovetails. Compare retaining versus withholding the 15 original links across cuts. The graph remains intact in production.

The original input symlinks point to unavailable HPC data. The trial cannot remap reads, recover new connectors, recompute depth and repeats, or validate scaffold continuity after ordering. No adopted build was edited. This is a test of regrouping conditional on saved evidence.

[Placement results](results/round28/trial.tsv) use reciprocal length majorities on unchanged, previously accepted single-copy controls to align group names. Compare each half against the frozen broad phase direction supported by both marker lengths.

| Treatment | Accepted pieces | Review pieces | Unplaced | Placed in expected phase |
|---|---:|---:|---:|---:|
| Retain original edges | 20 | 28 | 2 | 48 of 48 |
| Withhold those edges | 35 | 13 | 2 | 48 of 48 |

Both runs left `chain000563b` and `chain001549b` unplaced. The former triggered the same-group allele exclusion. The latter had a phase margin of 0.6 with the edge and triggered the allele exclusion without it. `chain000136` split into g24 then g20 with both pieces under review when the edge remained. `chain001567` split into g27 then g26, with both pieces accepted. `chain002401` was a marker-only lead in round 27 and was not split.

Among 2,288 previously accepted single-copy controls, one changed phase in both trials. Both original marker calls favor the old phase of `chain004167`. Its new placement went to review. The [retained](results/round28/retain.changes.tsv) and [withheld](results/round28/withhold.changes.tsv) runs brought 56 and 62 other chains into acceptance respectively, with support from both frozen scans for 39 and 41. The rest have incomplete checks. Withholding the original edges removes physical conflicts by construction. The increase in acceptance does not establish that suppressing these edges is safe.

In the [14-build regression](results/round28/panel.tsv) without experimental splits, all proposed groups, margins and acceptance decisions were preserved. The joint review queue remains at 126 entries in human_v2. The new evidence table gives more detail on existing cases. Fresh runs spend extra time reading mappings and, for paired candidates, positional Hi-C.

## Reproduction

Set WORK to the adopted human_v2 work directory, BUILDS to the saved build list, R26 and R27 to the earlier replay roots, WINDOWS to the directory containing `31.windows`, `21.windows` and their matching `.calls` files from round 27. Use fresh paths for NOW, TRIAL and OUT. Run from the repository root. The trial runs two grouping fits concurrently.

~~~bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
M=review/count_model
V=$M/results/round28
P=$R27/human_v2/now/groups
python3 -Wignore tests/test_units.py
python3 "$M/real_builds.py" "$BUILDS" "$NOW"
python3 "$M/block_audit.py" "$BUILDS" "$R27" "$NOW" > "$NOW/panel.tsv"
cmp "$V/panel.tsv" "$NOW/panel.tsv"
for build in human_v2 irma; do cmp "$V/$build.tsv" "$NOW/$build/now/groups.phase_breaks.tsv"; done
python3 "$V/trial.py" "$WORK" "$P" "$TRIAL"
python3 "$V/validate.py" "$WORK" "$R26/human_v2/now/groups" "$P" \
  "$NOW/human_v2/now/groups" "$WINDOWS" "$TRIAL/layout" "$OUT"
for name in adjacent reads trial retain.changes withhold.changes; do cmp "$V/$name.tsv" "$OUT/$name.tsv"; done
~~~
