# How the 23 places were judged

Rule: the one in the brief, unchanged. `verdicts.tsv` holds the verdicts. Working files and scripts are in `work/`, and on the HPC in `diag/judge/`.

## Result

X 4 (all leaning), Y 5 (4 clear, 1 leaning), neither 1 (leaning), cannot 13. Reads alone decided no place. The verdicts rest on graph links.

## Steps

1. **Joins.** For each place, the joins that only one version has, written as the two unitig ends (`work/joins.py`, `work/evid.py`; output `work/evid.txt`). Only joins of marked chains count.
2. **Overlaps.** L lines of the graph. For joins without one: end overlaps from an alignment of the 300 kb ends of every unitig to all unitigs (minimap2 asm5, alignments of 5 kb or more), and graph paths of up to 6 unitigs through unitigs no chain holds or connector chains, starting from the last 300 kb of a chain.
3. **Read test** (`work/rt.py`). 21 junction groups set up by hand and 157 single joins with all their competing links. Rule values: 1.85 per base, 12 better than every other path, no unitig better by 12, 1 kb past both ends of the overlap, 200 kb of flank. Reads: 20 kb or more, at least 5 kb aligned near the junction at under 0.6% difference, and at least 2 kb longer than the shortest overlap at the question (shorter ones cannot meet the anchor condition).
4. **Bridging reads.** For the 38 unlinked joins: corrected reads with 3 kb or more aligned (under 0.6%) within 30 kb of both ends, in the right order and direction. None was found for any.
5. **P07** timed out in step 3 and was mapped again read by read (15 reads long enough).

Jobs: 31272761, 31272805, 31273032, all exit status 0.

## Controls

Known near-identical pairs; the false paths swap copies in the middle of an identical stretch. 59 places chosen, 53 tested, 6 timed out. Each place has two true and two false paths.

| Identical stretch | Places tested | True paths with 3+ reads | False paths with 3+ reads | Places with a false path | May reads decide? |
|---|---|---|---|---|---|
| under 5 kb | 11 | 19 of 22 | 0 of 22 | 0 | yes |
| 5-15 kb | 11 | 20 of 22 | 6 of 22 | 4 | no |
| 15-30 kb | 8 | 14 of 16 | 6 of 16 | 3 | no |
| 30-60 kb | 12 | 18 of 24 | 1 of 24 | 1 | no (1 in 12 is above 1 in 20) |
| 60-100 kb | 9 | 3 of 18 | 0 of 18 | 0 | no false path, but too few places to show 1 in 20 |
| over 100 kb | 2 | 0 of 4 | 0 of 4 | 0 | too few places, and too few reads |

- The failures at 5-30 kb are all in places with 3000 to 4500 reads (repeats). They were not left out of the count.
- The overlaps at the disputed joins are mostly 40-147 kb. There, true paths rarely reach 3 reads, so "no deciding read" means undecided, not against.
- No verdict rests on reads of a class that failed. In P11, 3 reads (overlap 61 kb) agree with a verdict that the overlaps give alone.

## Choices the brief leaves open

- **One version leaves chains out.** A linked join then counts for the version that has it, but as leaning: the other version has no unsupported join, which `clear` asks for (P07, P08, P19, and most of P22). An unsupported join against leaving out is `cannot` (P03, P13, P20, P23).
- **P01, `neither`.** Both versions put chain0138 in series with chain0037. The graph leads from chain0142 into both and from both into chain8030, so they lie side by side. The links are to chains outside the question, hence leaning. Someone who reads "neither separates" strictly would write `cannot`.
- **P16, `Y`.** The rule goes by length. Y is better supported for 56.8 Mb of chains (chain0005 and chain0009 are 52.5 Mb of it), X for 31.2 Mb, and 38.4 Mb are not separated. X is right about far more chains, some 40 against 4. The verdict turns on counting whole chains by length.
- **`near_exact`** equals `verdict` everywhere: no unlinked join has an end overlap with 1 difference or fewer per 10 kb. The best were 0.6% (P16 Y, chain0016-chain0038) and 1.1% (P21, P23).

## P02 and P18: paths only through held chains

The rule counts a graph path only through unitigs no chain holds, or connector chains. Both places are `cannot` for that reason.

- **P18:** for Y, chain0149- leads to chain0216- and chain0226+ in 23 steps (5.0 Mb) through chain0090, chain0155, chain0105, chain0115 and others, the chains that version Y of P14 places there. X's joins have no path of any length. Counted, this would give Y.
- **P02:** for X, chain0074- leads to chain0049+ in 24 steps (4.8 Mb) through held chains. X's other join and both of Y's have no path. Counted, this would lean to X.

## Seen and not used

- **`breaks.txt`** gives reasons for the breaks, some with read counts and opinions. They touch chain0034 (P09 directly; also in the rows of P08 and P20), chain0119 (P08, P22; in the row of P14) and chain0088 (P16, P22; in the row of P14). The note on chain0062 touches no place.
- **`copy_number.tsv`** has a `status` column, an earlier keep or drop call for each unitig. It could touch every place, as all joins are between unitigs. I read depth from this file for orientation only; no verdict uses it.
- Text shown to me with the task (project notes, an index of memory notes, messages of the user) was not used, and no memory note was opened. Nothing told me which run a version comes from.

## Not checked

- Raw reads: not mapped. They might help where long overlaps leave corrected reads tied (P04, P05, P10, P15, P17, P09) and at the unlinked ends.
- Overlaps shorter than 5 kb between unlinked ends, and paths longer than 6 unitigs through free unitigs.
- Some links are not exact end-to-end matches: chain0002-chain0068 (P07), chain0116-chain0020 (P19) and utg299-utg785 (P09) by more than the alignment could show; utg739 at P15 and utg358-utg516 at P17 by 1 difference. They count as links under the rule.
- Single-join tests at utg1048-utg1154 and utg639-utg1048 (P22) timed out. Both joins are linked, and the verdict does not need them.
- Joins of chains in `( )` or without marks, and anything wrong in both versions.
