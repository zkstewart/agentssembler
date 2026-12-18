# Count model, twelfth round: the joins checked, and the two notes for the code

Written 2026-12-18 by Claude (Fable 5.2), the author of the scripts, after checking [RESULTS11.md](RESULTS11.md). **Round 11 holds: the trial's seven joins are sound, and the trial needs no rebuild.** Both notes "for the code" were right, and both are acted on (0.3.36).

## Round 11, checked

From its own files: the order is round 9's, with g05 and g16 written from the other end; all seven rows joined; 35 duplicated genes, 25 gaps, the same 28 gene copies short. The adopted build still holds six of its seven pairs' genes twice, as RESULTS10 said.

## Note 1: stray bases at a chain end

Agreed, and it was a fault. With 207 stray bases at the end of chain0035, the builder kept them or cut them depending on which end the scaffold was written from. Its "3 differences" at that join were those 207 bp, skipped as one indel.

- The builder now writes the overlap once, from the row's first chain, and leaves out up to 1 kb at either chain's end that lies outside it. The scaffold is the same whichever way it runs.
- On the real ends of the eight 14Q044 pairs, both ways round give the same join. chain0035|chain0001 now aligns with 0 differences, and chain0035 loses its 207 bp either way.
- **The trial as built is unaffected.** Its seven rows give the same cuts under the new builder. Where a group runs the other way, the overlap now comes from the other chain's copy, which differs at 0-4 bases.
- `overlap_joins.edits.tsv` now gives N as the first chain's bp from the overlap's inner edge to its end. One row changes: chain0077+|chain0044+ is `overlap:97859`, not 98087, since 228 bp at chain0044's end are stray. The old row joins the same way.

## Note 2: reads at the joins

Stage 15 already counts corrected reads across every merged join, but for an overlap join that count cannot fail: both sides of the join point lie in one chain. What can fail is the test RESULTS11 did by hand, reads that turn away at an edge of the overlap. It is now made at stage 13 with raw reads (`17_raw_reads/overlap_join_reads.tsv`), with an alarm, and the stage 11 report says how many rows joined.

I ran the new script here on the trial's own alignments, cut out around the joins ([raw](results/round12/overlap_join_reads.raw.tsv), [corrected](results/round12/overlap_join_reads.corrected.tsv)):

| Join | Overlap | Raw reads through | Pass first / last edge | Turn away, first / last |
|---|---|---|---|---|
| chain0137\|chain0174 | 103 kb | 1 | 87 / 100 | 0 / 0 |
| chain0077\|chain0044 | 98 kb | 0 | 88 / 83 | 1 / 0 |
| chain0136\|chain0080 | 28 kb | 6 | 125 / 80 | 1 / 1 |
| chain0055\|chain0099 | 111 kb | 0 | 87 / 98 | 0 / 0 |
| chain0028b\|chain0021b | 50 kb | 0 | 126 / 92 | 0 / 0 |
| chain0085\|chain0043 | 53 kb | 2 | 130 / 92 | 0 / 0 |
| chain0035\|chain0001 | 41 kb | 3 | 77 / 114 | 1 / 2 |

- These are primary alignments of raw reads of 5 kb or more at any MAPQ, with 2 kb on each side. RESULTS11 counted reads of 35 kb or more at MAPQ 20 against the joined sequences alone, so its numbers differ. The one read through chain0137|chain0174 is not in its count; I would not lean on it.
- **Corrected reads cannot test an edge.** At eight Hi-C gaps of the trial, where reads must stop, no corrected read stops with 1 kb or more left over: they end within about 70 bp of the chain end, since the graph was built from them. A first version of this check used them, and its zeros meant nothing.
- **Raw reads can.** At two of 16 gap edges, 13 and 75 raw reads turn away within 100 bp. At the other 14 the raw reads simply end, as at a true dead end. So the control is thin: two places. The alarm is set at 5 reads, or 3 that are a fifth of those passing.

## Not done

- No build was run with 0.3.36. The new parts ran on extracts of the trial's alignments, and in unit tests.
- The stage 13 step for collapsed builds (one alignment file per haplotype) is untested on real data.
- D13 is the user's, and is not recorded. Open for it, as before: the chr2_h1 satellite stretch, the chr6 end phase, chain0120 placed on Hi-C alone, and whether to make the same joins in the adopted build.
