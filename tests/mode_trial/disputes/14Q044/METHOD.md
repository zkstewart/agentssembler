# How the 33 places were judged

## The rule (written before any disputed place was scored with it; job 31224938)

**Read test.** For each question the competing unitig paths are built as sequences (unitigs joined at their overlaps, 200 kb of flank). Corrected reads of 20 kb or more from that region are mapped to each path (minimap2 map-ont, base alignment). A read supports a path when:
1. it fits that path end to end (alignment score at least 1.85 per base, of a possible 2);
2. no single unitig fits it better by 12 or more;
3. it scores at least 12 more on that path than on every other path. One base difference costs 6, so this is two differences.

Otherwise it is a tie, "elsewhere" or "no fit", and supports nothing.

**From reads to a verdict.** A path wins with at least 3 supporting reads and at least 80% of the deciding reads (leaning); with at least 5 and 90% it is clear.

**Overlaps.** A join counts as supported when the two unitig ends overlap, in an L line or as an exact end-to-end overlap in the alignment of the unitigs against each other. Such an overlap decides only where the other version's join has none, or where only one version uses it. Two joins that both have overlaps do not separate the versions, whatever the lengths.

**A place.** Reads first, then overlaps. If neither separates X from Y: "cannot".

## Additions to the rule (made after results were seen)

The rule above is unchanged. These were added later, and each makes it stricter or says what the words mean.

1. **Anchored on both sides.** A supporting read must also run at least 1 kb past both ends of the overlap at a disputed join. The brief asks for this; the rule as written forgot it. It was added after some reads "won" only because the path sequences were cut at different points (chain0088b/chain0088: 4 reads, chain0063: 3) or because of a difference on one side of the join (chain8089/8096/0144: 23, chain0013b/utg000731l: 54). Counts before and after are in `verdicts.tsv`.
2. **Paths.** A join with no direct overlap also counts when graph links lead from one chain to the other through unitigs that no chain holds, or through connector chains. In P04 and P16 the path runs through chain0118, which other scaffolds may use. A verdict that rests mainly on a path is "leaning" at most, except P25, where the other version has nothing at all.
3. **Exact means 0 differences.** I first read the rounded identity of 0.0 as exact. Counting the differences showed that some end overlaps have 1 to 5, so under the rule as written they do not count.
4. **Clear or leaning from overlaps.** Clear: the losing version has a join with no overlap or path and the winner's joins at that part have links. Leaning: the winner also has an unsupported join there, or the answer rests on a near-exact overlap being refused, or on a path.
5. **`near_exact` column.** The verdict if an end-to-end overlap with up to 1 difference per 10 kb also counted. Such pairs, none with a graph link: chain0098>0115 (1 in 71 kb), chain0013>0147 (1 in 55 kb), chain0111>0063 (1 in 36 kb), chain0088b>0088 (3 in 121 kb), chain0171>0144 (5 in 71 kb), chain0099>0055 in the direction neither version uses (5 in 111 kb).
6. **Several differences at one place.** The greater part by length decides. If that part cannot be told, the place is "cannot" even when a smaller part can (P10, P27). P28 is the exception, explained in its row.

## Data and steps

- Graph: L lines of the unitig graph (3,258) and an alignment of all unitigs against each other, used for end overlaps and to see where copies differ.
- Reads: 124,314 corrected reads of 15 kb or more near the disputed chain ends, mapped to all unitigs with every alignment kept. That job hit its 3 h walltime. The readable output was kept up to the last complete read, and the last read and all later ones (38,238) were mapped in three parts with the same settings. No read is in two parts; 124,304 have an alignment, 10 have none that passes the filter (1 kb, 3% difference).
- Read test: 49,176 of these reads (20 kb or more), 205 unitigs, 23 questions.
- Files: scripts and outputs in `work/`; on the HPC in `diag/judge/`.

## The chain0075 end (P17, P20, P32)

This question timed out twice and was then run in four parts of 40-read chunks. Together they hold all 749 reads on all three paths, none twice, and no chunk was cut.

| Path | Reads that prefer it | of these, on both sides of the disputed join |
|---|---|---|
| chain0075>0135 | 231 | 0 |
| chain0075>8093>0100 | 27 | 0 |
| chain0075>0100 directly | 0 | 0 |

363 reads tie and 128 fit another unitig better. One chain0075>0135 read crosses a join, but the one inside chain0135, which is not disputed.

**The both-sides check matters here.** By the rule as first written, 231 of 258 deciding reads (90%) would have leaned to chain0075>0135, against the verdicts given at these three places. Of the 231, 210 start past the end of chain0075, 20 start inside the overlap, and 1 lies wholly before the overlap (it won because the windows were cut at different points). The paths hold different sequence there, so these reads show that the sequence exists, not what chain0075 is joined to. The verdicts rest on the chain0100 end (and at P32 also the chain0107 end), where only one version has a graph link.

## The first read test failed and was dropped

It scored reads from their separate alignments to the unitigs. At 122 undisputed joins with a graph link it found a crossing read at 63, three or more at 35, but a read that clearly preferred the join at only 1. Near-identical parallel unitigs often hold the whole read, and errors inside overlaps were counted twice. Nothing in `verdicts.tsv` uses its preferences.

## Controls of the test that was used

52 places where two near-identical copies are known. True paths are the two copies; false paths swap from one to the other inside a stretch where they are identical.

| Identical stretch | Places | True paths | with 3+ reads | with 5+ reads | Median reads | False paths | False reads | False with 3+ |
|---|---|---|---|---|---|---|---|---|
| under 5 kb | 12 | 24 | 16 | 14 | 23 | 24 | 0 | 0 |
| 5-15 kb | 11 | 22 | 19 | 19 | 12.5 | 22 | 2 | 0 |
| 15-30 kb | 12 | 24 | 16 | 12 | 4.5 | 24 | 0 | 0 |
| 30-60 kb | 12 | 24 | 4 | 2 | 1 | 24 | 2 | 0 |
| over 60 kb | 5 | 10 | 1 | 0 | 1 | 10 | 0 | 0 |

- Three or more reads is good evidence at any length: no false path had it.
- **Above about 30 kb the test mostly finds nothing even where the path is true** (5 of 34 true paths reached 3 reads). Few or no reads there means "undecided", never "against".
- The disputed pairs lie in that range: a read has to cross 45 kb or more of identical sequence, often 70 to 200 kb.
- 12 of the 52 places lie in graph overlaps, 40 inside unitigs.

**Both-sides check on the controls.** At the 52 places every counted read passes it by construction: to beat both swapped paths a read must cover differences on both sides of the identical stretch. So the table is also the result after the check. As a second measure, reads that fit a joined pair of unitigs and run 1 kb past both ends of the overlap, whether or not they prefer it:

| Overlap | Undisputed links | with 1+ | with 3+ | Median | Disputed links | with 1+ | with 3+ | Median |
|---|---|---|---|---|---|---|---|---|
| under 30 kb | 5 | 5 | 5 | 37 | 5 | 5 | 5 | 75 |
| 30-60 kb | 57 | 41 | 26 | 2 | 34 | 30 | 21 | 4 |
| 60-80 kb | 33 | 11 | 2 | 0 | 27 | 14 | 6 | 1 |
| over 80 kb | 27 | 6 | 2 | 0 | 13 | 5 | 0 | 0 |

A disputed 0 after the check therefore means as little as a tie, except at the few short overlaps.

**Repeat-rich places have no controls.** 36 control places ran out of time, mostly in utg000018l, 66l, 90l, 103l, 114l, 396l and 735l. The disputed places of that kind are P06, P17, P20 and P32, and in part P04, P08, P10, P16, P23, P26 and P27 (utg000004l, 6l, 20l, 47l, 93l, 300l).

**Joins with no overlap.** Reads that touch both ends (3 kb within 30 kb of each): all 108 known 20 kb gaps had 3 or more. Of 1,964 random false pairs 1 had any (2 reads). An earlier false set held one disputed pair of P14 by mistake; it was removed. At the disputed joins without overlap, the only such reads are at P01, P07, P08 and P14, and all fail: they match through repeats or lie whole inside another unitig.

## Not checked

- Raw reads. The corrected reads come from them, and the identical stretches are longer than nearly all reads.
- Whether single differences between near-identical unitigs are real or consensus errors.
- Depth of reads was not used for any verdict.
- Joins that X and Y share, even where they look weak.
- Hi-C, reference, genes: not used and not opened.
