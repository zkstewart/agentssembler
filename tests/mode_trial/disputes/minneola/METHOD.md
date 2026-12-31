# How the 38 places were judged

Rule: the one fixed in the brief, unchanged. Scripts and tables are in `w/`.

## Comparing X and Y
- `P.py`: joins of neighbouring chains, direction normalised. A one-unitig chain and its unitig count as one name (some versions write one, some the other). Joins seen in one version only because the other window is cut off were left out.
- Many places repeat one difference, some with X and Y exchanged; `why` names them. There are about 15 separate questions, so the counts are not 38 independent results.
- Joins do not show everything: between shared chains, single chains can change haplotype without any join being new. I measured that separately (`phase.py`). It cannot be told, and `why` names it where it matters.

## Overlaps
- L lines of the graph; end-to-end overlaps from an all-against-all alignment of the unitigs near the disputed joins (minimap2 asm5, base alignment, differences counted); paths of up to 6 unitigs through unitigs no chain holds or connector chains.
- Three unitigs had been cut (379, 434, 601). Their pieces replace them in the graph and count as neighbours. `unitig_cuts.tsv` and the pieces' FASTA were allowed by an addition to the brief.
- "Gap" = no link, no exact end overlap, no path.

## Reads
- 230 joins with an overlap, each against all rival joins at the same two ends. Paths with 160 kb of flank (the brief says 200 kb), and up to 16 ways on at branches. Corrected reads of 20 kb or more that could reach past both ends of the overlap, picked from the existing alignments (best and secondary hits, up to 1% difference), were mapped to each path alone. The four conditions of the brief apply.
- Gaps: reads with 3 kb or more on both chains within 40 kb of the ends, in order and direction. Check: 65 of 78 true 20 kb gaps cut into unitigs reach 3 reads; 0 of 3,994 random pairs of ends reach 1.
- Result: apart from one cut unitig (72 reads), one join reached 3 reads for any path, and it separates no place. Most reads that cross fit both rivals, because the haplotypes are identical for longer than the reads. Three gaps inside P11 have 3 bridging reads each. **So all verdicts rest on overlaps.**

## Controls (60 places with two near-identical copies, 120 true and 120 false paths)

| Identical stretch | Places | True paths with 3+ reads | Places where a false path has 3+ reads |
|---|---|---|---|
| under 5 kb | 10 | 20 of 20 | 0 |
| 5-15 kb | 20 | 34 of 40 | 0 |
| 15-30 kb | 16 | 25 of 32 | 1 |
| 30-60 kb | 6 | 1 of 12 | 0 |
| over 60 kb | 8 | 0 of 16 | 0 |

- 15-30 kb: 1 of 16 places is more than 1 in 20, so reads of that class decide nothing here. No verdict used them.
- 30 kb and over: too few places (14) to show that the test is safe, and it has almost no power there. Few reads means undecided, never against.

## Judgement calls
- P02, P17: Y has no unsupported join; X wins because only X uses the links. Given as leaning.
- P06: the two parts (2.49 and 2.35 Mb) were taken as even, so `cannot`.
- P04 group, P08, P13, P21: "clear" applies to the joins. The part that cannot be told is nearly as long as the part that can, closest at P08 and P21. Someone who measures the parts in another way could call these `cannot`.
- P16, P23, P27: the verdict comes from the 0222-0253 region, not from the chain named in the question, whose haplotype cannot be told.
- P15: the only place where `near_exact` differs.

## Not checked
- Raw reads were not mapped. A longer raw read might cross a gap or an overlap that no corrected read crosses.
- Reads under 20 kb in the read test, and under 12 kb in the gap count.
- Whether joins that are the same in both versions are right.
- Depth was looked at only for P26 and decided nothing.
- Read sets come from an alignment table that drops weaker secondary hits, so a few crossing reads may be missing.
- Minimap2 2.31 was used here for the paths; the table of single-unitig scores came from the cluster's version. Scores were not compared directly, but true control paths were won as expected.

## Columns `own`, `own_confidence`, `own_why` and `question`
- Added on 2026-12-29 at the coordinator's request, before the key was opened. `verdict` and the other columns were not changed (copy from before: `w/verdicts.before_own.tsv`).
- `own` counts only the joins with a chain in question of that place at either end, and the haplotype of those chains. Rule, thresholds and evidence are the same; no new data. Scripts: `w/own.py`, `w/own_write.py`.
- Where nothing but the haplotype changes, or the own joins have links in both versions or in neither, it is `cannot`.
- Where own joins decide one part and the haplotype of other chains in question cannot be told, the greater part by length counts. P21 is the closest: without chain0093 in the decided part it would be `cannot`. P09 is 1.6 against 1.2 Mb.
- `question` has the same number where `own` rests on the same joins, or on the same undecided haplotype. Numbers that differ can still lie close together: 1, 24 and 27 share some gaps, and 8 and 14 share some links.
