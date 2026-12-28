# How the 46 places were judged

The rule of the brief was used as it stands. Input: `places.md`, and `places_wide.md` for the final comparison. Scripts and outputs are in `work/` (`work/out/` for job outputs).

## Steps

1. **Same names.** Connector chains and single unitigs that are the same sequence got one name (chain8042 = utg000813l). s1/s2 and scaffold direction were ignored.
2. **What differs.** For each place: the joins only one version has, and which one-haplotype chains go together across each shared chain (`gr.py`, `jd.py`).
3. **Overlaps.** L lines of the graph, and paths of up to 6 steps through unitigs that no chain holds or connector chains. For the 18 joins without a link, the last and first 300 kb were aligned (minimap2 asm5) to look for end-to-end overlaps. Six unitigs were cut into two chains; the two halves count as joined, because the graph holds them as one unitig.
4. **Reads.** Corrected reads of 20 kb or more; 21 questions, each with all competing paths and 200 kb of flank (minimap2 map-ont, base alignment). The four conditions of the brief were applied as written (1.85 per base, 12, 12, 1 kb past both ends). Where the difference is a swap across a shared chain, both ends means beyond the whole shared chain.
5. **Joins without a link.** Reads with at least 3 kb on both sides, within 30 kb of each end.
6. **Cut unitigs.** Reads through each of the six cuts; for four of them, a scan for reads that leave the unitig nearby.

## Controls

- **Read test:** 23 places where two near-identical copies are known, not the 50 the brief asks for: no more passed my filter. 3 timed out. Of the other 20:

| Identical stretch | Places | True paths with 3 or more reads | False paths with 3 or more reads |
|---|---|---|---|
| 0.3-5 kb | 8 | 15 of 16 | 0 of 16 |
| 5-15 kb | 4 | 6 of 8 | 0 of 8 |
| 15-30 kb | 5 | 6 of 10 | 0 of 10 |
| 30-60 kb | 3 | 3 of 6 | 0 of 6 |
| over 60 kb | 0 | no control found | no control found |

- The stretches measured at the disputed swaps are 110 kb or longer, so they lie outside the controlled range. No verdict rests on this read test.
- **Reads across joins without a link:** 0 of 2,000 false pairs had a read; 100 of 100 true gaps of 20 kb had 3 or more.
- **Reads at cuts:** at 60 random points inside unitigs, no read stopped.

## Result of the read test

No path at any of the 21 questions reached 3 anchored reads; one path got 1 (0093-0277). "Unanchored" wins are often caused by windows that end at different points, and count for nothing. The verdicts therefore rest on overlaps, apart from the reads across the cut in P33, P40 and P41.

## Choices the brief left open

- **A join against leaving a chain out.** If the join is linked and only one version uses it, that version wins, as leaning. If the join has no support, the place is `cannot`, because the other version offers no join that an overlap could favour. This decides P11, P20, P21, P30, P39 and P45. At P39 and P45 the evidence points against the version with the join (Y and X), but the rule does not reach a verdict.
- **P44** turns on which part is greater: 538 kb that cannot be told against up to 503 kb that favours Y.
- **P40 and P41** follow the "leaning" clause: the winner has an unsupported join too.

## Places that are one piece of evidence

- P02, P08, P12, P15, P18, P25, P27, P32, P34, P36, P37, P42
- P06, P07, P13, P23, P29, P43 (the join at chain0108 in P06, P13, P23 and P29 is that of P14)
- P01, P22 (and the outer part of P31)
- P04, P17 (and the swap in P21)
- P20, P21
- P11, P30 (P39 shares the join 0066-0084 with P11)
- P40, P41 (P33 rests on the same cut unitig)
- P09, P26 (the links from 0040 to 0134)

So the 46 places are far fewer independent answers.

## Raw reads

Not mapped. Expected number of raw reads spanning the identical stretch, both copies together, from the raw length table and a haploid size of 300 Mb: P09 0.3 (228.5 kb), P10 0.2 (305 kb), P04 0.2 (320 kb), P31 2.6 and 1.2 (110 and 137 kb). The rule needs 3. P31 is the one place where a raw mapping could by luck reach 3 at one swap, but there is no control at that length.

## Not checked

- Reads at 0040-0078 (P09, P26): 11 of 12 chunks timed out, so this join rests on its 28.4 kb link.
- Reads across shared chains of 395 kb or more: taken as impossible, as the longest corrected read is 293 kb. That these chains are identical in both haplotypes was taken from the graph, not tested.
- Why depth falls near the cuts in utg000001l (about 134 to 40) and utg000056l (130 to 95) with no read seen to leave.
- Whether unitigs used on both haplotypes really have two copies.
- Joins that are the same in both versions, even where they have no support.

## Failures and departures

- Two steps failed inside jobs that reported exit 0 (unitig self-alignment; controls and gap test). Both were fixed and run again.
- I listed file names and line counts of `12_broken/*.tsv` once, which includes files I may not open. I opened none but `connector_chains.tsv`.
- I once called the gate's job list for this project to test a script and discarded its output unread.
- No Hi-C, reference or gene evidence was used, and I did not learn which runs are compared.
