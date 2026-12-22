# Round 31. Joins that change haplotype, found before D04

**A chain changes haplotype where two unitigs overlap in sequence that both haplotypes share.** Those joins can be listed at stage 04 from files that are already there. On human_v2 a join with no differing site in its overlap was wrong 109 times out of 184. With one site it was 6 of 83, with two 3 of 67, and with three or more none of 597. Single reads and a trial grouping then settle many of the doubtful ones before D04, where a break costs nothing.

Both checks now run in the pipeline from ploidy 2, for either `group_method`:

| Stage | Script | What happens |
|---|---|---|
| 04 | `join_phase.py` | Every join gets a verdict. Where 3 or more single reads show a change of haplotype, the join is broken by rule ([D03](../../docs/decisions/D03_weak_joins.md)) |
| 05 | `phase_trial.py` | Every join left open is broken on a scratch layout and the pieces are grouped. Joins whose sides land on opposite haplotypes, with clear Hi-C, are proposed at [D04](../../docs/decisions/D04_chimeric_chains.md#also-at-d04-joins-that-change-haplotype) as lines ready to paste |

## What it does to human_v2

Sequence on the wrong haplotype after grouping, scored on 10 kb bins with the trio markers of [round 27](RESULTS27.md). The first row is the saved build's own layout, regrouped.

| Breaks | `joint`, wrong / unplaced (Mb) | `cluster`, wrong / unplaced (Mb) |
|---|---:|---:|
| None | 55.0 / 71.4 | 72.7 / 114.8 |
| Control: 592 joins the overlap does phase, at random | 53.6 / 63.5 | not run |
| The trial's proposals alone (111) | 18.4 / 61.9 | 45.7 / 95.3 |
| **As the pipeline does it: read rule and trial (146)** | **17.5 / 61.8** | **45.1 / 94.8** |

The last row also gives the grouping a graph link and reads across every break, as stage 06 would find them. The pieces stay apart all the same, and all 23 chromosomes come out either way. The adopted, hand-edited build has 60.9 Mb on the wrong haplotype, 38.5 Mb of it inside single chains, where no regrouping can reach it.

## How often it is right

**human_v2, against the trio.** Truth is known for 943 of 2,433 joins, 126 of them real changes ([verdicts](results/round31/human_v2.verdicts.tsv), [trial calls](results/round31/human_v2.trial.tsv)).

| Verdict or call | Same haplotype | Changes haplotype | No truth |
|---|---:|---:|---:|
| `phased`, by the overlap | 597 | 0 | 600 |
| `reads_keep` | 16 | 0 | 24 |
| `reads_switch`, broken by rule | **0** | **31** | 28 |
| `unphased` | 70 | 79 | 391 |
| `weak`, 1 or 2 sites | 130 | 8 | 330 |
| `no_allele` | 4 | 8 | 117 |
| Trial `break`, the 59 `reads_switch` included | **0** | **97** | 50 |
| Trial `lean` | 0 | 14 | 19 |

So 97 of 126 known changes (77%) are broken or proposed, none wrongly. The warning of [round 27](RESULTS27.md) named 25 on the same build. Hi-C alone could not call 27 of the 59 `reads_switch` joins, so the two tests add to each other.

**11 citrus builds.** There is no trio, so the hand edits are the check.

- **6 `break` proposals in all** ([list](results/round31/citrus.proposals.tsv)). Four are breaks made by hand on 14Q044 after grouping, at the same positions. The fifth is irma `chain0040`, which [round 28](RESULTS28.md) warned of. The sixth, 14Q044 `chain0056` at 3,005,835, is new: nobody has checked it.
- **14Q044 had six hand breaks of this kind.** Of the other two, one is `lean` at the next join along, and the one marked "lower confidence" by hand is `thin`.
- **20 `lean` rows**, at most 6 on a build.
- **Of the `phased` joins, Hi-C can judge 584**, and sees no change at any.
- **292 is the only one whose reads are here.** They break two joins: `chain0054` at 2,899,136 (22 of 23 reads), where Hi-C agrees, and `chain0121` at 202,120 (4 of 4). Neither was known.

## The read-continuity handoff

`READ_CONTINUITY_HANDOFF.md` proposed carrying phase through a repeat on several overlapping reads. **I did not build it, because it cannot work where it is needed.** Two reads can hand phase to each other only at a site where the haplotypes differ. If the overlap has such a site, the graph already used it, and the join is `phased`. If it has none, neither has the space between the reads. What does work is one read that reaches past the overlap to a site on both sides.

**That settles the handoff's three pairs.** Round 30 asked for reads anchored beyond both ends of the whole connector, up to 109 kb, and had none. The nearest differing sites are much closer:

| Pair | Must span | Reads that switch / keep | Trial |
|---|---:|---|---|
| 413 / 452 | 31.7 kb | 5 / 0 and 5 / 0 | both `break` |
| 563 / 574 | 32.3 kb | 3 / 0 and 3 / 0 | `break` on 574; 563's 184 kb side is unplaced, so the reads decide |
| 1035 / 1047 | 4.8 kb | 1047: 8 / 0. 1035: not testable, no SNV within 60 kb on one side | both `break` |

**Reach is the limit.** On human_v2, 510 joins have a site within 60 kb on both sides. A read did reach both in 230 of them, and three or more in 108. For joins with no site in the overlap the distance to cover is 43 kb at the median, and 398 of those 613 have no site near enough on one side. Longer reads would settle more, without a change to the code.

**The usual spanning-read count does not see any of this.** Over 13 builds, 1,749 of 2,646 joins with overlaps of 25 to 50 kb have no read across the whole overlap, against 64 for control intervals of the same length ([table](results/round31/spans.tsv)). The count at D03 stays near full depth, since it asks only for 2 kb either side.

## What was tried and turned down

- **Breaking every open join.** Best on human_v2 (10.7 Mb wrong), but it upsets some citrus builds: 10 sets for 9 chromosomes from `cluster` on IrPhSD_4153 and from `joint` on IrPhSD_4346. Hence the trial, whose breaks are thrown away except where they show something.
- **Proposing without a Hi-C condition.** 105 right and 2 wrong on human_v2. Asking each side to prefer its own haplotype removes the 2, and the strict form used keeps the list short on citrus.
- **Counting every difference as a site.** A tandem array gives hundreds in one place. Sites count 1 kb apart.
- **Comparing against every aligned unitig.** 1,410 of 2,433 joins looked unphased, because redundant copies of the same haplotype matched. Only the unitigs stage 04 keeps are compared.

## Cost

| | 292 (0.7 Gb) | human_v2 (6 Gb) |
|---|---|---|
| Stage 04: overlaps and reads | 19 s, 54 GB of FASTA | 26 min on a cluster node, 0.2 GB of memory, 114 GB of FASTQ.gz; 21 s without the reads |
| Stage 05: repeat table | 84 s | not timed whole; about 12 min at the same rate |
| Stage 05: trial grouping | 15 s | 2.3 min |

`chain_repeat.py` now sorts in numpy instead of looping over bases. 60 of 60 chains of 292 give the saved values.

## What was run, and what was not

- **Stages 04 and 05 ran through the driver on 292**, with the mappings of the saved build and its real reads. It stopped at D04 with the new lines in both reports. The saved mappings had to be renamed first, since a2d152d numbers the chains differently, and the Hi-C pairs were lifted, not mapped again.
- **All 200 unit tests pass**, 7 of them new (`JoinPhase`).
- **The default path is otherwise as on `main`.** `cluster` and `search` stay the defaults. `choose_bridges.py`, rewritten in rounds 24 and 25, gives `main`'s `choices.tsv` byte for byte on 292's reads.
- **Not run:** a whole build with these breaks in it, through ordering to validation. The human figures are for grouping only.
- **Not tested on real reads above ploidy 2.** The one triploid, 13Q010, no longer has its reads. There the read rule rests on made-up data; the trial made no proposal on it.
- **The thresholds were chosen on human_v2 and these 11 builds**, so the figures above are not from unseen data. A new genome with a trio would be the test.

## Next

1. **Accept 14Q044 `chain0056`?** Look at it the next time that build is opened: 583 kb would change haplotype.
2. **Say what each link is worth.** `group_joint.py` takes every graph link as 97% sure to stay on one haplotype. For a link whose overlap is `unphased` that is far too much. `join_phase.py` can test links as well as joins, and the grouping could weigh them by it ([IMPROVING](../../docs/IMPROVING.md)).

## Files

All in [`results/round31/`](results/round31/). `against_trio.py` makes the human tables, `regroup.py` and `phase_error.py` the [grouping comparison](results/round31/human_v2.regroup.tsv), `overlap_saved.py` and `sides_hic.py` the citrus check, `spans.py` the spanning-read table, `truth.py` the trio call per join. Each says how to run it. [Reads per join](results/round31/human_v2.reads.tsv) and [proposals](results/round31/human_v2.proposals.tsv) hold counts only, no read names.
