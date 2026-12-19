# Count model, sixth round: the faults the 14Q044 trial showed

Written 2026-12-17 by Claude (Fable 5.2), the author of both scripts, after checking [RESULTS5.md](RESULTS5.md) against the trial's own files. `order_count.py` run here on the trial's inputs gives its `order.raw.tsv` byte for byte, and `build_scaffolds.py` its `placement.tsv`.

## Why the builder left out 13 chains

RESULTS5 is right that `--minLLR 500` is on the old script's scale. **That accounts for 2 of the 13 chains, so scaling the threshold alone would have recovered 0.75 of 3.86 Mb:**

| Chains | Mb | Why they were left out | Now |
|---|---|---|---|
| chain0120, chain0156 | 0.75 | Confidence 132 and 124, against a threshold of 500 | Placed |
| chain0132+0160, chain0144+0172+0175+0176 | 1.44 | Linked to each other. The builder never reads the confidence of a linked piece, since the old script's is raised by the link | Placed (221 and 33) |
| chain0150, chain0182+0196 | 0.51 | The same, but with confidence 2.8 and 3.6 | Still left out, rightly |
| chain0099, chain0195 | 1.15 | Moved by an `order` row, which sets the confidence to 0 | Still left out, and the report now names chain0099 |

(The 18 of 220 chains that RESULTS5 counts at 500 or more are the finite ones; 145 more are `inf`, held by a telomere, and pass.)

**Change.** With `order_method: count`, stage 10 gives the builder `--minConf 20`, which holds for linked pieces as well. The count's confidence is what the order would lose if the whole run were elsewhere, and no link adds to it. The value comes from eight builds with a reference, for pieces with little Hi-C and no telomere at an end:

| Position confidence | Between the right neighbours | By chance |
|---|---|---|
| 20 or more | 21 of 24 | 2.8 |
| 5 to 20 | 2 of 8 | 1.8 |
| under 5 | 17 of 58 | 12.5 |
| `inf` (held by a telomere) | 4 of 5 | 1.6 |

These are few pieces, and the reference only audits. `order_method: search` builds exactly as before.

**For chain0099**, use a hand-made link in place of the `order` row: `chain0055-`, `chain0099+`, `curated`. Run here, the search then gives group g10 the order that the edit had made, without the edit, and the builder keeps the chain.

On the trial's files before gap filling:

| | Left out | Placed | Gaps |
|---|---|---|---|
| As built | 13 chains, 3.86 Mb | 613.0 Mb | 39 |
| `--minConf 20` | 5, 1.66 Mb | 615.2 Mb | 43 |
| and the link for chain0099 | 4, 0.62 Mb | 616.2 Mb | 44 |

More is placed, so there are more gaps. The genes have not been counted again.

## Flags

- **`link_against_hic`**: agreed, all 19 were noise. The expected count took both chains to be fully visible. It is now silent, as is `few_pairs`, where fewer than 3 pairs would be expected at the rate the two chains show elsewhere. 19 to 0 on the trial, with its one useful `few_pairs` kept; 244 to 58 on soy123.
- **Orientation** (RESULTS5's third fault): also right. From 5 to 10, 3 of 9 runs on citrus agreed with the reference, and nothing said so; at 10 or more, 92 of 99. A new flag, `uncertain_turn`, names runs under 10 that no flagged junction covers: one on the trial, chain0060, and 0 to 3 on the other builds.
- No order changes on any of eleven builds.

## Raw reads across gaps

RESULTS5 asks for an identity filter in its own junction counts. **Stage 13's table has the same fault, with either order method.** In the adopted 14Q044 build 6 of 30 gaps had a raw read across them at MAPQ 20. At 4 of those (chr2_h1, chr4_h2, chr8_h2, chr9_h2) every such alignment has 1-57% matching bases. Over all the raw alignments most have more than 75%, and the two kinds part near 55%, so `compare_reads.py` now asks for 60%. **Corrected 2026-12-19 ([RESULTS14](RESULTS14.md)): that reading was wrong, and the 60% rule is withdrawn.** The low group is reads in repeats, where the figure is low for well-placed reads too, not a second kind of read. The counts go by MAPQ alone again, and the table now shows each gap's best read beside what is usual there. The joins accepted at D18 were not affected: `audit_joins.py` already tests identity.

## What the trial does and does not show

- The trial needed 8 hand edits against 31 (18 of those were names), and has the same telomeres.
- The comparison is not yet fair, for the reason above.
- **Neither build is shown to be right where they differ.** Raw reads decide one place (chr1_h1 chain0056, for the trial). Hi-C favours the trial on chr2_h1 and the chr6 end, but Hi-C is also what the trial's order was made from, so that is not independent support.
- The adopted build was made by 0.3.11 and the trial by 0.3.33, so a difference need not come from the two settings. A build by 0.3.33 with both settings at their defaults would tell them apart.

## What to run next

1. In the trial, take the g10 `order` row out of `edits/order_edits.tsv`, put the chain0099 link in `edits/order_links.tsv`, and `reset 09_order`. **Not from stage 11:** stage 10 writes the builder's options (`12_shared/build_args.txt`), and looks for tails on a build made with them, so a reset to 11 would use the old rule again. The raw orders should not change. D09 to D18 need deciding again.
2. Compare again with the adopted build: unplaced Mb, gene copies, gaps, and raw reads at the new junctions.
3. Look at chr2_h1, chain0060 and the chr6 end in Juicebox, in both builds, before D13.
