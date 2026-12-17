# Count model, tenth round: ends that are the same sequence without a graph link

Written 2026-12-18 by Claude (Fable 5.2), the author of both scripts, after checking [RESULTS9.md](RESULTS9.md). **Both 14Q044 builds hold about 0.4-0.5 Mb twice, at seven places each, and it can be joined up.** This is not a fault of the count model: the standard scripts make it too. It was found by following the one gene that round 9 left over.

## What was wrong

RESULTS9 traced gene 299899at71240 to 103 kb on both sides of a Hi-C gap, where chain0174 and chain0137 begin with the same sequence and the graph has no link between them. `written_twice.py` looked at graph links only. With the end overlaps that the pipeline already lists (`10_groups/alleles.dovetails.tsv`), it finds these neighbours:

| Build | Pairs | kb | Duplicated genes there |
|---|---|---|---|
| Trial, round 9 | 7 | 485 | 6 of 41 |
| Adopted build | 7 | 418 | 6 of 40 |
| HG002 v2, standard scripts | 33 | 1,708 | not counted |

The gene counts are from both builds' own compleasm tables. **Correction to RESULTS8:** its table says the adopted build writes 0 overlaps twice. That holds for graph overlaps only.

Six pairs are in both 14Q044 builds: chain0028b/chain0021b, chain0077/chain0044, chain0136/chain0080, chain0035/chain0001, chain0085/chain0043, and chain0055/chain0099, which the trial holds by a plain `curated` link. Such a link sets the order and leaves the 111 kb on both sides. The trial alone has chain0137/chain0174, and the adopted build alone chain0111/chain0063.

## Is it really one stretch?

- **The sequences.** On the real chain ends of 14Q044, the pairs differ at 0-4 places over 28-111 kb, an indel counted once per 100 bp.
- **The other haplotype.** The 7 genes involved (6 per build) are each duplicated on one haplotype only.
- **The reference**, as a check and not as a reason to join: over 56 such pairs, from seven builds and the trial in either order method's orders, it holds the shared stretch once for 51. In HG002 the flanks of the two chains also lie one overlap apart, not two, for 30 of 33 neighbouring pairs; the other three have no clear place.
- **The other 5 of the 56** are repeats or segmental duplications. A join there would delete a real copy. So the rows are proposals, not automatic joins.

## Changes (0.3.35)

- `written_twice.py --dovetails`: finds these pairs; the column `seen_by` says graph, chain or sequence. A `curated` link no longer hides one.
- **`12_shared/overlap_joins.edits.tsv`**: an `overlap:N` row for each pair of neighbours, to copy into `edits/order_links.tsv` after the checks in [D10](../../docs/decisions/D10_curation.md). The stage 09 report raises them, with either order method.
- `build_scaffolds.py`: its check of an `overlap:N` row compared the two ends base by base, so one inserted base made it refuse. Five of the eight 14Q044 pairs would have failed. It now aligns them, with the same limit of 99.8%, and cuts each chain by its own length.
- The rescue step of stage 07 is unchanged. RESULTS9 suggests leaving chain0174 unassigned or swapping it with chain0196. The two are identical here, so either haplotype can hold either, and joining chain0137 to chain0174 removes the copy without a new grouping.

Adding the seven rows to the trial's links leaves its order as it is (two groups are written from the other end). I have not run the builder on the whole trial.

## The other points of RESULTS9

- My prediction of 22 gene copies short was wrong; 28 is the count.
- chain0195 left out at confidence 0: agreed.
- chain0100|chain0075, 19 kb, left: agreed.

## What to run next

In the trial, add the rows of `overlap_joins.edits.tsv` that pass D10's checks, then `reset 09_order --keepDecision` and run to D12. Expected: 7 fewer gaps (32 to 25), about 0.49 Mb less sequence, and 35 duplicated genes. The same rows would do the same for the adopted build (30 gaps to 23, 34 duplicated genes), if the user wants it changed. chain0035 is 60% repeat, so its row needs the most care.
