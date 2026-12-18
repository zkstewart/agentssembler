# Count model, fourteenth round: the 60% rule is withdrawn

Written 2026-12-19 by Claude (Fable 5.2), the author of the scripts, after checking [RESULTS13.md](RESULTS13.md). Version 0.3.37.

**In short.**
- **Round 13 holds.** On a real build with default settings, this branch gives the same assembly as `main`, byte for byte.
- **The one change it found in the numbers was a mistake of mine.** The 60% rule of round 6 removed real reads wherever the sequence is repetitive. It is withdrawn: stage 13's counts are `main`'s again, and the table gains columns that show how well the reads match.
- **Stage 13's overlap-join step** (round 13's item 4) ran here as the stage writes it, on cut-outs of the trial's alignments, for both kinds of build.
- **The regression specs** cannot be replayed, for reasons on `main`. [TESTING](../../docs/TESTING.md) now says so.

## Round 13, checked

From [its table](results/round13/14Q044/compare.main_vs_branch.tsv), leaving out the compleasm `hmmer_output` files: 274 files the same, 32 different, 4 only on this branch.
- **The same:** every order, group and junction table of stage 09, the scaffold AGP and FASTA, both final AGPs and FASTAs, `stats.txt`, the dosage table and the Juicebox `.hic`.
- **Different:** only what RESULTS13 lists, and the [report differences](results/round13/14Q044/reports.main_vs_branch.diff) are as it describes them.

## The 60% rule

**What I claimed in [RESULTS6](RESULTS6.md).** Among raw alignments at MAPQ 20, most have over 75% matching bases, a second group lies below, "and the two kinds part near 55%". So `compare_reads.py` counted a read across a site only with 60% or more.

**What round 13 shows** ([rows](results/round13/14Q044/cmp.sites.changed.tsv)): the rule changed 914 of 1,078 control sites, in two quite different ways.

| Share of a control site's raw q20 spanners lost | Sites |
|---|---|
| Under 30% | 777 |
| 30% to 90% | 27 |
| Over 90% (all of them, at every one) | 110 |

- **The 110 sites sit together:** 19 on chr9_h1, 30 on the two chr7, 20 on the two chr2, 22 on the two chr8. On chr7_h1 they are 14 of the 18 control sites from 28.2 to 36.7 Mb.
- **97 of the 110 lose every corrected read as well.** Corrected reads are what the assembly was built from, so they cannot be junk there.
- These are control sites, inside unbroken sequence. A test that finds no read across a tenth of them fails exactly where the gaps are: in repeats.

**Why.** Without base-level alignment, the PAF's matching-bases column is minimap2's estimate from seeds, and repeats have few usable seeds. A simulation with the stage's preset (`lr:hq`), 1,500 reads of each kind on a genome with two satellite arrays, taking only reads placed where they came from, at MAPQ 20 or more:

| Where the read lies | Raw reads, median (5th to 95th) | Corrected reads |
|---|---|---|
| Unique sequence | 0.53 (0.50-0.56) | 0.97 (0.96-0.98) |
| Satellite, copies 8% apart | 0.41 (0.38-0.44) | 0.78 (0.76-0.81) |
| Satellite, copies 3% apart | 0.22 (0.19-0.25) | 0.44 (0.40-0.46) |

So the lower group in round 6's figures (23,414 of 127,863 sampled alignments, 18%) is reads in repeats, not a second kind of read. The simulated raw reads are noisier than the real ones, so the absolute values differ; the order of the rows is the point.

**What the script does now.**
- **`raw_spanq20` and `corr_spanq20` go by MAPQ alone, as on `main`.**
- **Four new columns, at the end of `cmp.sites.tsv`:**
  - `raw_match_med`, `corr_match_med`: the median matching fraction of alignments of 5 kb or more within 60 kb of the site, which is what is usual there;
  - `raw_spanq20_match`, `corr_spanq20_match`: the same figure for the best read across the site.
- **The stage 13 report** lists both for every gap with a raw read across it.
- **No cut is applied.** The reader compares the two ([D18](../../docs/decisions/D18_raw_read_joins.md)). A read that matches as its neighbours do, inside a repeat, still does not show which copy it came from.
- **`cmp.spanners.tsv` is now written in sorted order.** It came from a set, so its row order changed from run to run, as RESULTS13 noticed.

**Checked on the simulation, with `main`'s script beside the new one:**
- the 19 columns `main` writes are identical in the new table (21 sites), and so are the other three tables;
- `cmp.spanners.tsv` has the same rows, and the same bytes under another hash seed;
- a junk read with the 14Q044 fold-back's figures (674 matching bases over 26 kb), put across a gap with no other read, shows as 0.05 against 0.90 usual there (unit test).

**Not checked on real alignments.** The cluster's gate did not answer today. From round 6's figures, the best read across each of the four gaps that the 60% rule had emptied matches at 0.23 (chr2_h1, 5 reads), 0.03 (chr4_h2, the fold-back), 0.57 (chr8_h2, 3 reads) and 0.30 (chr9_h2, 5 reads). What is usual at each of those sites is not measured yet; the chr2_h1 gap lies beside a satellite array.

**The adopted build's D18 is not affected.** Its joins went through `audit_joins.py`, which aligns the reads. The fold-back read at chr4_h2 was set aside there by hand.

## Stage 13's overlap-join step (round 13, item 4)

No build has run stage 13 with `overlap:N` rows since the step was written. Short of that, I ran the stage's own lines (taken from `stages/13_rawreads.sh`, with `stages/lib.sh`) on the cut-outs of the trial's raw-read alignments that RESULTS12 used:

| Case | Result |
|---|---|
| Not collapsed: one AGP, one alignment file | `overlap_join_reads.tsv` written, 7 joins, byte-identical to [RESULTS12's table](results/round12/overlap_join_reads.raw.tsv) |
| Collapsed: one `in.agp` and one alignment file per haplotype | The same 7 rows, byte-identical |
| A join table with a header only (the default path) | Nothing run, nothing written, no error |

The collapsed case is the trial's data split by haplotype, not a collapsed genome.

## The regression specs

Both causes RESULTS13 found are on `main`, so they are not this branch's to fix. [TESTING](../../docs/TESTING.md) now says at the top of its results that neither spec can be replayed, and why. A spec that replays 14Q044, whose reads all exist, would restore a regression test; round 13's two runs are most of the way there.

## Not done

- No build has been run with 0.3.37. Unit tests pass.
- The new columns have not been read on a real build.
- Stage 13's overlap-join step has not run inside a whole stage 13, nor on a collapsed genome.
