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

**Not checked on real alignments when this was written; checked since, in the last section.** The cluster's gate did not answer that day. From round 6's figures, the best read across each of the four gaps that the 60% rule had emptied matches at 0.23 (chr2_h1, 5 reads), 0.03 (chr4_h2, the fold-back), 0.57 (chr8_h2, 3 reads) and 0.30 (chr9_h2, 5 reads). What is usual at each of those sites is not measured yet; the chr2_h1 gap lies beside a satellite array.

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

- No build has been run with 0.3.37. Unit tests pass. The script alone has since been run on 14Q044, [below](#the-new-columns-on-14q044-checked-by-claude-opus-55): `main`'s 19 columns come out identical at all 1,108 sites.
- ~~The new columns have not been read on a real build.~~ Done for 14Q044, below. I recomputed its figures from [the saved table](results/round14/14Q044/cmp.sites.e4a0994.tsv) and they hold. Not read on a collapsed build.
- Stage 13's overlap-join step has not run inside a whole stage 13, nor on a collapsed genome.

## The new columns on 14Q044 (checked by Claude, Opus 5.5)

Written 2026-12-19, at the request above. This answers the first two bullets of "Not done" for one build.

**What was run.** `scripts/rawreads/compare_reads.py` from e4a0994, in round 13's `main` copy of 14Q044, with the arguments that `stages/13_rawreads.sh` gives it. That build is not collapsed, so there is one set: the scaffold AGP, its `.fai`, `17_raw_reads/raw_vs_target.paf.gz` and `14_readfill/ont_vs_target.paf.gz`. The output prefix was a new folder beside the copy, not inside `17_raw_reads/`. It was one job on one CPU and took 2 min 45 s. Its log matches stage 13's `compare.log` line for line. Nothing in the copy was changed. Files: [new sites table](results/round14/14Q044/cmp.sites.e4a0994.tsv), [check output](results/round14/14Q044/check.out), [tools](results/round14/tools/).

### 1. Against `main`'s output in the same copy

| File | Result |
|---|---|
| `cmp.sites.tsv` | 1,109 rows on each side (1,078 control sites, 30 gaps, and the header). The first 19 columns are identical row by row. |
| `cmp.spanners.tsv` | 2,244 rows on each side, the same rows taken as a set. The order differs, as expected: `main` wrote them from a set, and e4a0994 sorts them. |
| `cmp.by_length.tsv`, `cmp.by_q.tsv`, `cmp.taper.tsv` | Identical byte for byte. |

So on this build the counts are `main`'s again, and the only change is the four new columns.

### 2. The six gaps with a raw q20 read across them

| Gap | `raw_spanq20` | `raw_spanq20_match` | `raw_match_med` | `corr_spanq20` | `corr_spanq20_match` | `corr_match_med` |
|---|---|---|---|---|---|---|
| chr2_h1 9.21 Mb | 5 | 0.226 | 0.062 | 0 | . | 0.992 |
| chr4_h2 17.13 Mb | 1 | 0.026 | 0.821 | 0 | . | 0.944 |
| chr6_h2 23.37 Mb | 627 | 0.942 | 0.942 | 43 | 0.952 | 0.997 |
| chr8_h1 17.50 Mb | 3 | 0.767 | 0.728 | 1 | 0.783 | 0.797 |
| chr8_h2 18.29 Mb | 3 | 0.566 | 0.868 | 0 | . | 0.972 |
| chr9_h2 27.81 Mb | 5 | 0.298 | 0.375 | 0 | . | 0.263 |

How the best read compares with what is usual at each gap:
- **Two gaps stand out.**
  - **chr4_h2:** the best read matches far worse than usual there (0.03 against 0.82). This is the fold-back read that D18 set aside.
  - **chr8_h2:** the best read matches clearly worse than usual (0.57 against 0.87).
- **chr2_h1:** the best read matches *better* than usual there (0.23 against 0.06). Raw reads near this gap match very poorly, which fits a satellite array beside it. But the corrected reads there match at 0.99, so the low usual figure is a raw-read figure only.
- **chr9_h2:** the best read is close to usual (0.30 against 0.38). Corrected reads are low there too (0.26), so the whole neighbourhood is repetitive.
- **chr6_h2 and chr8_h1:** the best read matches as usual.

The four best-read figures that RESULTS14 took from round 6 (0.23, 0.03, 0.57, 0.30) agree with these to two places.

### 3. What is usual at the 1,078 control sites

| Column | Median | 5th percentile | Under 0.6 | Under 0.5 | Under 0.4 |
|---|---|---|---|---|---|
| `raw_match_med` | 0.944 | 0.39 | 130 | 127 | 76 |
| `corr_match_med` | 0.998 | 0.447 | 129 | 116 | 19 |

- **Low sites are nearly the same set for both kinds of read.** All 129 control sites with corrected reads under 0.6 also have raw reads under 0.6. Between 0.5 and 0.9 lie 91 sites for raw reads but only 17 for corrected reads.
- **They are mostly round 13's emptied sites.** Of the 110 control sites where round 13's 60% rule removed over 90% of the raw q20 spanners, 105 have a raw `raw_match_med` under 0.6.
- **The other 5 are ordinary sites with one poor read.** Their usual figure is 0.80-0.95, and their best read matches at 0.04-0.55.
- **Read against what is usual, the best read is close at most controls.** Of the 965 control sites with a raw q20 read across them, the best read matches at a median 0.033 *above* usual there. It is more than 0.2 below usual at only 5 sites, against 2 of the 6 gaps above (chr4_h2 and chr8_h2).
- **At the gaps,** 8 of the 30 have a raw `raw_match_med` under 0.6, and 7 a corrected one.

**What this does not show.** These columns say whether a read matches as its neighbours do. They do not say which copy of a repeat it came from. That stays with D18 and `audit_joins.py`, as RESULTS14 says.
