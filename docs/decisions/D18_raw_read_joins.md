# D18. Which read-derived joins survive raw reads?

**Only with raw reads.** Corrected reads remain first choice for fills, because single raw reads are too noisy to compare. Raw reads recover overlap closures that correction lost, and they audit joins.

**Read:** `17_raw_reads/audit.tsv` (one row per join with a suggestion), `cmp.by_length.tsv`, `cmp.by_q.tsv`, `cmp.sites.tsv`, and `reports/13_rawreads.md`.

**The suggestion is a prompt, not a verdict. Each flag means:**

| Flag | Test | What it catches |
|---|---|---|
| `under_2_clean_q20_reads` | Reads through at MAPQ >= 20 with no indel over 50 bp | Unsupported joins. Use judgement with shared flanks, where MAPQ is low for good reason |
| `array_depth` | Alignment depth within 20 kb is over 4 x haplotype | A tandem array. Anchors inside it pass MAPQ and agreement but say nothing about its length. **Reopen.** WatsonsChoice chr8_h1:15705206 and chr8_h2:14176965 (alignment depth 3,504 and 2,884 against a haplotype depth of 28), both accepted by the corrected fill, in both builds |
| `trim_has_no_copy_in_kept_flank` | The trimmed sequence has a copy of at least 99% identity over at least 90% of its length in the kept flank | A trim that discards real sequence. WatsonsChoice chr8_h2:5743770 (96.6%, in both builds: a 31.7 kb trim in a tandem repeat of about 16 kb units). **Reject.** The audit aligns trims under 300 bp with `-x sr` (`--shortTrim`), since `asm20` cannot seed so short a query and reported no copy: the WatsonsChoice rebuild's chr2_h2:35126979 trimmed 150 bp, trim cover 0.0 with asm20, and 150 of 150 bp at MAPQ 60 with `-x sr`, with 21 clean q20 reads through the join; kept. Check by aligning the trim to the flank's end yourself (`minimap2 -x asm20 -c`, or `-x sr` under 300 bp): a 13Q010 join was first rejected on "12.9 of 29.7 kb at 89.8%", when the whole trim aligns at 99.3% and 10 clean q20 reads cross the join. The 0.3.7 rebuild's audit passed it (chr2_h2:25630988, trim cover 1.0 at 99.05%) |
| `length_ratio_off` | Read/target length within 2% of 1 | Collapse or a kept duplication |
| `reads_break_here` | Many reads stop aligning at the join | A bad join |
| `low_identity_at_join` | Identity at the join under 95% | Wrong sequence, or low-quality reads. Compare with `id_flank` |

**Also check:**

- **`trim_kept_on`: a trim flagged as having no copy can be the other haplotype's arm.** At the edge of a D04 inside cut the cut is placed to one window, so the shared piece can hold a little of the other haplotype. Trimmed from this scaffold, that matches the kept flank under 99%, and the flag fires. The column names the scaffolds that still hold the same bases of the same unitig, and the report says so when the homolog is one. On IrPhSD_3252 a 7.1 kb trim matched at 86%, was whole on chr05_h2, and three agents kept the join. With `.` no scaffold holds the bases: both array trims with this flag in the saved builds (WatsonsChoice chr8_h2:5743770, minneola chr08_h2:11597761) read so, and the reject rule stands. The same bases on the homolog are a reason to look, not to keep: a shared chain is on both haplotypes in any case.
- **`through_q20_clean` can count both haplotypes.** It looks 2 kb each way. `clean_far_left` and `clean_far_right` count the clean reads with an indel over 50 bp further off. At most joins they are under a tenth of the clean reads. Beside a shared chain they can be half (56 and 49 of 120 at the join above, where an agent told 53 reads of h1 from 51 of h2): the other haplotype's reads cross it too, and the count does not support this haplotype alone. In an array they are high as well.
- **`raw_spanq20` and `corr_spanq20` in `cmp.sites.tsv` count reads across a site at MAPQ 20 or more, and MAPQ does not make a read fit.** On 14Q044 one gap's only such read was a fold-back, with 674 matching bases over 26 kb. So the table gives two more figures for each kind of read, in matching bases per aligned base: `raw_spanq20_match` for the best read across the site, and `raw_match_med` for what is usual for reads around it. The report lists both for every gap with a raw read across it.
  - **Compare the two, never one with a fixed value.** minimap2 estimates the figure from seeds, and repeats have few: reads placed rightly in a satellite give 0.2-0.45, in unique sequence 0.5-0.97. A fixed cut at 0.6 (0.3.34 to 0.3.36) removed every such read, raw and corrected, from 110 of 14Q044's 1,078 control sites.
  - **How far under is unusual:** on 14Q044 the best raw read was more than 0.2 under the usual figure at 5 of 965 control sites, and at 2 of the 6 gaps with a read across them (0.03 against 0.82, the fold-back; 0.57 against 0.87).
  - **Read the raw figure beside the corrected one.** At one gap of 14Q044 raw reads usually match at 0.06 where corrected reads match at 0.99, the only one of 1,108 sites that far apart. Raw reads as a group fit badly there, so a best read above that says nothing.
  - **A read that matches as its neighbours do, inside a repeat, shows that the read lies in the repeat.** It does not show which copy, so it is not evidence that the two chains meet. `audit.tsv` tests the joins themselves, by alignment.
  - `raw_span` is every read. Rows with `ctl` are control sites every 500 kb, not junctions; those are in `13_scaffold/S.graph.junctions.tsv`.
- A raw-read fill keeps about 1% error, with no polishing here. Say so for each.
- Low-quality raw reads can look like disagreement: at chr7_h1:11467902 two reads at 80% identity looked like an 83% conflict, and the fill was correct.
- Do not read pooled depth ratios: use medians per flank. Two arrays inflated the pooled figure from about 50% to 17-23% in my first report. Pooled spanner counts mislead too: on Busk, every q20 raw spanner at a gap (37) was at one array.
- **A join whose note says `trim removed N whole component(s)`** took out an overlap longer than the unitig at the gap edge. Reads across it cannot tell one overlap written twice from two copies of a repeat, so the fill asks the read depth, and takes the unitigs out only where the two sides hold up to 1.5 copies' reads (the note gives the figure). On soy123 five such joins read 0.81 to 1.19 and hold up. A sixth, chr20 36.36 Mb, reads 1.98: a trial without the check closed it, and raw reads then lay over it at 220x against 94 to 120x at the other five. Between about 1.3 and 1.5, look at the depth over the join yourself.
- Many spanners with disagreeing lengths mean an array, and they still confirm the adjacency. Say that, and leave the gap (Busk chr6_h2, 306 spanners, 8-14 kb of disagreement).
- `15_validate` writes `join_reads.tsv` for merged joins, which this audit does not cover. `no_q20` with many reads at low MAPQ is usually near-identical alleles: the read shows the join is possible, not which haplotype it belongs to.

**Correction behaviour to expect:** it loses and shortens reads near gaps, and it does not move reads between haplotypes. See "Read correction" in [RECORD](../RECORD.md).

**Edit:** `edits/join_decisions.tsv`: `scaffold, left_unitig, right_unitig, reason`, with unitig names without orientation, for every join to reverse or reject. It works on corrected joins as well as raw ones, and brings back what the join took out: whole unitigs, or an excised run with its gaps. Give the two unitigs that meet in the candidate. Then `run`.
