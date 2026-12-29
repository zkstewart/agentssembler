# D18. Which read-derived joins survive raw reads?

**The decision and its audit need raw reads.** `edits/join_decisions.tsv` and [a fill made by hand](#a-fill-made-by-hand) also work without them: stage 14 then starts from `15_final/`.

Corrected reads remain first choice for fills, because single raw reads are noisy. Raw reads recover overlap closures that correction lost, and they audit joins.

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

- **`raw_spanq20` and `corr_spanq20` in `cmp.sites.tsv` count reads across a site at MAPQ 20 or more, and MAPQ does not make a read fit.** On 14Q044 one gap's only such read was a fold-back, with 674 matching bases over 26 kb. So the table gives two more figures for each kind of read, in matching bases per aligned base: `raw_spanq20_match` for the best read across the site, and `raw_match_med` for what is usual for reads around it. The report lists both for every gap with a raw read across it.
  - **Compare the two, never one with a fixed value.** minimap2 estimates the figure from seeds, and repeats have few: reads placed rightly in a satellite give 0.2-0.45, in unique sequence 0.5-0.97. A fixed cut at 0.6 (0.3.34 to 0.3.36) removed every such read, raw and corrected, from 110 of 14Q044's 1,078 control sites.
  - **How far under is unusual:** on 14Q044 the best raw read was more than 0.2 under the usual figure at 5 of 965 control sites, and at 2 of the 6 gaps with a read across them (0.03 against 0.82, the fold-back; 0.57 against 0.87).
  - **Read the raw figure beside the corrected one.** At one gap of 14Q044 raw reads usually match at 0.06 where corrected reads match at 0.99, the only one of 1,108 sites that far apart. Raw reads as a group fit badly there, so a best read above that says nothing.
  - **A read that matches as its neighbours do, inside a repeat, shows that the read lies in the repeat.** It does not show which copy, so it is not evidence that the two chains meet. `audit.tsv` tests the joins themselves, by alignment.
  - `raw_span` is every read. Rows with `ctl` are control sites every 500 kb, not junctions; those are in `13_scaffold/S.graph.junctions.tsv`.
- A raw-read fill is the consensus of the reads that agree (3 or more; the note column says how many), and still keeps some error (rates below). With 2 reads it is one read's sequence, and may keep over ten errors per kb. Say so for each.
- Low-quality raw reads can look like disagreement: at chr7_h1:11467902 two reads at 80% identity looked like an 83% conflict, and the fill was correct.
- Do not read pooled depth ratios: use medians per flank. Two arrays inflated the pooled figure from about 50% to 17-23% in my first report. Pooled spanner counts mislead too: on Busk, every q20 raw spanner at a gap (37) was at one array.
- **A join whose note says `trim removed N whole component(s)`** took out an overlap longer than the unitig at the gap edge. Reads across it cannot tell one overlap written twice from two copies of a repeat, so the fill asks the read depth, and takes the unitigs out only where the two sides hold up to 1.5 copies' reads (the note gives the figure). On soy123 five such joins read 0.81 to 1.19 and hold up. A sixth, chr20 36.36 Mb, reads 1.98: a trial without the check closed it, and raw reads then lay over it at 220x against 94 to 120x at the other five. Between about 1.3 and 1.5, look at the depth over the join yourself.
- Many spanners with disagreeing lengths mean an array, and they still confirm the adjacency. Say that, and leave the gap (Busk chr6_h2, 306 spanners, 8-14 kb of disagreement).
- `15_validate` writes `join_reads.tsv` for merged joins, which this audit does not cover. `no_q20` with many reads at low MAPQ is usually near-identical alleles: the read shows the join is possible, not which haplotype it belongs to.

**Correction behaviour to expect:** it loses and shortens reads near gaps, and it does not move reads between haplotypes. See "Read correction" in [RECORD](../RECORD.md).

**Edit:** `edits/join_decisions.tsv`: `scaffold, left_unitig, right_unitig, reason`, with unitig names without orientation, for every join to reverse or reject. It works on corrected joins as well as raw ones, and brings back what the join took out: whole unitigs, or an excised run with its gaps. Give the two unitigs that meet in the candidate. Then `run`.

## A fill made by hand

Stages 12 and 13 close gaps by rule. A manual fill is a hand edit: you propose it with its evidence, it is listed in the reports of stages 14 and 15, and you name it to the user at [D13](D13_user_decisions.md).

**When:** reads of this haplotype cross the gap and agree, and the rules left it open: too few of them agreed on one read's sequence (raw reads), or raw reads show that the two flanks meet or overlap.

**Never:**
- a gap in an array (`array_depth`), or a repeat whose length the reads do not show (`ambiguous_repeat`);
- where the reads differ in length: that is two haplotypes the flanks do not tell apart, or an array;
- from one read.

**How:**

```bash
python3 scripts/gap_consensus.py WORK chr5_h1 utg000549l utg000094la --out WORK/edits/fill_chr5 --reads corrected   # or raw, or both
cat WORK/edits/fill_chr5.txt                                       # the evidence and the verdict
cat WORK/edits/fill_chr5.fasta >> WORK/edits/manual_fills.fasta    # not there when the verdict is `none`
cat WORK/edits/fill_chr5.row.tsv >> WORK/edits/manual_fills.tsv    # then put your reason in front of the last column
```

Then `run`, or `reset 14_apply_joins` if stage 14 has run. A plain rerun keeps the fill.

- **`refused` is a result.** Leave the gap. Do not lower `--minReads` or `--minIdentity` to get past it.
- **Corrected reads first.** Use raw reads where fewer than 3 corrected ones agree. On 87 places cut out of five finished citrus builds and made again from real raw reads, a consensus kept 0.7 errors per kb with 3 or 4 reads that agree, 0.2 with 5 to 7 and 0.1 to 0.2 with more, against 1.6 in the one read a fill used to be made of; most are runs of one letter one base short. So raw reads need 5 that agree.
- **Read the lines on columns under 80% and on length.** One weak column in a run of one letter is ordinary. Several beside each other mean two versions.
- **`none`:** the flanks meet, or overlap by the `trimRight` in the row. Stage 14 checks that the stretch it cuts stands on the other flank too.
- **Stage 14 refuses the whole file if one row does not fit exactly**, and then leaves `15_final_raw/` as it was. The row's md5 covers the fill and up to 1,000 bp of each flank, so another sequence, a cut that moved and a unitig turned round are all refused. What to do depends on the message:
  - `md5 differs`: make the row again with `gap_consensus.py`. Do not edit the md5.
  - `joined already`, or `the fill rf_... stands between them already`: stage 12 or 13 has closed the gap since. Take the row out. To use your sequence instead, reopen the join in `edits/join_decisions.tsv` as well.
- To take a fill out again, delete its row and `reset 14_apply_joins`, also when it was the last row.
