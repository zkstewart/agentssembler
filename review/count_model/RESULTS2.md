# Count model on the real builds: second and third round

Run 2026-12-16 by Claude (Fable 5.2), the author of both scripts, on the builds that the HPC gate lists. The first round ([RESULTS.md](RESULTS.md)) was run by another agent, which can no longer be reached. Files were downloaded and everything ran on a 6 GB machine; nothing was written to the HPC or to any build.

Trying the second round's scripts on real builds showed more faults. They are fixed, so the figures below are for the scripts as they are now (the third round). **The same builds were used to find the faults and to measure the fixes**, so builds nobody has tried yet are the real test.

**Not available here:** 17Q015, WatsonsChoice and 292 are only on the first agent's computer. 13Q010 is triploid.

## Ordering

Neighbours that agree with the reference, with the same groups and links:

| Build | Hand-edited | hic_order.py | order_count.py, first round | Now |
|---|---|---|---|---|
| 14Q044 | 119 of 127 | 114 of 127 | 118 of 127 | **121 of 127** |
| irma | 172 of 183 | 163 of 186 | 166 of 184 | 167 of 184 |
| IP21 | 59 of 62 | 60 of 64 | 55 of 63 | 58 of 64 |
| IrPhSD_3252 | 166 of 166 | 160 of 166 | 165 of 166 | 165 of 166 |
| IrPhSD_3284 | 152 of 171 | 148 of 171 | 153 of 171 | **158 of 171** |
| IrPhSD_4153 | 158 of 162 | 155 of 162 | 155 of 162 | 155 of 162 |
| IrPhSD_4346 | 50 of 58 | 50 of 60 | 53 of 60 | 53 of 60 |
| HG002 v1 | 14 of 17 | 13 of 16 | 13 of 16 | 13 of 16 |
| HG002 v2 | 7,882 of 8,056 | 7,876 of 8,056 | 7,807 of 8,055 | **7,891 of 8,055** |

- Against `hic_order.py` it is better on six, equal on two (IrPhSD_4153, HG002 v1) and worse on one (IP21, by 2). The hand-edited orders are still better on irma, IP21, IrPhSD_3252, IrPhSD_4153 and HG002 v1.
- The reference only audits: a real rearrangement counts as a disagreement.
- minneola and soy123 have no reference positions in their files. minneola honours 151 links (150 in the build), soy123 the same 1,588.
- IP21 is the final build (`trial_ttt_workdir`), irma `trial_v1layout_workdir`, minneola `agentssembler_workdir_trial1`.

**Time** (4 threads, whole run of `order_count.py`): 10 to 17 s on the citrus builds, 20 s on HG002 v1, 65 s and 0.9 GB on HG002 v2, whose 402-chain group takes under 4 s. soy123 takes 247 s and 1.8 GB (222 s in the first round's version), most of it reading 51 million pairs. So trying the link choices is affordable.

### Faults found and fixed

| Fault | Where | Change |
|---|---|---|
| **A crash that looked like a hang.** A link whose only rival led to a chain too thin to be ordered was neither free nor competing, so the search could break it. The worker then stopped and the program waited for it for ever | minneola g06 | Thin chains that have links take part in the choice, and are set aside after it if they got none. A worker's error now stops the program with its message |
| A false link that skips a chain was taken for two true ones | minneola g13 | A set that honours fewer links is never taken |
| **Pairs no order could explain counted as proof.** Two chains carry copies of one sequence, and the reads of one place fell on both: chain0037 and chain0138 have 6,837 rescued pairs along a diagonal, which gave their junction a confidence of 3,473 | IP21 g16, irma g16, 14Q044 | Such patches are cut to what the best order would show, with a `pile_up` flag. That junction's confidence is now 34. `hic_order.py` places the two together as well |
| `link_left_out` still listed links that could never be used | minneola (28), HG002 v2 (162) | Those are listed only where Hi-C prefers them: 11 and 100 |

## Grouping

Against the adopted grouping, scored with `evaladopt.py`:

| Build | First round: sets, Mb in a wrong set | Now | Left out (Mb) | Other haplotype (Mb) |
|---|---|---|---|---|
| 14Q044 | 9/9, 0 | 9/9, 0 | 3.4 | 4.4 |
| irma | 9/9, 0.4 | 9/9, 0.4 | 9.4 | 12.4 |
| minneola | 8/9, 5.9 | 8/9, 5.3 | 18.7 | 7.6 |
| IP21 | 7/9, 4.4 | 7/9, 4.4 | 12.7 | 18.6 |
| IrPhSD_3252 | 9/9, 0 | 9/9, 0 | 16.1 | 3.3 |
| IrPhSD_3284 | 9/9, 1.5 | 9/9, 1.5 | 22.9 | 2.3 |
| IrPhSD_4153 | 9/9, 0 | 9/9, 0 | 2.1 | 0 |
| IrPhSD_4346 | 7/9, 28.3 | **9/9, 0.1** | 10.9 | 1.4 |
| HG002 v1 | 14/24, 779 | **all 24 chromosomes; 3.7** | 7.3 | 0 |
| HG002 v2 | 0/23 | **23/23, 2.2** | 202 | 73 |

- **HG002 v1 is scored 22/24 with 66.2 Mb in a wrong set.** 62.4 Mb of that is the Y. That build's adopted files give X and Y a set each; this script makes them two haplotypes of one set, as HG002 v2's adopted files do. The groups are the same.
- `hic_group.py` was not run again. By the first round's table it is still better on minneola and IrPhSD_3284 (0 Mb in a wrong set on both).
- **Of the larger chains still in a wrong set, one carries no warning:** IP21 chain0043 (4.4 Mb, margins 11.5 and 6.2). The others do. minneola makes ten sets: chain0066 and chain0067 (2.7 Mb) are held to c6 by a score of 3. IrPhSD_3284 chain0052 (1.5 Mb) is held to c0 by 7.

### Faults found and fixed

| Fault | Where | Change |
|---|---|---|
| A short allele match switched off all Hi-C between two chains | HG002 v1 | Only a match worth `--minMargin` does |
| Where homologs show no more contact than other chromosomes, they were fitted as if they did | HG002 v1 | In the refit, contact between homologs is optional |
| The refit stopped trying too soon | HG002 v1 | It goes on until two floors in turn reach the chromosome number, or the floors run out |
| Long and short allele matches weighed the same | IrPhSD_4346 | Weight rises with length over 1 Mb |
| **X and Y in one group.** They align over their shared ends only, and a set with few alleles was made one haplotype | both HG002 builds | One haplotype only where Hi-C holds the halves together. Otherwise they stay two, with a warning |
| A whole Y was treated as a satellite chain | HG002 v1 | Not with 5 Mb or more of unrepeated sequence (`--maxUnique`) |
| **Nothing said when two well-phased halves are not phased to each other** | irma, IP21, IMR90 | New `turn_margin` column, `# weakest phase` lines and a D06 warning |

### Haplotypes that differ from the adopted build

Each chain can have a high margin while a whole block could be turned over for almost nothing. In 11 groupings with known haplotypes (public human Hi-C), 231 of the 332 Mb with a `turn_margin` under 3 were on the wrong haplotype, and none of the 43,000 Mb above it.

- **irma, 12.4 Mb:** 10.7 Mb of it is chain0035 and chain0040, two alleles that changed places together, at a turn margin of 9.8. The alleles fit both ways equally well, so only Hi-C decides. The first round's version had them the adopted way (2.6 Mb different in all), so this may be a step back.
- **IP21, 18.6 Mb:** all chain0009, at 7.7. By the alleles the new place is the better one (2.3 Mb of them on its own haplotype, 4.2 Mb in the adopted build). But IP21 has true third copies on chr5, which its curators documented, so this is not settled.
- **14Q044, IrPhSD_3252:** chains under 1.5 Mb at 0.8 to 5.4: not known.
- **HG002 v2, 73 Mb:** 13 Mb is in c15, where the larger chains align to their own haplotype in the adopted build and to the other one here, so there the new grouping looks right. The rest was not examined.

### Alleles inside one group (question 5 of the hand-over)

| Build | First round (Mb) | Now | Adopted |
|---|---|---|---|
| 14Q044 | 9.8 | 7.9 | 7.0 |
| irma | 4.0 | 1.1 | 1.1 |
| minneola | 6.4 | 0.7 | 0.2 |
| IP21 | 7.8 | 3.3 | 4.6 |
| IrPhSD_3252 | 1.4 | 0.2 | 0.3 |
| IrPhSD_3284 | 6.9 | 4.2 | 6.7 |
| IrPhSD_4153 | 2.0 | 1.0 | 1.0 |
| IrPhSD_4346 | 3.7 | 0.9 | 0.7 |
| HG002 v1 | 6.9 | 3.5 | 2.3 |
| HG002 v2 | 2,621 | 37.3 | 49.6 |

- **Cause:** mostly small chains that the adopted builds leave out and the first version placed. On the first nine builds the `own_allele` rule leaves out 205 chains, 0.30 Mb at most, and the adopted builds left out 184 of them too. Of those 205, most align only to the haplotype they would be put on, which is what a duplicate does.
- **What stays inside is mostly in the adopted builds too:** the largest pairs on 14Q044, IrPhSD_3284 and IrPhSD_4153 are in one group there as well.
- **On HG002 v2 the rule may go too far:** 572 chains, up to 1.34 Mb, 133 of which (25.9 Mb) the adopted build places.

## Still open

1. **17Q015 trial4, WatsonsChoice (both) and 292:** ordering and grouping have not been run since the first round. Of the five competing-link misses found there, only 14Q044 g15 could be tried again, and it now has the build's order there.
2. **soy123 has 244 `link_against_hic` flags of 1,588 links.** Those looked at show about a fifth of the expected pairs. Perhaps its chains end in repeats; it was not checked against reads. Too many to read one by one.
3. **No build has been taken through the later stages with these groups and orders**, so nothing here shows that a finished assembly is better.
4. Noisy flat libraries and 6-chromosome K562 fail as before ([HANDOVER](HANDOVER.md)).
