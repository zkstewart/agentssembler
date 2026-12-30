# D15. Which arm goes where?

**Only for `collapsed: true`.** `assign_arms2.py` chooses arms jointly with depth targets and labels what settled each one (`12_shared/arm_report.tsv`):

| Label | Meaning |
|---|---|
| `only` | One candidate path |
| `coverage` | Every other path scores lower, alone and with a change at one other junction |
| `supported` | Some alternatives tie, and reads and Hi-C exceed each by the ratio |
| `arbitrary` | Some alternative scores the same and nothing separates them |
| `edit` | You named it in `edits/arms.tsv` (below) |

**An arm few reads carry does not count.** The score is the length of the arms used, so the longest arm would win though next to no read goes through it. An arm under 0.36 x haplotype depth outside its overlaps (the bound for a real allele) weighs nothing where another arm of the same place reaches that depth (`thin` in `12_shared/arm_usage.tsv`). On 12 builds with 4,654 junctions this changed 11 arms, each to one with 2.6 times the depth or more, and at 10 of the 11 to one with more reads through its seams (at the other 46 against 42). At 24 more junctions the arm stayed and the label became `coverage`, so the raw-read test of `arbitrary` arms leaves them out. The bound is a line, not a scale: the report gives the depth of each thin arm, and one just under it deserves a look. A satellite arm (half or more repeated words) keeps its weight, because correction loses reads there. **In a sample that is a mixture of cells** the arm of a small minority is thin in this sense, and the majority's is taken: at a share of 20% it reads about 0.2 x. If you want the other, name it.

**Most arm phase is unknowable.** On the first WatsonsChoice build 102 of 139 bridge junctions were arbitrary. On the 0.3.10 rebuild, with the Hi-C allele rescue placing many of those arms as chains, 17 of 123 were arbitrary. Exchanging arms between haplotypes scores the same. Both alleles are present, but which haplotype holds which is not known. **Report it; do not paper over it.** An earlier test changing one junction at a time made most of them look decided; only paired swaps show this.

**An arbitrary choice is repeatable, not right.** Among solutions with the same score, observations choose only when they decide (`--ratio`, `--minObs`); otherwise the first path by unitig names wins. Where two solutions have the same reads, as when homolog junctions swap arms, the reads cancel and Hi-C alone is compared, for the choice and its label alike. On 292 the old rule followed small count differences, so a `reset 06_evidence --remap` (new read mapping, renumbered connectors) moved two arms to the other haplotype with no new evidence. Compare arbitrary arms between builds by unitig, not by chain name.

**With `settings.raw_phase_early`, the same test runs at stage 10, on the pre-build** (`12_shared/phase_reads.pre.tsv`), so a `conflict` can be looked at here, before the build, rather than at D18. It costs a raw-read mapping (about 2.5 h on 292), so it is off by default; turn it on when an earlier build of the sample had conflicting arms, or when many arms are arbitrary.

**After raw reads, some of these are no longer unknown.** `17_raw_reads/phase_reads.tsv` counts reads linking an arm to specific sequence, on its own scaffold (`cis`) and on the homolog (`trans`). Report `confirmed` separately from `arbitrary`. On WatsonsChoice reads spoke at 28 of 102 arbitrary junctions (0.3.10 rebuild: 4 confirmed, 1 mixed, 3 thin and 9 with no reads, of 17), and on the first Busk build at 16 of 32, so most stay unknown: specific sequence is typically hundreds of kb from the arm. The 2026 Busk rebuild had fewer, 18, and raw reads confirmed 16 (1 thin, 1 with no reads). A `conflict` is a prompt to look. **No arm has been swapped on this evidence,** and no route for doing so has been built.

**How `trans` is counted.** A read counts only if one molecule can give both alignments: they cover different parts of the read, and the second lies just beyond the homologous arm, on the right side and strand, within the read's length. `homolog_arm` is where that arm is. It comes from the nearest unitig both scaffolds hold, beside the arm or in it; `.` means there is none within 2 Mb, and then the reads must agree with each other on one place. Up to 0.3.42 every read with an alignment on each haplotype counted, which made all 67 conflicts of 13 saved builds; a conflict in a table that has no `trans_unfit` column is to be made again before it is looked at.

- *Real switches are found:* the two arms of 13 pairs were exchanged on purpose in the tables and mappings of 6 finished builds, and all 26 came out as `conflict`. Where only the sequence on one side of the arm was exchanged, 28 arms gave 24 `conflict` and 4 `mixed`, the class for reads that hold the arm on one side and leave it on the other. None was `confirmed`. These arms were chosen because reads reach specific sequence there; most arms have none in reach and stay `no_reads`, right or wrong.
- *`trans_unfit`* counts the reads that fail. Chimeric reads and repeats give 0 to 15 an arm on 20 saved builds, and those say nothing. **Many more can be a real switch:** if the haplotypes differ in length between the arm and the unitig it was found from, `homolog_arm` is in the wrong place and good reads fail. The report names arms with 20 or more. Look at where those reads go: if they agree on one place, treat the arm as a `conflict`, whatever its class.

**Hi-C cannot help here.** On the first Busk build 99.6% of Hi-C records on arm chains are exact ties between copies, with only 293 of 3.17 M showing any margin, so no filter or competitive mapping can recover them. Connectors have no Hi-C pairs at all, because they are restored after Hi-C mapping.

**Two checks:**

- A near-2x chain with a real alternative is the larger of two alleles, not one chain used twice. WatsonsChoice chain0398 and chain0564 (first build) are the example (`--minAllele`, `--maxPair`).
- A 1x chain on a path that is the only route through 2x flanks may legitimately be used twice. Say so. I first called such reuse legitimate without testing it, and ten were not clearly 2x: use `scripts/review/reused_depth.py` and `scripts/review/siblings.py`. Where a reused arm's likely allele is unplaced and reachable from the same hub, `12_shared/chain_forks.tsv` lists it as `LOST`: a chain ran through the fork. Settle it in D16's tangle check ([TANGLES](../TANGLES.md)).

**To choose an arm yourself,** add a row to `edits/arms.tsv`: `end_a`, `end_b`, `path`, `reason`, the first three as `12_shared/arm_report.tsv` writes them, or with `utg:` names, which survive renumbering. A shared chain may go without its copy name (`chain7+` for `chain7.g03+`) where that fits one junction only; otherwise stage 10 stops and lists the names. The path must be one of the junction's candidates (`12_shared/graph.bridges.tsv`); the rest is solved around it. Then `reset 10_arms_tails`. Good reasons are reads through both seams, or a depth that the table gets wrong.

**Usually no edit is needed.** To record the outcome: `--reason "x only, y coverage, z supported, w arbitrary; reused arms checked."`
