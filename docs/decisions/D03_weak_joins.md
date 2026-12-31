# D03. Which weak joins are real?

**Read:** `07_chains2/joins.verify.tsv`, `07_chains2/ont_vs_chains.paf.gz.log` and the stage report. Check first that the self-alignment finished (`06_chains/chains_self.paf.gz.log`): an incomplete `chains_self.paf.gz` undermines round 2.

**The rule, applied automatically:** fewer than 3 spanning reads breaks the join. It removed 1 of 1,033 joins on one build.

**Decide:** look at joins under 10 reads, for their MAPQ >= 20 count and local depth.

**Limit:** this rule missed the worst join on that build, which had 8 reads, all at MAPQ 0 (see [D04](D04_chimeric_chains.md)). Read count alone is not enough. You are not expected to find every chimera here: D04 tests them another way.

**Joins that change haplotype.** From ploidy 2, `07_chains2/joins.phase.tsv` says for every join whether it keeps to one haplotype. The question is separate from read support: a join from one haplotype to the other is made of real sequence, so reads span it well. `verdict`:

- `phased`: the overlap differs from the other haplotype at 3 or more sites at least 1 kb apart, so the graph could only join the right two. None of the 597 such joins with trio truth on human_v2 was wrong, nor any of the 584 that Hi-C can judge on 11 citrus builds.
- `same_reads_at`: other `reads_switch` joins of the chain where most of the same reads switch. The rows are then one finding: the reads run over both joins, and the change lies somewhere between their outer sites.
- `reads_keep`, `reads_switch`: the overlap is the same in both haplotypes, and 3 or more single reads reach a differing site on both sides of it. They show whether the chain stays on its haplotype. **`reads_switch` breaks the join by rule**, listed in the stage report. On human_v2 all 31 with trio truth were real changes, and none of the 16 `reads_keep` was. Above ploidy 2 it has met two on one triploid, one exchange with 4 of 4 reads switching, and both looked right: look at each one there, and keep it with a `keep` row (below) if reads or the graph say so.
- `dropped_` columns: for `no_allele`, the same test against unitigs dropped as redundant, since the other haplotype may be among them. No verdict rests on them. `unphased` there is no finding, because a dropped unitig is often a copy of this haplotype. On 292 a dropped one covers 57 of 71 such joins; 4 read `phased` against it, and no read could settle any of the rest.
- `unphased`, `weak` (1 or 2 sites), `no_allele` (no other haplotype to compare): open. On human_v2, 109 of the 184 joins whose overlap has no site were wrong. Do nothing here: stage 05 tests them for [D04](D04_chimeric_chains.md#also-at-d04-joins-that-change-haplotype).

A broken join is not lost: the graph link between the two ends stays, and the later stages can use it if grouping puts them together after all.

**Long overlaps are barely tested by reads.** A read must cover the join to count, but where two chains overlap by more than read length (median 66 kb on Busk, 28 of 288 over 100 kb), reads confirm the sequence inside the overlap, not that the chains connect. Look at dovetail joins over about 30 kb: do any reads run from unique sequence on one side into unique sequence on the other, and do flanks have sensible depth? `07_chains2/chains.contained.tsv` lists unitigs wholly inside such an overlap.

**Joins inside ribosomal DNA.** `07_chains2/joins.rdna.tsv` lists the joins with 45S genes on both sides within 100 kb. `own` means the assembly graph does not have the link: stage 04 made it from an alignment, and an alignment there fits any copy of the array, on any chromosome with one. The report raises an alarm where no unique read crosses either. That named 3 joins over 15 builds: one joined two chromosomes, and the other two could not be tested, for want of Hi-C on one side. Break such a join unless something outside the array holds it: the ends stay free, and D09 names them as one array's ends if they are. The gene motifs are those of plants.

**Edit:** add lines to `edits/join_breaks.txt`, in the form `<unitig>+ <unitig>-<TAB>reason`, then `reset 04_chains`. To hold a join that the rule breaks, write `keep <unitig>+ <unitig>-<TAB>reason`. Both ends are named as `08_final_chains/breaks.txt` has them: `left` as in the tables, `right` with its sign turned. A row that does not name two ends stops the stage. Stage 05 still tests a join kept against its reads (`kept` in `10_groups/phase_breaks.d04.tsv`), and proposes it at D04 only if Hi-C shows the change. A break that you are unsure of can stand: stage 08 finds the graph link between the two ends again if grouping puts them together.
