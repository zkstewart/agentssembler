# Round 30. Competitive read mapping of three reciprocal phase switches

**Prioritize `chain001035` and `chain001047` for paired phase review.** Their two proposed connections have the strongest molecular evidence for local phase. For `chain000413` and `chain000452`, the graph, Hi-C and older trio-labelled sequence still point to the first cuts, but six of the nine read preferences have a margin of only one edit. No read in this assay establishes continuity beyond both outer overlaps on any path. The count model keeps all three pairs under review. There were no automatic breaks, acceptance changes or adopted build edits.

## Results on the actual molecules

The PBS job extracted all 9,256 requested read names from the human_v2 R10.4.1 duplex FASTQ. That is 250,501,856 bases with a longest read of 114,300 bp. A separate job checked the control sequences and a competitive mapping job aligned the same reads against the original and proposed joins together. Only aggregate results were retrieved. The analysis used the positions flagged in [round 29](RESULTS29.md), which had already been investigated with a second assembly of the same sample.

The table counts [inner links on the reads](results/round30/actual.links.tsv). Each row goes from the left piece of one chain to the right piece of another. The numbers abbreviate chain IDs. For example, 413 → 452 means `chain000413` left and `chain000452` right. Diagonal rows are the current paths. A read can match multiple paths in the first three columns of counts. The stable column requires an exclusive marker link and continuous support in every competitive panel.

| Path | At least one 31-mer on each side | At least one of each size per side | Two separated words of each size per side | Stable | Stable with MAPQ ≥20 |
|---|---:|---:|---:|---:|---:|
| 413 → 413 | 1 | 0 | 0 | 0 | 0 |
| 452 → 452 | 2 | 0 | 0 | 0 | 0 |
| 413 → 452 | 1 | 1 | 0 | 0 | 0 |
| 452 → 413 | 5 | 0 | 0 | 0 | 0 |
| 563 → 563 | 1 | 0 | 0 | 0 | 0 |
| 574 → 574 | 0 | 0 | 0 | 0 | 0 |
| 563 → 574 | 5 | 5 | 1 | 0 | 0 |
| 574 → 563 | 0 | 0 | 0 | 0 | 0 |
| 1035 → 1035 | 0 | 0 | 0 | 0 | 0 |
| 1047 → 1047 | 2 | 0 | 0 | 0 | 0 |
| 1035 → 1047 | 9 | 9 | 6 | 6 | 1 |
| 1047 → 1035 | 24 | 24 | 19 | 16 | 0 |

### 413 and 452

Each of the four paths has 16 [continuous inner spans](results/round30/actual.summary.tsv) across the three panels. None has a MAPQ 20 primary span stable across the panels. On 452 → 413 two molecules carry separated 31-mers on both sides, but neither can be confirmed at 21 bases. One molecule links 413 → 452 at both sizes with the weaker one-word test. The current paths also attract individual 31-mer links.

The strict outer marker test requires at least 97,527 bp for 413 → 452 and 109,235 bp for 452 → 413 assuming error-free, ungapped reads. Among all 9,256 candidates just seven and one, respectively, are that long, before checking where they start. Even the inner test needs 78,214 bp in the 452 → 413 direction. The nearest unique 21-mer on the left of 452 is nearly 70 kb from the cut. A shorter word is more likely to recur elsewhere in the assembly. Failure at that size is weak evidence against the longer-word links.

Keep 1,665,689 and 1,631,906 as the leading candidate boundaries on these two chains. Obtain longer molecules phased on both arms or independent parental markers before deciding the two breaks together. The two marker sizes here use the same reads and assembly.

### 563 and 574

Six reads span each inner path continuously across all panels. Five support 563 → 574 at one word of each size per arm. The single read passing the two-word test also has a competing marker link. The reciprocal 574 → 563 has none even at the one-word level. The unresolved `chain000563b` placement and overlap with `chain004377` from round 29 still require copy-number review.

### 1035 and 1047

The direct read scan yields six and nineteen links with two separated words of each size in the two alternative directions. Two of the nineteen also support a competitor at the one-word level. Of the remaining seventeen, sixteen survive the alignment and continuity check in all three panels. Neither original join has a two-word link. This adds local phase evidence beyond the nearby 6 kb deletion seen in round 29. The inner interval itself is only 4,074 bp. The outer intervals for the two alternative paths are 83,110 and 78,497 bp before adding anchors. The inner links alone cannot determine the complete connector sequence.

### What the negative results mean

Across all three panels there are zero outer spans even before the marker and MAPQ checks. No amount of threshold tuning can turn the observed inner spans into reads anchored beyond the entire connector. A lack of outer evidence also affects the current paths. Inspect all four competitors together. Exact reads can have low mapping quality when homologues and different paths reuse sequence. On 413 and 452, even the long control reads correctly identified by markers fail the requirement for high MAPQ under all three overlap choices. Keep MAPQ visible and check positive controls before interpreting its absence.

## Which path fits the same read best?

The [four-way comparison](results/round30/competition.tsv) takes the union of inner spans for each pair. Require one qualifying alignment per path and identical query length, start, end and strand across all four paths in all three panels. For a unique winner require a continuous best alignment and strictly fewer edits (`NM`) than every other path, with the same winner in each panel. Keep gapped competitors in this comparison. The margin is the smallest difference to the runner-up across panels. Each path can win or lose by a single base, irrespective of its marker count. This comparison and marker linkage reuse the same reads.

| Pair A and B | Reads considered | A → B best | B → A best | Original best | Tie | Winner changes | Incomplete | Minimum margin among consistent wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 413 and 452 | 16 | 5 | 4 | 0 | 7 | 0 | 0 | 1 |
| 563 and 574 | 6 | 3 | 2 | 0 | 0 | 1 | 0 | 1 |
| 1035 and 1047 | 29 | 5 | 22 | 0 | 0 | 0 | 2 | 2 |

**413 and 452.** The nine wins for the proposed paths all persist across the three panels. Six win by one edit, two by two edits and one by three. The other seven reads each tie between paths sharing an arm. A read can distinguish one arm by dozens of edits and give no information about which other arm follows it. The four-way comparison explains why counting nominal spans as votes for the assembled join would give the wrong impression. This comparison includes all 16 inner spans in the new remap. Round 29 could compare only 15 intervals against the archived connector mappings.

**563 and 574.** All five consistent wins have a minimum margin of one edit. The sixth read prefers 563 → 574 by one edit with upstream or connector sequence but prefers 563 → 563 by one edit with downstream sequence. Changing how an overlap is trimmed can change the apparent phase.

**1035 and 1047.** All 27 comparable reads prefer the proposed paths. The smallest margins are two edits in the 1035 → 1047 direction and three in the reverse direction. A large deletion can distinguish one arm but a path must also beat the competitor sharing that arm. The marker and edit counts use different inclusion criteria. Do not infer that every read in one table is also in the other.

In `competition.tsv`, each comma-separated vector gives the extra edits over the best path in the order AA, AB, BA, BB. The `all` rows report all three vectors in upstream, downstream, connector order, separated by slashes. `incomplete` includes missing or duplicated alignments and inconsistent query intervals. `changes` means the best path or tied set changes. The counts are descriptive for three selected diploid cases. They do not calibrate an automatic confidence threshold.

## Competitive mapping

The six flagged chains and six unused connector unitigs define the cohort. Taking both flanking unitigs of each cut gives 18 unitigs in total. Recruit a read if **any** saved alignment touches any of those 18 targets in `02_ont_map` or any of the six intact chains in `11_ont_chains`. Include secondaries where available. Use the union of names without inspecting the preferred phase. This avoids requiring a primary mapping to the alternative, which conditioned the [round 29](RESULTS29.md) comparison. Reads absent from both sets of saved alignments are missed.

For each intact chain, reconstruct 110 kb on both sides of its cut from the oriented raw unitigs, requiring byte identity with the corresponding stage 06 sequence. For each alternative, restore the right overlap and apply the two terminal graph overlaps from [round 29](results/round29/routes.tsv). The right arm's origins differ between paths. Account for that shift when projecting every marker and counting aligned bases. Reconstruct all 12 paths together three times. The first version assigns overlaps to the upstream sequence, the second to the downstream sequence and the third preserves the entire connector between trimmed flanks. The third uses the original upstream spelling for direct joins. Each panel checks the same six switches with different choices of sequence in shared intervals.

Run minimap2 2.29 with `-x lr:hq -c --eqx --secondary=yes -N 20 -p 0.3` on each panel separately. The competitors are the 12 paths, including both haplotypes of the other pairs. MAPQ is local to that panel. It cannot establish genome-wide uniqueness. A single read can align to several paths.

### What constitutes a link?

* **Inner** excludes the part of each arm that could come from either terminal unitig. For each arm exclude the larger of the direct overlap and the intersection of the two connector overlaps. This tests which arms share a molecule. Markers can still lie inside the connector.
* **Outer** goes beyond the entire terminal graph overlaps. On each arm exclude the larger of the direct and alternative terminal overlaps. Use the same eligible arm bases on both paths. This is the stronger test for physical continuity.
* **Aligned** requires at least 2,000 aligned bases on each side in a single alignment, counting matches and substitutions. **Continuous** also excludes any insertion or deletion of at least 2,000 bases anywhere in that alignment. These tests alone do not separate homologues.
* **Markers** are exact canonical 31-mers and 21-mers occurring once in the entire unsplit human_v2 stage 06 chain FASTA. No other assembly or parental label enters this test. Use all words in the 12 flanks at each size. Only count whole words outside the excluded intervals. Overlapping words can report the same variant, so count a second word only if the starts are at least 100 bases apart. This spacing rule is a diagnostic choice. It does not guarantee independent variants.
* **Direct scan** searches both strands of every recruited molecule without using the alignments. The endmost marker hits on each arm must occur in the correct order. Their projected offsets must agree within 2 kb across the two arms. For the two-word test, require separation in both target and query coordinates. `exclusive` requires two words per arm at each size on the same read and no other path with even one per arm at either size.
* **Stable** additionally requires that same read to span continuously with two separated markers at each size on both arms in a single alignment to that path under every overlap convention. Secondary alignments are eligible because the separate word test already checks competing paths. `stable_q20` also requires an unambiguous primary alignment at MAPQ 20–254 under all three conventions. These are overlapping subsets of reads. Never add the rows for the three panels, the two marker sizes or the two distances.

The [length calculation](results/round30/reach.tsv) gives the shortest error-free interval containing both 2 kb anchors and the nearest qualifying marker pairs for both sizes. `long_enough` includes reads from all six chains regardless of position. It measures the opportunity to obtain evidence. Indels, repeats, sparse variants, alignment failure and the read's actual starting point affect whether evidence is observed.

### Controls

[Positive controls](results/round30/control.links.tsv) consist of one exact molecule in each orientation at 30, 50, 70, 100 and 150 kb, centered on the outer interval of each upstream path. All 24 of the 150 kb controls must support the correct path at both distances under every spelling. A control supporting a different path at both word sizes even at the one-word level fails the run. Controls test coordinates, orientation and marker discrimination on the supplied sequences. They cannot assess sequencing error, missing copies or biological correctness. The [control alignment counts](results/round30/control.summary.tsv) include secondary alignments.

## Reproduction

From the repository root use `WORK` for the matching human_v2 adopted layout, `OUT` for a fresh absolute path, `UNITIGS` for the hifiasm primary unitig FASTA and `READS` for the R10.4.1 duplex FASTQ.gz. The marker step needs an indexed chain FASTA and a C++17 compiler. The extraction step needs pigz and seqkit. On the cluster, run extraction and mapping in PBS with the inputs read-only. Only aggregate tables need to leave the project. When preparing positions locally, transfer the `inputs` directory and scripts to the project and set the paths in the job accordingly.

~~~bash
set -euo pipefail
V=review/count_model/results/round30
python3 "$V/test_round30.py"
bash "$V/prepare.sh" "$WORK" "$OUT"
bash "$V/recruit.sh" "$WORK" "$UNITIGS" "$READS" "$OUT/inputs" "$OUT/reads"
cd "$V"
bash run.sh "$OUT/inputs" "$WORK/12_broken/chains.fasta" "$OUT/reads/units.fa" "$OUT/reads/reads.fa" "$OUT/run"
python3 -c 'from targets import fasta; import sys; print(*(len(s) for _, s in fasta(sys.argv[1])), sep="\n")' "$OUT/reads/reads.fa" |
    python3 reach.py "$OUT/inputs" "$OUT/run/targets" > "$OUT/reach.tsv"
for sample in control actual; do
    for name in summary links; do cmp "$sample.$name.tsv" "$OUT/run/$sample/$name.tsv"; done
done
cmp joins.tsv "$OUT/run/targets/joins.tsv"
cmp reach.tsv "$OUT/reach.tsv"
python3 compare.py "$OUT/run/targets" "$OUT/run/actual" | cmp competition.tsv -
~~~

`run.sh` accepts `-` instead of a reads file to run only the controls. These scripts reproduce the selected human_v2 pairs. They assume opposite-side paths with intersecting overlaps and sufficiently long terminal unitigs. They do not write decisions, replace stage 08 or validate performance in other builds.
