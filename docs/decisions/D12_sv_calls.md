# D12. Is an SV candidate real?

**A claim about biology must survive a direct test before it is written down.** I made two false inversion claims on one genome, and one reached a curation file.

**Candidates:** `16_validate/sv_candidates.tsv` (reference), `16_validate/sv/inv/merged.tsv` (homologs: inverted blocks of 400 kb aligned or more). `sv/inv/small.tsv` lists those of 100 to 400 kb, which stage 15 does not test: 3 to 25 on a build. Take one from there only for a reason, such as reads or a gene, and test it before you call it. They are a list to test, not findings. In the reference table, `note` marks rows that look like a repeat in the reference rather than a rearrangement, and lists them last. `ref_repeat` means the row takes several times its reference span. `ref_hotspot` means rows from three or more chromosomes hit the same reference window. On 14Q046, 7 of 10 rows came from six chromosomes onto one 260 kb satellite window of the reference's chr4. Grade a marked row too, usually as a satellite and not an SV, but test it if its scaffold side is not satellite.

**Apply in this order, and record each result in `16_validate/sv/sv_calls.tsv`.** Stage 15 puts the header there (`config/handover_templates/sv_calls.tsv`); keep its columns, one row per candidate tested, including those not supported. `examples/Busk/sv_calls.tsv` is a filled one. After a reset, the report names the archived table: re-test each of its rows on the new build, and do not copy rows across.

1. **Whole-scaffold direction first.** A scaffold mostly inverted against its homolog is a writing-direction flag, not an inversion. The report raises this: at D16 from the pre-build (`12_shared/homolog_direction.tsv`), at stage 11 with the tails, and at stage 15 from whole-scaffold alignments. List one of the two scaffolds in `edits/flip.txt` (scaffold, reason); stage 12 applies it before mapping reads, so before stage 12 it costs nothing. Found after stage 12, it costs `reset 12_fill`.
   - *Much sequence in both directions* (under 80% of it reversed) is not a writing direction. Of four such cases, two had a chain in the wrong place, and a flip would have hidden it; one was a real 19 Mb inversion; one was a true direction with a 4 Mb inversion inside. Look at the order first (D09).
   - *A row in `edits/flip.txt` outlives a reset.* If the new order writes the scaffold forward, the row turns it backwards. The reports of stages 10 and 11 raise that too: take the row out.
2. **Dosage:** `16_validate/dosage.txt`. Do translocation partners balance to the ploidy?
3. **Homologs:** align the region to all scaffolds **except its own** (`scripts/validate/summarise_regions.py`). A self-hit otherwise hides everything else. A real inversion is `+ / - / +` against both homologs. Colinear with even one means it is not specific to this haplotype. No stage does this. For each region, with 100 kb or more on both sides (all eight regions of 0.4 to 1 Mb tried on one build found both homologs, at up to 20% difference):

   ```bash
   R=chr05_h1:12000000-13000000; FA=15_final_raw/SAMPLE.final.fasta; mkdir -p regions     # 15_final/ without raw reads
   samtools faidx $FA $R > regions/r.fa
   samtools faidx $FA $(cut -f1 $FA.fai | grep -vx "${R%%:*}") > regions/others.fa
   minimap2 -c -x asm20 -N 20 -p 0.1 -t 8 regions/others.fa regions/r.fa | gzip > regions/r1.paf.gz
   python3 scripts/validate/summarise_regions.py regions/*.paf.gz
   ```

   Keep `-N 20 -p 0.1`: without them a second homolog can go unlisted. The table counts alignments of 10 kb or more.
4. **Reads at the exact transition:** `sv/bp_reads.tsv`, or `scripts/validate/transitions.py`. Take the boundary from step 3, not the reference block's edge.
5. **Hi-C flanks:** `scripts/sv_flanks.py` with `16_validate/identity.agp` and `16_validate/pairs.scaffold.tsv.gz` (with the final AGP it returns zeros), at the breakpoints and every 2 Mb for background. A ratio `cross / sqrt(L_self x R_self)` far below background, with well-covered flanks, is a warning. **A flank with under 500 self pairs says nothing**: it is satellite, not a chimera.
6. **Orientation:** `sv/inversion_test.txt`. Near-end contacts should beat far-end. Hi-C is uninformative for blocks under about 1 Mb at a 500 kb window. Where a block's end has low-Hi-C arms, near/far misleads, so read `scripts/validate/block_profile.py`.

**Grades:**

- **High:** breakpoint inside a contig or unitig, reads span it, Hi-C normal, homologs agree.
- **Medium:** one element weak or untestable.
- **Low:** few signals, usually a small block with flat Hi-C.
- **Not supported:** no coherent homolog evidence, or satellite. Withdraw claims openly.

A breakpoint inside one unitig has read-level support from the assembler. At a Hi-C-only gap it has much less. Say which it is.

**Junctions set by the homologs** (`12_shared/order_homolog_junctions.tsv`, AGP evidence `unspecified`) were placed by an accepted stage 3 proposal (D09), so the haplotypes agree there by construction. An SV with its breakpoints at such a junction cannot be seen; grade any candidate touching one undetermined. Junctions Hi-C confirms but a homolog contradicts (`12_shared/order_stage3.txt`, "Hi-C confirms") are candidates to test here.

**An opposite direction between homologs with flat Hi-C and no reads is undetermined, not an inversion.** WatsonsChoice chr5 chains 0275 and 0350 (first build) are the example. On the 0.3.10 rebuild, the last 0.49 Mb of chr1_h2 is inverted against chr1_h1. It ends at an open scaffold end with 0 reads at the breakpoint and 0 Hi-C pairs in its outer flank (36 on h1): graded undetermined.

**A block inverted the same way in both haplotypes** against the reference, with its junctions on Hi-C alone, is an order question before it is an SV: read the block's runs in `12_shared/order_runs.tsv` (not only the report's run-orientation alarms) and D09 ("Runs Hi-C would flip"). The homologs agree with each other, so step 3 cannot see it.

**After rebuilding an adopted build,** expect more than the gaps to change ([RECORD](../RECORD.md), "What rebuilding with connectors changed"):

- A block between Hi-C-only gaps can change orientation once a graph join sets it. Re-test every SV call touching such a block; two WatsonsChoice calls were withdrawn this way.
- Satellite stacks can become placed by graph bridges. Check them in Juicebox.
- Haplotype numbers can change with the same content. Map old to new names by shared unitigs before comparing calls, and warn anyone whose annotation uses the old names.

**Never fix toward the reference.** Report the disagreement.
