# The work directory

What a work directory holds, which stage writes each part, and what you add by hand. The directory's own name and place are yours to choose. Below, `S` stands for `sample` in the config, `hK` for a haplotype (`h1`, `h2`, ...), and `chrN` for a chromosome name.

## Read this first: directory numbers are not stage numbers

Stages are numbered 01 to 15. Directories are numbered 00 to 17. **The two sets of numbers are unrelated.** `06_chains/` is written by stage `04_chains`; there is no `06_evidence/` directory, and stage `06_evidence` writes `12_broken/`, `11_ont_chains/` and more. Use this table, not the numbers.

| Stage | Writes into | Stops for |
|---|---|---|
| `01_inputs` | `00_inputs/`, `01_genes/` | |
| `02_map_unitigs` | `02_ont_map/`, `03_unitig_align/` | |
| `03_depth` | `04_copynumber/` | D01 |
| `04_chains` | `04_copynumber/copy_number.tsv`, `05_nonredundant/`, `06_chains/`, `07_chains2/`, `08_final_chains/` | D03 |
| `05_hic_chains` | `09_hic_map/`, `10_groups/chain_breaks.tsv`, `10_groups/join_skips.d04*`; from ploidy 2: `10_groups/join_routes.d04.tsv`, `10_groups/phase_breaks.d04*`, `10_groups/chain_repeat.d04.tsv`; collapsed only: `07_chains2/depth*`, `10_groups/hub_cores.d04.tsv` | D04 |
| `06_evidence` | `12_broken/`, `11_ont_chains/`, `10_groups/` (alleles, chain statistics, end links, shared candidates), `16_validate/telomeres.chains.tsv` | |
| `07_group` | `10_groups/` (`groups*`, `shared.txt`, `eval_groups.txt`, `chain_forks.txt`, `group_copies.tsv`) | D05, D06, D14 |
| `08_bridges` | `10_groups/final*`, `12_shared/`, `13_scaffold/bridges/` | D07 |
| `09_order` | `12_shared/` (`order*`, `by_chrom/`) | D09, D10 |
| `10_arms_tails` | `12_shared/` (`choices.tsv`, `arm_*`, `tails*`, `chain_forks.tsv`, `rescue_swaps.tsv`, `homolog_direction.tsv`, `placed_copies.tsv` at ploidy 1, `gap_copies.tsv`, `pre/`), `13_scaffold/names.tsv`, `13_scaffold/repeat_chains.fasta` | D17, D15, D16 |
| `11_build` | `13_scaffold/` | |
| `12_fill` | `14_readfill/`, `15_final/` | D11 |
| `13_rawreads` | `17_raw_reads/` | D18 |
| `14_apply_joins` | `15_final_raw/` | |
| `15_validate` | `16_validate/` | D12, D13 |

**A read mapping has a `.target` beside it** (`X.paf.gz.target`, `pairs.tsv.gz.target`): the checksum of the sequence it was mapped to. A kept mapping whose target has since changed stops the stage instead of being reused (a mapping older than these files is tested by the names and lengths of its targets); `reset --remap` archives the mapping and its `.target` together.

Three things look like mistakes and are not:

- **`01_genes/` is not a Hi-C mapping.** It is compleasm on the unitigs (stage `01_inputs`). Hi-C is mapped once, to the chains, by stage `05_hic_chains` into `09_hic_map/`.
- **There are two `12_` directories**, `12_broken/` (stage 06) and `12_shared/` (stages 08 to 10).
- **`16_validate/` is begun at stage 06** (one telomere table) and finished at stage 15, after `17_raw_reads/`.

## Top level

| Path | Made by | Contents |
|---|---|---|
| `config.yaml` | `init` | A copy of the config you gave. This copy is the one every later command reads. `init` never replaces it: to change a setting, edit it and `reset` from the earliest stage affected |
| `README.md` | `init`, then you | Status of the build, from `config/handover_templates/README.md`. Keep it current, and complete it at D13 |
| `state/` | driver | `STAGE.done` per finished stage, holding the settings it ran with and the agentssembler version and commit; `versions.tsv`, one row per `init`, `run` and `reset` with the version and commit, since a build can span versions; `base_dir`, the directory `init` was run in, from which relative config paths resolve; `length_scale.json`, measured when stage 04 finishes, and `hic_density.json`, when stage 06 finishes ([SETTINGS](SETTINGS.md)) |
| `decisions/` | `decide` | `Dnn.yaml` per recorded decision: who, when, reason, settings, and a checksum of every edit file at that moment |
| `edits/` | `init`, then you | Every hand edit, each row with its reason. See below |
| `reports/` | driver | `STAGE.md` per finished stage. `02_map_unitigs.md` and `01_inputs.md` are short by design (`01_inputs.md` gives compleasm on the unitigs) |
| `logs/` | driver | `STAGE.log` per stage, appended on each run |
| `archive/` | `reset` | Only after a `reset`. See [Re-running](#re-running) |
| `CLEANED.tsv` | `scripts/cleanup/clean_work.py` | Only after a cleanup: each deleted file with its size, checksum and rule ([CLEANUP](CLEANUP.md)) |
| `ttt/` | you | Only if TTT was used at D16: tangles, boundary files, coverage, the read GAF and runs ([TANGLES](TANGLES.md)). `reset` leaves it alone |
| `00_inputs/` to `17_raw_reads/` | stages | Below |

A copy of the config beside these, such as `sample.yaml`, is harmless. Do not add other files or folders at the top level without listing them in `README.md`.

## Files you write

Everything else is written by a stage, and **must not be edited by hand**.

| File | Decision | Notes |
|---|---|---|
| `edits/join_breaks.txt` | D03 | Ends to break, or `keep` and the ends of a join the rule would break |
| `edits/chain_breaks.txt` | D04, D06 | |
| `edits/shared.txt` | D14 | Replaces the whole candidate list. Collapsed samples only |
| `edits/group_edits.tsv` | D05, D06, D07, D14 | |
| `edits/order_links.tsv` | D07, D09, D10 | The type column is free text: `telomere_tip`, `curated`, `ttt` ([TANGLES](TANGLES.md)), except `overlap:N`: an end overlap the graph lacks, joined with no gap after a sequence check ([D10](decisions/D10_curation.md)) |
| `edits/order_edits.tsv` | D09 | Actions `unplace`, `append`, `prepend` (each takes its chain out before the search), and `order`: a group's whole order (oriented chains in the `where` column), copied from `12_shared/order_proposals.edits.tsv` (homologs, or ribosomal DNA) |
| `edits/arms.tsv` | D15 | The arm of a junction, chosen by hand among its candidates. Collapsed samples only |
| `edits/names.tsv` | stage 10 | Replaces the automatic names. With the `chains` and `ref` columns of `13_scaffold/names.tsv`, kept as they are, `flip` follows the order when it is written from its other end |
| `edits/accepted_tails.tsv` | D16 | Rows copied unchanged from `12_shared/tails.tsv` |
| `edits/fill_retry.tsv` | D11 | |
| `edits/flip.txt` | D11, D12 | |
| `edits/join_decisions.tsv` | D18 | |
| `edits/manual_fills.tsv` | D11, D18 | Sequences for single gaps, one row each, made by `scripts/gap_consensus.py`. The sequences themselves go in `edits/manual_fills.fasta`, names beginning `rf_manual_` |
| `16_validate/sv/sv_calls.tsv` | D12 | Stage 15 puts the header there |
| `16_validate/curation_targets.tsv` | D13, D17 | Stage 15 puts the header there |
| `README.md` | D13 | |

`init` copies a template with a header for each `edits/` file from `config/edits_templates/`. A file holding only comment lines changes nothing. `examples/` holds filled-in ones.

## Marks used below

- **[C]** only when `collapsed: true`. **[N]** only when `collapsed: false`.
- **[ref]** only with `inputs.reference`. **[raw]** only with `inputs.raw_reads` (or `raw_bams`, its earlier name).
- **[opt]** only when the optional tool is set: `plot_python`, `juicer_tools` or `compleasm`.
- **[edit]** only when the named edit file has rows.

Every mapping `X.paf.gz` made by the driver has a `X.paf.gz.log` beside it, and is `X.paf.gz.part` while running. A mapping you linked or copied in has no log. A file ending `.failed` is the partial output of a step that crashed: read the stage log, then delete it.

## `00_inputs/` (stage 01)

Symlinks to the inputs under fixed names, and two indexes. Raw reads are not linked: stage 13 reads them from the config's paths. The read links take the extension of what they hold: `ont_corrected_reads.fasta`, `.fasta.gz`, `.fastq` or `.fastq.gz`, and `hic_R1.fq.gz` or `.fq`, `.fa`, `.fa.gz` (R2 alike). The stages find them through `AS_READS_LINK`, `AS_HIC_R1_LINK` and `AS_HIC_R2_LINK`. A build linked before 0.3.2 keeps `ont_corrected_reads.fasta` and `hic_R1.fq.gz` whatever they hold. "ont" in a file name means the corrected long reads, nanopore or HiFi.

`unitigs.fasta`, `unitigs.gfa`, `ont_corrected_reads.*`, `hic_R1.*`, `hic_R2.*`, `unitigs.fasta.fai`, `reference.fasta` and `reference.fasta.fai` **[ref]**.

`links.check.tsv`: every graph link, with whether its overlap is in the sequence (`exact`, `same`, `unjudged`, `none` given, `failed`). If any failed, `unitigs.gfa` is a copy of the input without those links, not a symlink.

## `01_genes/` (stage 01) **[opt: compleasm]**

compleasm's own output on the unitigs (`summary.txt`, `LINEAGE/full_table_busco_format.tsv`), and `01_genes.log` beside it: every gene copy on the unitigs, lifted onto chains by stages 05, 07 and 10. Kept by `reset` unless `--remap`. A run made elsewhere can be put in place: the step is skipped when `summary.txt` exists.

## `02_ont_map/`, `03_unitig_align/` (stage 02)

- `02_ont_map/ont_vs_unitigs.paf.gz`: corrected reads to all unitigs.
- `02_ont_map/raw.windows.tsv`, `raw.unitigs.tsv` **[raw, setting raw_depth_early]**: depth of the raw reads on them (stage 03; kept by `reset`).
- `03_unitig_align/unitigs_self.paf.gz`: unitigs against themselves.
- `03_unitig_align/unitigs_vs_ref.paf.gz` **[ref]**.

These are the mappings most often made elsewhere and put in place. See [HPC.md](HPC.md).

## `04_copynumber/` (stages 03 and 04)

`depth.windows.tsv`, `depth.unitigs.tsv`, `class_depth.tsv` (stage 03, read at D01). `copy_number.tsv` (stage 04, after D01).

## `05_nonredundant/`, `06_chains/`, `07_chains2/`, `08_final_chains/` (stage 04)

Three rounds of chains. Each round has `chains.agp`, `chains.fasta`, `chains.fasta.fai`, `chains.joins.tsv`, `chains.contained.tsv`, `chains.circular.txt`.

- `05_nonredundant/kept.txt`: unitigs kept.
- `06_chains/`: first chains, plus `chains_self.paf.gz`, `ont_vs_chains.paf.gz`, `depth.windows.tsv`, `depth.unitigs.tsv`.
- `07_chains2/`: round 2, plus `kept2.txt`, `dovetails.gfa`, `links.gfa`, `redundant_chains.txt`, `repeat_chains.txt`, `ont_vs_chains.paf.gz`, `joins.verify.tsv` (read at D03; `graph_link` says whether the assembly graph has the join), `joins.rdna.tsv` (joins inside ribosomal DNA, D03), `joins.phase.tsv` (from ploidy 2: does each join keep to one haplotype, by its overlap and by single reads; read at D03, used by stage 05), `restored_arms.tsv` **[C]**.
- `08_final_chains/`: chains after join breaks, plus `breaks.txt`. **These are the chains Hi-C maps to.**

## `09_hic_map/` (stage 05)

`chains.fasta` and `chains.fasta.fai` (symlinks to `08_final_chains/`), `decoys.txt`, `targets.fasta` (chains plus `decoy_*` unitigs) with its bwa index (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`), `bwa_index.log`, `bwa.log`, `samblaster.log`, `HiC.bam`, `pairs.tsv.gz` with `pairs.log` (pairs kept and why the rest were dropped; earlier builds also have `HiC.filtered.bam`); `alleles08.pairs.tsv`, `alleles08.blocks.tsv` (alleles of these chains), `pairs.rescued.tsv.gz` (pairs with an allele-ambiguous end), `rescue.log`; `rescue_signal.txt` and `rescue_signal.tsv` (Hi-C-blind chains, read at D04).

Only `pairs.tsv.gz` and `pairs.rescued.tsv.gz` are read later, by any stage or review script. When it was linked in from another build, nothing else is here. `HiC.bam` is large (8 GB on 292). It only saves the remap if stage 05 is ever re-run with other filters; an older build's `HiC.filtered.bam` can be remade from it. Deleting either is the user's call; say what was deleted in `README.md`. To free disk after a run, use [CLEANUP](CLEANUP.md), which deletes the BAM and the other rebuildable files and can remake them.

## `10_groups/` (stages 05 to 08)

| File | Stage |
|---|---|
| `chain_breaks.tsv`; `join_routes.d04.tsv` (joins that passed a longer overlap by, leading through a dropped unitig to another chain, and where Hi-C leans); `join_skips.d04.tsv` (joins on a short overlap where a dropped unitig links the same two with another length, and the reads for each length; `.txt`: the breaks for those the reads speak against); `hub_cores.d04.tsv` **[C]** (collapsed hubs on the chains D04 breaks, from stage 04's mapping, which also gets `07_chains2/depth.*`) | 05, read at D04 |
| `phase_breaks.d04.tsv` (from ploidy 2: every join stage 04 left open, broken and grouped on a scratch layout, with a call), `phase_breaks.d04.txt` (its `break` rows, ready for `edits/chain_breaks.txt`), `phase_breaks.d04.log` (the trial grouping's log), `chain_repeat.d04.tsv` (repeat fraction of `08_final_chains`) | 05, read at [D04](decisions/D04_chimeric_chains.md#also-at-d04-joins-that-change-haplotype) |
| `alleles.pairs.tsv`, `alleles.blocks.tsv`, `alleles.dovetails.tsv` (identical end overlaps: graph links, not alleles), `alleles.clipped.tsv` (alignments that end in a trimmed overlap, which the other three leave out unless `allele_clip` is on; only `group_copies.tsv`, and the rescue for `arbitrary` calls, use it), `unlinked_overlaps.tsv` (chain ends that are the same sequence with no graph link, and whether one haplotype or both hold it), `chain_stats.tsv`, `chain_repeat.tsv`, `end_links.tsv`, `shared.candidates.txt` | 06 |
| `hub_edges.d04.tsv`, `hub_edges.tsv` **[C]** (each proposed hub break: is there satellite beyond, and do two copies go on by raw reads), `break_holes.d04.tsv`, `break_holes.tsv` **[C]** (what a break leaves on one haplotype only: for the breaks proposed, and for those made), `chain_repeat.d04.windows.tsv`, `chain_repeat.windows.tsv` (repeat share per 10 kb) | 05 and 06, read at [D04](decisions/D04_chimeric_chains.md#also-at-d04-collapsed-hubs) |
| `shared.core.tsv`: chains classed single-copy that read two copies between their graph overlaps, with the windows and the 1x stretch of that core | 06, read at D14 |
| `hub_cores.tsv` **[C]**: chains classed single-copy with a 2x core of unique reads, the unitig-boundary breaks that free it, and whether it is breakable | 06, read at D06 |
| `groups.tsv`, `groups.chroms.tsv`, `groups.shared.tsv` **[C]**, `groups.dosage.tsv` **[C]** (above ploidy 2, and only if a shared chain is in fewer haplotypes than its chromosome has; with `group_method: joint` its `hic_ratio` column is a score), `groups.one_copy.tsv` **[group_method joint]** (two chains with one stretch, of which the reads make fewer copies than haplotypes would hold it: `left_out`, or `placed` and to be checked; `close`: enough copies, but only just, D05), `groups.hemizygous.tsv` (every seed's Hi-C depth per Mb against the median, allelic share and read depth, and whether it was scored as hemizygous-like), `groups.margins.tsv` **[set: group_method joint]** (what each chain would lose in its next best set and on the other haplotype), `hic_group.log`, `shared.txt` **[C]**, `eval_groups.txt` **[ref]**, `chain_forks.txt` **[C]**; `groups.rescued.tsv` and `groups.hic.tsv` (grouping before the rescue) **[set: hic_allele_rescue]**, or `rescue_preview/` and `rescue_preview.txt` (what it would place) when off; `genes_placed.txt`, `genes_placed.tsv` **[opt: compleasm]**; `foreign.tsv`, `foreign.txt` (chains that look like another organism's; a header alone when there are none) | 07, read at D05 |
| `groups.cores.tsv`, `groups.cores.edits.tsv` **[C]** | 07, ploidy 2: a row for every chain of `shared.core.tsv` (made shared, by a fork of the graph or with `place_cores: all`; proposed as shared; left out and why; or on one haplotype; columns `fork` and `was`: the chains it rests on, or what was missing, and the haplotype that had it), and ready rows for `edits/group_edits.tsv` that share those proposed and those left on one haplotype ([D14](decisions/D14_shared_chains.md)) |
| `groups.near_copies.edits.tsv` | 07, with the Hi-C rescue: ready rows for `edits/group_edits.tsv` for chains that balance alone put beside their own copy ([D06](decisions/D06_wrong_group.md)) |
| `groups.unplaced_hubs.tsv`, `groups.unplaced_hubs.edits.tsv` **[C]** | 07: unplaced parts of the graph that hang on chains with two copies, with the gene copies each holds and the chromosome that the graph and Hi-C give it, and (ploidy 2) ready rows for `edits/group_edits.tsv` that share those hubs ([D14](decisions/D14_shared_chains.md)) |
| `groups.decisions.tsv`, `groups.review.tsv`, `groups.queue.tsv` | 07, joint grouping before rescue and edits. Per-chain status, complete evidence by case (including within-chain `phase_switch` leads when the AGP and positional pairs are available) and a prioritized index of cases for [D05](decisions/D05_group_count.md) |
| `groups.phase_breaks.tsv` | 07, joint grouping with stage 06 positional inputs. One row per warned chain. Current and [D04](decisions/D04_chimeric_chains.md) coordinates, adjacent component margins, overlapping sequence, spanning reads and reciprocal graph alternatives. Review only. |
| `groups.phase_routes.tsv` | 07, joint grouping with stage 06 positional inputs. Two rows per reciprocal phase alternative for [D04](decisions/D04_chimeric_chains.md). Connector lengths, overlaps and matched read intervals from earlier mappings. Review only. |
| `groups.repeat_phase.tsv` | 07, joint grouping with repeat data and ploidy above one. Advisory phase sensitivity for accepted late repeats with an occupied rival. See [D06](decisions/D06_wrong_group.md). |
| `groups.end_evidence.tsv`, `groups.junctions.tsv` | 07, joint grouping with stage 06 pairs, alignments and end links available. Physical end counts and split-read gaps, then oriented graph routes and alternative contacts indexed by review case. See [D05](decisions/D05_group_count.md). |
| `final.tsv`, `final.chroms.tsv`, `final.shared.tsv` **[C]**, `final.dosage.tsv` **[C]** | 08, the groups after `edits/group_edits.tsv` |
| `final.edit_conflicts.tsv` | 08, chains a group edit put in a group with their own allele, with the depth of both where they align; an alarm, not a refusal ([D05](decisions/D05_group_count.md), [D06](decisions/D06_wrong_group.md)) |
| `final.dropped.txt` | 08, chains a `drop` row took out of the grouping and of the graph links ([D06](decisions/D06_wrong_group.md)) |
| `final.edit_cores.tsv` | 08, group edits that take a chain out of shared (`unshared`: the other haplotype loses its copy) or part the two sides of a unitig cut (`cut_apart`); an alarm, not a refusal ([D14](decisions/D14_shared_chains.md)) |
| `final.with_moved.tsv` | 08, group edits whose `with:<chain>` names a chain the edits then moved or re-paired: `with:` resolves on the stage 07 grouping (TRAPS T19); a check, not a refusal |

Groups are `g01`, `g02`, ... and chromosomes `c1`, `c2`, ..., both numbered by size (T19).

## `11_ont_chains/`, `12_broken/` (stage 06)

- `12_broken/`: chains after D04 breaks, with restored arms and connectors. `breaks.txt`, `chains.agp`, `chains.fasta`, `chains.fasta.fai`, `pairs.tsv.gz` and `links.tsv` (Hi-C lifted to these chains, no remapping), `pairs.rescued.tsv.gz` (the same for allele-ambiguous pairs), `connectors.tsv` and `connector_chains.tsv` (unless `restore_connectors: false`), `restored_chains.tsv` **[C]**.
- `12_broken/` when D04 has inside breaks (a cut inside a unitig, [D04](decisions/D04_chimeric_chains.md)): `unitig_cuts.tsv` (one row per piece: unitig, piece, start and end on the unitig, and the chain position of the cut on its right), `chains.split.agp` and `breaks.split.txt` (08_final_chains with the pieces in place of each cut unitig, and the breaks, all at junctions now), `cut_links.tsv` (chain ends that meet at a cut), `split_unitigs.log`, and `unitigs/`: the unitig-level files with the pieces in place of each cut unitig (`unitigs.fasta`, `unitigs.gfa`, `unitigs_self.paf.gz`, `unitigs_vs_ref.paf.gz`, `copy_number.tsv`, `depth.unitigs.tsv`, `genes.tsv`). Every stage from 06 on reads those in place of `00_inputs/`, `03_unitig_align/`, `04_copynumber/` and the compleasm table (`unitig_files` in `stages/lib.sh`), since the AGPs from here on name the pieces.
- `11_ont_chains/`: `ont_vs_chains.paf.gz` (reads to `12_broken/chains.fasta`), `depth.windows.tsv`, `depth.unitigs.tsv`, `chain_class.tsv`; `raw_depth.tsv`, `raw_depth.windows.tsv` **[raw, setting raw_depth_early]** (copies of each chain by raw reads, D14).

**From here on, "chains" means `12_broken/chains.*`.**

## `12_shared/` (stages 08 to 10)

The working set for ordering. When **[C]**, shared chains appear here as one copy per haplotype, named `<chain>.<group>`, and every file is rewritten for them. When **[N]**, the first seven files are symlinks or copies of those in `12_broken/`, `10_groups/` and `16_validate/`.

| Files | Stage |
|---|---|
| `groups.tsv`, `chains.agp`, `chains.fasta.fai`, `pairs.tsv.gz`, `end_links.tsv`, `chain_stats.tsv`, `telomeres.tsv`, `copies.log` **[C]** | 08 |
| `pairs.rescue_order.tsv.gz` and `projected.log` **[set: hic_allele_rescue]**: rescued pairs projected onto one group, read by ordering only; `pairs.tsv.gz` keeps unique pairs, which validation uses | 08 |
| `graph.bridges.tsv`, `graph.tips.tsv` (read at D07), `graph.beyond.tsv` (pairs of ends that only a path longer than `hops` connects, D07), `base.bridges.tsv` **[C]** | 08 |
| **[order_method count, the default]** `order_count.log`, `order_flags.tsv` (what to look at, per group), and `order.raw.tsv`, `order_runs.tsv`, `order_junctions.tsv` (with each junction's confidence), `order_proposals.tsv` in the columns of the search's own; none of its `by_chrom` files, cross-check, calibration or `order_stage3.txt` | 09 |
| `order_rdna.tsv`: chain ends in ribosomal DNA, joined or apart; `order_rdna_ends.tsv` **[order_method count]**: every such end, read by `order_count.py`; `order_rdna_joins.tsv` **[order_method count]**: per group, the best order that joins two of them, with the bp missing between and the score gained; `order_turns.tsv`: neighbours whose ends would be the same sequence if one were turned round (D09) | 09 |
| `order_groups.tsv` **[edit: order_edits]** (the groups the search gets, without the chains that the edits take out or add by hand), `order.left_out.tsv` (chains in a group that the builder will leave out of this order, with the rule, D09), `groups.edited.tsv` **[edit: order_edits]** (the groups after the edits), `hand_links.tsv` (rows of `edits/order_links.tsv` that may name the wrong end since a D04 break, D09), `written_twice.tsv` (overlaps the order would write twice, D09), `short_links.tsv` (neighbours that a graph link under 5 kb joins, which stay a gap, with what else is linked to the two ends, D10), `left_out_twins.tsv` (chains left out whose near-identical twin is placed, with the gap they would fit, D09), `overlap_joins.edits.tsv` (rows for `edits/order_links.tsv` that join neighbours with the same sequence at the facing ends, or with a graph link under 5 kb, D10; once joined, `13_scaffold/SAMPLE.graph.overlap_joins.tsv` says where each lies, and `17_raw_reads/overlap_join_reads.tsv` and `16_validate/overlap_join_reads.tsv` count the reads there), `order_links.base.tsv`, `order_links.tsv`, `by_chrom/decay.tsv` (Hi-C decay model, built once for all chromosomes), `by_chrom/cN.groups.tsv`, `by_chrom/cN.order.tsv`, `by_chrom/cN.log`, `by_chrom/order_kernel.TAG.so` and `by_chrom/order_kernel.log` (the search's C kernel, built once; TAG from its source), `order.raw.tsv`, `order.tsv`, `groups.edited.tsv` **[edit: order_edits]**, `eval_order.txt` **[ref]**, `unhonoured.txt`; the cross-check **[C]**: `by_chrom/cN.xcheck.order.tsv`, `order.xcheck.tsv`, `by_chrom/xcheck*`, `order_crosscheck.tsv` (verdict `better`, `disagrees` or `tie` per group that differs, and `junctions_changed`), `order_crosscheck.edits.tsv`; stage 3 **[set: homolog_order]**: `by_chrom/hic_calibration.tsv`, `by_chrom/cN.{runs,junctions,proposals}.tsv`, `by_chrom/cN.stage3.log`, `order_runs.tsv`, `order_junctions.tsv`, `order_proposals.tsv`, `order_proposals.edits.tsv`, `order_stage3.txt`, and `order_homolog_junctions.tsv` **[edit: order rows]** | 09 |
| `choices.tsv`, `arm_report.tsv` `arm_depth.tsv` `arm_usage.tsv` **[C]**, `build_args.txt` | 10 |
| `pre/S.agp`, `pre/S.fasta`, `pre/S.junctions.tsv`, `pre/S.placement.tsv`, `pre/S.left_out.tsv`, `pre/S.unplaced.fasta`, `pre/target.fasta` | 10, a trial build to find tails |
| `tails.tsv`, `tail_report.tsv`, `tail_checks.tsv` (when there are candidates), `phase_reads.pre.tsv` **[C, setting raw_phase_early]**, `tail_genes.tsv` and `tail_genes.txt`, `unplaced_genes.tsv` and `unplaced_genes.txt` (genes on chains left unplaced) **[opt: compleasm]** | 10, read at D16 |
| `chain_forks.tsv` **[C]**: forks with `LOST` rows first, for D16's tangle check. For those, `on_scaffolds`, `on_chains` and `identity` say how much of the lost chain the pre-build holds already, and `not_held` which stretches it does not | 10 |
| `rescue_swaps.tsv`: Hi-C gaps of the pre-build that swapping two chains between homologs would close; a swap is a group edit and `reset 08_bridges` | 10, read at D16 |
| `placed_copies.tsv` (ploidy 1): sequence written twice in one scaffold, with the reads on each side; `one_copy` is one copy's reads (D09). Stage 15 repeats it as `16_validate/placed_copies.tsv` | 10, read at D16 |
| `gap_copies.tsv`: sequence one scaffold holds twice, both times at a gap, at any ploidy. Stages 11 and 15 repeat it as `13_scaffold/gap_copies.tsv` and `16_validate/gap_copies.tsv` | 10, read at D16 |
| `ring_chains.tsv`: chains whose end the graph links to their own start, with their place in the order (D09) | 09 |
| `overlap_copies.tsv` **[edit: order_links]**: for each `overlap:N` row, how often the two chains' copies differ and how many corrected reads fit each (D09, D10) | 10, read at D16 |
| `homolog_direction.tsv`: the pre-build's scaffolds against their first homolog, bp forward and reversed; an `inverted` one goes in `edits/flip.txt`, which stage 12 applies | 10, read at D16 |
| `names.check.tsv`: with names in `edits/names.tsv`, whether each still fits the order and the groups (`ok`, `turned`, `moved`, `unclear`, `gone`, `against`) | 10 |

## `13_scaffold/` (stages 08, 10, 11)

- `bridges/outer/` contains the separate stage 08 remap for joint grouping or count ordering. `anchors.tsv` covers every candidate at a same-group junction. `target` identifies the sequence in this directory's `targets.fasta` and alignments in `reads.paf.gz` when reads were mapped. Use [D07](decisions/D07_telomere_tips.md) to compare it with the original ranking.
- `bridges/`: `choices.tsv`, `ids.txt`, `targets.fasta`, `reads.paf.gz`, `mm2.log`, `seqkit.log` (stage 08). `arms.tsv`: paths that differ from the first-ranked by 50 bases or more in one place, and the reads over the difference (D07). `direct.tsv`: pairs of ends with a graph link of 5 kb or more and a path too, and the reads for each way (D09); `direct/` holds what it was counted from.
- `names.tsv`, `repeat_chains.fasta` (stage 10).
- `S.graph.agp`, `S.graph.fasta`, `S.graph.fasta.fai`, `S.graph.junctions.tsv`, `S.graph.placement.tsv`, `S.graph.left_out.tsv` (chains in a group and not in the build, with the rule), `S.graph.unplaced.fasta`, `target.fasta` (scaffolds plus unplaced), `target.fasta.fai`, `build.log` (stage 11).
- `rescue_swaps.tsv` (stage 11): the same test as stage 10's on the final scaffolds, read at D13.
- `rdna_gaps.tsv` (stage 11): gaps with ribosomal DNA on both sides, for the hand-over ([D09](decisions/D09_order.md)).
- `homolog_direction.tsv` (stage 11): stage 10's direction check repeated on the scaffolds with tails. An `inverted` scaffold goes in `edits/flip.txt` before stage 12.
- `gap_copies.tsv` (stage 11): stage 10's check for sequence written twice at a gap, repeated with the tails.

Scaffolds are named `chrN_hK`. Unplaced sequence is named `unplaced_<chain>` or `repeat_*`.

## `14_readfill/`, `15_final/` (stage 12)

A fill writes seven files from one prefix: `.agp`, `.fills.fasta`, `.report.tsv`, `.links.tsv`, `.membership.tsv`, `.excised.tsv`, and `.conflicts.tsv` (where the reads of each `read_conflict` go on, with the trim that would let them cross, D11).

**[N]** one fill over all scaffolds:

- `ont_vs_target.paf.gz`, `S.graph.*` (the six files), `fill.log`, `fills.fasta`, `gap_tails.tsv`.

**[C]** one fill per haplotype, on masked targets:

- `target.masked.tsv`, `target.hK.fasta`, `target.hK.fasta.fai`, `ont_vs_target.hK.paf.gz`.
- `hK/in.agp`, `hK/in.fasta`, `hK/in.fasta.fai`, `hK/names.txt`, `hK/ont.paf.gz`, `hK/fill.hK.*` (the six files), `hK/fill.log`.
- `retry_<scaffold>/` **[edit: fill_retry]**, with `in.agp`, `fill.*`, `fill.log`.
- `merged.agp`, `fills.fasta`, `gap_tails.tsv`.

`15_final/`: `S.final.agp`, `S.final.fasta`, `S.final.fasta.fai`, `S.final.unplaced.fasta`, `S.final.unplaced.fasta.fai`, `stats.txt`. **This is the assembly when there is no `15_final_raw/`.**

## `17_raw_reads/`, `15_final_raw/` (stages 13 and 14) **[raw]**

`17_raw_reads/`:

- `reads.tsv.gz` (name, length, quality of every raw read), `corrected.lens.tsv.gz`.
- `raw_vs_target.paf.gz` **[N]**, or `raw_vs_target.hK.paf.gz` and `raw.hK.paf.gz` **[C]**.
- `cmp.by_length.tsv`, `cmp.by_q.tsv`, `cmp.sites.tsv`, `cmp.spanners.tsv`, `cmp.taper.tsv`, `compare.log`. In `cmp.sites.tsv`, `raw_spanq20_match` beside `raw_match_med` says how well the best read across a site matches, against what is usual there ([D18](decisions/D18_raw_read_joins.md)).
- `neargap.ids`, `neargap.fasta`: the only raw reads written to disk.
- `fill/in.fasta`, `fill/in.fasta.fai`, `fill/candidate.agp`, `fill/candidate.fasta`, `fill/candidate.fasta.fai`, `fill/fills.fasta`.
- **[N]** `fill/raw.paf.gz`, `fill/fill.*` (the six files), `fill/fill.log`, `fill/audit.paf.gz`.
- **[C]** `fill/target.masked.tsv`, `fill/raw.hK.paf.gz`, `fill/hK/` (as in `14_readfill/hK/`, with `raw.paf.gz` and `fill.*`), `fill/audit.masked.tsv`, `fill/audit.hK.paf.gz`.
- `audit.tsv` (read at D18), `end_joins.tsv` (scaffold ends, gap edges and unplaced chains that raw reads join, D18), `raw_depth.tsv` and `raw_depth.windows.tsv` (copies of each chain by raw reads, and how many haplotypes hold it, D14), `gap_tails.tsv`, `phase_reads.tsv` **[C]**.

`15_final_raw/`: the same six files as `15_final/`. It appears whole, once the stage has succeeded. **This is the assembly when there are raw reads**, and also without them once `edits/join_decisions.tsv` or `edits/manual_fills.tsv` has rows. `15_final/` stays as it was. `manual_fills.applied.tsv` **[edit: manual_fills]**: each fill with its place in the final coordinates. `join_decisions.applied.tsv` **[edit: join_decisions]**: each row, `reopened` or `open_already` (the join is not made any more, so the row did nothing).

## `16_validate/` (stage 15, and one file from stage 06)

- `telomeres.chains.tsv` (stage 06), `telomeres.final.tsv`, `stats.txt`.
- `identity.agp`, `pairs.scaffold.tsv.gz`, `pairs.specific.tsv.gz`, `lift.log`, `homolog_groups.tsv`, `phase_scan.txt`, `unplaced_components.txt`, `join_reads.tsv`, `join_bases.tsv` (joins without a gap where bases are missing or written twice; the first line says how many were compared), `gap_copies.tsv`, `organelles.tsv` (repeat unitigs that look like a plastid or a plant mitochondrion, or match `inputs.organelles`, D13).
- `dosage.txt`, `sv_candidates.tsv` **[ref]**.
- `tail_joins.tsv`, `tail_joins.log` **[edit: accepted_tails]**.
- `maps/specific/` and `maps/scaffold/`, each with `crosstalk.tsv` and `chrN.png`; `maps/specific.log`, `maps/scaffold.log` **[opt: plot_python]**.
- `reads/`: **[N]** `ont.paf.gz`; **[C]** `target.masked.tsv`, `mask.log`, `all.hK.paf.gz`, `ont.hK.paf.gz`.
- `depth_flat.txt` **[N]**; `depth.windows.tsv`, `depth_classes.log`, `depth.2x_chains.tsv` (haplotype-specific windows above 1.5x, with their chain; `note` says where a shared chain's end or a satellite explains one) **[C]**.
- `sv/final_vs_ref.paf` **[ref, setting reference_dotplot]**, `sv/inv/<scaffold>_vs_<scaffold>.paf` (each haplotype against the first), `sv/inv/merged.tsv` and `sv/inv/small.tsv` (inverted blocks of 400 kb and up, and of 100 to 400 kb), `sv/inversion_test.txt` and `sv/bp_reads.tsv` (when there are inverted blocks), `sv/final_vs_ref.paf` **[ref]**.
- `sv/sv_calls.tsv`, `curation_targets.tsv`: **yours to fill.**
- `juicebox/`: `out_JBAT.hic`, `out_JBAT.assembly`, `out_JBAT.sizes`, `out_JBAT.components.tsv`, `juicer_tools.log`, `done.ok` **[opt: juicer_tools]**.
- `compleasm/`: `hK/` and `unplaced/` (compleasm's own output, with `summary.txt`), `hK.log`, `unplaced.log`, `complement.txt` **[opt: compleasm]**; `hK_unloc/` and `hK_unloc.log`: haplotype K's scaffolds plus its unlocalized sequences **[opt: compleasm, ploidy 2]**.
- `unloc/` **[ploidy 2]**: `SAMPLE.unloc.fasta` (`<scaffold>_unloc_NN`: unplaced chains with a known chromosome and no position), `SAMPLE.unloc.tsv` (chain, haplotype, phase evidence, depth), `SAMPLE.unplaced_rest.fasta`, `SAMPLE.unloc.skipped.tsv` (every sequence left in it, with the reason), `SAMPLE.unloc.conflicts.tsv` (allele pairs that could not all be split, once each), `unloc.txt`. Part of the assembly handed over, with the scaffolds; leaving it out is the user's call ([D13](decisions/D13_user_decisions.md)).

## Re-running

**Within a work directory, use `agentssembler reset WORK STAGE`.** It moves that stage's outputs, and those of every later stage, to `archive/<YYYYmmdd_HHMMSS>/` under their own paths, with the decisions they informed, their reports and their state files in `decisions/`, `reports/` and `state/` beside them (the last two since 0.3.45; before, they were deleted). Costly mappings stay in place unless `--remap`. Then `run` rebuilds under the usual names.

- **Do not make `12_shared_v2/`, `15_final_v3/` or the like by hand.** Stages read and write fixed paths, so a suffixed folder is invisible to them, and a reader cannot tell which one is current.
- **`archive/` is the record of what a re-run replaced.** Compare groups by chain against it after any reset above stage 07 (T19). It can be large: [CLEANUP](CLEANUP.md) removes the rebuildable files inside it. Delete the folder itself only when the user agrees, and write in `README.md` what was reset, why, and that the archive was deleted.
- **A reset archives both hand tables**, `16_validate/sv/sv_calls.tsv` and `16_validate/curation_targets.tsv`, and stage 15 starts new ones with the header only. Its report names the archived copies. **Treat them as a list to re-check, not rows to restore:** a re-run can change coordinates and haplotype numbers ([D12](decisions/D12_sv_calls.md)). Only when nothing before stage 15 was reset are the final files the same, and a row may be carried over once you have confirmed that.
- **To try something that changes the method**, such as a setting that alters the chains, make a second work directory beside the first with `init`, and link the reusable mappings in before `run` ([PROCESS.md](PROCESS.md), "Reusing mappings"). Name it for what differs, and say in both `README.md` files which is current. Do this only for a trial the user has agreed to after the run (AGENTS.md, "One output, then proposals"). The D16 tangle check, TTT included, is not such a trial: it runs in the work directory itself.
- **To keep the output of a `run` command**, redirect it into `logs/`, for example `logs/run.06.out`. The driver does not do this.

## Not in the work directory

Anything you compute to reach a decision, with a script from `scripts/review/`, `scripts/validate/` or your own. Print it, quote the numbers in the decision's reason, and do not leave files among the stage outputs. If a result must be kept, put it under `notes/` at the top level and list it in `README.md`.
