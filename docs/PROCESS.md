# The process, start to end

## The whole run

1. **Before starting,** check the inputs: `p_utg` FASTA and GFA from the same hifiasm run, corrected reads, Hi-C, and raw reads if you have them. Know the chromosome number and ploidy, and ask the user if unsure. For a polyploid or an inbred sample, what to enter is not always the textbook figure ([SETTINGS](SETTINGS.md)). Tell the user that every input must stay on disk until the end: `agentssembler run` checks all the inputs in `config.yaml` before it starts any stage. Corrected reads are used by stages 02, 04, 06, 08, 12 and 15, Hi-C reads by stage 05, and raw reads by stage 13. Set `compute.guard_path` to the drive that fills first.
2. **Run and decide, in a loop.** `agentssembler run WORK` stops at each decision. Read the report and guide, inspect the evidence, put any change in an `edits/` file with its reason, record the decision, and run again. A report's alarm is a prompt to look, not a verdict.
3. **Go back when evidence says to.** `agentssembler reset WORK STAGE` undoes that stage and everything after it, keeping what it replaces in `WORK/archive/<timestamp>/`. Do not copy a directory to a `_v2` name instead ([LAYOUT.md](LAYOUT.md), "Re-running"). It is often cheaper than it looks: mappings stay unless `--remap`. Busk went back from validation to fork breaks at stage 06, and that took h1's missing genes from 19 to 7.
4. **Hand over at D13.** Give the user the final AGP and FASTA, unplaced sequence, Juicebox files, SV table, curation targets, every open choice with your recommendation, and the limits of the result. Propose here anything outside the process that might help this assembly, with its evidence; the user decides whether to trial it. Stop there: adoption and risk are theirs.

**Finished means:** `15_final_raw/` (or `15_final/` where there is none) holds the assembly, `16_validate/` its evidence, `decisions/` and `edits/` every judgement with its reason, D13 records the user's answer in their words, and `README.md` in the work directory is filled in.

**Reusing mappings from an earlier build.** Link them into the new work directory before `run`, since a step skips when its output exists, and the costly stages then take minutes. `tests/specs/*.yaml` list the files.

- **Unitig-level mappings** (stages 02) depend only on the inputs, so they are always reusable.
- **Chain-level mappings** (stages 04, 05, 06) are reusable only if the chains are identical. Compare `chains.fasta` first: a code fix upstream can change them (T16).
- **Mappings to scaffolds** (stages 12, 13, 15) are reusable only for the same scaffolds.

**Do not reuse an earlier build's edit files without rereading them.** Chain and group labels can change, and each edit answered a question about that build.

## The stages

Each stage is a bash script in `stages/`. Each writes `reports/STAGE.md` and logs to `logs/STAGE.log`. Outputs go in numbered directories in the work directory, **whose numbers are not the stage numbers**: [LAYOUT.md](LAYOUT.md) maps each stage to its directories and lists every file. The check under each stage is the question to ask; the numbers are from the genomes tried, so expect yours to differ.

Steps skip when their output exists, and costly mappings write to `.part` until complete. **To map elsewhere, such as an HPC,** follow [HPC.md](HPC.md): `agentssembler env WORK` gives the environment, the stage script runs there, and the outputs are put in place.

```mermaid
flowchart TD
  A[01 inputs] --> B[02 map unitigs] --> C[03 depth] --> D01{{D01}}
  D01 --> E[04 chains] --> D03{{D03}} --> F[05 Hi-C to chains] --> D04{{D04}}
  D04 --> G[06 evidence] --> H[07 group] --> D05{{D05 D06 D14}}
  D05 --> I[08 bridges] --> D07{{D07}} --> J[09 order] --> D09{{D09 D10}}
  D09 --> K[10 arms and tails] --> D16{{D17 D15 D16}} --> L[11 build] --> M[12 fill] --> D11{{D11}}
  D11 --> N[13 raw reads] --> D18{{D18}} --> O[14 apply joins] --> P[15 validate] --> D12{{D12 D13}}
```

## 01_inputs (about 1 h with compleasm, else seconds)

Links inputs, indexes them, checks tools, and checks `unitigs.gfa` against `unitigs.fasta`. **Graph links:** the overlap of every link is compared with the sequence (`link_check.py`, seconds; `00_inputs/links.check.tsv`): the 31-mers that occur once must be at the same place on both ends, or the ends must align at 1% or less. This is done because a join cuts it off one of the two unitigs. A link whose overlap is not there is left out of `00_inputs/unitigs.gfa`, which every later stage reads: 1 of 12,600 links on seven graphs, and it had ended a chromosome in the wrong chain. A work directory begun before this check does not have it, and the reports of stages 04 and 09 say so. `link_check.py` can be run there by hand; `reset 01_inputs` takes a failed link out. **Genes on the unitigs** (compleasm, when set): what the assembly could hold, in `01_genes/`. Stages 05, 07 and 10 lift these hits onto chains, so D04, D05 and D16 can say how many genes a choice gains or loses without running compleasm again. On 292 the unitigs held 99.7% of genes while the first build placed 92%: the shortfall was placement, and this is the earliest place to see the ceiling. It runs first so that a wrong compleasm path or lineage stops the run before hours of mapping; `reset` keeps it unless `--remap`.

**Check:** every read set is complete. A truncated read file looks like low depth later.

## 02_map_unitigs (hours)

Corrected reads to all unitigs, with base-level alignment and near-equal secondaries. Unitigs against themselves, to find alleles and near-identical twins. Unitigs to the reference, as an alarm.

**Memory:** pick a thread count that fits within your memory limit; [RESOURCES](RESOURCES.md) has measurements and examples. minimap2's memory grows with `-t`, and the unitig self-alignment (`-N 20`) needs the most: 40 GB at 16 threads on 17Q020. If the stage is killed by the OOM killer (`dmesg`, or exit 137), delete the `.part` file and run the stage again with fewer threads: `AS_THREADS=6` held 292's self-alignment to 21.7 GB on a 30 GB machine. Use the driver's environment (`agentssembler env`, as in [HPC](HPC.md)), and record the thread count in the work directory's `README.md`.

## 03_depth, then D01

Primary depth per unitig, and sequence-class depth adding near-identical copies. Class depth over haplotype depth is the number of haplotypes carrying a sequence.

## 04_chains, then D03 (1-3 h)

1. **Copy number and kept set.** Longest first; a unitig is redundant when its windows already have enough copies among kept unitigs. Unique sequence is never dropped. 13Q010: 2,305 unitigs (1,101 Mb) to 1,507 (1,027 Mb).
2. **First chains** along unambiguous graph links. The left unitig of a join is written whole and the overlap comes off the right one. Its length can differ between the two (one side has an indel; the graph gives each side its own number), so the edge is placed by sequence: the right one goes on with the base after the place where the left one's last 1,000 bp lie in it. Stage 10 does the same between chains. Where the last 1,000 bp fit several places about alike, as in many repeats, the graph's length stands; where another place fits them clearly better, the edge moves there, also inside a repeat. If an indel over 20 bp lies within those 1,000 bp, the last 300 or 100 bp place the edge. Two limits: the place is looked for within 1% of the overlap (300 bp at least), and an indel over 20 bp that lies within 100 bp of the end is mostly not placed. `join_bases.tsv` (stage 15) lists such a join as `differs`, but not if it lies in the last 20 bp or so.
3. **Round 2.** Drops contained and high-copy chains, and adds exact end-to-end overlaps as links. 13Q010: 568 chains to 274.
4. **Join verification.** Reads across every join. Under 3 reads breaks it. From ploidy 2, `join_phase.py` also asks whether each join keeps to one haplotype: its overlap has to differ from the other haplotype, or single reads have to reach a differing site on both sides. Where 3 or more reads show a change of haplotype the join is broken by rule. The joins that stay open go to stage 05 ([D03](decisions/D03_weak_joins.md)).
5. **Restored arms** if collapsed. Arms next to a collapsed node were dropped because reads land on the node, which loses an allele. One is restored where the node has fewer kept paths at that end than haplotypes. They return in stage 06.
6. **Length scale.** Mean chromosome length over 36 Mb, measured from the final chains and kept for the build. It multiplies the chromosome-scale windows of later stages ([SETTINGS](SETTINGS.md)). The report gives it, and an alarm when it is far from the citrus value of about 1.

## 05_hic_chains, then D04 (about 1.6 h)

Hi-C to the final chains, keeping pairs at MAPQ >= 1 and NM < 3. **This is the only Hi-C mapping, and the driver runs it** (`bwa mem -5SP`, `samblaster`, then `scripts/hic_pairs.py`, which keeps pairs as HapHiC's `filter_bam` did): there is no earlier Hi-C step (`01_genes/` is compleasm on the unitigs). The target also holds every unitig stage 04 set aside as high-copy, named `decoy_*`, so that organelle reads do not land on nuclear insertions as if unique ([RECORD](RECORD.md), "Organelle Hi-C on nuclear insertions"); pairs touching a decoy are dropped. `reset 05_hic_chains --remap` is needed to redo the mapping, since `09_hic_map` is kept otherwise.

**A large Hi-C library in chunks.** The mapping is one `bwa mem` pipe, so its time grows with the library: HG002's 441.7 M pairs would have taken about a day as one job. It was split and mapped in parallel instead, outside the driver ([HPC](HPC.md); jobs and times in [RESOURCES](RESOURCES.md), HG002):
1. In `09_hic_map/`, write `targets.fasta` (the chains plus the `decoy_*` unitigs) and its bwa index with the stage script's own lines.
2. Split R1 and R2 into the same number of chunks, keeping pairs in step (`seqkit split2 -p 8 -1 R1 -2 R2`).
3. Map each chunk in its own job with the stage's `bwa mem -5SP` and convert to BAM **without sorting**, so that each pair's records stay together, as `samblaster` needs.
4. In one job, stream the chunk BAMs through one `samblaster`, with the header from the first chunk only, then `samtools view -F 3340` to `HiC.bam`, and `hic_pairs.py` with the stage's arguments to `pairs.tsv.gz`; write `pairs.tsv.gz.target` with `target_sum chains.fasta` (from `stages/lib.sh`), as the stage does. One `samblaster` over all chunks marks duplicates across the whole library, as the single pipe does; one per chunk would miss duplicates in different chunks.
5. Run the driver: it finds the outputs and their checksum, skips the mapping and writes the report.

Say in the work directory's `README.md` that stage 05 was mapped in chunks.

**Joins that skip sequence.** `10_groups/join_skips.d04.tsv` lists joins on a short overlap where a dropped unitig links the same two unitigs with longer ones and another length, with the reads for each length ([D04](decisions/D04_chimeric_chains.md#also-at-d04-a-join-that-skips-sequence)). It reads stage 04's mapping once: 5 to 60 s.

**Hi-C allele rescue, decided at D04.** Whatever the setting, this stage also keeps pairs with an allele-ambiguous end, and lists the Hi-C-blind chains that grouping will leave unassigned (`09_hic_map/rescue_signal.txt`, with their gene copies). At ploidy 2 only, deciding `hic_allele_rescue` here costs nothing (above it the driver refuses the setting); later it costs `reset 07_group` or more ([D04](decisions/D04_chimeric_chains.md)). If collapsed, the stage also lists collapsed hubs on the chains D04 will break (`10_groups/hub_cores.d04.tsv`), so their breaks go in with the chimera breaks.

**Joins that change haplotype, from ploidy 2.** Every join stage 04 left open is broken on a scratch layout, and the pieces are grouped with `group_joint.py`, whatever `group_method` is. A join whose two sides go to the two haplotypes of one chromosome, with clear Hi-C on both, is proposed as a break in `10_groups/phase_breaks.d04.txt` ([D04](decisions/D04_chimeric_chains.md#also-at-d04-joins-that-change-haplotype)). The trial layout is thrown away and nothing is broken without D04.

## 06_evidence (about 40 min)

Applies D04 breaks without remapping Hi-C. A break marked `inside` first cuts its unitig into pieces (`split_unitigs.py`, ploidy 2 only): every unitig-level file a later stage reads is written again under `12_broken/unitigs/` with the pieces in place of the unitig, the cuts are listed in `12_broken/unitig_cuts.tsv`, and the two sides of each cut are a link (`12_broken/cut_links.tsv`) that grouping, ordering and the build treat as a graph join with nothing to trim. The stage report lists the cuts; the stage 11 report checks that each cut link is joined. Restores **connectors**: dropped unitigs that are the graph path between two chain ends (`restore_connectors: true`). Unused ones are dropped again at `11_build`. Then gathers everything grouping needs: reads to the broken chains, allele table, Hi-C density, repeat fraction, telomeres, graph and read links at chain ends, and depth class. The driver then measures the library's Hi-C density H and sets `min_within` to 0.13 x H for the rest of the build ([SETTINGS](SETTINGS.md)).

## 07_group, then D05, D06, D14

With `hic_allele_rescue`, chains left unassigned are placed by allele-ambiguous Hi-C (`10_groups/groups.rescued.tsv`); the chains it leaves out, and why, are in [D04](decisions/D04_chimeric_chains.md). Without it, the same step runs on a copy (`10_groups/rescue_preview/`) and the report says what it would place. With genes on the unitigs, `10_groups/genes_placed.txt` counts genes short of a copy and those the rescue, or its preview, makes whole.

Hi-C clustering under the allele-conflict constraint: two chains that are alleles cannot share a group. Diploids use `hap_first`, because chromosome-first clustering failed on divergent homologs. Above ploidy 2, shared chains also get a dosage: which of the haplotypes carry them ([D14](decisions/D14_shared_chains.md)). If collapsed, at ploidy 2, short hubs that miss a haplotype are then shared where the graph forks to both haplotypes, and the others get ready rows for D14 (`10_groups/groups.cores.edits.tsv`; `place_cores` turns the sharing off or widens it, [D14](decisions/D14_shared_chains.md)). Parts of the graph that stay out as a whole because their two-copy hubs are in no group are listed with the genes they hold, and their hubs get ready rows too (`10_groups/groups.unplaced_hubs.tsv`). If collapsed, also scans for chains running through a fork (`10_groups/chain_forks.txt`), which cannot be seen until groups exist. **Check:** chromosomes x ploidy groups, bridges within groups, at most 2 telomeric ends each, and any `HUB` rows: a break costs a read mapping, so settle them before ordering.

## 08_bridges, then D07

Applies group edits. If collapsed, writes one copy of each shared chain per haplotype and rewrites groups, AGP, pairs, links, stats and telomeres. Finds graph paths between group ends, up to `hops` steps (12 by default), and ranks them by the reads over the places where they differ ([D07](decisions/D07_telomere_tips.md#how-paths-are-ranked)). Where two ends have both a path and a graph link the builder would take first, the reads for each are counted (`13_scaffold/bridges/direct.tsv`, [D09](decisions/D09_order.md)); most builds have no such pair, and then no read is mapped.

**`group_method: joint`** replaces this step's `hic_group.py` with `group_joint.py` ([SETTINGS](SETTINGS.md), [D05](decisions/D05_group_count.md)). It needs no seeds, thresholds on flatness, or repairs: sets and haplotypes are the grouping with the best total of pairwise log-odds, shared chains included from the start. Above ploidy 2 the number of haplotypes in a set comes from its alleles, and a shared chain's haplotypes from its depth and the score (`groups.dosage.tsv`). The first has run on one real build, a triploid; the dosage on made-up genomes only. Build with `cluster` there ([D05](decisions/D05_group_count.md)).

## 09_order, then D09, D10 (minutes; up to 70 min with `search`)

One run of `order_count.py` orders every group (`order_method: count`, the default since 0.3.40; [SETTINGS](SETTINGS.md), [D09](decisions/D09_order.md)). It scores an order by the pairs seen against the pairs that order predicts, so a chain Hi-C sees badly gains nothing by being pushed aside. Links that nothing competes with are kept; each choice among competing ones is tried on the whole group. Its C core (`order_count.c`) tries every block move and reversal. Groups of over 110 runs are searched in windows and lumps, which keeps time from growing with the fourth power of their size. Chains Hi-C hardly sees, satellites mostly, are put in last, where their own pairs say. Where two ends in ribosomal DNA could be the sides of one array but the order keeps them apart, an order that joins them is proposed if it scores higher with megabases missing between; it is never applied. It needs a C compiler, which stage 01 checks for.

**`order_method: search`** runs `hic_order.py` instead, the default before 0.3.40. A build it ordered keeps it until stage 09 is reset. Orders each chromosome's groups in parallel. Hi-C sets the base score. The search climbs from a greedy order to convergence (the round cap scales with the group's chains), then tries escapes the single block moves cannot make: a telomeric chain moved to an end, a double in-place reversal, and climbs from orders that honour an unhonoured link. On collapsed builds the half-weight cross-check search runs first, and the real search also climbs from its order. Random restarts are off since 0.3.18: on six genomes they beat the greedy start twice in 563 runs, and at human scale they cannot converge in affordable time. Graph and read links, and telomeres, carry a bonus large enough to act as near-hard constraints, which follows from the evidence order. The reference check is an alarm, and `unhonoured.py` tests order without a reference.

The search's scoring runs in a small C kernel (`order_kernel.c`), which the stage compiles once into `12_shared/by_chrom/`. It gives the same orders, logs and LLRs to the bit as the Python code, and is hundreds of times faster on groups of a few hundred chains: on HG002 a 402-chain group takes 15 minutes. If no C compiler is found, the stage prints a warning and the search runs in Python with the same results. That is fine for citrus, but on human-sized groups it can take days (RECORD, "An exact C kernel for the ordering search"). Each chain pair's score is tabulated once and read from the table after that (0.3.21); a process keeps at most 4 GB of tables, and the report raises an alarm when a group needs more or the search ran in Python. The climb tries every block at every position, scoring each move by the pairs it changes (0.3.22), so time grows with about the fourth power of the number of chains.

## 10_arms_tails, then D17, D15, D16

Sets names, chooses arms at bridges (jointly if collapsed), builds once, then lists one-sided tails and tests them. Names are conventions: `<chrom>_h<k>`, with arbitrary haplotype numbers, and `flip` writes a scaffold in the reference's direction only. To set names yourself, copy `13_scaffold/names.tsv` to `edits/names.tsv`, change it, and `reset WORK 10_arms_tails`. `flip` is against the way the order is written, and stage 09 can write the same order from its other end: keep the `chains` and `ref` columns as they are, also where you change `flip`, and stage 10 turns `flip` with the order (`12_shared/names.check.tsv`; the report says which). It does not where the chains are in another group since a regrouping, are gone, or were turned without the rest of the scaffold: the report raises those names. **Nothing here changes layout except accepted tails.**

**Check, before tails (D16):** the tangle check ([TANGLES.md](TANGLES.md)).

- If collapsed, `12_shared/chain_forks.tsv` lists `LOST` rows. In each, a placed or tail chain runs through a 2x hub, and the hub's other exit reaches an unplaced 1x chain. The report names them, and says which scaffolds hold how much of each lost chain already.
- Look for tails that stop inside a small tangle short of unplaced telomeric chains.
- With `hic_allele_rescue`, `12_shared/rescue_swaps.tsv` lists Hi-C gaps that swapping two chains between homologs would close ([D16](decisions/D16_tails.md)).

**Direction:** `12_shared/homolog_direction.tsv` compares each pre-build scaffold with its first homolog. The report flags one written in reverse: list it in `edits/flip.txt` now, which stage 12 applies before mapping reads ([D12](decisions/D12_sv_calls.md)). Stage 11 has no stop, so this is the last stop before stage 12.

**Sequence written twice:** `12_shared/gap_copies.tsv` lists sequence the pre-build holds twice on one scaffold, both times at a gap. An alarm, but for ends that agree inside a repeat; join the two chains or leave one out before stage 12 ([D16](decisions/D16_tails.md#sequence-written-twice-at-a-gap)).

**Genes on tails:** with genes on the unitigs, `12_shared/tail_genes.tsv` gives each tail's genes and how many have no full set of placed copies elsewhere. They make a tail worth testing; they do not pass it ([D16](decisions/D16_tails.md)).

A break or a TTT result goes in as edits, followed by a `reset` back (`06_evidence --remap` for a break). Doing it here costs a stage-06 mapping, against stages 12-15 if it is found after validation. On GammaCitrus both chr5 telomeric arms and a 779 kb lost allele were behind such forks.

## 11_build

Writes scaffolds, junctions, placements and unplaced sequence. Chains with too little Hi-C to place are left unplaced. **Check:** `build_scaffolds` places a chain by density within it, not evidence for its position, so run `scripts/review/weak_placed.py` (with the pairs of `12_broken`, not those of `12_shared`, which name copies). It repeats stage 10's direction check with the tails (`13_scaffold/homolog_direction.tsv`). Stage 11 does not stop, so `run` goes on to stage 12: a flag raised only here is acted on at D11, for `reset 12_fill` ([D12](decisions/D12_sv_calls.md)).

## 12_fill, then D11 (about 1 h)

**Freeze the order first: this mapping is costly.** Reads across gaps with unique anchors in both flanks, agreeing with each other. If collapsed: two masked targets, since reads cannot anchor over sequence present twice, a fill per haplotype, and no `--target`, since excision would treat true shared copies as false duplication.

**Check:** sum of AGP sequence and gaps equals FASTA length. Most gaps stay open, and that is correct: most gaps have no spanning read. The report lists scaffolds much shorter than their homolog, and gap edges whose read tails mostly enter one unplaced sequence (`14_readfill/gap_tails.tsv`). Both are prompts to look behind the gap ([D11](decisions/D11_gap_closures.md)), not grounds to place anything.

## 13_rawreads, then D18 (1-2 h; optional)

Streams raw reads into minimap2 against the same targets as the corrected reads. Compares them at gaps and control sites, extracts reads near gaps, re-fills (with the consensus of the reads that agree), and audits every read-derived join, old and new. Repeats the tail scan with raw reads (`17_raw_reads/gap_tails.tsv`), since correction loses reads near gaps. Lists pairs of scaffold ends, gap edges and unplaced chains that raw reads join (`17_raw_reads/end_joins.tsv`).

## 14_apply_joins

Takes stage 13's candidate, reopens the joins in `edits/join_decisions.tsv`, then puts the sequences of `edits/manual_fills.tsv` into their gaps ([D18](decisions/D18_raw_read_joins.md)). Writes `15_final_raw/`, leaving `15_final/` as it was. Without raw reads it starts from `15_final/`, and runs only when one of the two files has rows. A row added after stage 14 or 15 has run needs `reset 14_apply_joins`.

**Check:** the report lists each manual fill. A row that does not fit exactly stops the stage, and `15_final_raw/` stays as it was before.

## 15_validate, then D12, D13 (about 1.5 h)

On the final files only: size and N50, telomeres, dosage against the reference, Hi-C lifted to final coordinates, contact maps and crosstalk, phase scan, depth by class, homolog alignments and inverted blocks with breakpoint evidence, tail joins, corrected reads across every join with no gap (`join_reads.tsv`; the report names the weak ones), whether each such join keeps every base once (`join_bases.tsv`), connected unplaced tangles (`unplaced_components.txt`), Juicebox files, and compleasm **on the unplaced sequence too**. Genes in unplaced sequence and missing from every haplotype point to an ordering or placement error ([D09](decisions/D09_order.md)). The report raises an alarm when a haplotype is under `compleasm.min_complete` (95%) complete, or when more than 1% of gene copies are short on the scaffolds and some of those genes are complete in unplaced sequence. At ploidy 2 it also writes **unlocalized scaffolds** (`unloc/`: chromosome known, position not), which are part of the assembly handed over ([D13](decisions/D13_user_decisions.md)). **Read `compleasm/complement.txt` before the per-haplotype scores:** haplotype numbers are arbitrary across chromosomes, so with translocations "all h1 scaffolds" is not a complete set ([RECORD](RECORD.md), "Gene sets across translocations").
