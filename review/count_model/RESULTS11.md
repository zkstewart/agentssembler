# Count model, eleventh round: the seven overlap joins made in the 14Q044 trial

Run 2026-12-18 by Claude (Opus 5.5) in `GENOMES/14Q044` on the HPC, as agreed with the user. It follows [RESULTS10.md](RESULTS10.md). I rebuilt the trial `trial_count_model_workdir` from stage 09 with agentssembler 1061beb (0.3.35) and joined the seven overlaps that RESULTS10 found. **The adopted build `agentssembler_workdir` is still the current build and nothing in it changed**: I only read it, and its Juicebox file has the same md5 as before (c21a1b81). The trial stops before D13, which is the user's.

**In short.** All seven rows passed D10's checks and were joined. The build log says `joined` for each, at 0 to 6 differences. RESULTS10's predictions hold:

| | Predicted | Round 11 |
|---|---|---|
| Duplicated genes | 35 | 35 (17 + 18) |
| Gaps | 25 | 25 |
| Size | about 0.49 Mb less | 485,882 bp less |

- **Order:** unchanged. Two groups are written from the other end.
- **Genes:** no gene is lost. Every gene complete in round 9 is still complete. Gene copies short stay at the same 28.
- **chain0035/chain0001:** the 41 kb overlap is held once on the other haplotype, appears nowhere else in the chains, and 8 raw reads run through it.
  - The site's round-9 read "contradiction" and its gap tails to every chromosome came from a ~150 bp high-copy repeat. It sits in the first 207 bp of chain0035, just outside the overlap.
  - The reads do not hold those 207 bp, and the build cut them with the overlap.
  - Had the scaffold been written from the other end, the builder would have kept them (see "For the code").

## What was done

1. **Code.** I uploaded 1061beb to `workdir/tools/agentssembler_1061beb/`. Stages 01-06 keep 158ed75, and 07-08 keep f89baae.
2. **Proposals.** I ran `reset WORK 09_order --keepDecision` (round 9's outputs went to `archive/20261218_064911`), then `run`. That gave [`overlap_joins.edits.tsv`](results/round11/overlap_joins.edits.tsv) with the 7 rows expected.
   - The order was identical to round 9's.
   - The same 7 pairs, 485 kb, were in `written_twice.tsv` as `sequence` ([before](results/round11/written_twice.before_links.tsv)).
3. **Checks (D10).** Two jobs, described below. I accepted all seven rows.
4. **Links.** I wrote the seven rows into `edits/order_links.tsv` with my reason in each ([order_links.tsv](results/round11/trial_edits/order_links.tsv)).
   - The chain0055-/chain0099+ `overlap:111462` row replaces the `curated` row.
   - chain0174 and chain0196 were not regrouped.
5. **Run.** I ran `reset 09_order --keepDecision` again (that first run went to `archive/20261218_073217`), then stages 09-15 in four jobs.
6. **Decisions.**
   - D09 was kept as recorded in round 9.
   - D10, D16, D11, D18 and D12 were made again from the new reports ([trial_decisions/](results/round11/trial_decisions/)). **D13 is not recorded.**
   - The trial's `README.md` is updated ([trial_README.md](results/round11/trial_README.md)).

## The D10 checks

For each row I built the joined sequence: 150 kb of chain a up to and including the overlap, then 150 kb of chain b after it ([joincheck.py](results/round11/tools/joincheck.py)). Then:

- **The other haplotype.** I aligned the joined sequence to all chains (minimap2 `asm10`, secondaries kept; [joined_vs_chains.paf](results/round11/joincheck/joined_vs_chains.paf)). The test is whether a homolog chain runs through the stretch, or whether two of them meet in it once.
- **A repeat?** I aligned the overlap alone to all chains (`asm20`, up to 100 hits; [overlap_vs_chains.paf](results/round11/joincheck/overlap_vs_chains.paf)) and read `10_groups/chain_repeat.tsv`.
- **Raw reads.** Every raw read of 35 kb or more (about 0.3 M of 31 M) was streamed from the BAM to the seven joined sequences (minimap2 `lr:hq`). I kept alignments with MAPQ 20 and 75% matching bases.
  - A read **through** the overlap holds it once, with both chains' own sequence around it.
  - A read that runs from one chain to the overlap's far edge and then turns into other sequence would argue for two copies ([rawjoin.py](results/round11/tools/rawjoin.py), [rawjoin_detail.py](results/round11/tools/rawjoin_detail.py); [rawjoin.tsv](results/round11/joincheck/rawjoin.tsv), [rawjoin_detail.tsv](results/round11/joincheck/rawjoin_detail.tsv)).

| Row (group, scaffold) | Overlap | Hi-C across | Repeat (31-mers) | Other haplotype | Elsewhere | Raw reads through (≥0.5 / ≥10 kb each side) | Turn away at an edge |
|---|---|---|---|---|---|---|---|
| chain0028b-\|chain0021b- (g01, chr5_h1) | 49,558 | 24 of 28.9 | 0.6%, 0.7% | chain0028+\|chain0021- (g02), graph-linked, meet in it | connector chain8060 | 0 / 0 (56 enter) | 0 |
| chain0077+\|chain0044+ (g04, chr2_h1) | 98,087 | 83 of 96.7 | 5.4%, 2.8% | chain0014 (g05) runs through, one alignment of 334 kb | none | 0 / 0 (66 enter) | 0 |
| chain0136+\|chain0080- (g05, chr2_h2) | 28,149 | 50 of 52.9 | 2.2%, 0.9% | chain0140 (g04) runs through, 34 kb on | chain0079 (g04, 26 kb of it) | 14 / 4 | 0 |
| chain0035-\|chain0001+ (g06, chr7_h1) | 41,269 | 82 of 78.4 | **60.3%**, 7.8% | chain0020\|chain0094 (g07), graph-linked, meet in it | none | 8 / 5 (longest 100 kb) | 0 |
| chain0055-\|chain0099+ (g10, chr4_h2) | 111,462 | curated link | 5.2%, **51.8%** | chain0058 (g09) runs through, 27 kb on | chain0093 (g09, 41 kb of it) | 0 / 0 (74 enter) | 0 |
| chain0137-\|chain0174- (g16, chr1_h2) | 103,204 | 2 of 1.0 (blind) | 2.2%, 1.2% | chain0150 (g15) and chain0196 (unassigned) | connectors chain8037, 8047, 8077, 8091 | 0 / 0 (85 enter) | 0 |
| chain0085+\|chain0043+ (g17, chr6_h1) | 53,446 | 16 of 32.5 | 0.8%, 1.0% | chain0083 (g18) runs through, 63 kb on | none | 4 / 1 | 0 |

- **The order at each junction** is round 9's, and no order flag is on any of these junctions. chain0137|chain0174 has almost no Hi-C (a blind junction between two short chains), but the telomeres hold g16's order and the two chains begin with the same 103 kb.
- **The other haplotype** holds each stretch once:
  - For four rows, one homolog chain runs straight through it.
  - For three, two homolog chains meet in it, joined in the graph. Their own neighbours overlap there once.
  - At chain0035|chain0001, the homolog side has a 36 kb stretch after the overlap that `asm10` does not align to chain0001. It is the same length, so I read it as diverged sequence, not a second copy.
- **Elsewhere:** the overlaps appear only on these chains, their homologs and connectors. None is a dispersed repeat.
- **Raw reads:**
  - 26 reads cross the three shorter overlaps (28, 41 and 53 kb). In the full CIGARs ([through_vs_joined.paf](results/round11/joincheck/through_vs_joined.paf)), none has an indel of 20 bp or more there.
  - The four overlaps of 50 kb or more have none: 56 to 85 reads enter each from one side or the other, but none is long enough to cross.
  - At no join does a read run to an edge and turn into other sequence. Reads that stop inside an overlap with sequence clipped do so at scattered depths, not at an edge.
  - The clipped piles in each joined sequence lie away from the overlaps, except at chain0035.

### chain0035 and chain0001

chain0035 is 60% repeat, so this row needed the most care. In round 9 it was also the site of a Hi-C gap with:
- **a read call of "contradict":** 2,939 clipped alignments next to the gap, and 0 reads across;
- **gap tails to every chromosome.**

In the raw reads streamed to the joined sequence, 5,727 alignments of about 154 bp (median 154, 90th centile 164) start and end at one place:
- **Where:** the first ~207 bp of chain0035. The dovetail in `alleles.dovetails.tsv` starts at chain0035:207, so those bp lie just outside the overlap.
- **What it is:** a short high-copy repeat at a unitig end. That explains round 9's "contradiction" and its gap tails.

The eight reads that cross the join show where the 207 bp go. Over those 207 bp of chain0035 each read has 122 to 125 differences. Over the next 207 bp it has 1 to 7, and over a control 2 kb inside the overlap 0 to 11. Over the same stretch they match chain0001.
- **So:** chain0001 holds the true sequence there, and chain0035's first 207 bp are not in the genome next to this overlap.
- **The build:** g06 writes chain0001+ then chain0035+, so the builder cut chain0035 by the full 41,269 bp: the overlap and the 207 bp. The AGP has `utg000035l` 1-4,148,120, where chain0035's first component is 1-4,189,389. Nothing of the stub is in the scaffold.

The chr7_h2 Hi-C gap chain0008-|chain0094- (24,876,812) is the homolog's site of the same repeat. It has 3,979 gap tails and was round 9's other "contradict" junction.

## The build

The `curated overlap` lines of `13_scaffold/build.log` ([build.curated_overlap.log](results/round11/build.curated_overlap.log)):

| Row | Identity | Differences | Length change in chain b | Result |
|---|---|---|---|---|
| chain0028b-\|chain0021b- | 0.99996 | 2 | | joined |
| chain0077+\|chain0044+ | 0.99994 | 6 | | joined |
| chain0136+\|chain0080- | 1.00000 | 0 | | joined |
| chain0035-\|chain0001+ | 0.99993 | 3 | 203 bp shorter | joined |
| chain0055-\|chain0099+ | 0.99997 | 3 | 3 bp longer | joined |
| chain0137-\|chain0174- | 0.99996 | 4 | 3 bp shorter | joined |
| chain0085+\|chain0043+ | 0.99993 | 4 | 7 bp longer | joined |

Five of the seven needed the 0.3.35 alignment.

**The order is unchanged.** Every group has the same chains in the same order as round 9. g05 and g16 are written from the other end, as RESULTS10 said ([order.trial.tsv](results/round11/order.trial.tsv)).
- `written_twice.tsv` keeps only its two rows with a chain between ([written_twice.trial.tsv](results/round11/written_twice.trial.tsv)): chain0100+|chain0075+ (19 kb, round 9's row) and chain0062-|chain0035- (161 kb, with chain0090 between).
- The order flags are round 9's 15.
- The stage 10 rescue-swap alarm on chr5_h1 is gone: that Hi-C gap is now the chain0028b|chain0021b join.

## The builds compared

[compare.txt](results/round11/compare.txt) is `agentssembler compare` of the trial against the adopted build.

| | Trial, round 11 | Trial, round 9 | Adopted |
|---|---|---|---|
| Duplicated genes, h1 + h2 | **17 + 18 = 35** | 18 + 23 = 41 | 21 + 19 = 40 |
| compleasm single, h1 / h2 | 98.97% / 98.79% | 98.93% / 98.61% | 98.68% / 98.68% |
| Gene copies short of 2 | 28 (19 genes) | 28 (19 genes) | 34 (25 genes) |
| Gaps before filling / after | **25 / 25** | 32 / 32 | 30 / 30 |
| Size of the 18 scaffolds | **615,760,023** | 616,245,905 | 614,952,542 |
| Contig N50 | 24.88 Mb | 21.67 Mb | 22.44 Mb |
| Unplaced | 93 sequences, 12.17 Mb | 93, 12.17 Mb | 99, 13.80 Mb |
| Telomeric ends; telomere to telomere | 35 of 36; 17 of 18 | 35 of 36; 17 of 18 | 35 of 36; 17 of 18 |
| Inverted homolog blocks | 3 | 3 | 4 |

- **Size:** 485,882 bp less than round 9. That is the seven overlaps (485,175 bp) and their seven 100 bp gaps, with the builder's 7 bp of indels.
- **Gaps:** no build closes a gap with reads, so the counts before and after filling are the same.
- **Gene copies short:** the same 28 as round 9, gene for gene. Per gene, none is short more often than in the adopted build.

**Genes.** No gene complete in round 9 is short in round 11, on either haplotype ([gene_trace.r11_vs_adopted.txt](results/round11/genes/gene_trace.r11_vs_adopted.txt)).
- **No longer duplicated:**
  - 299899at71240 (chr1_h2, chain0137|chain0174);
  - 691573, 837924, 870810 and 920301 at71240 (chr4_h2, chain0055|chain0099);
  - 875607at71240 (chr5_h1, chain0028b|chain0021b).
- **Newly duplicated:** none.
- **Against the adopted build:** no gene is duplicated in the trial and on neither haplotype of the adopted build.
  - Six are duplicated in the adopted build and not in the trial. Five are the chain0055|chain0099 and chain0028b|chain0021b copies, which the adopted build still holds twice.
  - The sixth, 922922at71240, is on chain0111|chain0063, the pair only the adopted build has (RESULTS10).

## D10 to D12

- **D10:** the seven links and the checks above. The 161 kb chain0062|chain0035 row, with chain0090 between, is not a neighbour pair and is left.
- **D16:**
  - Pre-build placed 615.8 Mb.
  - There are 0 tail candidates.
  - Only chain0195 (0.11 Mb) is left out as `hic_not_decisive`, as in round 9.
  - The rescue-swap alarm is gone (see above).
- **D11:**
  - 25 gaps, none closed by reads; contig N50 24.88 Mb.
  - chr7_h1 has no gap now, and its gap tails are gone.
  - The chr1_h2 alarm is now 1.5 Mb (6%) shorter than chr1_h1, from 1.4 Mb, because chr1_h2 lost its second 103 kb.
- **D18:**
  - There are 0 read joins.
  - The same three gap sites as round 9 have a raw q20 spanner (3 of 25).
  - Stage 13 does not look at the joins, which are no longer gaps. The raw-read checks above stand in for it.
- **D12:**
  - The round-9 rows were re-tested on this build ([sv_calls.tsv](results/round11/trial_tables/sv_calls.tsv), 11 rows; generator [make_tables.py](results/round11/tools/make_tables.py)). Candidates and inversion tests are round 9's.
  - Three rows move because they lie after a join: the chr7_h1 reference repeat, chr2_h1 chain0038b|chain0039 and the chr6_h1 end.
  - [curation_targets.tsv](results/round11/trial_tables/curation_targets.tsv) has 15 rows:
    - The round-9 chr1_h2 copy and chr5_h1 rescue-swap rows are replaced by rows for those two joins.
    - There is a row for each of four other joins: chr7_h1, chr2_h1, chr2_h2 and chr6_h1.
    - The chain0099 row now describes its overlap join; the remaining rows are round 9's.

## For the code

These are not changed here, as asked. They are for the scripts' author:

1. **A dovetail that stops short of a chain end.**
   - `written_twice.py` gives N as the overlap plus the bp it stops short of the chain end. Here that is chain0035's 207 bp stub, so N = 41,269 against an overlap of 41,062.
   - `build_scaffolds.py` cuts the chain written second, aligned against the full N of the chain written first.
   - In this build chain0035 is written second, so the stub went with the cut. If g06 had been written from the other end, chain0035 would come first and keep all of its N bp. chain0001 would lose only its overlap, so the 207 bp stub, which the reads do not hold, would stay at the join.
   - The builder could cut the first chain's overhang as well, or the proposal could give the two chains' cuts separately.
2. **Stage 13 no longer sees the joined sites.** The raw-read evidence for an `overlap:N` join has to come from a separate check like the one here. An audit of `overlap:N` joins at stage 13 would cover that, as it does for read joins.

## Juicebox files

The trial's files are rebuilt from this build:
- **Location:** on the user's machine at `GENOMES/14Q044/diag/count_model/r11/juicebox/trial/`, with `out_JBAT.hic` (69 MB, md5 453aeecc) and `out_JBAT.assembly`.
- **Coordinates:** [trial.regions.jbat.tsv](results/round11/juicebox/trial.regions.jbat.tsv) gives Juicebox coordinates for the seven joins (±500 kb) and for round 9's regions, moved where a join lies before them.
- **The adopted build:** its files are unchanged. They are still in `GENOMES/14Q044/diag/count_model/r9/juicebox/adopted/`, with their coordinates in [round 9's](results/round9/juicebox/adopted.regions.jbat.tsv).

## Time and memory

| Job | What | Wall time | Peak memory |
|---|---|---|---|
| d09 (twice) | stages 09-10 to D16 | 30 s each | 0.8 GB |
| joincheck | joined sequences to chains; raw reads ≥ 35 kb to the joins | 32 min (BAM stream 31 min) | 1.3 GB (minimap2) |
| cigar | 26 crossing reads realigned with CIGARs | 4 min | small |
| d11 | stages 11-12 to D11 | 55 min | 5.0 GB |
| d18 | stage 13 to D18 | 2 h 8 min | 14.4 GB |
| d12 | stages 14-15 to D12 | 1 h 52 min | 9.2 GB |

## What could not be checked

- **The four longest overlaps** (50, 98, 103 and 111 kb) have no raw read long enough to cross them. For those, the other haplotype, the absence of other copies, and the absence of any read turning away at an edge are the evidence.
- **The reference** was not used to decide anything. As in earlier rounds, the HG002 assembly stays blinded.
- **The other rows of the trial** (the chr2_h1 satellite stretch, the chr6 end phase, chain0120 placed on Hi-C alone, and chain0174 and chain0196 on the other haplotypes from the adopted build) are as in round 9, still open for D13.
