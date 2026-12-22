# Resources

Measured threads, memory and time per step, from real builds, to choose `compute.threads` and, on an HPC, each job's request. Local or HPC, the advice is the same: **pick a thread count that fits within your memory limit, using the measurements below.** The pipeline does not adjust threads to memory. Add each new build's measurements here, with its input sizes.

## Unitig self-alignment (stage 02)

The step that needs the most memory: `minimap2 -x asm20 -c -N 20`, the unitigs against themselves. Its memory grows with `-t`. Every other step of the citrus builds below fitted in 30 GB at 16 threads; for HG002 see its own section.

| Build | Unitigs | Where | Threads | Peak memory | Wall | Result |
|---|---|---|---|---|---|---|
| 292 | 748 Mb | local, 30 GB | 6 | 21.7 GB | – | completed |
| 17Q020 | 692 Mb | PBS job, 80 GB requested | 16 | 39.9 GB | 4.5 min | completed |
| 14Q046 | 716 Mb | local, 30 GB | 16 | – | killed after about 3 min | out of memory |
| 14Q046 | 716 Mb | local, 30 GB | 6 | not measured | 7.5 min | completed |
| HG002 | 6,061 Mb (2,058 Verkko pieces) | PBS job, 200 GB requested | 24 | 83 GB | 62 min | completed |

The two measured peaks fit about **11 GB plus 1.8 GB per thread** for about 700 Mb of unitigs. That is two points, so treat it as a starting estimate and keep headroom. **It does not scale in proportion to unitig size:** at 24 threads it gives about 54 GB for 700 Mb, and HG002's 6 Gb, nearly nine times as much, peaked at 83 GB. HG002's unitigs were few and long Verkko pieces, so a hifiasm unitig set of that size may need more. Examples:
- A 30 GB workstation: 6 threads (about 22 GB) leaves room for the rest of the machine; 16 threads did not fit.
- A job allowed 64 GB: 16 threads (about 40 GB) fits; about 28 threads is the most the estimate allows.

The index is kept whole at any size (`-I 1000G`, since 0.3.41). On a 0.61 Gb citrus genome it took 6.9 GB for each Gb with `asm20` and 4.3 with `lr:hq` (4 threads, index only), so a target over 8 Gb, which minimap2 used to split, now needs more memory than before.

If the step is killed anyway (exit 137, or the OOM killer in `dmesg`), delete the `.part` file and run the stage again with fewer threads ([PROCESS](PROCESS.md), stage 02).

## A whole build on an HPC (17Q020)

QUT aqua, PBS, run through hportalc ([HPORTALC](HPORTALC.md)). Inputs: 692 Mb of unitigs, 36.4 GB of corrected ONT reads, a 42.5 GB raw ONT BAM, 2 x 4.4 GB of Hi-C reads (17.4 M pairs kept); diploid, 9 chromosomes, `collapsed` false, 634 Mb placed. Every job is in that build's `job_resources.tsv`. Requests leave headroom over the peaks; scale by input size for other genomes.

| Job covers | Stops at | Wall / peak memory | Suggested request |
|---|---|---|---|
| 01 (compleasm on unitigs) | (parallel) | 23 min / 5 GB | 24 cpus, 16G, 2h |
| 02: ONT reads to unitigs | (parallel) | 21 min / 8 GB | 24 cpus, 24G, 3h |
| 02: unitig self-alignment | (parallel) | 4.5 min / 40 GB (16 threads) | 16 cpus, 64G, 2h |
| 02: unitigs to reference | (parallel) | 7 min / 17 GB (8 threads) | 8 cpus, 32G, 2h |
| 02 report, 03 | D01 | 43 s / 0.1 GB | 24 cpus, 8G, 1h |
| 04 | D03 | 47 min / 18 GB | 24 cpus, 48G, 3h |
| 05 (bwa Hi-C) | D04 | 56 min / 13 GB | 24 cpus, 32G, 3h |
| 06-07 | D05 D06 | 26 min / 5 GB | 24 cpus, 16G, 2h |
| 08 | D07 | 2 min / 7 GB | 24 cpus, 16G, 1h |
| 09 | D09 D10 | 1 min / 0.7 GB | 24 cpus, 8G, 1h |
| 10 | D16 | 20 s / 0.1 GB | 24 cpus, 4G, 1h |
| 11-12 | D11 | 19 min / 5 GB | 24 cpus, 16G, 2h |
| 13 (raw reads) | D18 | 50 min / 13 GB | 24 cpus, 32G, 3h |
| 14-15 (validation, compleasm on haplotypes, Juicebox files) | D12 D13 | 1 h 36 min / 9 GB | 24 cpus, 32G, 4h |
| A D13 trial from 09 to D12/D13 | D12 D13 | 3 h / 14 GB | 24 cpus, 32G, 6h |

## A whole build on an HPC (HG002, 6 Gb)

QUT aqua, PBS, run through hportalc, 0.3.10. Inputs: 6,061 Mb of unitigs in 2,058 pieces (Verkko contigs split at their gaps), 136.8 Gb of duplex nanopore reads used as corrected (114 GB gzipped FASTQ), no raw reads, 2 x 56 GB of Hi-C reads (441.7 M pairs of 2 x 250 bp); diploid, 23 chromosomes, `collapsed` true, 5,952 Mb placed. `compute.threads` 24. The requests used were set before any of these were measured, and most were at least twice the peak; the suggested requests leave about 1.5 x the peak memory and 2 x the wall time.

| Job covers | Stops at | Wall / peak memory | Request used | Suggested request |
|---|---|---|---|---|
| 01 (compleasm, primates_odb12) | (parallel) | 22 min / 59 GB | 24 cpus, 96G | 24 cpus, 96G, 2h |
| 02: ONT reads to unitigs | (parallel) | 75 min / 34 GB | 24 cpus, 128G | 24 cpus, 64G, 4h |
| 02: unitig self-alignment | (parallel) | 62 min / 83 GB | 24 cpus, 200G | 24 cpus, 128G, 3h |
| 02: unitigs to reference | (parallel) | 73 min / 42 GB (16 threads) | 16 cpus, 96G | 16 cpus, 64G, 3h |
| 04 | D03 | 3 h 14 min / 31 GB | 24 cpus, 160G | 24 cpus, 48G, 8h |
| 05: split the Hi-C into 8 chunks (seqkit) | (parallel with 04) | 20 min / – | 16 cpus, 16G | 16 cpus, 16G, 2h |
| 05: targets and bwa index | – | 2 h 51 min / 8.8 GB | 4 cpus, 32G | 4 cpus, 16G, 6h |
| 05: bwa mem, one chunk of 55 M pairs (8 at once) | – | about 1 h 40 min / 19 GB each | 24 cpus, 48G | 24 cpus, 32G, 4h |
| 05: merge, samblaster, pairs | – | 1 h 52 min / 8 GB | 12 cpus, 128G | 12 cpus, 16G, 4h |
| 05 report | D04 | 50 min / 1.8 GB | 24 cpus, 96G | 24 cpus, 8G, 2h |
| 06-07 | D05 D06 D14 | 2 h 04 min / 30 GB | 24 cpus, 96G | 24 cpus, 48G, 4h |
| 08, 09, 10 (three jobs) | D07; D09 D10; D17 D15 D16 | 1-5 min of CPU each / not recorded | 24 cpus, 96G | 24 cpus, 32G, 1h |
| 11-12 | D11 | 3 h 08 min / 16 GB | 24 cpus, 96G | 24 cpus, 32G, 6h |
| 12 again, a D11 `fill_retry` on 4 scaffolds | D11 | 2 h 32 min / 14 GB | 24 cpus, 48G | 24 cpus, 32G, 5h |
| 15 (validation, compleasm on haplotypes, Juicebox files) | D12 D13 | 5 h 02 min / 35 GB | 24 cpus, 128G | 24 cpus, 64G, 10h |

Without queueing or decisions, the jobs on the critical path took about 25 h. Stage 05's chunked mapping, the step that would otherwise take about a day, is described in [PROCESS](PROCESS.md), stage 05.

## A whole build locally (14Q046)

A workstation with 16 threads and 30 GB of RAM (WSL). Inputs: 716 Mb of unitigs, 21.1 GB of corrected ONT reads (FASTA), a 24.1 GB raw ONT BAM, 2 x 4.5 GB of Hi-C reads; diploid, 9 chromosomes, `collapsed` true, so stages 12, 13 and 15 map each read set once per haplotype. Times are the mapping steps from the stage logs, at 16 threads unless noted; memory was not measured.

| Stage | Step | Wall |
|---|---|---|
| 01 | compleasm on unitigs (whole stage) | 23 min |
| 02 | ONT reads to unitigs | 25 min |
| 02 | unitig self-alignment | killed at 16 threads; 7.5 min at 6 |
| 02 | unitigs to reference | about 10 min |
| 04 | chains against themselves; ONT reads to chains, twice | 8.5 min; 20 and 24 min |
| 05 | whole stage (bwa Hi-C) | 69 min |
| 06 | ONT reads to chains | 17.5 min |
| 12 | ONT reads to each haplotype's target | 19.5 min and about 20 min |
| 13 | raw reads to each target; gap fill; audit | 30 and 32 min; 3.5 and 2.5 min; 3 and 3 min |
| 15 | ONT reads to each haplotype | 20.5 min and up to 35 min |
