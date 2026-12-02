# Resources

Measured threads, memory and time per step, from real builds, to choose `compute.threads` and, on an HPC, each job's request. Local or HPC, the advice is the same: **pick a thread count that fits within your memory limit, using the measurements below.** The pipeline does not adjust threads to memory. Add each new build's measurements here, with its input sizes.

## Unitig self-alignment (stage 02)

The step that needs the most memory: `minimap2 -x asm20 -c -N 20`, the unitigs against themselves. Its memory grows with `-t`. Every other step of the builds below fitted in 30 GB at 16 threads.

| Build | Unitigs | Where | Threads | Peak memory | Wall | Result |
|---|---|---|---|---|---|---|
| 292 | 748 Mb | local, 30 GB | 6 | 21.7 GB | – | completed |
| 17Q020 | 692 Mb | PBS job, 80 GB requested | 16 | 39.9 GB | 4.5 min | completed |
| 14Q046 | 716 Mb | local, 30 GB | 16 | – | killed after about 3 min | out of memory |
| 14Q046 | 716 Mb | local, 30 GB | 6 | not measured | 7.5 min | completed |

The two measured peaks fit about **11 GB plus 1.8 GB per thread** for about 700 Mb of unitigs. That is two points, so treat it as a starting estimate, scale it with unitig size, and keep headroom. Examples:
- A 30 GB workstation: 6 threads (about 22 GB) leaves room for the rest of the machine; 16 threads did not fit.
- A job allowed 64 GB: 16 threads (about 40 GB) fits; about 28 threads is the most the estimate allows.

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
