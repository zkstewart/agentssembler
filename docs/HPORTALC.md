# Running agentssembler on an HPC through hportalc

This guide is for an agent running a whole agentssembler build on a PBS cluster that it reaches only through the [hportalc](https://github.com/zkstewart/hportalc) gate. The data and the work directory stay on the HPC. Heavy stages run as PBS jobs. Light commands, such as `status`, `decide`, `reset`, `report` and quick looks at files, run straight away on the login node with `ssh hportalc run`. Only small files come back to the PC.

Read the session's `CLAUDE.md` (from hportalc's `local/claude/CLAUDE.md.example`) first: it lists the gate's commands. `ssh hportalc help` shows the live list and limits. [HPC.md](HPC.md) covers a different case: moving single mappings to another machine by hand. 17Q020 was the first build run this way ([RECORD](RECORD.md#17q020-2026-11)); its numbers are below.

## What the gate guarantees, and what it asks of you

Every job and every `run` command runs inside hportalc's sandbox (Linux Landlock), which the kernel enforces:

- **Writes** go only to `projects/<p>/workdir/` (and a job's `$TMPDIR`). Anything else fails with `Permission denied`, whatever tool tries. So `rm -rf`, `agentssembler reset` and `scripts/cleanup/clean_work.py` are safe to use as they are, inside the workdir. `/tmp` is not writable: hportalc sets `TMPDIR` for `run` to `workdir/.tmp` and points Java's temporary folder at `TMPDIR` (hportalc 928635c or later; with an older gate, see "Things that differ" below).
- **Reads** are limited to the project folder, the system, the cluster's software, and the tool folders in the user's home that the gate's config lists. A tool that fails with `Permission denied` on a **read** is reading a folder that isn't listed: tell the user which folder, don't work around it.
- **Network:** jobs can reach ports 80 and 443 only (downloads work). `run` has no network.

The rules that remain are about fair use and PBS:

| Rule | Why | Effect on a build |
|---|---|---|
| `#PBS -P <code>` on every job, if the site wants a project code (QUT aqua: the RPID) | Site accounting; a job without it is refused | Ask the user for it before the first job |
| Job name `agent_<p>_<step>`, explicit `walltime`/`ncpus`/`mem`, `set -u` | Gate policy | Template below |
| At most 24 cpus, 220G, 48 h; 5 active jobs per project; no array jobs, no `-q` | Fair use | No stage comes close |
| No `#PBS -o`/`-e` | PBS writes those files outside the sandbox | Output lands in `projects/<p>/logs/`, and only when the job ends |
| `run`: 120 s wall, 60 CPU-s and 4 GB per process, 1 MiB of output, one at a time per project, one line, no network | Fair use of the login node | Anything heavier is a job |
| Keep `#!/bin/bash -l` in job scripts | The login profile puts the tools on PATH | A site profile may print noise in every login shell (aqua: three `ssh-oscar.sh ... Permission denied` lines and a banner). The gate's `RUN_OUTPUT_FILTER` drops it from `run` output; job logs keep it, so ignore it there |
| In local commands, no `$(...)` or backticks outside single quotes next to `ssh`/`rsync`, and no heredoc in the same command | The local hook blocks them, since your PC would expand them | Write files with the Write tool, then upload in a separate command. Inside single quotes, `ssh hportalc run <p> 'wc -l $(ls)'` is fine: it expands on the HPC |
| `ls` takes one path | Gate policy | One `ssh hportalc ls` per folder |

## Layout

The gate's paths are relative to `STAGE_DIR` (on aqua, `/scratch/<user>/agent_work`, which resolves to `/mnt/weka/scratch/<user>/agent_work`). Inside jobs, use absolute paths.

```text
STAGE_DIR/projects/<p>/
├── data/                         inputs, read-only (put there by the user)
│   ├── hifiasm/  hic/  nanopore/  relative_reference/
├── jobs/                         job scripts you upload
├── logs/                         PBS output
└── workdir/                      the only place anything you run can write
    ├── tools/agentssembler/      the repo, uploaded by you (below)
    ├── tools/agentssembler.commit
    ├── tools/juicer_tools.jar    optional, uploaded
    ├── agentssembler_workdir/    AS_WORK: the build
    ├── trial_<what>_workdir/     a D13 trial, if the user asks for one
    └── diag/                     your analysis scripts, and diag/out/ for their output

local: /home/<user>/research/genomes/<p>/
├── hpc_jobs/                     job scripts, written here first
├── diag/                         the same analysis scripts, kept here
└── results/                      downloads: reports, handover files, final files
```

Put the build in a subfolder of `workdir/`, so a trial can sit beside it.

## Setting up

1. **Make the folders first.** rsync through the gate can't create missing parents:

   ```bash
   ssh hportalc run <p> 'mkdir -p tools diag/out'
   ```

2. **Upload the code at a known commit.** Record the commit first, then upload without `.git`:

   ```bash
   cd /home/<user>/github/agentssembler && git status --short && git rev-parse HEAD > /home/<user>/research/genomes/<p>/agentssembler.commit
   ```

   ```bash
   rsync -a --exclude .git /home/<user>/github/agentssembler/ hportalc:projects/<p>/workdir/tools/agentssembler/
   ```

   Upload the commit file to `tools/agentssembler.commit`, have every job echo it, and say in the build's `README.md` which commit ran. If `git status` shows uncommitted changes, say so too. Re-upload whenever the local repo changes, and note it in the README.

3. **Write `config.yaml`** locally, with HPC paths throughout, and upload it to the workdir:

   ```yaml
   inputs:
     unitigs_fasta: /scratch/<user>/agent_work/projects/<p>/data/hifiasm/<p>.asm.hic.p_utg.fasta
     # gfa, corrected_reads, hic_r1/r2, reference and raw_reads likewise
   tools:
     minimap2: /home/<user>/various_programs/minimap2/minimap2   # whatever a probe job found
     samtools: samtools                                          # module on PATH via the login profile
     compleasm: /home/<user>/various_programs/compleasm_kit/compleasm.py
     juicer_tools: /scratch/<user>/agent_work/projects/<p>/workdir/tools/juicer_tools.jar
     plot_python: python3
   compleasm:
     library: /home/<user>/various_programs/compleasm_kit/db   # an existing, readable library; or one under the workdir
     lineage: eudicotyledons_odb12
   compute:
     threads: 24          # must equal the jobs' ncpus
     min_free_gb: 40
     guard_path: /scratch/<user>/agent_work/projects/<p>/workdir
   ```

   Use a probe job once per site to find the tool paths and versions: `command -v`, `--version`, and `python3 -c 'import numpy, yaml, matplotlib'`. On aqua: minimap2 2.29, samtools 1.18, seqkit 2.14, bwa 0.7.17, samblaster 0.1.26, juicer_tools 1.9.9 (Java 17) and Python 3.11. Record them in the README.

4. **`init` with `run`.** It checks the inputs and copies templates, which takes seconds:

   ```bash
   ssh hportalc run <p> 'python3 tools/agentssembler/bin/agentssembler init config.yaml agentssembler_workdir'
   ```

   Below, `AS` stands for `python3 tools/agentssembler/bin/agentssembler`, and `W` for `agentssembler_workdir`. `run` starts in `projects/<p>/workdir/`.

## The first stretch in parallel (stages 01-03)

Stage 01's compleasm and stage 02's three mappings don't depend on each other. Run them as four jobs at once, then one small job that runs the driver: it finds stage 01 done and each mapping in place (it checks them by their `.target` checksums), writes the stage 02 report and runs stage 03 to D01. On 17Q020 the four finished within 23 minutes; one serial job would have taken about an hour.

- **Stage 01:** `AS run --only 01_inputs W`. If an earlier attempt left a partial `01_genes/`, remove it first (`[ -s 01_genes/summary.txt ] || rm -rf 01_genes 01_genes.log`).
- **Each mapping** uses the stage's own `map_paf` with the driver's environment, and the same arguments as `stages/02_map_unitigs.sh` (check them against the code you uploaded). Use the real input paths (`$AS_UNITIGS`, `$AS_READS`, `$AS_REFERENCE`), not the `00_inputs/` links, which the stage 01 job may be re-creating at the same moment. The `.target` records the content, so the driver accepts it either way.

  ```bash
  #!/bin/bash -l
  #PBS -N agent_<p>_s02_self
  #PBS -P <code>
  #PBS -l walltime=02:00:00
  #PBS -l ncpus=16
  #PBS -l mem=64G
  #PBS -j oe
  # Why: unitig self-alignment (asm20, -N 20); 17Q020: 4.5 min, 41 GB peak at 16 threads
  set -euo pipefail
  W=/scratch/<user>/agent_work/projects/<p>/workdir/agentssembler_workdir
  cd "$W"
  set +u; eval "$(python3 ../tools/agentssembler/bin/agentssembler env "$W")"; export AS_THREADS=16
  source "$AS_REPO/stages/lib.sh"; set -u
  mkdir -p 02_ont_map 03_unitig_align
  map_paf 03_unitig_align/unitigs_self.paf.gz -x asm20 -c -t "$AS_THREADS" -D --dual=no --secondary=yes -N 20 -p 0.3 "$AS_UNITIGS" "$AS_UNITIGS"
  ```

  The ONT-to-unitigs and unitigs-to-reference jobs differ only in the output and arguments.
- **The driver job** is submitted at the same time, held until the four succeed: `ssh hportalc qsub -W depend=afterok:<ID1>:<ID2>:<ID3>:<ID4> projects/<p>/jobs/<run>.sh`. It needs little memory and time (it ran 43 s), but the driver takes its thread count from `compute.threads` alone, so ask for that many cpus (8G and 1h would do).

## The loop

1. **Run the next stretch as a job.** `agentssembler run` stops at the next decision and exits 0, so one job covers exactly the stages before it:

   ```bash
   #!/bin/bash -l
   #PBS -N agent_<p>_run_d03
   #PBS -P <code>
   #PBS -l walltime=03:00:00
   #PBS -l ncpus=24
   #PBS -l mem=48G
   #PBS -j oe
   # Why: stage 04 to D03; 17Q020: 47 min, 19 GB peak
   set -euo pipefail
   P=/scratch/<user>/agent_work/projects/<p>
   cd "$P/workdir"
   echo "[$(date -Is)] job ${PBS_JOBID:-local}; agentssembler $(cat tools/agentssembler.commit)"
   python3 tools/agentssembler/bin/agentssembler run agentssembler_workdir
   python3 tools/agentssembler/bin/agentssembler status agentssembler_workdir
   ```

   Upload it to `projects/<p>/jobs/` and `ssh hportalc qsub` it.

2. **Wait for it** with one background loop that exits when the job finishes, checking every 5 minutes. The hook blocks `$(...)` around `ssh` in a command line, so put the loop in a script file and run that with `bash`:

   ```bash
   #!/bin/bash
   # wait_job.sh ID: exits when PBS job ID has finished
   while true; do
     st=$(ssh hportalc qstat -x "$1" 2>/dev/null | grep "^$1" | awk '{print $5}')
     [ "$st" = F ] && { echo "job $1 finished"; exit 0; }
     sleep 300
   done
   ```

   The job's own log in `projects/<p>/logs/` appears only when it ends. For progress, read the stage's log in the build (`ssh hportalc tail -n 50 projects/<p>/workdir/W/logs/STAGE.log`) or a mapping's `.paf.gz.log` and `.part` size. When it ends, check `Exit_status` with `ssh hportalc qstat -fx <ID>` before reading the report: a stage that fails names its log, and a failing step's own message can sit one level deeper (for stage 09, `12_shared/by_chrom/cN.log`).

3. **Read the report** where it is: `ssh hportalc cat projects/<p>/workdir/W/reports/STAGE.md` (up to 1 MiB), or `ssh hportalc run <p> 'AS report W STAGE'`.

4. **Inspect the evidence.** One-liners go through `run`: `head`, `awk` over a table, `samtools view -c` on a region. Once quoting nests (an `awk` script inside the `run` string, a literal tab), write a script instead: keep it in the local `diag/`, upload it to `workdir/diag/`, and `run` it (`ssh hportalc run <p> 'cd W && python3 ../diag/x.py ...'`). It is kept and can be re-run, and it avoids the quoting mistakes that silently give wrong output. `run` refuses multi-line commands anyway. Within `run`'s 120 s, read a large file once: one pass over the 240 MB Hi-C `pairs.tsv.gz` took 13 s, one pass per chain timed out. The D12 scripts (`sv_flanks.py`, `block_profile.py`, `score_orders.py`) fit; anything that builds a minimap2 index of the assembly does not, and goes in a short job writing to `workdir/diag/out/`. To view a plot or a table locally, download just that file: `rsync -av hportalc:projects/<p>/workdir/W/<path> <local dir>/`.

5. **Write edits and decide.** Write the edit file locally, upload it over the one in `W/edits/` (overwriting is intended here), then record the decision on the HPC:

   ```bash
   ssh hportalc run <p> "AS decide W D04 --by agent --reason '...'"
   ```

   Here the outer double quotes are local and the inner single quotes reach the HPC, so the reason can't hold an apostrophe or `$`. For a long reason, or one quoting the user word for word, write it to a file, upload it to `workdir/diag/`, and read it on the HPC: `ssh hportalc run <p> 'AS decide W D13 --by user --reason "$(cat diag/d13_reason.txt)"'`. Then `AS status W` confirms the decision.

6. **Go back when the evidence says so:** `ssh hportalc run <p> 'AS reset W STAGE'`. It moves outputs into `W/archive/`, within the same filesystem, which takes seconds. A failed stage needs no reset: fix the cause and submit the same job again, and the driver reruns that stage.

7. **Next stretch:** submit the next `run` job. When no decision sits between two jobs, chain them: `ssh hportalc qsub -W depend=afterok:<ID> projects/<p>/jobs/<next>.sh`.

**What to upload:** only `config.yaml` (before `init`), edit files, the code, diagnostic scripts, and the handover files you are asked to fill: `README.md`, `16_validate/sv/sv_calls.tsv` and `16_validate/curation_targets.tsv`. The stages write those three with a header; download each, fill it locally (keep the copy in `results/`), and upload it back to the same path. **Never upload other stage outputs, `.done` or `.target` files, or `decisions/*.yaml`.** The driver's checks depend on them being made where the build runs. To change `config.yaml` after `init`, edit it with `run` (or upload over it) and `reset` from the earliest stage it affects, the same rule as locally.

## Sizing jobs

Measured on 17Q020 on aqua: 692 Mb of unitigs, 36.4 GB of corrected ONT reads, a 42.5 GB raw ONT BAM, 2 x 4.4 GB of Hi-C reads (17.4 M pairs kept), diploid, 9 chromosomes, 634 Mb placed. Every job is in that build's `job_resources.tsv`. Scale by input size for other genomes, and add your own measurements (`qstat -x -f <ID>`: `resources_used.walltime`, `mem`, `cput`) to the build's README.

| Job covers | Stops at | 17Q020 wall / peak memory | Suggested request |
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

`compute.threads` must equal the job's `ncpus`. The driver takes the thread count from the config alone (an `AS_THREADS` in the job's environment is overwritten), so every driver job asks for that many cpus, even the stages that barely use them; only the hand-run mapping jobs of the parallel stretch, which set `AS_THREADS` after `agentssembler env`, can ask for fewer. Queue waits on aqua were a few minutes. Stages 08-10 together took under 4 minutes, so when D07 and D09/D10 are likely to need nothing (a non-collapsed build with no tips), the agent may prefer one job for 08-10 and accept a reset if a decision then needs one.

## Things that differ from a local build

- **compleasm's lineage:** point `compleasm.library` at an existing library under a readable folder (aqua: the compleasm kit's `db/`), or let a job download it (ports 80/443) into a folder under the workdir.
- **Java:** `juicer_tools` (stage 15) writes temporary files with `File.createTempFile`, which ignores `TMPDIR` and uses `/tmp`. hportalc from 928635c points Java at `TMPDIR` itself. With an older gate, stage 15 fails with `java.io.IOException: Permission denied`; put `export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=${TMPDIR:-<workdir>/tmp}"` in every job script.
- **Reusing another build's mappings:** a job or `run` makes symbolic links inside the new build. The other build must be under `STAGE_DIR` or another readable folder.
- **A D13 trial:** copy the build in a job, linking the largest file and leaving out what the reset will remake, then edit, reset and run:

  ```bash
  rsync -a --exclude /09_hic_map/HiC.bam --exclude /13_scaffold --exclude /14_readfill --exclude /15_final \
    --exclude /15_final_raw --exclude /16_validate --exclude /17_raw_reads --exclude /archive "$SRC/" "$T/"
  ln -s "$SRC/09_hic_map/HiC.bam" "$T/09_hic_map/HiC.bam"
  # early-stage outputs that live in the folders left out
  mkdir -p "$T/16_validate" "$T/13_scaffold" "$T/17_raw_reads"
  cp -p "$SRC/16_validate/telomeres.chains.tsv" "$T/16_validate/"
  cp -rp "$SRC/13_scaffold/bridges" "$T/13_scaffold/"
  cp -p "$SRC/17_raw_reads/corrected.lens.tsv.gz" "$T/17_raw_reads/"
  for s in 11_build 12_fill 13_rawreads 14_apply_joins 15_validate; do rm -f "$T/state/$s.done"; done
  ```

  The copy (about 8 GB) took under a minute on aqua. This list is for a trial that resets from 09 or later; from an earlier stage, check which files in the left-out folders the stages before it write (`agentssembler/stages.py`), and replace the trial's `README.md` with one saying what differs. Record each decision the trial reaches again, with the trial's own reason.
- **Cleanup:** `scripts/cleanup/clean_work.py` runs in a job. Its checksum pass is heavy, so it doesn't belong in `run`.
- **`compare` at D13:** fits in `run` (seconds), since it reads reports.
- **Final FASTA, AGP and Juicebox files:** give the user their HPC paths. Download through the gate only what they ask for: on 17Q020, `15_final_raw/` (640 MB) and `16_validate/` without its `pairs.*.tsv.gz` and the compleasm lineage folders (300 MB) took a minute each.
- **The README** records the commit that ran, the tool versions on the HPC, the job IDs of each stage, anything done outside the driver (the parallel stage 02 jobs, `diag/` scripts), and which work directory is current.

## When the gate or hook says no

`DENIED`, `BLOCKED` or `Permission denied` comes with a reason. Fix the command, script or path. Don't retry the same thing, and don't look for another route to the same effect. A refused write outside the workdir means a path is wrong. A refused read means a folder needs adding to the gate's read list, which is the user's call. If a rule stands in the way of a step, explain the case to the user.

## Privacy

The user's account can reach data the conversation must never see. The sandbox's read limits enforce this for jobs and `run`. Still, never try to find files outside the project, and never put paths outside the project into commands. If something you need isn't readable, ask.
