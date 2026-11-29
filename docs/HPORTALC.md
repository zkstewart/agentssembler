# Running agentssembler on an HPC through hportalc

This guide is for an agent running a whole agentssembler build on a PBS cluster that it reaches only through the [hportalc](https://github.com/zkstewart/hportalc) gate. The data and the work directory stay on the HPC. Heavy stages run as PBS jobs. Light commands, such as `status`, `decide`, `reset`, `report` and quick looks at files, run straight away on the login node with `ssh hportalc run`. Nothing large comes back to the PC.

Read the session's `CLAUDE.md` (from hportalc's `local/claude/CLAUDE.md.example`) first: it lists the gate's commands. `ssh hportalc help` shows the live list and limits. [HPC.md](HPC.md) covers a different case: moving single mappings to another machine by hand.

## What the gate guarantees, and what it asks of you

Every job and every `run` command runs inside hportalc's sandbox (Linux Landlock), which the kernel enforces:

- **Writes** go only to `projects/<p>/workdir/` (and a job's `$TMPDIR`). Anything else fails with `Permission denied`, whatever tool tries. So `rm -rf`, `agentssembler reset` and `scripts/cleanup/clean_work.py` are safe to use as they are, inside the workdir.
- **Reads** are limited to the project folder, the system, the cluster's software, and the tool folders in the user's home that the gate's config lists. A tool that fails with `Permission denied` on a **read** is reading a folder that isn't listed: tell the user which folder, don't work around it.
- **Network:** jobs can reach ports 80 and 443 only (downloads work). `run` has no network.

The rules that remain are about fair use and PBS:

| Rule | Why | Effect on a build |
|---|---|---|
| `#PBS -P <RPID>` on every job (QUT aqua) | Site accounting; a job without it is refused | One line in each script |
| Job name `agent_<p>_<step>`, explicit `walltime`/`ncpus`/`mem`, `set -u` | Gate policy | Template below |
| At most 24 cpus, 220G, 48 h; 5 active jobs per project; no array jobs, no `-q` | Fair use | No stage comes close |
| No `#PBS -o`/`-e` | PBS writes those files outside the sandbox | Output lands in `projects/<p>/logs/` |
| `run`: 120 s wall, 60 CPU-s and 4 GB per process, 1 MiB of output, one at a time per project, no network | Fair use of the login node | Anything heavier is a job |
| Keep `#!/bin/bash -l` in job scripts | The login profile puts the tools on PATH | On aqua it also prints three harmless `ssh-oscar.sh ... Permission denied` lines: ignore them |
| In local commands, no `$(...)` or backticks outside single quotes next to `ssh`/`rsync`, and no heredoc in the same command | The local hook blocks them, since your PC would expand them | Write files with the Write tool, then upload in a separate command. Inside single quotes, `ssh hportalc run <p> 'wc -l $(ls)'` is fine: it expands on the HPC |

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
    ├── tools/juicer_tools.jar    optional, uploaded
    ├── agentssembler_workdir/    AS_WORK: the build
    └── diag/                     ad hoc checks (constructs, read spans, ...)

local: /home/<user>/research/genomes/<p>/
├── hpc_jobs/                     job scripts, written here first
└── (anything you download to look at: plots, small tables)
```

Put the build in a subfolder of `workdir/`, so a second build (a trial, as for 17Q015) can sit beside it.

## Setting up

1. **Upload the code at a known commit.** Record the commit first, then upload without `.git`:

   ```bash
   cd /home/<user>/github/agentssembler && git status --short && git rev-parse HEAD > /home/<user>/research/genomes/<p>/agentssembler.commit
   ```

   ```bash
   rsync -a --exclude .git /home/<user>/github/agentssembler/ hportalc:projects/<p>/workdir/tools/agentssembler/
   ```

   Upload the commit file beside it, and say in the build's `README.md` which commit ran. If `git status` shows uncommitted changes, say so too. Re-upload whenever the local repo changes, and note it in the README.

2. **Write `config.yaml`** locally, with HPC paths throughout, and upload it to the workdir:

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
     library: /scratch/<user>/agent_work/projects/<p>/workdir/compleasm_lib   # or a readable existing one
     lineage: eudicotyledons_odb12
   compute:
     threads: 24          # must equal the jobs' ncpus
     min_free_gb: 40
     guard_path: /scratch/<user>/agent_work/projects/<p>/workdir
   ```

   Use a probe job once per site to find the tool paths and versions: `command -v`, `--version`, and `python3 -c 'import numpy, yaml, matplotlib'`. On aqua: minimap2 2.29, samtools 1.18, seqkit 2.14, bwa 0.7.17, samblaster 0.1.26 and Python 3.11. Record them in the README.

3. **`init` with `run`.** It checks the inputs and copies templates, which takes seconds:

   ```bash
   ssh hportalc run <p> 'python3 tools/agentssembler/bin/agentssembler init config.yaml agentssembler_workdir'
   ```

   Below, `AS` stands for `python3 tools/agentssembler/bin/agentssembler`, and `W` for `agentssembler_workdir`. `run` starts in `projects/<p>/workdir/`.

## The loop

1. **Run the next stretch as a job.** `agentssembler run` stops at the next decision and exits 0, so one job covers exactly the stages before it:

   ```bash
   #!/bin/bash -l
   #PBS -N agent_<p>_run_d01
   #PBS -P <RPID>
   #PBS -l walltime=12:00:00
   #PBS -l ncpus=24
   #PBS -l mem=120G
   #PBS -j oe
   # Why: stages 01-03, the unitig mappings (the minimap2 -N 20 self-alignment is the peak, ~50G at 16 threads)
   set -euo pipefail
   P=/scratch/<user>/agent_work/projects/<p>
   cd "$P/workdir"
   python3 tools/agentssembler/bin/agentssembler run agentssembler_workdir
   ```

   Upload it to `projects/<p>/jobs/` and `ssh hportalc qsub` it. Then wait with one background loop that exits when the job finishes, checking every 3 to 5 minutes. Meanwhile, `ssh hportalc tail -n 50 projects/<p>/workdir/W/logs/STAGE.log` shows progress.

2. **Read the report** where it is: `ssh hportalc cat projects/<p>/workdir/W/reports/STAGE.md` (up to 1 MiB), or `ssh hportalc run <p> 'AS report W STAGE'`. Check the end of the job's log in `projects/<p>/logs/` as well.

3. **Inspect the evidence.** Quick looks go through `run`: `zcat … | awk …`, `head`, `samtools view -c` on a region, or one of the repo's light scripts. Anything that would take more than about a minute of CPU, such as a minimap2 call, a construct test, or reading a whole PAF, is a job writing to `workdir/diag/<name>/`. To view a plot or a table locally, download just that file: `rsync -av hportalc:projects/<p>/workdir/W/<path> <local dir>/`.

4. **Write edits and decide.** Write the edit file locally, upload it over the one in `W/edits/` (overwriting is intended here), then record the decision on the HPC:

   ```bash
   ssh hportalc run <p> "AS decide W D04 --by agent --reason '...'"
   ```

   Here the outer double quotes are local and the inner single quotes reach the HPC. Keep `$` and backticks out of the reason, or the hook will block it. For a long reason, upload a small script to `workdir/diag/` and `run` that instead. Then `AS status W` confirms the decision.

5. **Go back when the evidence says so:** `ssh hportalc run <p> 'AS reset W STAGE'`. It moves outputs into `W/archive/`, within the same filesystem, which takes seconds.

6. **Next stretch:** submit the next `run` job. When no decision sits between two jobs, chain them: `ssh hportalc qsub -W depend=afterok:<ID> projects/<p>/jobs/<next>.sh`.

**What to upload:** only `config.yaml` (before `init`), edit files, the build's `README.md`, the code, and diagnostic inputs. **Never upload stage outputs, `.done` or `.target` files, or `decisions/*.yaml`.** The driver's checks depend on them being made where the build runs. To change `config.yaml` after `init`, edit it with `run` (or upload over it) and `reset` from the earliest stage it affects, the same rule as locally.

## Sizing jobs

The hours are [PROCESS.md](PROCESS.md)'s, from the citrus builds with about 700 Mb of unitigs. The requests are first estimates: replace them with what `qstat -x -f <ID>` reports as used.

| Job covers | Stops at | Hours | Request |
|---|---|---|---|
| 01–03 (compleasm, all unitig mappings) | D01 | 4–8 | 24 cpus, 120G, 12h |
| 04 | D03 | 1–3 | 24 cpus, 64G, 6h |
| 05 (bwa Hi-C) | D04 | ~1.6 | 24 cpus, 64G, 6h |
| 06–07 | D05 D06 D14 | ~1 | 16 cpus, 64G, 4h |
| 08, 09, 10 (one job each) | D07, D09/D10, D17/D15/D16 | under 1 each | 8 cpus, 32G, 3h |
| 11–12 | D11 | 1–2 | 24 cpus, 64G, 6h |
| 13 (raw reads) | D18 | 1–3 | 24 cpus, 96G, 8h |
| 14–15 (compleasm on haplotypes) | D12 D13 | 2–4 | 24 cpus, 96G, 8h |

Memory isn't the constraint it is on a 30 GB PC, so drop PROCESS.md's `AS_THREADS` workarounds. `compute.threads` must match the job's `ncpus`.

## Things that differ from a local build

- **compleasm's lineage:** the compute nodes can download it (ports 80/443) into `compleasm.library` under the workdir. A library elsewhere works if it's under a readable folder.
- **Reusing another build's mappings:** a job or `run` makes symbolic links inside the new build. The other build must be under `STAGE_DIR` or another readable folder.
- **Cleanup:** `scripts/cleanup/clean_work.py` runs in a job. Its checksum pass is heavy, so it doesn't belong in `run`.
- **`compare` at D13:** a job, since both builds are on the HPC.
- **Final FASTA, AGP and Juicebox files:** give the user their HPC paths. Multi-GB transfers are theirs to make, preferably through a data-transfer node. Download through the gate only files of a few hundred MB, and only if they ask.
- **The README** records the commit that ran, the tool versions on the HPC, the job IDs of each stage, and anything that was done by hand.

## When the gate or hook says no

`DENIED`, `BLOCKED` or `Permission denied` comes with a reason. Fix the command, script or path. Don't retry the same thing, and don't look for another route to the same effect. A refused write outside the workdir means a path is wrong. A refused read means a folder needs adding to the gate's read list, which is the user's call. If a rule stands in the way of a step, explain the case to the user.

## Privacy

The user's account can reach data the conversation must never see. The sandbox's read limits enforce this for jobs and `run`. Still, never try to find files outside the project, and never put paths outside the project into commands. If something you need isn't readable, ask.
