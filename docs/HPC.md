# Running a mapping elsewhere

The costly steps are mappings. Any of them can be made on another machine, such as an HPC, and put in place: a step is skipped when its output exists.

To run a whole build on a cluster reached through the hportalc gate, with a local mirror for decisions, see [HPORTALC.md](HPORTALC.md) instead.

**Nothing here has to be done by the user.** Write the job script, hand it over or submit it if you have access, check what comes back, and carry on.

## Which mappings, and what to bring back

| Stage | Bring back | Needs on the other machine | Hours |
|---|---|---|---|
| `02_map_unitigs` | `02_ont_map/ont_vs_unitigs.paf.gz`, `03_unitig_align/unitigs_self.paf.gz`, `03_unitig_align/unitigs_vs_ref.paf.gz` (with a reference) | Unitig FASTA, corrected reads, reference | 2-6; up to 50 GB |
| `04_chains` | `06_chains/chains_self.paf.gz`, `06_chains/ont_vs_chains.paf.gz`, `07_chains2/ont_vs_chains.paf.gz` | Chains made earlier in the same stage, so only by running the stage there | 1-3 |
| `05_hic_chains` | `09_hic_map/pairs.tsv.gz`, `09_hic_map/HiC.bam`, `09_hic_map/pairs.rescued.tsv.gz`, `09_hic_map/alleles08.pairs.tsv` and `.blocks.tsv` | `08_final_chains/`, `07_chains2/repeat_chains.txt`, `03_unitig_align/unitigs_self.paf.gz`, unitig FASTA, Hi-C reads; with `collapsed: true` also `07_chains2/ont_vs_chains.paf.gz`, `chains.fasta.fai` and `chains.agp` (the hub-core test); and the tools bwa, samblaster and samtools | about 1.6 |
| `06_evidence` | `11_ont_chains/ont_vs_chains.paf.gz` | `12_broken/chains.fasta`, made earlier in the same stage, and corrected reads; so only by running the stage there, which needs most of the work directory | about 0.7 |

Stage 02 depends only on the inputs, so it is the one worth moving, and it can be started before anything else. The others depend on results of the run itself, and the stage 06 mapping is short enough that moving it rarely pays.

## Method

The stage scripts read everything from `AS_*` variables, so a stage runs anywhere those are set.

1. **On the other machine,** clone this repository, and make a directory to stand for the work directory. For stage 02 it needs only `00_inputs/` with the files under their fixed names (links are fine):

   ```text
   WORK/00_inputs/unitigs.fasta
   WORK/00_inputs/ont_corrected_reads.fasta   # the name in AS_READS_LINK from step 2
   WORK/00_inputs/reference.fasta        # only with a reference
   ```

   For stage 05, copy `08_final_chains/`, `07_chains2/repeat_chains.txt` and `03_unitig_align/unitigs_self.paf.gz` there too (with `collapsed: true` at ploidy 2, also `07_chains2/ont_vs_chains.paf.gz`, `07_chains2/chains.fasta.fai`, `07_chains2/chains.agp` and `00_inputs/unitigs.gfa`, which the hub-core test reads to keep overlap arms with their core, or the stage stops there), and add the Hi-C reads under the names in `AS_HIC_R1_LINK` and `AS_HIC_R2_LINK`. Bring back the whole of `09_hic_map/`: the rescued pairs and the allele table are made from `HiC.bam` in the same stage. With the hub-core test, bring back `10_groups/hub_cores.d04.tsv` and `07_chains2/depth.windows.tsv` too: D04's hub breaks, inside cuts included, are read from them.

2. **Get the environment** from the real work directory:

   ```bash
   agentssembler env WORK > env.sh
   ```

   Copy `env.sh` across and correct every path in it for that machine: `AS_WORK`, `AS_REPO`, `AS_GUARD_PATH`, the inputs, and the tools. Leave the settings alone, and the `*_LINK` names, which are relative to `AS_WORK`.

3. **Run the stage script** in a job. For PBS:

   ```bash
   #!/bin/bash
   #PBS -N map_unitigs
   #PBS -l walltime=12:00:00
   #PBS -l mem=64G
   #PBS -l ncpus=24
   set -eo pipefail
   source /path/to/env.sh          # the corrected copy
   export AS_THREADS=24
   bash "$AS_REPO/stages/02_map_unitigs.sh"
   ```

   Pick `ncpus` and `mem` together so the thread count fits the memory; [RESOURCES](RESOURCES.md) has measurements and examples. For SLURM, replace the header with `#SBATCH -c 24 --mem=64G -t 12:00:00`. A job that is killed leaves `.part` files, never a finished-looking output. Submit it again and it resumes at the first missing mapping.

4. **Check before copying back.** Each output must pass `gzip -t`. Record `md5sum` there, and compare after the copy. Bring back each mapping's `.target` file with it (`pairs.tsv.gz.target`, `ont_vs_chains.paf.gz.target`, ...): it holds the checksum of the sequence mapped to, and the stage compares it with the work directory's copy. A mapping without one is accepted unchecked; one whose `.target` differs stops the stage (exit 4), which is the point.

5. **Put the files in place** under the paths in the table, creating the directory if needed, then `agentssembler run WORK`. The stage logs `skip, exists` for each one, writes its report, and the run goes on.

**Say in the work directory's `README.md`** which mappings were made elsewhere, with the minimap2 or bwa version used there. A mapping put in place has no `.log` beside it, so this is the only record.

## What must match

- **The same input files.** A mapping to a different unitig FASTA gives no error, only wrong depths.
- **`-I 1000G` on every mapping made by hand**, as the stages give it: over 8 Gb of target minimap2 otherwise splits the index, and each read gets a primary alignment in every part.
- **minimap2 2.27 or later**, for `-x lr:hq`, and the same preset: `AS_READ_PRESET` in `env.sh`.
- **Stage 05 only: the same chains.** Compare `08_final_chains/chains.fasta.fai` on both sides before mapping, and again before using `pairs.tsv.gz` (T16).

## Reusing another build's mappings

Link them in before `run`, by the same paths. [PROCESS.md](PROCESS.md) says which are safe to reuse; `tests/specs/*.yaml` list the files.
