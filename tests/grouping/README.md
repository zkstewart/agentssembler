# Checking a change to joint grouping

Not needed to run an assembly. Scripts to try before and after a change to `group_joint.py`, `phase_switch.py` or `join_phase.py`. What they showed so far is in [RECORD](../../docs/RECORD.md#count-based-ordering-and-joint-grouping). Those the unit tests import are marked **T**.

**Order of work:** the unit suite, then `real_builds.py`, then the made-up sets that touch what you changed. `group_joint.py` uses several threads by itself: set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, and run the sets one after another. Borderline made-up genomes come out differently on different machines, so compare two versions on one machine, never with a number from another.

## Saved builds

| Script | What it answers |
|---|---|
| `real_builds.py` **T** | Does every saved build keep its groups? Scores each against its adopted groups and its graded translocation calls. 14 builds in about 5 minutes. **Start here** |
| `adjudicate.py` **T** | On its output: do the review tables catch the placements that later edits changed? |
| `phase_contacts.py` **T** | Which Hi-C contacts support a disputed phase of a late placement? |

The list of builds is a file of `name<TAB>work directory` lines, and stays out of the repository.

## Made-up genomes with known answers

Most take the script to compare with: `git show COMMIT:scripts/group_joint.py > old.py`.

| Script | Genomes |
|---|---|
| `whole_chain_cases.py`, `all_but_one_cases.py` | Whole chromosomes as single chains, few long chains, and ordinary ones |
| `too_many_asked.py` | Control: two chromosomes more asked for than there are |
| `earlier_cases.py OLD` | The 477 of `whole_chain_cases.py`: are the files the same byte for byte? About 15 minutes |
| `polyploid_cases.py` | Ploidy 3, 4 and 6, with collapsed stretches |
| `translocation_cases.py`, `real_like_cases.py` **T** | A reciprocal translocation, plain and with the stray evidence real builds have |
| `accepted.py` **T** | The same: is any sequence marked `accepted` wrong, and how much goes to review? |
| `repeat_cases.py`, `fork_cases.py` | Late repeats with few contacts, and with a competing graph link |
| `phase_switch_cases.py` | One join with known contacts: when does `phase_switch` warn? |
| `stage08_smoke.sh` | Stage 08 on two reads over long overlaps. Needs minimap2 and seqkit on PATH |

## human_v2 against the trio

The only truth here that does not come from Hi-C. HG002 is built twice, and the Verkko build's unitigs carry trio labels. These need both builds in one folder (`GENOMES/human`, `GENOMES/human_v2`), and the marker hits:

```bash
c++ -O3 -pthread -std=c++17 tests/grouping/unique_markers.cpp -o markers
for k in 31 21; do ./markers human_v2/adopted_build/12_broken/chains.fasta human/adopted_build/12_broken/chains.fasta $k 32 | gzip -1 > agentssembler-markers-round27/$k.tsv.gz; done
```

| Script | What it answers |
|---|---|
| `unique_markers.cpp` **T**, `marker_phase.py` **T** | Words that occur once in both assemblies, and the haplotype each chain carries by them |
| `trio_truth.py GENOMES` | Does each join of human_v2 stay on its haplotype? |
| `trio_calls.py TABLE truth.tsv chains.agp` | How right are the verdicts of `join_phase.py`, or the calls of `phase_trial.py`? |
| `regroup.py` | Group a saved build again with chosen joins broken |
| `trio_phase_error.py` | How many Mb of a grouping are on the wrong haplotype? |
