# Findings: a nearly fully collapsed chromosome gets no seed at grouping (IrPhSD_4153, "Proposal C")

Status: built in 0.3.29 as the review recommends (C3 as trigger, pinned C1, balanced scores under a flatness gate); see docs/TESTING.md. Originally investigation only. Written 2026-12-12 for external review (Fable 5.2). The review, the same day, is at
`IrPhSD_4153/diag/agentssembler_tests/fable_scratch/REVIEW.md`. It found two readings here wrong: the "summing" loss comes from
how `dep` normalises, and the end-window advantage comes from translocations against the reference. It also found missed
translocations, t(3;8) and t(5;9), in the build's `sv_calls.tsv`. It recommends C3 as the trigger and a pinned, locked C1 as the
action, with a balanced Hi-C score gated on library flatness.
Code at main + 0.3.28 (branch `shared-graph-assign`: shared chains placed by a graph walk, "Proposal B").

## 1. The problem

IrPhSD_4153 is a citrus build (9 chromosomes, ploidy 2, `collapsed: true`, `hap_first` on, seed length 0.82 Mb from
`length_scale` 0.82). Its chromosome 7 is about 78% collapsed: 27.7 Mb of its 35.3 Mb of chains is shared (2x), and its
heterozygous (1x) sequence is in short chains. The longest is an allele pair, `chain0113` (589 kb) and `chain0114` (586 kb),
with 552 kb of allelic alignment. Both are below the seed length, so haplotype-first grouping had **no seed on chromosome 7**. It
still had to make 18 groups, so it split other chromosomes to reach the count.

The build's agent fixed it by hand at D05/D06/D14. They seeded two groups with `chain0113`/`chain0114`, then assigned the 18
chromosome 7 shared chains in `edits/group_edits.tsv`, and chromosome 7 then ordered 19/19 chains collinearly. Their proposal
(`IrPhSD_4153/results/proposals_and_enhancements.md`, Proposal C) is this: when a collapsed build has a large unassigned
shared-chain graph/Hi-C component (>= 5 Mb) with no seeded chromosome, `hic_group.py` should promote the largest 1x allele pair
(>= 250 kb) that is graph-linked to that component as seeds for the chromosome.

**What I'd like reviewed:** whether that proposal is the right fix, and if not, which design in section 7 (or another) is.

## 2. The library is the main obstacle, not only the seed length

The Hi-C here barely separates chromosomes between chains. Normalised links between chains of 200 kb or more,
`links / sqrt(within_x x within_y)`, from `12_broken/links.tsv`, using the reference chromosome of each chain (aligned bp of its
unitigs in `03_unitig_align/unitigs_vs_ref.paf.gz`, MAPQ >= 5, majority >= 60%):

| Build | Same-chromosome mean | Different-chromosome mean | Ratio |
|---|---|---|---|
| IrPhSD_4153 | 1.67 | 1.26 | **1.3** |
| 292 | 0.82 | 0.59 | 1.4 |
| 17Q015 | 1.88 | 0.54 | 3.5 |
| 13Q010 (ploidy 3) | 6.00 | 1.61 | 3.7 |
| WatsonsChoice | 5.49 | 1.13 | 4.8 |

Summed over a whole chromosome, as grouping and shared assignment do, the signal vanishes. Nine large chains (3 to 16 Mb) are not
graph-joined to the rest of their chromosome. None reaches a ratio of 1.5 between the best and second-best chromosome graph
component (most score 1.00-1.03), and the best is the right chromosome for only one of them. See `scripts/` below.

**Pairwise, and near chain ends, the signal is still there.** For each chain of 1 Mb or more, how often is its single best Hi-C
partner (normalised) on the same chromosome? And what is the mean ratio when only pairs within 500 kb of a chain end are counted
(`12_broken/pairs.tsv.gz`, `scripts/endhic.py`)?

| Build | Whole chain: ratio, best partner right | 500 kb end windows: ratio, best partner right |
|---|---|---|
| IrPhSD_4153 | 1.3, 85% | **1.9, 94%** |
| 292 | 1.9, 72% | 3.9, 72% |
| WatsonsChoice | 4.3, 86% | 5.7, 90% |

So "which chain is my neighbour" works on this library, but "which chromosome does this chain's Hi-C mass favour" does not.
Grouping and shared assignment use the second.

## 3. What grouping did

From `10_groups/hic_group.log` (and the archived first run in `archive/20261209_032335/10_groups/`):

- 89 seeds, 45 haplotype-specific (357 Mb), target 18 groups. The merge-score ratio at the target was 1.05: no cliff.
- 7 pairs and 4 unpaired groups (16.2, 13.5, 5.3, 1.2 Mb). The 16.2 and 13.5 Mb ones are single large chains of chromosomes 8
  and 9.
- Rerun here at seed length 0.82 Mb and scored against the reference: 11 chromosome sets, 8 of them at least 90% one chromosome.
  Only 3 of 9 chromosomes came out as one clean set with two groups. Chromosomes 3 and 4 were each split over 3 sets, and
  chromosomes 5, 8 and 9 over 2. Chromosome 7 had no set.
- `refine_chroms` (recorded at D05) made it worse. The bp placed in a set of the wrong chromosome rose from 16.2 to 31.0 Mb, and it
  logged "10 chromosome sets for 9 chromosomes after refinement".

| Chromosome (ref) | Chain Mb | Shared Mb | Specific Mb | Seeds >= 0.82 Mb (n, Mb) | Largest allele pair among specific chains |
|---|---|---|---|---|---|
| 01 | 49.5 | 9.7 | 39.8 | 6, 39.3 | chain0016 7.3 / chain0019 6.9 Mb |
| 02 | 44.2 | 27.8 | 16.4 | 2, 9.4 | chain0034 5.1 / chain0038 4.3 Mb |
| 03 | 80.4 | 1.1 | 79.3 | 15, 74.3 | chain0004 17.2 / chain0007 14.9 Mb |
| 04 | 49.9 | 27.6 | 22.3 | 3, 5.6 | chain0081 1.23 / chain0082 1.23 Mb |
| 05 | 95.9 | 3.1 | 92.8 | 7, 89.7 | chain0001 32.8 / chain0002 31.8 Mb |
| 06 | 34.9 | 17.7 | 17.2 | 2, 16.4 | chain0013 8.3 / chain0014 8.0 Mb |
| **07** | 35.3 | 27.7 | 7.6 | **0** | chain0113 589 / chain0114 586 kb |
| 08 | 60.2 | 0.0 | 60.2 | 5, 55.8 | chain0006 15.5 / chain0010 11.0 Mb |
| 09 | 65.6 | 6.6 | 59.0 | 3, 50.8 | chain0003 23.3 / chain0008 14.1 Mb |

Four chromosomes (2, 4, 6, 7) are heavily collapsed. Chromosome 7 is just the one with no seed.

## 4. Experiments with grouping (none recovers chromosome 7)

`hic_group.py` rerun on the build's own stage 06 outputs with the build's settings (`--hap 41`, `--minWithin 964`, shared and end
links as stage 07 passes them), scored with `scripts/evalgroups.py`:

| Variant | Sets / groups | Sets >= 90% pure | Clean chromosomes (one pure set, 2 groups) | bp in a wrong set | Chromosomes with no set |
|---|---|---|---|---|---|
| hap-first, seed 0.82 Mb (as built) | 11 / 18 | 8 | 3/9 | 16.2 Mb | 07 |
| + refine_chroms | 10 / 19 | 6 | 3/9 | 31.0 Mb | 07 |
| hap-first, seed 0.55 Mb | 10 / 18 | 8 | 3/9 | 19.2 Mb | 04, 07 |
| + refine_chroms | 9 / 18 | 5 | 2/9 | 34.9 Mb | 04, 07 |
| hap-first, seed 0.35 Mb + refine | 10 / 20 | 6 | 3/9 | 31.7 Mb | 07 |
| chromosome-first, seed 0.82 Mb | 7 / 14 | 4 | 1/9 | 103.8 Mb | 01, 04, 06, 07 |
| chromosome-first, seed 0.55 Mb | 8 / 16 | 2 | 0/9 | 101.4 Mb | 03, 04, 06, 07 |
| hap-first 0.82 Mb, **chain0113 and chain0114 forced in as seeds** (the proposal's seeding step alone) | 11 / 18 | 7 | 2/9 | 17.4 Mb | 07 |

With the pair as seeds (at 0.55 Mb, or forced in), each chain joins a group of another chromosome (g04, chromosome 3, and g18, a
small mixed set). They are alleles of each other, so they can't share a haplotype cluster. Their Hi-C mass ties them to nothing in
particular (`chain_stats.tsv`: top partner chain0001/chain0003 with 85-86 links). And chromosome 7's own Hi-C partners, its shared
chains, are not in haplotype-first clustering. **So promoting the pair as seeds does nothing on its own.** The agent's manual fix
worked because they also gave chromosome 7 its shared chains and fixed the target count by hand.

## 5. The unitig graph separates chromosomes almost perfectly

Connected components of the chain graph (`10_groups/end_links.tsv`, `graph_overlap >= 5000`, the same `--minOverlap` grouping uses
for dosage), components of 5 Mb or more:

| Component | Chains | Shared Mb | Reference chromosomes (Mb) |
|---|---|---|---|
| 95.8 Mb | 32 | 3.1 | 05: 95.8 |
| 75.6 Mb | 46 | 1.1 | 03: 75.6 |
| 68.3 Mb | 56 | 15.7 | **09: 45.4, 02: 22.7** (the one impure component) |
| 42.0 Mb | 12 | 9.7 | 01: 42.0 |
| **35.0 Mb** | 66 | 27.7 | **07: 35.0** |
| 34.8 Mb | 14 | 17.7 | 06: 34.8 |
| 34.4 Mb | 46 | 27.6 | 04: 34.4 |
| 31.1 Mb | 12 | 0.0 | 08: 23.3, unplaced 7.4 |
| 20.4 Mb | 25 | 18.7 | 02: 20.4 |
| 16.2, 13.5, 11.0, 8.5, 7.3, 6.5, 5.3 Mb | 1 each | 0 | 08, 09, 08, unplaced, 01, 04, 08 |

Collapse helps here. Where the haplotypes are identical, hifiasm's graph runs through the collapsed sequence, so the most collapsed
chromosomes (7, 4, 6, 2) are the best-connected, purest components. That is where Hi-C grouping fails worst. Heterozygous
chromosomes break into separate haplotype chains, which Hi-C and alleles handle well.

With `minOverlap 1` the impure component also absorbs chromosome 5 (164 Mb: 05, 09 and 02). So the overlap filter matters, and
one or more junction chains (repeats, or a real link between 9 and 2 in this sample) must be found and cut.

The 0.3.28 graph walk for shared chains (Proposal B) uses the same links, up to 3 hops. On this build it placed 30 shared chains
(67.1 Mb), all on the chromosome the reference gives. It left 54.1 Mb, of which 27.7 Mb is chromosome 7 (no set to walk to) and
20.7 Mb is chromosome 2.

## 6. What the reports said

- 07 report: the D05 alarms for unpaired groups and suspect groups, and refine_chroms's "10 chromosome sets for 9 chromosomes".
  None names the cause, a chromosome-scale component with no seed. The 0.3.26 seed warnings count only the chromosome clusters
  that were formed, so a missing chromosome never shows. The 0.3.28 unassigned-shared alarm would fire (54 Mb), and lists the
  largest chains.
- Hidden from the 07 report altogether: groups splitting chromosomes 3, 4, 5, 8 and 9. The agent found these by hand from alleles
  and graph links.

## 7. Candidate designs

**C1. The proposal as written:** promote the largest 1x allele pair graph-linked to an unseeded shared component. Section 4 shows
the seeds alone are absorbed elsewhere. To work, the pair would need to be pinned to a cluster of its own, made from the
component's shared chains, and the target bookkeeping fixed. That turns into C2 for one chromosome at a time.

**C2. Graph components as chromosome scaffolds.** Before Hi-C clustering, take chain-graph components of chromosome scale
(>= some fraction of the expected chromosome size, here >= 20 Mb). Treat each as one chromosome: a must-link constraint on its
chains, shared chains included. Haplotypes within a component come from the allele conflicts (pairs from
`alleles.pairs.tsv`), as now. Hi-C then only has to attach the leftover chains to components, and merge components that are
pieces of one chromosome. Open points:
  - Impure components (09+02 here): detect and cut them. Candidates are allele pairs that both sit in one component but are not a
    haplotype pair, a component over about 1.5x the expected chromosome size, end-window Hi-C that splits the component in two,
    and articulation chains with high depth or repeat fraction.
  - Attaching leftovers: whole-chain Hi-C sums fail here (ratios 1.00-1.48 for the 9 large unattached chains). End-window or
    best-partner scores might work (section 2: 94% best-partner accuracy), but this needs testing.
  - How it interacts with `hap_first` and `refine_chroms`, which it would largely replace on collapsed builds.

**C3. Detection only.** Count chromosome-scale graph components with no seed and no haplotype-specific chain at the seed length.
Then alarm in the 07 report: "component of 35 Mb (66 chains, 27.7 Mb shared) has no seed: likely a collapsed chromosome; the
groups are probably splitting another chromosome to reach the target." The agent would then have known at once what they found
by hand. It is cheap, and useful even if C2 comes later.

**C4. End-window Hi-C scores** in place of whole-chain sums for chromosome-level linkage, in grouping, refine_chroms and shared
assignment. It would help both B and C on weak libraries. It needs `pairs.tsv.gz` (positions) instead of `links.tsv` totals.

My leaning: C3 now, as a small change. Then C2 with end-window attachment (C4) as the real fix, tested on IrPhSD_4153, 292,
WatsonsChoice, 17Q015 and 13Q010 against their references. C1 alone looks like a dead end.

## 8. Questions for the reviewer

1. Is section 4's conclusion right, that seeding the allele pair alone cannot work? Or would a variant of C1 (pin the pair as the
   two haplotypes of a new chromosome built from its graph component) be simpler and safer than C2?
2. For C2: what minimum component size, and what impurity tests, would you trust? The expected chromosome size is
   `chain_bp / chromosomes`, which a heavily collapsed build underestimates (about 1.07 Gb of chains for 2 Gb of genome on soy123
   at ploidy 2).
3. Is the end-window evidence (section 2) strong enough to base attachment on? What window, and should it be tied to
   `length_scale`?
4. On builds with a good library (WatsonsChoice, 13Q010), C2 should change little. What regression criteria would you require?
5. Anything in the data that contradicts the reading in sections 2-5?

## 9. Caveats

- One build shows the problem. Chromosome labels come from a relative reference (`murcott_hap1.fasta`), not the sample itself.
  A real translocation would look like an impure component or a "wrong" call.
- "Clean chromosome" and "bp in a wrong set" use each set's majority reference chromosome. Chains with no reference call are left
  out.
- Seed length variants change which chains are seeds, and so the `min_within` held-back set. I kept `--minWithin 964` fixed.

## 10. Files

All local, copied read-only from the HPC build. Under `/home/stewarz2/research/genomes/IrPhSD_4153/diag/agentssembler_tests/`:

- `w/`: the build's own files at their work-directory paths:
  - `10_groups/` (all, after D05: `hic_group.log`, `groups*.tsv`, `alleles.pairs.tsv`, `end_links.tsv`, `shared.txt`,
    `chain_stats.tsv`)
  - `12_broken/` (`links.tsv`, `pairs.tsv.gz`, `chains.agp`, `chains.fasta.fai`)
  - `11_ont_chains/` (`chain_class.tsv`, `depth.windows.tsv`)
  - `03_unitig_align/unitigs_vs_ref.paf.gz`, `00_inputs/*.fai`
  - `00_inputs/gfa_links.tsv`: the unitig GFA's S lengths and L lines
  - `edits/`, including the agent's `group_edits.tsv`; `decisions/`, `reports/`, `config.yaml`, `state/`
- `archive_10_groups/`: the first grouping run (before refine_chroms)
- `chain_ref.tsv`: each chain's reference chromosome and majority fraction (`scripts/truth.py`)
- `run/`: every grouping rerun in section 4 (`c_*`, `e_*`), and `old`/`new` (0.3.28 without and with the graph walk)
- `scripts/`:
  - `truth.py`: chain to reference
  - `evalgroups.py`: set and group purity
  - `evalrun.py`: shared calls
  - `flat.py`: section 2's whole-chain table
  - `endhic.py`: section 2's end-window table
  - `scorers.py` and `shared_test.py`: Proposal B prototypes
  - `hg_extra.py`: `hic_group.py` with `EXTRA_SEEDS`
  - `regress.sh`: old and new grouping on a work directory
- The citrus comparisons use local builds:
  - `/home/stewarz2/research/genomes/292/agentssembler_rebuild`
  - `/home/stewarz2/research/genomes/17Q015/agentssembler_workdir`
  - `/home/stewarz2/research/genomes/WatsonsChoice/agentssembler_trial44`
  - `/home/stewarz2/research/genomes/13Q010/agentssembler_workdir`
- The agent's proposal document: `/mnt/wsl/Ubuntu/home/stewarz2/research/genomes/IrPhSD_4153/results/proposals_and_enhancements.md`
- Code: `/home/stewarz2/github/agentssembler`: `scripts/hic_group.py` (seeds near line 108, haplotype-first clustering near line
  150, refine_chroms near line 230, shared assignment and the 0.3.28 graph walk near line 316), `stages/07_group.sh`,
  `docs/decisions/D05_group_count.md`, `D14_shared_chains.md`.
