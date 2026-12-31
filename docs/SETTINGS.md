# Settings

Everything goes in the config (`config/sample.example.yaml`), except the values set by D01. The defaults are the values that worked on the genomes tried: treat them as starting points.

## From the sample

| Setting | How to set it |
|---|---|
| `chromosomes`, `ploidy` | Known biology, but see "What to enter for a polyploid or an inbred sample" below. Ask the user if unsure |
| `hap_depth` | Main histogram peak ([D01](decisions/D01_haplotype_depth.md), which lists the values used so far) |
| `repeat_depth` | Above anything the haplotypes can share: the larger of 4.4 and `ploidy` + 1.4, times `hap_depth` (D01). That is 4.4 x up to ploidy 3 and 5.4 x at ploidy 4. A gap beside a flank deeper than this is an array's and stays open (`array_depth`, D11) |
| `collapsed` | Long unitigs near 2x, with or without a visible peak (D01) |
| `hap_first` | Defaults to true at ploidy 2, and false above it. Can be set true at any ploidy ([D05](decisions/D05_group_count.md)), but only ploidy 2 has been run |
| `length_scale` | Left out, it is measured after stage 04 (below). Set a number to fix it: `1` gives the windows the citrus genomes were built with |
| `telomere_motif` | `CCCTAAA` is the plant default; `CCCTAA` is the vertebrate type. Confirm for other taxa |
| `telomere_window`, `telomere_min_copies` | 20000 and 50: an end is telomeric with at least this many copies of the motif in its last this many bp. Set for the citrus genomes' arrays (several kb). A taxon with short or degenerate arrays needs fewer copies; check `16_validate/telomeres.chains.tsv` for ends just under the bar before changing them |

## What to enter for a polyploid or an inbred sample

`ploidy` is the number of haplotypes that are **alleles of each other and distinct in the unitigs**, and `chromosomes` is the number of sets of them. That is not always the textbook ploidy.

| Sample | `chromosomes` | `ploidy` | Why |
|---|---|---|---|
| Diploid or triploid, heterozygous | Haploid number | 2 or 3 | The tested cases |
| Allopolyploid, heterozygous (subgenomes pair only within themselves) | Haploid number of the whole genome: 26 for cotton, not 13 | 2 | Homeologs are different chromosomes. They share no Hi-C, so entering 13 and 4 asks grouping to merge chromosomes that never touch |
| Allopolyploid, inbred | As above | 1 | Each subgenome's two copies are identical and collapsed |
| Diploid, inbred or doubled haploid | Haploid number | 1 | The main depth peak is both copies together. Set `group_method: joint` and `allele_clip: true` too (below) |
| Autopolyploid, heterozygous | Haploid number of one set | 4, 6, ... | Set `collapsed: true` at D01 if any long unitigs sit at 2x or more. Shared chains then get a dosage ([D14](decisions/D14_shared_chains.md)) |
| Autopolyploid from a recent doubling (two pairs of identical haplotypes) | Haploid number of one set | 2 | It is a diploid at twice the depth |

**An inbred sample still has heterozygous stretches,** and at ploidy 1 grouping alone keeps their two alleles from being written one after the other ([RECORD](RECORD.md#an-inbred-soybean-both-alleles-in-one-scaffold-soy123-2026-12)). On soy123, `cluster` put 85 allele pairs in one group, and `joint` with `allele_clip: true` none, with less full-depth sequence left out and no hand edits. One genome: read `12_shared/placed_copies.tsv` at D16 whatever you set.

**Entering ploidy 2 for an inbred diploid.** With `cluster` it fails at grouping (soy123: 96% of seed bp shared, 4 groups formed instead of 40, 437 Mb unassigned). `joint` finds all 20 chromosomes, but which heterozygous stretches belong together is not known: they lie up to megabases apart on sequence both copies share, too far for HiFi reads, and two halves of the Hi-C disagree on 20% (under 1% on four citrus builds). So use it only to see both alleles, never as phased haplotypes.

A single depth peak does not tell an inbred sample from a fully phased heterozygous one, so the driver checks once `hap_depth` is set (0.3.26), at ploidy 2 and up:

- **When stage 04 starts, and in its report:** the share of long-unitig sequence at 1.54 x `hap_depth` or above. Over 50%: an alarm to enter ploidy 1. 20-50%: a caution for long runs of homozygosity. Four citrus builds had 0-4%, soy123 at ploidy 2 had 85-87%.
- **The 06 report:** grouping seeds that are shared candidates. Over 50% of seed bp, or fewer haplotype-specific seeds than `chromosomes x ploidy`: an alarm, before grouping. Citrus 0-4% and 3 to 7 times the groups; soy123 99% (3 seeds for 40 groups).
- **The 07 report:** `hic_group.py` warns when there are fewer haplotype-specific seeds than groups, or when a quarter or more of the chromosomes have none (soy123: 17 of 20).

**Of the rows below the first, only the inbred diploid has been run on real data** (soy123). Ploidies above 3 are exercised only by unit tests on made-up data. Read the histogram at D01 before trusting the row you chose: the number of depth peaks in long unitigs says how many haplotypes the unitigs separate. If the peaks disagree with the config, tell the user, change `ploidy` in `WORK/config.yaml` and `reset 04_chains`.

An allopolyploid's subgenomes are not labelled. Chromosome names come from the reference, if it holds both subgenomes.

## Known limits

Genomes of these kinds break an assumption the process makes. Two have been run, both in one human sample (HG002), through the whole pipeline, from Verkko contigs rather than hifiasm unitigs: XY sex chromosomes and acrocentric chromosomes. **Tell the user before starting** if the sample is one, and say in the hand-over which assumption was at risk.

| Sample | Assumption it breaks | What goes wrong |
|---|---|---|
| Heteromorphic sex chromosomes (XY, ZW, X0) | Every chromosome has `ploidy` homologs at the same depth | The hemizygous parts read 1x as on any homolog, but have no allele, and their Hi-C reads map uniquely, so their Hi-C depth can be tens of times the rest. Grouping scores them so that they cluster (`hemizygous_density`), and the stage 07 report names them; the pairing still looks for a partner that does not exist, so X and Y are left as unpaired groups for D05 to confirm. HG002 was built before that rule, with X's grouping fixed by hand at D05; the rule reproduces those groups exactly. Its X and Y each finished as one telomere-to-telomere scaffold, and no later stage misbehaved. The later stages are still not sex-aware: depth classes can call X's unique sequence a lost haplotype, and homolog-based ordering and checks have nothing to compare it with, so review X and Y in their reports. In an X0 sample the group target, `chromosomes` x 2, is one too many, so one chromosome would be split to reach it |
| Aneuploidy, B chromosomes | The same | A chromosome at another copy number is called collapsed or missing; a B chromosome has no homolog to group with |
| More than six haplotypes (octoploid and above) | Haplotypes separate in the unitigs and depth steps are distinguishable | Adjacent dosages differ by one haplotype depth, a small fraction of the total near full dosage (7 against 8 copies: 12%), which read depth cannot separate reliably |
| Pore-C or other multi-contact libraries | Hi-C reads are pairs | Concatemers would need splitting into pairs first; the pair filters were tuned on Hi-C |
| Telomeres that are degenerate or retrotransposon-based (some insects) | A short motif repeated at chromosome ends | Telomere calls fail, so ends are never closed and tips go unplaced. `telomere_motif`, `telomere_window` and `telomere_min_copies` change the call, not the kind of telomere |
| Acrocentric chromosomes (in human, 13, 14, 15, 21 and 22) | Each chromosome's sequence belongs to it alone | The short arms share rDNA and satellite arrays between chromosomes, so reads and Hi-C there map ambiguously, chains are collapsed or shared, and order and orientation rest on thin Hi-C. On HG002, all nine joins between Verkko contigs that the published assembly does not make were on acrocentric chromosomes, mostly in the short arms, and these were the least complete chromosomes (89-98% against at least 97%). Mark the short arms as low confidence in the hand-over |
| Partly inbred diploids with long runs of homozygosity | Homologs are distinct in the unitigs except at small collapses | Long collapsed runs make many chains shared, and ordering and arm phase lose the haplotype-specific evidence they need (D14, D15) |

The scaling limits found so far are handled: depth per window, not per base (multi-Gb genomes), chain names past 7999 chains, multi-op GFA overlaps, `ploidy: 1`, and Juicebox maps past 2.1 Gb (scaled, untried).

## Defaults

| Setting | Value | Meaning |
|---|---|---|
| `group_method` | `cluster` | Grouping (07). `cluster` is `hic_group.py`. `joint` is its intended replacement, `group_joint.py`: one score for Hi-C, alleles and links, with the rates and the between-chromosome background learned from the library. Any ploidy, but above ploidy 2 it has been run on made-up genomes and one real build only, a triploid without shared chains, where it gives the adopted sets and leaves out 6.6 Mb to `cluster`'s 1.3. It warns so at D05: build with `cluster` there, and treat a `joint` run as a trial to compare. There it also sets the dosage of shared chains (`groups.dosage.tsv`, D14). With `joint`, these settings have no effect: `hap_first`, `min_within` (in grouping), `hemizygous_density`, `refine_chroms`, `allele_repair`, `found_sets`, `flat_gate`. Where D04 cut unitigs, the two sides of each cut are a link for it (`12_broken/cut_links.tsv`), and it needs no lending of a cut core's Hi-C, since shared chains take part in its grouping; one build with cuts, IrPhSD_3252, has been taken to D13 with it ([RECORD](RECORD.md)). Compared with the adopted groups of 13 builds, and after changes with 10 of them again; used for one full build, the 14Q044 trial ([RECORD](RECORD.md#count-based-ordering-and-joint-grouping)). Change it, then `reset 07_group` |
| `order_method` | `count` | Ordering (09). `count` is `order_count.py`: links hold, and Hi-C orders the runs by pairs seen against pairs expected. Any ploidy. `search` is `hic_order.py`, the default before 0.3.40. **A build whose order `search` made keeps `search`** until stage 09 or an earlier one is reset, since stage 10 reads the confidences by method; a value set here or by a decision always counts. With `count`, these have no effect: `link_bonus`, `tel_bonus`, `min_within` (in ordering: `count` takes the same 0.13 of its own fitted density, and puts such chains in last); and the builder judges a chain with little Hi-C by the count's own confidence (D09). Needs a C compiler. Pieces cut out of eight builds and put back: 81% to `search`'s 78% on the five it was not written on, and never behind; one of three conditions set beforehand was missed on one build, before chance pairs were counted once ([RECORD](RECORD.md#chains-hi-c-hardly-sees-put-in-last)). Weaker than `search` against the reference on very sparse Hi-C (minneola). Taken to D13 with it so far: 14Q044, and IrPhSD_3252 from stage 07 ([TESTING](TESTING.md)). Change it, then `reset 09_order` |
| `min_within` | 0.13 x H, measured (below) | Hi-C pairs/Mb within a chain below which it carries no placement information. Such chains do not seed grouping, are ordered after the rest, and stay unplaced without a link or telomere. Set a number to fix it: `700` is the value the citrus builds used. Look at `10_groups/chain_stats.tsv` for a low-density class |
| `link_bonus` | max(20000, 12 x H), measured (below) | Order score for honouring a link. Set above the Hi-C differences between orders, so a confirmed link is effectively a hard constraint. This follows from the evidence order. A number pins it |
| `tel_bonus` | `link_bonus`'s value | Order score for each scaffold end where a telomere faces out. A number pins it. Before 0.3.24 it was always 20000 and not a setting, so pinning only `link_bonus` now moves it too |
| `hic_allele_rescue` | false | Place chains Hi-C leaves unassigned by pairs with an allele-ambiguous end (MAPQ 0, every other hit on an allele partner): chromosome from those pairs, haplotype by allele exclusion, unique Hi-C, a graph link to one haplotype, or arbitrary balance (`10_groups/groups.rescued.tsv`, calls labelled). For near-identical haplotypes. Decide at D04 from `09_hic_map/rescue_signal.txt`; acts in stages 06-08. On 292: +26 Mb placed, compleasm single-copy +2.5 and +3.3 points (h1, h2; the rescue alone, before tails: [RECORD](RECORD.md#hi-c-allele-rescue-and-collapsed-hubs-292)); cost, more inverted blocks and sequence on both haplotypes of chr2, to review in Juicebox. **Diploids only** (refused above ploidy 2 since 0.3.8): on 13Q010 (ploidy 3) 10 of its 19 placements were wrong and none gained a gene ([D04](decisions/D04_chimeric_chains.md)). |
| `homolog_order` | true | Stage 3 of ordering (09): where Hi-C cannot see a junction between runs or the runs themselves, propose the order the homologs' graph joins give, for D09 to accept as an order edit (never applied by itself). Ploidy 2 and up. On 17Q015 it found the hand-derived chr2 order on both haplotypes; on 13Q010 it proposed nothing ([D09](decisions/D09_order.md)) |
| `raw_depth_early` | false | With raw reads: map them to the unitigs at stage 03 and keep their depth (`02_ont_map/raw.windows.tsv`; the PAF is deleted). Corrected reads cannot count copies in satellite, raw reads mostly can. D01 then lists unitigs at two copies by raw reads, D04 says at which hub edges the two copies go on (`10_groups/hub_edges.d04.tsv`), and D14 has the copies of each chain (`11_ont_chains/raw_depth.tsv`). It changes no class and no group by itself. Costs one raw-read mapping (about 1.5 h on 292). Off, because it has not been run on a genome; stage 13 gives the same table for nothing, later |
| `raw_phase_early` | false | With raw reads and a collapsed sample: map raw reads to the stage 10 pre-build and run the raw-read arm-phase test there (`12_shared/phase_reads.pre.tsv`), so D15 sees conflicting arms before the build rather than at D18. Costs a raw-read mapping at stage 10 (about 2.5 h on 292); the PAFs are deleted after. Only runs when the pre-build has arbitrary arms. |
| `hemizygous_density` | 5 | Grouping (07), ploidy 2 and up: a seed whose Hi-C depth per Mb is at least this many times the median seed's (length-weighted, shared and 2x chains left out), with allelic bp under 10% of its length (satellite partners left out), at under 1.5 x `hap_depth` and not shared, is scored with the geometric mean of its own depth and the median depth for its length. Such a chain has no homolog (X or Z outside the PAR in a heterogametic sample), so its reads never tie at MAPQ 0 and its depth can be tens of times the rest: on HG002 X read 25 x, and the two halves of X were scored apart while chr17 merged with a chr22. The geometric mean cancels the excess exactly, because a pair needs both ends unique; rescaling by length alone over-corrected (X's links to other chromosomes then scored about 5 x too high). Calls go to `10_groups/groups.hemizygous.tsv`. On eight citrus builds nothing was called and the groups were unchanged; the densest seeds there (5.1-5.9 x) were collapsed shared sequence. `0` turns it off ([D05](decisions/D05_group_count.md)) |
| `refine_chroms` | false | Grouping (07), with `hap_first`: when a group is over 1.6 x the median group bp, or a chromosome has other than `ploidy` groups (unpaired), the chains of those suspect groups are re-scored against every chromosome's other chains, shared chains included, by observed/expected Hi-C, leaving out their own group. A chain moves when another chromosome scores 1.3 x its own; a chain of an unpaired group alone in its set moves when the best chromosome scores 1.3 x the runner-up, its allele partners left out; changed chromosomes are re-clustered into haplotypes under the allele constraint. Chromosome sets are never merged: a leftover set is a D05 warning. A build with no suspect group is untouched. For collapsed samples with thin Hi-C, where a chromosome's signal sits on its shared chains and one early wrong merge holds several chromosomes in one group. The stage 07 report says when it would act. On 17Q015 and IrPhSD_3252 it took chromosome purity from 0.96 and 0.87 to 1.00; on WatsonsChoice, 292, 14Q044, 17Q020 (and 13Q010, chromosome-first, where it does not apply) nothing was suspect ([D05](decisions/D05_group_count.md), RECORD: "Chromosome refinement for collapsed samples") |
| `allele_repair` | true | Grouping (07), `hap_first`, ploidy 2: repair the groups where the alleles and the Hi-C disagree, and flag what is left. A part of a group whose alleles lie in another set moves there when Hi-C does not hold it (a background-free ratio of four Hi-C scores, and its Hi-C to its own group under 1.10 x that to the target); an unpaired group joins the set its alleles name as a further group; a set holding two chromosomes' allele-linked parts with no Hi-C tie is split while there are fewer sets than chromosomes. Every place still in doubt is a `# WARNING (D05)` or `(D06)` line in `hic_group.log`, listed in the 07 report. On 13 test builds it took wrong groupings from 9 to 5, each of the 5 flagged; 292, which had been wrong with no warning, became correct. Founded sets are never touched ([D05](decisions/D05_group_count.md), TESTING 0.3.31) |
| `allele_clip` | false | The allele table (stages 05 and 06). An allele alignment that runs into a trimmed overlap (the end of a unitig that its neighbour in the chain writes, where bubble arms end) is dropped; `true` cuts it to the kept sequence. Either way what is dropped is listed (`10_groups/alleles.clipped.tsv`). Off because the gain is not even: it separates more allele pairs on soy123, and on human_v2 it takes `cluster` from 72.7 to 57.7 Mb on the wrong haplotype but mixes two chromosome sets, and takes `joint` from 55.0 to 68.4 Mb ([IMPROVING](IMPROVING.md)). A trial costs `reset 05_hic_chains` without `--remap` |
| `found_sets` | true | Grouping (07), `hap_first`, ploidy 2, `collapsed: true`: a component of the chain graph with no haplotype-specific seed, at least 0.25 of a chromosome (shared chains counted once per haplotype), whose Hi-C names no chromosome set (balanced O/E lower bound under 1.15, or under 1.1 x the next), becomes a chromosome set of its own. Its largest allele pair are the two groups, locked in the move step, and the target is lowered by 2. Not above 1.5 chromosomes, and not for more than a quarter of the chromosomes (an inbred sample has many such components). IrPhSD_4153's collapsed chromosome 7 had no seed, and the groups split other chromosomes; with this, all 9 chromosomes came out as one set each. Off: the component is reported only (D05) |
| `place_cores` | `forks` | Grouping (07), ploidy 2, `collapsed: true`: what to do with short hubs that read two copies between their graph overlaps (`10_groups/shared.core.tsv`) and are in no group or on one haplotype. `forks`: a hub is shared where one of its ends overlaps chains of both haplotypes of one chromosome, and nothing speaks against it ([D14](decisions/D14_shared_chains.md) has the rule); every other gets a ready row in `10_groups/groups.cores.edits.tsv`. `off` (or false): ready rows only. `all` (or true): besides those at forks, every hub in no group is shared where graph links or Hi-C name its chromosome. That is not all gain: genes on both haplotypes rose on three of four builds, but bridges through the added chains doubled up to 0.6 Mb of one-copy sequence on three, and two got more Hi-C gaps. It runs after grouping by either method and after the rescue, so no other call of stage 07 moves, and your edits win, order edits that name the chain included. Not above ploidy 2, where their dosage has not been tested. A changed value takes effect with `reset 07_group` |
| `flat_gate` | 1.7 | Grouping (07): when the Hi-C flatness index (95th percentile over median of balanced O/E between chains of 1 Mb or more, printed in `hic_group.log` and the 07 report) is under this, every grouping score uses balanced inter-chain marginals instead of read-end depth, and shared chains still unassigned take their chromosome by graph component. 1.40 on IrPhSD_4153, 1.98-3.41 on 292, 13Q010, 17Q015 and WatsonsChoice. Balanced scores everywhere made 17Q015 worse, hence the gate. 0 or false: off |
| `reference_dotplot` | true | With a reference: align the final assembly to it at stage 15 (`16_validate/sv/final_vs_ref.paf`), the quickest whole-assembly dot plot. No script reads it; turn it off to save the alignment. |
| `unloc_purge` | 0.2 | Unlocalized scaffolds (stage 15, `unloc/`): of two chains put on one haplotype that align over at least this fraction of the shorter, the shorter stays unplaced. Overlapping fragments of one haplotype otherwise duplicate genes. 292: no purge D 2.0%, 0.3 D 1.4% (h1), 0.2 D 0.9%; `0` turns it off |
| `restore_connectors` | true | Restore dropped unitigs that are the graph path between chain ends (stage 06) |
| `hops` | 12 | Longest bridge path. Connectors add hops without much sequence: 3 and 8 have each missed a real path. On 10 of 15 finished builds 16 found the same as 12; on the others it joined 1 to 8 more pairs of ends within a group, which the 08 report names (D07). The search takes no longer with 16. Of the 6 pairs with a free end on four finished plant builds, 4 were neighbours in the adopted order already, by Hi-C alone. Still 12, since nobody has tried how well reads choose among so many long paths (up to 96 for a pair) |
| `read_preset` | `lr:hq` | minimap2 preset for `corrected_reads` wherever they are mapped (stages 02, 04, 06, 08, 12, 15). `lr:hq` suits corrected or Q20 nanopore reads and HiFi; `map-hifi` is minimap2's own HiFi preset. Set it before stage 02: a mapping that exists is kept. Only corrected nanopore reads with `lr:hq` have been run |
| `raw_preset` | `lr:hq` | The same for the reads streamed from `raw_reads` (stage 13). `map-ont` suits older, less accurate basecalls |

## Derived from `hap_depth`

Set automatically, so the scripts have no sample-specific defaults. Rounded to whole numbers. Bounds on shared sequence rise with `ploidy`, since up to that many haplotypes can carry one collapsed chain. The second column is the value at ploidy 2, which the diploid genomes were built with. The triploid was built with those values too, before the bounds followed ploidy: its tail candidates may differ on a rebuild.

| Value | Multiple at ploidy 2 | In general | Used by |
|---|---|---|---|
| 1x lower bound | 0.64 | 0.64 | `chain_class.py` |
| Shared range | 1.54 to 2.68 | 1.54 to `ploidy` + 0.68 | `chain_class.py`, `restore_arms.py` |
| 2x threshold | 1.5 | 1.5 | `assign_arms2.py`, `make_tails.py` |
| Copy target of an arm or tail chain | 1 or 2 | 1 below the 2x threshold, else depth over `hap_depth` rounded, from 2 to `ploidy` | `assign_arms2.py`, `make_tails.py` |
| Highest tail depth | 3 | `ploidy` + 1 | `make_tails.py` |
| Real allele | 0.36 | 0.36 | `assign_arms2.py` |
| Largest allele pair sum | 2.68 | 2.68, plus 1 for each copy of the target above 2 | `assign_arms2.py` |

## Derived from the length scale

Windows that are a fraction of a chromosome cannot be the same bp on yeast, citrus and wheat. They are multiplied by the **length scale: mean chromosome length over 36 Mb**, where mean chromosome length is the bp of the stage 04 chains over `chromosomes` x `ploidy`. The anchor is citrus: four builds measured 35.0 to 37.1 Mb, so 0.97 to 1.03, and at most one chain of about 1 Mb changed sides of the seed length against the fixed 1 Mb used before.

- **Held down by chain N50,** so that seeds are never longer than half the chain bases can reach: a 14 Gb genome with 2 Mb chains gets 2, not 19. The stage 04 report says when this applies.
- **Never below 0.02.**
- **Measured once,** when stage 04 finishes, and kept in `state/length_scale.json` for the rest of the build. `reset` to stage 04 or earlier measures it again.
- **Underestimated when most of the genome is collapsed,** since shared sequence is counted once: by up to half at ploidy 2.
- **Untested away from 1.** The stage 04 report raises an alarm below 0.67 or above 1.5.

| Value | At scale 1 | Used by |
|---|---|---|
| Seed length for grouping | 1 Mb | `hic_group.py --seedLen` |
| Chimera test: reach each side of a junction, flank for the contact profile, shortest side tested | 500 kb, 1 Mb, 100 kb | `chain_breaks.py` |
| Ways passed by: reach each side of a join | 500 kb | `join_routes.py` |
| Contact map bin | 250 kb | `contact_map.py` |
| Dosage bin against the reference; runs reported at 4 bins | 500 kb | `dosage.py` |

**Not scaled:** windows set by read length (10 kb depth windows, 5 kb overlaps, 20 kb allele blocks, the 50 kb allele conflict), counts of Hi-C pairs (link and pair minimums; `min_within` and the order bonuses have their own ruler, below), and the fixed windows inside the review and validation scripts (`phase_scan.py`, `sv_candidates.py`, `inversion_test.py`). On a genome far from citrus scale, give those scripts their own values.

## Derived from Hi-C density

A chain is low-information when its Hi-C reads rarely place uniquely, as in a satellite array. That is relative to the library: four times the Hi-C lifts satellite chains over any fixed count. So `min_within` is **0.13 x H**, where H is the length-weighted median within-chain density (`within_per_mb`) of chains at least the seed length long, from `10_groups/chain_stats.tsv`.

| Build | H (pairs/Mb) | 700 as a share of H | 0.13 x H |
|---|---|---|---|
| 13Q010 | 5,655 | 0.124 | 735 |
| irma | 5,446 | 0.129 | 708 |
| WatsonsChoice | 4,692 (4,699 on the first build) | 0.149 | 610 |
| Busk | 22,951 | 0.030 | 2,984 |

- **On the first three it changes nothing:** no seed chain, and at most 2 chains of 20 kb or more (0.2 Mb), cross the threshold.
- **On Busk it moves 11 chains (3.2 Mb) below it** (2026 rebuild; 10 in the first). The seven of 100 kb or more have a median repeat fraction of 0.56, against 0.04 above. They are satellite-rich chains that cleared 700 on library depth alone. This rests on one deep library: it is the reason for the ruler, and its only test.
- **Measured once,** when stage 06 finishes, and kept in `state/hic_density.json`. `reset` to stage 06 or earlier measures it again. A build that had grouped before this existed keeps 700.
- **The stage 06 report** gives H and the threshold, and raises an alarm when H is under 2,350 (half the lowest run so far).
- **Within-chain density is not long-range density.** The share of pairs over 100 kb apart ran from 5% (irma) to 38% (WatsonsChoice), so this ruler is not right for the pair minimums. They stay fixed.

### The order bonuses (0.3.24)

Stage 09 scores an order as its Hi-C log-likelihood plus a bonus per honoured link and per outward telomere. The Hi-C part of a difference between two orders grows with library depth; a fixed bonus does not. On soy123 (H 134,726, about 25 times citrus), 20000 left telomeres facing inward in 17 of 20 groups, with whole arms beyond them. So **both bonuses are max(20000, 12 x H)**, with H as above.

- **Never below 20000.** On four citrus builds, every bonus from 20000 to 1,280,000 gave the same scaffolds in all 81 groups, while below 20000 links broke and telomeres turned inward within a factor of 1.4 to 11 (review/prior_scaling). Lowering the bonus for a shallow library gained nothing when tested by thinning pairs.
- **Why H and 12.** The lowest bonus at which a build's best orders win, divided by H, was 0.65 to 2.96 on the citrus builds and 2.75 on soy123; long-range and inter-chain densities did not hold across builds. 12 is four times the largest. On soy123 it gives 1,616,712; every value from 480,000 to 1,920,000 gave the same links and telomeres, and the lower values left two groups in poorer optima. Thinning soy123's pairs to 1/25 moved its edge to 5,000-10,000, where 20000 works.
- **Measured once,** when stage 06 finishes, and kept in `state/order_bonus.json`. `reset` to stage 06 or earlier clears it. A build that had already run stage 09 keeps 20000. If `min_within` is pinned, H is still measured for this.
- **The stage 09 report** gives the bonuses and where they came from.
### Report thresholds on the same scale (0.3.25)

Two thresholds in stage 09's reports are Hi-C log-likelihood differences too, so they are raised in the same way, by max(1, H / 4,831), 4,831 being the H of 14Q044, where the run-flip alarm was fitted: the **run-flip alarm** (a run Hi-C alone prefers flipped by more than 2,000, D09) and **`--blindLLR`** (20; a run below it is `hic_blind` in `order_runs.tsv`).

- **Why.** With the order fixed, soy123's run LLRs at 1/4 and 1/25 of its pairs were 0.21 and 0.033 of full depth (medians). At full depth the fixed alarm fired for two runs (−7,672 and −5,654) that score −160 and −176 at citrus depth; raised, it fires for none, as at 1/25. On the four citrus builds the raised values gave the same alarm counts and blind counts within one run.
- **Up only,** as the bonuses: a shallow library's LLRs are noisier, and these are leads for review. Untested below H 2,812.

- **A changed bonus can write the same scaffold the other way round** (4 of 81 citrus groups at 12 x H). Order edits that `append` or `prepend` act on a group's end: after a rerun of stage 09 with a new bonus, check them.

## Validation and comparison

| Setting | Meaning |
|---|---|
| `compleasm.min_complete` | Validation alarm when a haplotype, with its unlocalized scaffolds, is less complete than this (%). Default 95 |
| `inputs.baseline_agp` | Optional: an earlier build's AGP, for the reference alarm table of stage 07 (`eval_groups.txt`) to compare against |
| `inputs.organelles` | Optional: a FASTA with organelle genomes of the species or a relative. Stage 15 then says which unplaced unitigs match which of them (`16_validate/organelles.tsv`); without it the table goes by size, GC and depth alone |

## Compute

| Setting | Meaning |
|---|---|
| `compute.threads` | Threads per job. Pick a count that fits within your memory limit: the stage 02 unitig self-alignment needs the most, about 40 GB at 16 threads. Measurements and examples are in [RESOURCES](RESOURCES.md) |
| `compute.min_free_gb` | Mappings stop below this. Default 40 |
| `compute.juicer_gb` | Java heap for `juicer_tools` in stage 15, in GB. Default 8, enough for the citrus libraries (5 to 9 M pairs kept). soy123, with 161 M, ran out of it; 36 was enough there. On an HPC, ask for that much memory on top of the stage's own (about 10 GB) |
| `compute.guard_path` | Path whose free space counts. **Under WSL use the host drive**, such as `/mnt/d`, because `df /` overstates it |
