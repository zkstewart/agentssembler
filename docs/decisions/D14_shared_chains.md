# D14. Is a chain shared between haplotypes?

**Only for `collapsed: true`.** With `collapsed: false` no shared copies are made, and stage 08 refuses a `shared` or `shared_in` row. One or two chains at two copies are not a reason to change that:

- **Linked in the graph at both ends:** leave it `unassigned`. Stage 08 can use it as the path between two chains in each haplotype, and it is then written in each. A `group` row takes it out of every path: on one build it removed all four bridges through such a chain, two of them in use.
- **Linked at one end, such as a telomeric tip:** it is written once. Give it to the haplotype that its graph link, a missing telomere or Hi-C points to (a `group` row), and say at D13 what the other lacks.

The 07 report sorts them so. If they come to megabases, go back to D01.

A shared chain is collapsed sequence that belongs in more than one haplotype of its chromosome: in both at ploidy 2, and in 2 to `ploidy` of them above that ("Dosage" below). `make_shared_copies.py` writes a copy `<chain>.<group>` for each haplotype that carries it.

**Read:** `11_ont_chains/chain_class.tsv` (`core_kb` and `core_depth`: the sequence clear of the graph overlaps at both ends, and its median depth), `10_groups/shared.candidates.txt`, `10_groups/groups.shared.tsv`, and `scripts/review/hub_depth.py`, `scripts/review/reused_depth.py`.

**Yes when** interior depth (outside graph overlaps) is near 2x and Hi-C is tied between homologs.

**Not shared when** the chain is high copy: over about `ploidy` + 1 times haplotype depth (3x on a diploid), with Hi-C across all groups. Unassign it (WatsonsChoice chain0184, 262x, and chain0267, 100x, on the first build).

**Shared chains with no chromosome** reach no scaffold unless placed here. Since 0.3.28 grouping tries the unitig graph before Hi-C: a shared chain takes a chromosome when every grouped chain within 3 graph hops (through short chains in no group) is on that one chromosome, unless Hi-C passes the ratio for another (`--graphHops`; `# shared by graph only` in `10_groups/hic_group.log` lists those calls). The 07 report raises an alarm when over 5 Mb and over 20% of shared bp is still unassigned. On IrPhSD_4153, whose Hi-C barely separates chromosomes (same-chromosome pairs of chains 1.3 x others, against 2.3-4.8 on other citrus), Hi-C placed none of 68 shared chains (121 Mb). The graph walk placed 30 (67.1 Mb), all on the chromosome the reference gives, and left 54.1 Mb: 27.7 Mb on a chromosome that had no seed at grouping, and 20.7 Mb on one with a small set. On 17Q015, 292 and WatsonsChoice nothing placed before was lost or moved, and WatsonsChoice gained 2.0 Mb; 5 hops instead of 3 made a wrong call on 292. Check each graph-only call against the alleles and the pairwise Hi-C. Since 0.3.29, on a flat library or when an unseeded component was found (D05), shared chains still unassigned take their component's chromosome when every grouped or called chain in it is of one set, or the set its Hi-C names when it holds none. A component that joins two sets (a translocation, or a false graph join) is listed in `hic_group.log` for you. On IrPhSD_4153 this placed 115.3 of 117.4 Mb, none wrong.

**In satellite, count with raw reads.** Corrected reads cannot count there: over 226 satellite chains of 500 kb or more on ten builds, one copy read 0.13 to 0.92 of the haplotype depth and two copies 0.16 to 1.39. Comparing a satellite with a one-copy satellite does not help, for the same reason. Raw reads give 0.6 to 1.2 for one copy, much the same for all satellites of a genome, and twice that for two.

- `17_raw_reads/raw_depth.tsv` (stage 13, from its own mapping) has the copies of every chain beside the haplotypes that hold it. `few` means more copies than haplotypes that hold it, `many` fewer. For a collapsed sample the report raises `few` chains of 300 kb or more. On ten diploid builds that is 28 chains, and Hi-C was as strong to the homolog as to their own group for 20 of the 22 it could test, against 14% of other chains. With `collapsed: false`, or at ploidy 1, nothing can be shared, so the report only lists them: on one such build Hi-C favoured their own haplotype for all three. Above ploidy 2 it has seen one build, with no such chain.
- `11_ont_chains/raw_depth.tsv` has the same before grouping, with `settings.raw_depth_early`.
- Without raw reads, leave a satellite's copy number open and say so at D13. Hi-C tied between the homologs is then the only sign of two copies.

A chain found at D18 is shared by the same edit, and `reset 08_bridges`.

**The score ratio alone is too strict.** Hub chains at 2x with a ratio of 1.5 were left unassigned or forced into one haplotype on WatsonsChoice. Read the call with depth and graph position. 11 chains were promoted by hand on the first build. On the 0.3.10 rebuild, `hub_depth.py` promoted 15 with interior of 15 kb or more at 50-68x. 13 of them were rescue `fork` calls, which the rescue had rightly left unassigned. For example:

`chain0175  shared  with:<a chain of that chromosome>  Interior depth 64.6x; Hi-C to chr3 5.23x next chromosome (32,356 pairs), no separation between g17 and g18; 13 complete genes; graph-linked hub of the chr3 gap`

**Short hubs: read their core.** Reads in a graph overlap are split with the neighbour, so over a short hub the median of all windows reads near 1x, and the class is `specific`: on Busk five of 190-335 kb had medians of 64-88x and interiors of 27-119 kb at 125-156x. `10_groups/shared.core.tsv` lists every `specific` chain whose core, the sequence clear of the overlaps, reads 2x over 15 kb or more. The 06 report names them. On ten diploid builds that is 144 chains (32 Mb). Raw reads, which had no part in the rule, put 141 of them at 1.4 copies or more.

**What stage 07 does with them** (ploidy 2; `10_groups/groups.cores.tsv` has a row for each, and `10_groups/groups.cores.edits.tsv` has ready rows). It shares those at a fork of the graph itself (`settings.place_cores: forks`, the default); for the others, copy the rows you accept into `edits/group_edits.tsv`.

- **At a fork of the graph** (`placed`, `by` = `fork`): one end of the chain overlaps, by 5 kb or more, chains of both haplotypes of the row's chromosome. That is what a collapsed stretch looks like where the haplotypes part. Column `fork` names the end and those chains, and `was` the haplotype that had the chain before. The chromosome must have exactly two groups, and at neither end may an overlap, a link of 3 reads or more, or a unitig cut lead to a chain of another chromosome. A chain that is mostly repeat is not shared so, since corrected reads cannot count its copies. Shared chains do not count, since they cannot tell haplotypes apart, and the groups are taken as they stood before this step. A chain that was in no group needs two things more: Hi-C leans to the same chromosome (10 links or more), and its other end has a link too (5 kb, or 3 reads). For every ready row that is left, column `fork` and the row's reason say what was missing.
- **In no group after grouping and the rescue** (`proposed`): a row that shares it, where graph links or Hi-C name its chromosome. The rules are those for shared chains above, and each is judged against the finished groups. Over the ten builds that is 93 of 144 with `cluster` and 63 with `joint`; with the rescue on, 71 and 48. Of the 275 calls in these four runs, 264 are on the reference's chromosome, 10 are not and one the reference cannot say. All 10 follow graph links to chains of their own chromosome that grouping had put in a wrong set, so the thing to mend there is the set (D05, D06). The reason says when Hi-C leans to another chromosome than the graph links: of 17 such calls 5 were wrong.
- **On one haplotype** (`one`): the other haplotype probably lacks it, and the row shares it. Of 196 such calls in the same runs raw reads read 191 as two copies, and Hi-C was tied between the homologs in 175. There is no row where Hi-C is clear for its own group. Where column `fork` says `repeat`, count the copies with raw reads before you take the row ("In satellite", above).
- **Nothing names its chromosome** (`none`), the two disagree (`conflict`), or it is mostly repeat (`satellite`): no row.
- **A chromosome with three groups** (D05) still has two haplotypes, so the row is `shared_in` with two of them, and its reason says what chose them. `arbitrary` is a guess.

**What sharing at forks does.** Stages 07 to 09 were run with and without it on four curated diploids, from two sets of chains each, with both grouping and both ordering methods (32 runs). It shared 18 different chains, 1 to 6 a run and none in some, and all 18 are on both haplotypes of that chromosome in the curated builds. The neighbours that the builds have and the runs made went from 1,812 to 1,952 of 2,682 with `joint`, and from 1,488 to 1,582 with `cluster`; no run lost one. Two more chains had a fork and belonged elsewhere; the two conditions for chains in no group stopped both. On the automatic groups of nine other builds the rule takes 132 chains on seven of them (93 on one human build): 106 are shared by hand between the same haplotypes there, 15 are in no group (12 of these are written on both as a path) and 11 were left on one haplotype. None is on another chromosome.

- With `joint` most of these chains had one copy before (25 of 32 placements); with `cluster` most were already on both haplotypes as a path between two chains (12 of 19), so there the gain is mainly a firmer order.
- Stage 10 without reads: one-copy sequence written twice (`over`) stayed the same in 15 of 16 runs and rose by 82 kb in one, and gaps went from 762 to 757 over the 16.
- What it can bring with it: on one build an arm of 0.39 Mb that repeats the end of its homolog's chain was kept, because the shared chain beside it now links it into the scaffold. No table calls it a copy, so look whether one of the chains that `fork` names is the same sequence as another (`alleles.pairs.tsv`). With `search`, one or two chains of up to 5.3 Mb that had been right were turned or moved on that build in 3 of 4 runs: read the junctions beside a newly shared chain at D09. An alarm can also go while the fault stays: on that build a chain of 4.4 Mb lay turned and misplaced with and without the rule (`cluster` with `count`), but the alarm on its junction (few Hi-C pairs) fell silent once a shared chain stood there.

*Your edits win.* A chain that has a row in `edits/group_edits.tsv` when stage 07 runs, or that a row names after `with:`, is not touched. The same holds for order, link and tail edits (`order_edits.tsv`, `order_links.tsv`, `accepted_tails.tsv`) that name the chain without the suffix of a copy (`chain`, not `chain.gNN`), and for every chain of a chromosome in which an `order` row sets a group's whole order without naming a copy of it: stage 09 stops at such a row once the chain is shared. These chains keep their ready rows, with `edit` in column `fork`. If you take one, write the copy into the group's `order` row as well, or take that row out. A row added later is applied at stage 08 over the placement: `unassigned` or `drop` takes the chain out, `group` puts it on one haplotype (back where it was: `with:` a chain of the group in `was`). Do not name a placed chain after `with:` in a row of any action: it is in no single group now, and stage 08 stops ("is not in a group"). A `pair` row cannot be about one either. Name a chain of the same chromosome that has a single group. Look at the placement again if you move one of the chains named in `fork` to another chromosome: it rests on them.

**What sharing all the chains in no group does to the scaffolds.** Stages 07 to 10 were run with and without them in eight runs on six builds:

- Good: with `cluster`, genes on fewer than two haplotypes went from 369 to 326, 327 to 302 and 177 to 173 on three builds, and stayed at 31 on a fourth, where 17 of the 20 hubs were on both haplotypes already as bridge arms. With `joint` they went from 104 to 102 and stayed at 183.
- Bad: on one build a hub opened a bridge with no reads through a 0.78 Mb chain of one copy, and both haplotypes got it. On two others 0.3 Mb of one-copy sequence in bridge arms was doubled. Hi-C gaps rose from 13 to 14 and from 19 to 21 on two builds. Some other chains were ordered or turned differently on two builds, at junctions flagged uncertain.

So that is not the default. After sharing any, look at stage 10 for chains marked `over` in `12_shared/arm_usage.tsv` and for new bridges without reads (D15). With `place_cores: all` stage 07 also makes the chains in no group shared itself, where graph links or Hi-C name the chromosome (`placed`, `by` = `graph`, `hic` or both; those on one haplotype and at no fork stay as rows). A chain placed so has no say in the chromosome of other shared chains at stage 08, unless an edit names it; one placed at a fork has. With `place_cores: off` nothing is shared, and `fork` still says which rows the rule would take.

Look at these first, in all classes:

- **A core of one or two windows** (`core_windows`) is little to go by. 38 of 40 such chains agreed with raw reads, but one at 2.4x by a single window read one copy. `hub_depth.py` gives the depth over the core to the base.
- **A 1x stretch inside the core** (`core_under_2x_kb`; `10_groups/hub_cores.tsv` has a row for a chain with a long 1x arm, `yes`, `check` or `no`). Shared whole, the arm goes on both haplotypes. Break it off (D04) where the row says `yes`; otherwise weigh its length against the core's. The droop at a contig's end also reads so.
- **Hi-C clearly for one homolog** (`own_lead` for a chain on one haplotype).

A thin core or a one-copy stretch does not stop a row or a placement. Shared wrongly, a one-copy chain is one copy too many; left out, it is one too few; and most of them hold two.

They do not take part in grouping itself, because sharing them all before it did harm: with `cluster` a shared chain of 0.72 Mb lost its chromosome on one build, and with `joint` 21 Mb changed haplotype set on one build and five chains (10.4 Mb) went to the haplotype that Hi-C speaks against on another.

**Unplaced components that hang on two-copy chains** (`10_groups/groups.unplaced_hubs.tsv`, raised in the 07 report). Where the two haplotypes are nearly identical, Hi-C places neither the hubs nor the arms between them, and the whole stretch stays out. An arm reaches a scaffold only as a path between placed chains, and the paths begin and end at the hubs, so nothing comes in until the hubs are shared. Each row is one such part of the graph: its chains, its Mb, the gene copies it holds of those the groups lack, its hubs, and the chromosome that the graph and the Hi-C of all its hubs together give it. The hubs are shared chains with no chromosome and the short hubs above. Read `call`:

- `both`: the graph and Hi-C agree. `10_groups/groups.unplaced_hubs.edits.tsv` has a row for each hub that has none in `groups.cores.edits.tsv`. On ten diploid builds, grouped four ways each, all 77 such components are on the reference's chromosome.
- `thin`: they agree, but Hi-C's lead is within counting error. 20 of 23 are right. The rows are there, and say so.
- `disagree`, `graph_only`, `hic_only`, `none`: no row from this table. Follow the graph from the component's ends and look at its genes and alleles. A hub may still have its own row in `groups.cores.edits.tsv`, which looks at that hub alone; the report then names the chromosome in it. 7 of 9 such rows are right.

In 26 `disagree` components the graph's best chromosome was the reference's in 15 and tied for best in 4; Hi-C's was in 4, and Hi-C was wrong with a lead beyond counting error as well. So neither is a rule. But look at how many links the graph has: on one build a component of 20 Mb was `disagree` through a single link to another chromosome, against 1,160 Hi-C links, and Hi-C was right. If its genes and alleles agree with Hi-C, write the `shared` rows yourself.

Where a hub's own row in `groups.cores.edits.tsv` names another chromosome than its component, the row here says so: in 3 of 3 such cases the component was right. Raised are components of 5 Mb or more, or with 5% of the missing gene copies: none to four a build. Smaller ones are in a line of the report.

*What sharing them does.* Stages 07 to 10 were run without and with these rows, without reads, so arms were chosen by depth and Hi-C alone:

- On one build three components (42 Mb) hold 237, 97 and 10 of the 605 missing gene copies. With 13 rows, 91 of the 113 chains around the two large ones came in, the chromosome went from 27 and 19 Mb to 40 and 33 Mb, gene copies missing and held by unplaced chains fell from 455 to 140, and gaps placed by Hi-C from 10 to 8. The order inside the block follows the reference on both haplotypes. On one of them the whole block lay the wrong way round between its neighbours; the 09 report raised that junction, with the right order as a ready proposal.
- On a second build 17 rows brought in 79 of 132 chains (+19.5 Mb), with Hi-C gaps from 20 to 23, and 2.0 Mb of one-copy arms then stood on both haplotypes (`over` in `12_shared/arm_usage.tsv`), 1.0 Mb of it one chain. One hub, from a `thin` row, went to the wrong chromosome and took seven chains (1.4 Mb) along.
- On two more builds, 7 and 8 rows brought in 4.3 and 5.2 Mb, and missing gene copies held by unplaced chains fell from 281 to 124 and from 88 to 23. But one component of 5.1 Mb hardly moved (2 of 17 chains), and its hub, sharing one end with a satellite of 2.24 Mb whose place had next to no Hi-C, pushed that chain out of the scaffold; the other build lost four chains (0.7 Mb) that had been placed. Hi-C gaps stayed at 49 and rose from 29 to 31.

So nothing is shared by itself. After accepting rows, read the new junctions at D09, and `over` chains and arms at D15: which arm is on which haplotype stays unknown for most.

Under 15 kb between the overlaps a chain is not listed. The 07 report nominates unassigned ones from the middle third of their windows.

**Rescue `fork` chains at 1.2x or more.** A `fork` (stage 07, `10_groups/groups.rescued.tsv`) is a chain whose graph links reach every group of its chromosome: it sits where the haplotypes meet. The report lists those whose median 10 kb window depth is at least 1.2x haplotype depth as shared candidates. On WatsonsChoice (2026-12), 11 of 46 forks read that high and 9 of those ended shared; most of the rest were later placed as bridge connectors. The list only nominates, like the middle-third list: `hub_depth.py` decides.

**Then run `scripts/review/hub_depth.py`, and require real interior.** I first promoted seven on window depth, then reversed two: chain0171 and chain0206 had 4.7 and 4.4 kb outside graph overlaps, and about 360 Hi-C pairs. A depth over that little sequence says nothing. The five kept had 27-119 kb. Unassigned chains can still serve as bridge arms, so leaving one out loses little. Read degree too: chain0108 is tied in Hi-C but has degree 1,1 and depth about 60-88x, and was left alone.

**Why this matters:** promotion and 8-hop ordering, with tails, took genes complete only in unplaced sequence from 52 to 0. They were tested together, so their separate contributions are not known.

**An edit that unshares a chain.** The stage 08 report lists group edits that take a chain out of shared (`10_groups/final.edit_cores.tsv`). Read the chain's depth now, not the row's reason: after a D04 break the old name is the first piece alone. On one genome a row written for a 3.16 Mb 1x arm kept its 840 kb core (118x) on one haplotype through four builds. If it reads 2x, drop the row.

**Candidate list:** by default it comes from depth class. To replace it, add rows to `edits/shared.txt` (one chain per line, under its header) before `07_group` runs, or reset that stage. With no rows, the automatic list is used.

**Edit:** `edits/group_edits.tsv`, action `shared`, value `with:<a chain on that chromosome>`.

## Dosage: which haplotypes, above ploidy 2

At ploidy 2 a shared chain is in both haplotypes and there is nothing to choose. Above it, a chain at 2x of 4 is in two haplotypes, and copying it into all four would put sequence where it does not exist. **Untested on real data.**

`hic_group.py` sets each shared chain's dosage to its median depth over haplotype depth, from 2 to the number of haplotypes of its chromosome. A chain below that number is listed in `10_groups/groups.dosage.tsv` with the groups chosen to carry it. The `call` column says what separated them from the groups left out, in the evidence order:

| Call | Meaning | Trust |
|---|---|---|
| `graph` | Every chosen group has a member with a graph link to the chain, and no group left out has one | Highest |
| `alleles` | Every group left out holds an allele of the chain, and no chosen group does: a haplotype cannot carry both | High, if the allele is not a repeat hit |
| `hic` | Links per group depth to the weakest chosen group are at least twice those to the best group left out (`hic_ratio`) | Read the ratio |
| `arbitrary` | None of those. The groups are the best guess and no more | None: the report raises an alarm |

**Check before accepting:**

- **The dosage itself.** It comes from the median of all windows, which long overlaps pull down (compare `core_depth` in `chain_class.tsv`). Run `scripts/review/hub_depth.py` on chains whose `median_depth` sits between two whole multiples.
- **Every `arbitrary` row.** Either find evidence and name the haplotypes, or unassign the chain. An unassigned chain can still serve as a bridge arm, at up to its depth's worth of haplotypes.
- **Warnings in `12_shared/copies.log`** after stage 08: a graph link from a group's member into a shared chain that has no copy in that group contradicts the call, and the graph outranks Hi-C.

**Edit:** `edits/group_edits.tsv`, action `shared_in`, value a comma list of the groups that carry the chain, each written `with:<a chain in that group>`:

`chain0175  shared_in  with:chain0012,with:chain0040  3.1x outside overlaps is wrong: 2.1x by hub_depth; graph links to both`

**Across a translocation (any ploidy).** After a reciprocal translocation the homolog of a segment lies in a group of another chromosome, so `shared` (every haplotype of one chromosome) is wrong for a collapsed chain there. `shared_in` may name groups of different chromosomes: `chainX  shared_in  with:<chain in chr5_h1>,with:<chain in der(8)>`. Use it only with graph links from the chain to both groups (a hub on both paths, as TTT or `chain_forks.py` shows); Hi-C cannot separate the copies. A wrong row duplicates sequence into a chromosome that lacks it, which validation's dosage table shows as an extra copy.

With `group_method: joint` the same table comes from `group_joint.py`, with two differences. The `hic_ratio` column holds a score, the margin between the weakest haplotype chosen and the best left out (3 or more is a call, as for chains). And `arbitrary` also marks a call that rests on another arbitrary one: two shared chains that are alleles of each other are given no haplotype in common, so where the first was a guess the second is too, though the two agree. A whole stretch with no single-haplotype chains comes out this way, and Hi-C cannot settle it.

`shared` still means every haplotype, and replaces a dosage call. `10_groups/final.dosage.tsv` holds the calls after edits, and is what stage 08 reads.
