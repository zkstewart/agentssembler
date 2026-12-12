# Review of FINDINGS.md: a nearly fully collapsed chromosome gets no seed (IrPhSD_4153, "Proposal C")

Reviewer: Fable 5.2, 2026-12-12. Code read at `shared-graph-assign` (ef08ede, 0.3.28). Nothing outside
`fable_scratch/` was written; no HPC access; no git state changed.

## Verdict

- The document's measurements reproduce. Every number I re-derived in sections 2-5 matched (details in section 1).
- Its main diagnosis is right in part. The library is flat, and seeding the allele pair alone does nothing. But two of its
  readings are wrong, and both change the design:
  1. **"Summed over a chromosome the signal vanishes" is a property of the score, not of the data.** `hic_group.py` divides links
     by `dep`, the count of all read ends on a chain, most of which are intra-chain pairs. With the expected count taken from
     inter-chain links only (balanced, as in ICE), the best Hi-C partner of every chain of 1 Mb or more on IrPhSD_4153 is on its
     own chromosome (83/83), and graph components that belong together score 1.14-3.2 against 1.04 or less for 95% of those that
     do not.
  2. **End windows are not better than whole chains.** The table that says so used reference chromosomes as truth on builds that
     are rearranged against the reference. Against each build's adopted groups, end windows are worse on 292 (83% against 93%)
     and 17Q015 (90% against 98%).
- **"Graph components are nearly chromosome-pure" holds on this build only.** Against adopted chromosome sets, four of the five
  builds have one impure chromosome-scale component (50-98 Mb each), and none of the impurity tests the document lists detects
  them. A must-link on components (C2 as written) would be unsafe as a default.
- **The document missed that this sample has two real reciprocal translocations**, t(3;8) and t(5;9), both in the build agent's
  own `sv_calls.tsv`. They explain several things the document reads as grouping or graph faults.
- **Recommended design: C1 pinned, driven by C3's detection, with a balanced Hi-C score gated on library flatness.** I ran it as a
  prototype. On IrPhSD_4153 it gives 9 sets and 18 groups with no hand edit, each adopted chromosome as exactly one set, 1.9 Mb
  in a minority set, and 115.3 of 117.4 Mb of shared chains on the right chromosome with none wrong. The triggers do not fire on
  the other four builds, so they would be unchanged.

## 1. What I reproduced

All on the files in section 10 of the document. "Adopted sets" below means each build's `10_groups/final.tsv` with
`final.chroms.tsv` and `final.shared.tsv`: the grouping the build was finished with.

| Claim | Result |
|---|---|
| Section 2, table 1 (cis/trans ratio 1.3, 1.4, 3.5, 3.7, 4.8) | Same: 1.32, 1.40, 3.51, 3.69, 4.83 |
| Section 2, table 2 (IrPhSD 85% to 94%; 292 72% to 72%; WatsonsChoice 86% to 90%) | Same with `endhic.py` and the reference labels: 75/88 to 83/88; 50/69 to 50/69; 113/131 to 118/131 |
| Section 3, log figures and the per-chromosome table | Same, every row. The allele pair's `alleles.pairs.tsv` row is 552,574 / 524,695 bp |
| Section 4, all eight rows | Same from the stored runs. My rerun of the first row is byte-identical to `run/c_hapfirst_820.tsv` |
| Section 5, component table; 164 Mb at `minOverlap 1` | Same |
| Section 5, graph walk: 67.1 Mb right, 0 wrong, 54.1 Mb left (27.7 Mb chr7, 20.7 Mb chr2) | Same |
| `chain_ref.tsv` | My own piece-aware labels (`truth2.py`) agree on all 399 chains |

Two notes on the scripts. `flat.py` calls `truth.py` and writes to a session scratch path under `/tmp/claude-1000/...`, which
will not survive; it cannot be rerun as stored. `truth.py` weights by `ln/int(s[7])` (the piece's end coordinate, not the unitig
length) and has an unused `tot`; harmless here.

## 2. What the document got wrong or missed

### 2.1 The translocations

`results/README.md` and `sv_calls.tsv` of the build record two high-confidence balanced reciprocal translocations, t(3;8) and
t(5;9), each breakpoint inside one unitig with 11-21 spanning reads. The document does not mention them. They matter:

- **The 164 Mb component at `minOverlap 1` is not a filter failure.** The one link that joins chromosome 5 to the 09+02
  component is `chain0011+ / chain0124-` (overlap 1,289 bp). chain0011 is der(5) (8.8 Mb of chr5 and 1.1 Mb of chr9) and
  chain0124 is a shared chain of the chr9 tip that der(5) carries. That link is true. The 5 kb filter dropped it by luck. The
  build agent restored it by hand with `shared_in` rows.
- **"Unplaced 7.4 Mb" in the 08 component is chain0018, der(8)** (3.9 Mb chr8, 3.4 Mb chr3: 53% majority, under the 60% cut).
  chain0007 (der(3)) holds 3.8 Mb of chr8 inside the "pure" 03 component. chain0009, one of the two large unpaired groups, is
  der(9) with 4.1 Mb of chr5.
- **The section 4 metric has a ceiling the document does not show.** Scored with `evalgroups.py`, the adopted, hand-curated
  grouping gets 6/9 clean chromosomes and 8.6 Mb in a wrong set, with chromosomes 3 and 4 split over 2 sets. So "3/9" is three
  short of the best possible, not six. Part of the rest is chr8 satellite that aligns to chr4 (chain0005, chain0012).
- In a sample heterozygous for a translocation, the graph and the alleles both join the two chromosomes legitimately. "One
  component is one chromosome" is false by construction there.

### 2.2 The 09+02 junction is one 108 kb chain, and it may be real

The impure component is joined by `chain0275` alone (`utg000385l`, 108,470 bp), between chain0068 (chr9 shared) and chain0137
(chr2 shared):

- bases 0-54,489 align to chr9 at 1.46 Mb; bases 54,488-108,470 align to chr2 at 34.15 Mb, both at MAPQ 60;
- each half is a 100% identical copy (`de` 0.0000 in `alleles.blocks.tsv`) of the inside of chain0179 and chain0130;
- median depth 24.8 (0.60 x the haplotype depth of 41), repeat fraction 0.009, class `specific`;
- uniquely placed ONT depth of about 16 in the 10 kb window over the junction;
- Hi-C across it is above background: chain0068-chain0137 51 links against 30.5 expected (O/E 1.67), chain0076-chain0130 1.79,
  chain0003-chain0130 417 against 330. True neighbours on either side score 2.0-2.5. The two sides as wholes score 0.98.

So the document's candidate test, "articulation chains with high depth or repeat fraction", points the wrong way: this one has
low depth and almost no repeat. The evidence fits a real junction present in a fraction of the cells, which is plausible in
irradiated material, better than it fits a repeat. The breakpoint on chr9 (1.46 Mb) lies inside the 0-4.62 Mb tip that t(5;9)
moved. I could not settle it from these files. It should go to D12 as a candidate, and grouping should not depend on cutting it.

### 2.3 "The signal vanishes" is the normalisation, plus distance

`w()` and `avg()` divide by `dep`, which `break_chain.py` counts as every read end on the chain, both ends of an intra-chain
pair included. On this library chain0001 has 6,599 within-chain pairs and 7,280 inter-chain ends per Mb, so about two thirds of
its `dep` is intra-chain. That share falls with chain length. The bias between a long and a short chain is larger than the
1.3-1.5 x cis signal. On a good library the cis signal is 5-9 x and hides it.

Replacing `dep` with balanced inter-chain marginals (expected links between x and y = b[x] b[y], fitted so each chain's
expected inter-chain total equals its observed one):

| Test on IrPhSD_4153 | `links/sqrt(dep)` (as `hic_group.py`) | End windows 500 kb (`endhic.py`) | Balanced O/E, lower bound (O - 2 sqrt O)/E |
|---|---|---|---|
| Best partner on the same adopted set, chains >= 1 Mb | 73/83 (88%) | 77/83 (93%) | **83/83 (100%)** |
| Same, shared chains only | 36/40 | not run | 40/40 |
| Pairs of different sets: 99th percentile over median | 3.81 | not run | 1.28 |

Between graph components of 3 Mb or more (`oe.py`; the junction chain0275 was left out by hand for this test only, so the 09
and 02 parts count separately):

- same-set component pairs: median O/E 1.31 (n = 24);
- different-set pairs: median 1.00, 95th percentile 1.04, maximum 1.19 (n = 129);
- of 13 components that have a partner component on their chromosome, the best partner is right for 12;
- the 5 components that are complete on their own have a best O/E of 1.04-1.06, so a cut at 1.15 makes no false merge.

The one wrong call is chain0009 (der(9)) to chain0005 (chr8) at 1.19 against 1.14 for its own chromosome. Both are large
pericentromeric chains, and chain0009 carries 4 Mb of chr5.

The document's test of nine large chains against chromosome-scale components is correct as run. In my rerun with
links per target depth, none of eight such chains reaches 1.5 either (best over second 1.02-1.47), and the best is right for
three. But the reason is distance, not noise. Chromosome 8 is a row of large chains with no shared sequence. Each one's Hi-C
goes to the next chain (O/E 1.6-3.2 between neighbouring pieces). To the 31 Mb chr8 component it is 0.99-1.05 for five of the
six pieces, and 1.71 for the one that lies next to it. Average linkage against a whole chromosome dilutes that. So the lesson is "merge nearest neighbours, with a correct expected count",
which keeps `links.tsv` and needs no positions.

The lower bound matters. Plain O/E is worse than the current score on thin libraries (292: 82%; 17Q015: 95%) because pairs with
a handful of links get large ratios.

A second example of the same artefact is in section 4: "their Hi-C mass ties them to nothing in particular (top partner
chain0001/chain0003 with 85-86 links)". Balanced, chain0113 and chain0114 score 32 to each other, 2.5-2.9 to chain0092 and
chain0094 (their graph neighbours, chr7 shared chains), and 0.84-1.09 to chain0001 and chain0003. Their Hi-C does name
chromosome 7. The document's other reason is the real one: chromosome 7's chains are shared, and haplotype-first clustering
leaves shared chains out.

### 2.4 End windows

With adopted sets as truth (best partner on the same set, chains >= 1 Mb, `endhic.py` unchanged):

| Build | Whole chain, `endhic.py` score | End windows 500 kb, `endhic.py` | Whole chain, balanced lower bound |
|---|---|---|---|
| IrPhSD_4153 | 74/83 (89%) | 77/83 (93%) | 83/83 (100%) |
| 292 | 67/72 (93%) | 60/72 (83%) | 69/72 (96%) |
| 17Q015 | 60/61 (98%) | 55/61 (90%) | 61/61 (100%) |
| WatsonsChoice | 133/133 | 133/133 | 133/133 |
| 13Q010 | 133/133 | 129/133 (97%) | 133/133 |

The document's 72% for 292 comes from the reference: 292's adopted groups have reference shares as low as 0.44. The gain on
IrPhSD_4153 is three chains. The ratio of means does rise in end windows (1.4 to 2.1), but no decision uses a ratio of means.
The best partner is rarely just the allele: on IrPhSD_4153 13 of 83 best partners are allele partners, and with those excluded
the best partner is still right for 83/83.

End windows do have one good use: checking a specific graph link, where the graph says which two ends should touch (2.5 below).

### 2.5 Graph components on the other builds

Components of `end_links.tsv` at `graph_overlap >= 5000`, 5 Mb or more, against adopted sets (`comps_adopted.py`):

| Build | Components | Impure (>= 1 Mb of a second set) | What joins them |
|---|---|---|---|
| IrPhSD_4153 | 16 | 68.3 Mb: chr9 40.6 + chr2 18.5 | chain0275 (2.2) |
| 292 | 17 | 49.7 Mb: 37.1 + 10.9 | six parallel connector paths in a region homologous between the two sets (a translocation) |
| 17Q015 | 15 | 84.4 Mb: 51.2 + 26.7 | chain0269, 106 kb, depth 0.37 x haplotype, one link of overlap 5,771 |
| WatsonsChoice | 28 | none | |
| 13Q010 | 47 | 97.7 Mb: 45.1 + 35.4 + 16.0 | chain0126 (1.4 Mb) by links of overlap 5,979 and 31,462 |

No overlap threshold from 1 to 30,000 clears all five. What I tested as impurity tests:

- **Size.** The impure components are 1.15, 0.65, 1.14 and 0.90 of one chromosome's dosage-weighted chain bp. A 1.5 x cut
  catches none.
- **Depth of the articulation chain.** Rejected. Short connector chains are below haplotype depth as a rule. A rule that cuts a
  sole bridge under 0.75 x haplotype depth made 7 cuts on IrPhSD_4153 of which 1 was wanted, and 14 on WatsonsChoice, all of them
  true links (`trust2.py`).
- **Hi-C between the two linked ends** (1 Mb windows, balanced expectation, only for a sole bridge between blocks of 5 Mb or
  more). This separates the clear false joins: 17Q015 has 0 links against 1.9 expected; 13Q010 has 0 and 6 against 5.0 each.
  True links have a median lower-bound O/E of 2.6 (IrPhSD_4153) to 31 (13Q010), with 1-2% under 1.0 on those two builds and 10%
  on WatsonsChoice. It does not reject chain0275 cleanly (19 links against 9.5 expected), consistent with 2.2. On 17Q015 the
  expected count is too small for a test at 1 Mb.

### 2.6 Smaller points

- **The move step undoes a pinned pair.** When I gave the pair its own set, the single-chain move step (any 5% gain in
  links per depth) first moved other chains into the two one-chain groups, then moved chain0113 and chain0114 out to g04 and g18,
  the same two groups the document reports. A tiny group has a tiny, noisy depth sum. Pinned chains must be locked.
- **C3 as written would raise two alarms here.** There are two unseeded components: chr7 (35.0 Mb) and a 20.4 Mb piece of chr2
  (18.7 Mb shared) whose seeds, chain0034 and chain0038, sit in the 09+02 component. The second is not a missing chromosome.
- **The 3-hop walk is not enough even with a set to walk to.** With the pair pinned it placed 7.5-15.4 Mb of chr7's 27.7 Mb.
- **`refine_chroms`' size test does not suit a collapsed build.** Group bp leaves out shared chains, so chromosome 5's correct
  43-45 Mb groups are "over 1.6 x the median" of 19 Mb. I confirm the document's finding that it made this build worse: against
  adopted sets, 9.6 Mb in a minority set before and 23.3 Mb after.
- **Expected chromosome size.** `chain_bp / chromosomes` is 59.6 Mb here. Counting each shared chain `round(depth / hap)` times
  gives 73 Mb, in line with 75-80 Mb on the other diploid builds (108 Mb at ploidy 3).

## 3. Experiments on the recommended design

`hg_bal.py` is a scratch copy of `hic_group.py` with three switches: `BAL` (balanced marginals in place of `dep`), `PIN`
(a named allele pair held out as its own set, target reduced by 2) and `PINLOCK` (pinned chains skip the move step and no chain
moves into their groups). Build settings as in section 4 of the document. Truth is the adopted set of each chain; shared
figures are Mb right / wrong / unassigned.

| IrPhSD_4153 run | Sets / groups | Adopted sets that are exactly one set | Missing | Mb in a minority set | Shared |
|---|---|---|---|---|---|
| As built, seed 0.82 Mb | 11 / 18 | 5/9 | chr7 | 9.6 | 66.1 / 0 / 51.3 |
| As built + refine_chroms (0.3.28 rerun; the build's own groups score the same) | 10 / 19 | 6/9 | chr7 | 23.3 | 66.7 / 0 / 50.7 |
| Balanced only | 10 / 18 | 6/9 | chr7 | 1.9 | 66.7 / 0 / 50.6 |
| Pinned and locked, current score | 10 / 18 | 6/9 | chr4 | 4.3 | 56.7 / **27.6** / 33.0 |
| **Pinned and locked, balanced** | **9 / 18** | **9/9** | none | **1.9** | 76.5 / 0 / 40.9 |
| Same + refine_chroms | 9 / 18 | 9/9 | none | 1.9 | 76.5 / 0 / 40.9 |

Neither change is enough alone. Balanced without the pin still has no chromosome 7. The pin without the balanced score costs
chromosome 4 its set, and its 27.6 Mb of shared chains go to chromosome 6's. The 1.9 Mb is chain0093 and chain0095, the chr5 tip
alleles that sit either side of t(5;9). By the document's own metric the last run scores 5/9 clean and 9.5 Mb, against the
ceiling of 6/9 and 8.6 Mb.

Then the shared chains still unassigned, by component (`sharedcomp.py`, on the pinned balanced run):

- the chr7 component holds chains of one set only (the pinned one): its 20.1 Mb left over go to it, all right;
- the 20.4 Mb chr2 component holds no grouped chain. Its balanced O/E lower bound is 1.23 to the chr2 set and 0.95 to the next:
  18.7 Mb, all right;
- 2.1 Mb in the 09+02 component stays unassigned, because that component holds two sets.

Total 115.3 Mb right, 0 wrong, 2.1 Mb unassigned, of 117.4 Mb with a label. The same test on the unpinned runs shows why
chromosome 7 must be a new set: its component's best O/E to any existing set is 0.96, with 0.95 next.

Balanced score on the other builds (`rungroup.sh`, each build's own settings):

| Build | Current score | Balanced |
|---|---|---|
| 292 | 4.1 Mb in a minority set | 0.0 Mb |
| 17Q015 | 10 sets, 25.2 Mb | 9 sets, **53.7 Mb** (one 61.7 Mb group) |
| WatsonsChoice | 0.0 Mb | 0.0 Mb, same sets |
| 13Q010 | 0.0 Mb | 0.0 Mb |

So the balanced score is not a free replacement: it is worse on 17Q015. I did not find out why. It has to be gated.

A full C2 prototype (`proto.py`: components with bridge checks, merged by allele coverage, then by balanced Hi-C, single
linkage) gave 9 sets with every adopted set recovered on IrPhSD_4153 (one wrong merge, 14.5 Mb), 17Q015 and WatsonsChoice (no
wrong merge). On 292 one wrong allele merge put 44.5 Mb in a minority set, and on 13Q010 six wrong merges chained five
chromosomes into one 424 Mb set. The wrong merges sit where sets share homologous sequence. That is the reason I do not
recommend C2 as a default.

## 4. Recommended design

C3 as the trigger, C1 pinned as the action, a balanced score when the library is flat. No C4. C2 only in the limited form of
step 3 below.

**Step 1. Balanced marginals** (once, after `links.tsv` is read). Fit b[c] over all chains with inter-chain links so that
b[c] x (sum of b - b[c]) equals c's inter-chain links (18 iterations here). Print a flatness index: the 95th percentile over the
median of O/E for pairs of chains of 1 Mb or more with at least 20 expected links. It needs no truth. Values: IrPhSD_4153 1.40,
292 1.98, 13Q010 2.37, 17Q015 2.47, WatsonsChoice 3.41.

**Step 2. Detect unseeded components** (always, as a D05 alarm; this is C3). Components of `end_links.tsv` at `--minOverlap`.
One is unseeded when it holds no haplotype-specific seed and its dosage-weighted bp is at least 0.25 of the mean
dosage-weighted chromosome. On the five builds this fires for the two IrPhSD_4153 components only (0.86 and 0.54 of a
chromosome); the nearest others are 0.09 here and 0.06-0.07 on 13Q010. For each, test attachment: balanced O/E lower bound of
the component against each chromosome set (its grouped chains plus shared chains already called), at least 30 expected links.
- best >= 1.15 and >= 1.1 x the next: it is part of that chromosome. Report it so.
- otherwise: "component of 35.0 Mb (66 chains, 27.7 Mb shared, 0.86 of a chromosome) has no seed and no Hi-C to any set
  (best 0.96): a collapsed chromosome; the groups are probably splitting another chromosome to reach the target."

**Step 3. Found a set for a component that attaches to none** (new setting, default off until the regression passes, then on
for `collapsed: true`).
- Take its largest allele pair among chains that are not shared and pass the existing conflict test (`--minConflict`,
  `--minConflictFrac`, not above `--maxRepeat`). I would not add a 250 kb floor: the pair only labels the two groups.
- Hold those chains out of clustering, lower the target by `ploidy`, add them as the groups of a new set after the gather step.
- Lock them in the move step, both ways.
- With no such pair, create the set with empty groups, if stages 08-09 accept that (untested; 0.3.27 covers an emptied set).
- Skip and alarm if the component is over 1.5 dosage-weighted chromosomes, or if more components qualify than
  `chroms` minus the chromosomes that have a seed.

**Step 4. Shared chains by component**, after the Hi-C and graph-walk calls, for those still unassigned:
- if every grouped or called chain in its component is of one set, take that set (`how` = `component`);
- if the component has none and passed the attachment test of step 2, take that set (`how` = `component_hic`);
- if the component holds two or more sets, leave it unassigned, as now, and list the chains that join the sets for D14.

**Step 5. Balanced score in clustering**, only when the flatness index is under 1.7: use b in place of `dep` in `avg`, the move
step, `refine_chroms`' `oe` and shared assignment. Keep `dep0` for the hemizygous test and short-chain placement. Above 1.7
nothing changes.

**Failure modes.**

| Case | What happens | Guard |
|---|---|---|
| Unseeded component is impure (two collapsed chromosomes joined) | One set made of two chromosomes | Size cap of 1.5 chromosomes; sole bridges between blocks >= 5 Mb listed with their end-window Hi-C in the D05 report |
| Component with seeds is impure (09+02 here) | Nothing new: step 4 does not act on it | Listed for D14 |
| Heterozygous translocation | The graph joins two sets; steps 3-4 never merge sets, so no harm. Shared chains at the junction stay unassigned | `shared_in` by hand, as now. Report links between sets as D12 candidates |
| Good library | Steps 3-5 do not run | Flatness gate; no unseeded component |
| Sub-clonal junction (chain0275) | Not cut, not used | Report: a sole bridge chain whose halves are exact copies of its neighbours |
| Thin library | Too few expected links for the attachment test | Require >= 30 expected; else alarm only |
| Hemizygous or sex chromosome | Has seeds, so no trigger | Check on HG002 |
| Inbred sample entered at ploidy 2 (0.3.26 warnings) | Many unseeded components | The count check in step 3; test on soy123 before turning on |
| Above ploidy 2 | Untested | Alarm only (step 2) |

**Tests.**

1. Unit: balanced marginals reproduce row sums; a synthetic three-chromosome graph with one all-shared chromosome gets a set;
   pinned chains survive the move step.
2. IrPhSD_4153, from stage 06 outputs, no edits: 9 sets, 18 groups; each adopted set is one set; at most 2 Mb in a minority
   set; no shared chain on a wrong set; at least 110 Mb of shared chains called; the D05 report names the chr7 component as
   unseeded and the 20.4 Mb component as part of chr2. Then run stages 08-09 on it and compare chr7's order with the adopted
   19/19 collinear result.
3. Regression, required: on 292, 17Q015, WatsonsChoice and 13Q010, `groups.tsv`, `groups.chroms.tsv`, `groups.shared.tsv` and
   `groups.dosage.tsv` byte-identical to 0.3.28, apart from the new report lines. My reruns show the triggers do not fire on any
   of the four. Add 14Q044, 17Q020, HG002 and soy123 on the same terms.
4. IrPhSD_3252 (the other flat, collapsed build; not available to me): report its flatness index. If under 1.7, its set purity
   against adopted groups must not fall below the `refine_chroms` result in D05 (0.998 / 0.992).
5. If the balanced score is ever proposed without the gate: set purity against adopted groups must not fall on any build.
   17Q015 fails that today (0.959 to 0.912).

## 5. Answers to section 8

**1. Is section 4's conclusion right? Would a pinned variant of C1 be simpler and safer than C2?**
The conclusion is right: seeding alone does nothing, and I reproduce it. The reasons need correcting (2.3, 2.6): the pair's Hi-C
does point to chromosome 7, to shared chains that clustering leaves out, and the move step pulls even a pinned pair apart.
Yes, the pinned variant is simpler and safer, and it works: 9 sets, 9/9, with the balanced score. Without that score it costs
chromosome 4 (section 3). "C1 alone looks like a dead end" is true of C1 as written, not of C1 pinned.

**2. For C2: minimum component size and impurity tests?**
Size: 0.25 of the mean dosage-weighted chromosome, with shared chains counted `round(depth / hap)` times. That fixes the
underestimate on collapsed builds. Impurity: I would not trust any of the listed tests. Size catches none of four impure
components (0.65-1.15 chromosomes). Depth and repeat of the articulation chain point the wrong way here and cut true links
elsewhere. Hi-C between the linked ends of a sole bridge catches three clear false joins but not chain0275, which may be real.
So I would not build on cutting: use a component only when it holds chains of at most one set, and leave the rest as now.

**3. Is the end-window evidence strong enough? What window? Tied to `length_scale`?**
No. On the right truth, end windows are worse than whole chains on 292 and 17Q015 and three chains better on IrPhSD_4153, while
the whole-chain balanced lower bound is best or equal on all five (2.4). Base attachment on that; it needs only `links.tsv`. If
end windows are used to check a graph link, 1 Mb did better than 500 kb here (true links under 1.0: 2% against 5%). Set the
window by expected links (grow until at least 5-10, capped at the chain length), not by `length_scale`: 17Q015 has 1.9 expected
at 1 Mb.

**4. Regression criteria on good libraries?**
Byte-identical grouping outputs on every build where no trigger fires (section 4, test 3). That is achievable because steps 3-5
are gated, and it is a stronger criterion than a purity score. The numbers that show the gates hold: flatness 1.98-3.41 against
1.40; no unseeded component over 0.07 of a chromosome against 0.54 and 0.86.

**5. Anything that contradicts sections 2-5?**
- Section 2: the table-2 gain is a truth artefact on 292, and "the signal vanishes" is the `dep` normalisation plus distance
  (2.3, 2.4). The first table stands: same-haplotype pairs are 1.5 x other-chromosome pairs here against 2.2-8.6 on the others.
- Section 3: stands. Read with the translocations in mind (2.1).
- Section 4: stands as run. The metric's ceiling is 6/9 and 8.6 Mb.
- Section 5: stands for this build. It does not generalise (2.5); the `minOverlap 1` reading is wrong (2.1); the junction is
  identified and is not a repeat (2.2).

## 6. Limits of this review

- One build shows the problem, and the thresholds (1.7, 1.15, 1.1, 0.25) are set on five builds with one positive case.
- "Adopted sets" on IrPhSD_4153 are the build agent's hand curation, which the reference informed. Chains with `shared_in`
  rows (two sets) are left out of the scores.
- I pinned chain0113 and chain0114 by name. The selection rule in step 3 picks the same pair (they are the two longest
  specific chains of the component and pass the conflict test), but I did not code it.
- Steps 2 and 4 were run as separate scripts on a grouping run's outputs, not inside `hic_group.py`.
- Nothing downstream of stage 07 was run. Haplotype assignment inside the sets was not assessed beyond group purity.
- I did not find why the balanced score is worse on 17Q015.
- Whether the chr9-chr2 junction is real is open.

## 7. Files

All in `/home/stewarz2/research/genomes/IrPhSD_4153/diag/agentssembler_tests/fable_scratch/`. Run with `python3 -I`.

| File | What it does |
|---|---|
| `lib.py` | Loaders: truth, adopted sets, end links, alleles, balanced marginals |
| `truth2.py`, `cr_<build>.tsv`, `ad_<build>.tsv` | Reference labels (piece-aware) and adopted-set labels, in `chain_ref.tsv` layout |
| `comps.py`, `comps_adopted.py`, `junction.py`, `junction2.py` | Components and their junctions, against reference and adopted sets |
| `flat2.py` | Section 2 table 1, with same-haplotype and homolog pairs split |
| `bestpartner.py`, `bestpartner2.py` | Best-partner accuracy by score |
| `binpairs.py`, `bins_<build>_100000.npz` | Hi-C pairs in 100 kb bins |
| `attach.py`, `oe.py` | Hi-C between components: current score, end windows, balanced O/E |
| `edgehic.py`, `edgehic2.py`, `trust.py`, `trust2.py` | Hi-C across graph links; cut rules tried |
| `hg_bal.py`, `rungroup.sh`, `run/` | Scratch copy of `hic_group.py` with `BAL`, `PIN`, `PINLOCK`, `EXTRA_SEEDS`; every run in section 3 |
| `evalad.py`, `sharedcomp.py`, `trigger.py` | Scoring against adopted sets; step 4; step 2 and the flatness index |
| `proto.py` | Full C2 prototype |
