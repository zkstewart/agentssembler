# Ordering scaffold blocks where Hi-C is blind: 17Q015 chr2, and a proposed guard

**What this is.** An account, in the order the evidence came in, of one ordering problem in the 17Q015 assembly. It covers a proposed code change to `hic_order.py` (agentssembler stage 09) and an open design choice within that change. It is written for a reviewer who hasn't seen the work. Every number below was measured on this assembly. I've marked the places where I was wrong along the way, and the numbers I first computed while writing this document.

**What I'd like from you.** Your view on the design choice in [section 4](#4-the-open-choice-what-may-veto-a-homolog-guided-move), and especially on the middle option. The specific questions are in [section 6](#6-questions-for-the-reviewer).

**State of things.** The live 17Q015 assembly is unchanged; it is waiting at the curation decision (D13). The code change is not in main. It is `scripts/hic_order.py` (the "draft stage 3" commit on branch `review/hic-blind-ordering`), against agentssembler main `9746138` (0.3.9).

---

## 1. Background

### 1.1 The sample and the policy on the reference

- **The sample:** 17Q015, a diploid hybrid *Citrus* with 9 chromosomes, so 18 haplotype scaffolds (chr1_h1 … chr9_h2).
- **The data:** HiFi-style corrected nanopore reads assembled by hifiasm (p_utg unitig graph), Hi-C, and raw nanopore reads for validation.
- **The reference:** Murcott hap1, a related but more distant *Citrus*. It is used only for naming and orientation. The working rule is that the reference "only says where to look, never what to change". Every edit has to rest on this sample's own graph, reads, alleles or Hi-C. In what follows, Murcott raised the alarm, and all the evidence for a fix comes from the sample.

### 1.2 How stage 09 orders a chromosome

- **Chains** are contiguous pieces built from the unitig graph. Graph adjacencies between chain ends (direct overlaps, or bridges through short connector unitigs with spanning reads) become **links**.
- **Grouping:** each chromosome has one group per haplotype (for chr2: g12 = chr2_h1, g16 = chr2_h2). One stage 09 job orders all the groups of one chromosome, so the homologs are in the same process.
- **The score `hic_order.py` maximises:**
  - **Hi-C term:** a sum over inter-chain Hi-C pairs within the group of `log p(d)`, where `d` is the implied distance in the candidate order. `p` is an empirical decay curve built once from within-chain pair distances (`12_shared/by_chrom/decay.tsv`).
  - **Link bonus:** 20,000 per satisfied graph link.
  - **Telomere bonus:** 20,000 per chain end with telomere repeats placed at a scaffold end.
- **Low-information chains:** chains below 366 within-chain pairs per Mb have their pairs excluded from the main ordering stage. A later stage places them as blocks with the backbone fixed. On 17Q015, 286 of 381 chains are low-information.
- **Projected pairs:** chains placed by the Hi-C allele rescue have no Hi-C of their own. They are given "projected" pairs copied from their allele (`pairs.rescue_order.tsv.gz`, 123k pairs). These are used for ordering and never for validation.
- **Runs:** consecutive chains joined by links. Hi-C only decides how runs are ordered and oriented relative to each other, because inside a run the link bonus dominates.

A property that matters later: the Hi-C term only scores the pairs present. It has no term for how many pairs a distance *should* produce. So shortening any pair's distance raises the score, whether or not the pair count fits adjacency. I call this the **compaction bias** below.

### 1.3 Notation

- **chr2 blocks**, named by where they hit Murcott chr2:

  | Block | Murcott chr2 | Note |
  |---|---|---|
  | X | none | 1 Mb on chr2_h1 that matches neither Murcott nor chr2_h2 |
  | S0 | 0.13–2.0 Mb | assembled on chr2_h1 only |
  | A | 2.0–3.5 | |
  | B | 3.5–4.5 | |
  | C | 4.6–7.1 | |
  | D | 7.2–8.1 | |
  | rest | 8.1 Mb onward | |

- **Gaps:** `|` marks a gap whose position and orientation were set by Hi-C alone, with 0 spanning reads.
- **Chain ends:** `chainN+` is a chain's end, `chainN-` its start.
- **Coordinates:** g12 is written flipped in the final FASTA, so `hic_order` coordinates for g12 run opposite to chr2_h1 coordinates.

---

## 2. How the problem was found and diagnosed (in order)

### 2.1 The SV-review step flagged chr2 0–9 Mb

At the SV-review step (D12), aligning each haplotype to Murcott showed chr2 0–9 Mb disordered on **both** haplotypes:

- **chr2_h1:** `C+ |2.56| X S0 A B |8.15| D rest`
- **chr2_h2:** `A− |1.53| D− C− B− |6.27| rest`. In forward terms the middle run is B C D.

Every jump against Murcott falls on one of these four Hi-C-only gaps. Inside the runs, Murcott position advances smoothly in 100 kb windows. So the runs are internally sound, and only their arrangement is in question.

### 2.2 The homologs cross each other's gaps with graph joins

Every join inside a run comes from the hifiasm graph:
- direct overlaps of 37–120 kb between chains' end unitigs;
- or bridges through restored connector unitigs, with reads spanning each side (for example 65 and 8 reads).

At each Hi-C-only gap, the other haplotype passes through the same Murcott position with a graph join and no gap:

| Hi-C-only gap | Murcott position | Crossed on the homolog by |
|---|---|---|
| chr2_h1:2.56 (end of C → X) | 7.1→7.2 | chr2_h2: 76.8 kb direct overlap at 2.55 Mb |
| chr2_h1:8.15 (end of B → D) | 4.5→4.6 | chr2_h2: bridges at 4.84 and 5.26 Mb |
| chr2_h2:6.27 (end of B → rest) | 3.5 | chr2_h1: direct overlaps of 119 kb and 57 kb at 6.98 and 7.20 Mb |
| chr2_h2:1.53 (end of D → A) | 8.1 | chr2_h1: 99.6 kb direct overlap at 9.11 Mb |

Putting the graph-joined adjacencies of both haplotypes together gives **X S0 A B C D rest**. That is Murcott's order too, but the argument doesn't use Murcott.

**Two further checks:**
- **X is the chromosome end:**
  - X sits at the start of one 2.86 Mb unitig (utg000019l) that runs on into S0.
  - 0.37 Mb of X is self-repeat.
  - Raw reads leaving X's outer edge run into chain0062, an unplaced telomeric satellite chain (11 of 17 q20 reads).
  - So C is currently placed outside the chromosome's end sequence. The chr2_h1 start also has no telomere (1 repeat copy).
- **chr2_h2 lacks S0 and X:** only chain0250 (128 kb) of S0 was assembled for h2, and it was left unplaced. This accounts for part of chr2_h2 being 2.6 Mb short.

**The assumption here:** reading one haplotype's graph joins as evidence for the other assumes the two haplotypes are collinear at these points. A real SV whose breakpoints fell exactly at these gaps would look the same. Nothing points to one, but this is an assumption, not a measurement.

### 2.3 Why Hi-C didn't object

- **The stage 09 report looked confident.** The per-chain confidence values in `order.tsv` read 20,000–40,000 on chr2. They are mostly the link and telomere bonuses, because nothing reports the Hi-C term on its own. One run's Hi-C-only orientation value was 3.3.
- **Almost no Hi-C at the run ends.** In the final Hi-C map, the 500 kb windows at these run ends hold 0–5 pairs each, against a median of about 1,500 per 500 kb elsewhere on chr2. Pairs across the gaps: 0 for the current adjacencies and 0–1 for the proposed ones.
- **A guess at the cause (not tested):** the haplotypes are about 99.6% identical here and share many collapsed chains. So most Hi-C reads probably fail the uniqueness filter.

The conclusion at this point: Hi-C had nothing to say about these junctions, so the ordering step placed the runs arbitrarily.

### 2.4 The request and the first plan

The request was: catch this scenario without affecting the rest of the genome, where Hi-C is beneficial. Use homolog evidence only where Hi-C cannot help, because genuine SVs between homologs must still be discoverable.

**First plan (three parts, all in `hic_order.py`):**
1. **Measure Hi-C alone, per run.** After the existing stages, split each order into runs at unlinked junctions. For each run, compute a Hi-C-only orientation value (flip the run in place) and a position value (best alternative position), with no bonuses. A run with both values under a threshold is "Hi-C-blind".
2. **Homolog support, from the homolog's graph joins only.** For each blind run end, lift it through `10_groups/alleles.blocks.tsv` (allele blocks, with chain coordinates and strand; satellites excluded) or through shared chains. A junction between two run ends is homolog-supported only if:
   - both lifted positions fall in **one graph-joined run** on the homolog, not across one of its own Hi-C gaps;
   - they are within 1 Mb;
   - they face each other in the right orientation.

   This stops two Hi-C guesses from reinforcing each other. Where both haplotypes are blind at the same place, there is no evidence.
3. **Stage 3: move only blind runs.** A hill climb over blocks of blind runs. A move must increase homolog support and keep every link and telomere bonus. Each move was capped by a Hi-C cost of at most `blindLLR` (default 20).

**Why this was expected to protect real SVs:**
- inside a chain or run nothing can move (both high-confidence inversions on this genome sit inside single unitigs);
- where Hi-C is informative, no homolog term applies;
- every homolog-set junction is reported, and D12 treats it as untested by Hi-C.

**An earlier attempt:** `docs/IMPROVING.md` records an earlier "homolog synteny term" in ordering, judged not worth repeating. It was a small bonus applied everywhere and changed nothing over four rounds. This differs in being gated on blindness, using only graph-joined homolog adjacencies, and moving only blind blocks.

### 2.5 Implementation and the go/no-go test

The implementation is in the patch. Runs and junction tables are written per chromosome.

- **No effect when off:** with stage 3 off, all 9 chromosome orders are identical to the live build.
- **Stage 3 finds the order:** with the cap removed (`--blindLLR 1e9`), stage 3 reproduces the hand-derived order on both haplotypes from homolog graph joins alone: chr2_h1 `X S0 A B C D rest` and chr2_h2 `A B C D rest`. Junctions it set ([`tables/uncapped_stage3/c4.junctions.tsv`](tables/uncapped_stage3/c4.junctions.tsv)):

  | group | left end | right end | homolog support |
  |---|---|---|---|
  | g12 | chain0118+ | chain0202− | 1 |
  | g12 | chain0185− | chain0260− | 0 |
  | g16 | chain0250− | chain0241+ | 0 |
  | g16 | chain0122+ | chain0168+ | 1 |
  | g16 | chain0093− | chain0171+ | 1 |

  The support-0 junctions are the far side of a moved block. A move creates two or three junctions and usually only one has a homolog match.

- **The failure:** the whole-group Hi-C-only likelihood prefers the **current** orders, by **722** on g12 and **220** on g16. The run-level values don't separate chr2 from the rest either. The chr2_h2 D C B run has an orientation value of 219, similar to well-placed runs. The cap therefore blocks the fix.

  Run values for chr4 (`c4`, report-only; [`tables/report_only/c4.runs.tsv`](tables/report_only/c4.runs.tsv)):

  | group | run | first → last | chains | Mb | Hi-C orientation | Hi-C position |
  |---|---|---|---|---|---|---|
  | g12 | 1 | chain0015 | 1 | 15.71 | 7168.9 | 7168.9 |
  | g12 | 2 | chain0024 → chain0118 | 5 | 11.75 | 4104.4 | 4104.4 |
  | g12 | 3 | chain0260 → chain0041 (X S0 A B) | 14 | 5.94 | 134.2 | 134.2 |
  | g12 | 4 | chain0202 → chain0185 (C) | 14 | 2.54 | 0.3 | 0.3 |
  | g16 | 1 | chain0250 | 1 | 0.13 | 0.0 | 0.0 |
  | g16 | 2 | chain0122 → chain0241 (A) | 8 | 1.76 | 1.2 | 1.2 |
  | g16 | 3 | chain0093 → chain0168 (D C B) | 20 | 4.71 | 219.0 | −59.7 |
  | g16 | 4 | chain0171 | 1 | 0.20 | 0.0 | −84.7 |
  | g16 | 5 | chain0089.g16 → chain0007 (rest) | 2 | 26.55 | 1931.1 | −84.7 |

**Recounted while writing this document:** genome-wide, the run-level rule (both values under 20) flags 39 of 65 runs, 215 Mb. That count includes:
- runs that make up almost a whole scaffold, which score 0 by construction, because flipping them is the same as flipping the scaffold;
- runs with *negative* position values, meaning Hi-C alone would put them elsewhere and the bonuses keep them where they are. An example is g06 run 5, 31.9 Mb, at −263.

I haven't looked into the negative values. They may be the compaction bias of 2.10, or a fault in my position scan. Either way, the run-level measure is not a usable blindness test.

### 2.6 Where the 722 and 220 come from

I wrote a separate scorer, [`diag/contrib.py`](diag/contrib.py), using the same decay model and the same low-information exclusion. It splits the likelihood difference by chain pair.
- **Checks:** it gives 0 for an order against its own reversal, and it reproduces hic_order's totals.
- **A bug on the way:** the first version keyed results on swapped chain names and gave +35,428 for a reversed order. It was fixed with a canonical key.

**g12 (chr2_h1), total −722** (measured pairs −635, projected −87). The top costs, homolog order minus current:

| Δ | pair | n |
|---|---|---|
| −410.6 | chain0024 – chain0041 | 658 |
| −128.6 | chain0024 – chain0083.g12 | 176 |
| −68.8 | chain0015 – chain0041 | 143 |
| −66.2 | chain0015 – chain0083.g12 | 116 |
| +112.5 | chain0024 – chain0100b.g12 | 78 |
| +54.7 | chain0015 – chain0100b.g12 | 49 |

- None of the top costs involves C. They are pairs between run 2 and run 3, both fixed, whose distance grows by 2.5 Mb when C is inserted between them.
- C's own pairs (chain0100b.g12, chain0231.g12) favour the move.

**g16 (chr2_h2), total −220** (measured −167, projected −52):

| Δ | pair | n | source |
|---|---|---|---|
| −276.2 | chain0007 – chain0083.g16 | 364 | measured |
| −92.9 | chain0007 – chain0127 | 167 | projected |
| −41.3 | chain0007 – chain0127 | 73 | measured |
| −19.7 | chain0007 – chain0144.g16 | 121 | measured |
| +54.8 | chain0083.g16 – chain0137.g16 | 45 | measured |
| +49.3 | chain0083.g16 – chain0129.g16 | 31 | measured |

- chain0007 is the 26.1 Mb "rest" chain.
- chain0083.g16 is in block B, which the homolog order moves about 3 Mb further from chain0007 (from 1.6 Mb to 4.9 Mb, midpoint to junction).
- Here the cost is from the moved block's *own* pairs, not from third-party stretch.

**Split by whose pairs they are** (computed for this document). "Own" means at least one chain is in the moved block. For g12 that is run 4 (C); for g16 it is runs 2 and 3 (A and D C B, both flipped in place).

| group | own, measured | third-party, measured | own, projected | third-party, projected |
|---|---|---|---|---|
| g12 | **+303.7** | −939.0 | +2.4 | −89.5 |
| g16 | **−167.2** (−329.0 to fixed runs, +161.8 among moved runs) | 0.0 | −52.4 | 0 |

(Breakdowns in [`tables/dump_g12.tsv`](tables/dump_g12.tsv) and [`tables/dump_g16.tsv`](tables/dump_g16.tsv).)

### 2.7 A wrong turn (withdrawn)

At this point I told the user that chain0083, chain0127 and chain0100/0100b have non-specific Hi-C, with as many contacts to other chromosomes as within themselves, against about 0.4 for normal chains. **That was wrong.** The `trans_per_mb` column in `chain_stats.tsv` counts pairs to *any other chain*, not to other chromosomes. Among the 95 informative chains its ratio to within-chain density has a median of 0.99 (q10 0.47, q90 1.46). Large ordinary chains such as chain0014 (16.3 Mb) sit at about 1. I withdrew the claim.

Checking it showed something else. On chr2_h2, the C and D chains with the most apparent contact with chain0007 have no measured Hi-C:
- chain0093 has 981 pairs with chain0007, all projected;
- chain0091 and chain0103 were placed by the allele rescue too.

All three are low-information, so ordering already ignores their pairs.

### 2.8 A local test of whether Hi-C could see a junction

Since the whole-group likelihood can't show blindness, I measured it locally ([`diag/junction_power.py`](diag/junction_power.py), output [`tables/junction_power.tsv`](tables/junction_power.tsv)):
- **What it counts:** for each junction, measured pairs within the 500 kb window on each side (self_L, self_R) and pairs across it (cross).
- **Calibration:** graph-linked junctions are taken as real adjacencies. Among the 63 with at least 100 self pairs on both sides, cross/√(self_L·self_R) has median 0.019 (q10 0.009, q90 0.058).
- **Rule:** a junction is **blind** if the expected cross count for a real adjacency, 0.019·√(self_L·self_R), is under 5. If the adjacency were real, Hi-C couldn't confirm it.
- **Results:**
  - All chr2 0–9 Mb Hi-C-only junctions are blind: 0–4 self pairs on at least one side, and 0 cross pairs at every one. The two chr2_h1 junctions have expected cross 0.9 and 0.0; the four chr2_h2 ones have 0.0, 0.0, 1.6 and 1.0.
  - Junctions with real support are clearly not blind. Examples: chr2_h1 chain0015|chain0024 (expected 8.1, observed 54), chr4 chain0049|chain0033 (expected 23, observed 110), chr4 chain0033|chain0014 (expected 17, observed 73).
  - Genome-wide, **33 of 47** Hi-C-decided junctions are blind, mostly small subtelomeric satellite chains. *(I earlier reported 28 of 47 to the user. The recount for this document, applying the rule as stated to the saved table, gives 33. I don't have a record of what produced 28.)*

**The revised proposal at this point:** stage 3 may only break or create locally blind junctions, and the whole-group Hi-C change is reported but not used as a cap.

### 2.9 The question: what does the whole-chromosome Hi-C veto protect?

The user asked what the global check currently does for scaffolding and what we'd lose without it.

- **In today's pipeline nothing is vetoed:** the whole-group likelihood *is* the ordering signal. Most of Hi-C's information about run order and orientation comes from pairs at 0.5–5 Mb, summed across all chain pairs, not from contacts right at a junction. That is how a multi-Mb run gets oriented when its junction windows are poor: its two ends contact their flanks unequally.
- **The case a local-only guard would lose, on this genome:** the chr7 junction chain0040|chain0031 is blind by the local test (51 and 1,066 self pairs, expected cross 4.4, observed 0). Yet chain0031 (4.66 Mb) has Hi-C-only orientation and position values of 247.6 ([`tables/report_only/c7.runs.tsv`](tables/report_only/c7.runs.tsv)). Under a local-only guard, homolog evidence could flip or move chain0031 even though Hi-C knows where it goes. It doesn't happen here only because the chr7 haplotypes now agree.
- **Why that matters for SVs:** this is exactly the shape of a real inversion between haplotypes whose breakpoints lie in satellite or collapsed sequence, and breakpoints often do. A local-only guard would overwrite it with the homolog's order, and the haplotypes would then agree. The junction would be listed as homolog-set, but the inversion would be gone.
- **A second protection:** the long-range term also checks for a wrong join in the homolog's graph, for example through a collapsed hub. 17Q015 had three such hubs, broken by hand.
- **What keeping the global check costs:** the chr2 fix, for the reasons in 2.6.

### 2.10 New while writing this: the contact profile, and the decay curve itself

To test whether chain0083.g16's 364 pairs with chain0007 really point to adjacency, I binned them along chain0007 (2 Mb bins, measured pairs only). I normalised each bin by chain0007's own Hi-C coverage in that bin.

| partner | n | 2 Mb bins, far end (bin 0) → near end (bin 12) |
|---|---|---|
| chain0007 self coverage | | 10594 11633 12579 11976 5167 6738 15574 15866 27342 25973 26311 18087 11482 |
| chain0089.g16 (graph-linked neighbour) | 580 | 9 8 15 14 6 19 23 28 46 47 53 109 203 |
| chain0083.g16 | 364 | 16 11 33 26 13 17 16 18 41 43 40 43 47 |
| chain0127 | 73 | 2 5 4 4 1 0 3 9 8 10 10 8 9 |
| chain0144.g16 | 121 | 4 6 7 11 2 8 4 12 8 16 18 15 10 |
| chain0100b.g16 | 114 | 7 6 7 8 7 1 8 6 5 18 12 13 16 |
| chain0137.g16 | 95 | 6 3 7 4 5 3 5 8 13 16 9 9 7 |

The observed near/far gradient is the coverage-normalised density in bin 12 divided by that in bins 0–1. I compared it with what each order predicts from the decay curve:

| partner | observed | live decay: current | live decay: homolog | `--decayNorm`: current | `--decayNorm`: homolog |
|---|---|---|---|---|---|
| chain0089.g16 (true neighbour) | **23.1** | 329 | 329 | **28.8** | 28.8 |
| chain0083.g16 | **3.4** | 197 | 126 | 16.4 | **8.6** |
| chain0127 | 2.5 | 181 | 130 | 14.7 | 9.1 |
| chain0144.g16 | 1.9 | 108 | 98 | 7.0 | 6.4 |
| chain0100b.g16 | 2.4 | 141 | 157 | 10.4 | 12.2 |
| chain0137.g16 | 1.5 | 102 | 104 | 6.6 | 6.7 |

Three things follow.

**1. The live decay curve is much too steep at Mb scale.**
- It falls with slope −1.24 (log-log) over 1–10 Mb and **−3.45** over 10–25 Mb.
- For the confirmed neighbour it predicts a gradient of 329 where 23 is observed.
- The curve is a raw histogram of within-chain pair distances. Few chains are long enough to show 10–25 Mb distances, so long-range contact is understated.
- `hic_order.py` already has a correction for this, `--decayNorm`, added on 2026-11-23 after an earlier review. It divides each distance bin by the bp at which that distance can be observed. **It is off by default, and stage 09 doesn't pass it.** With it, the slopes are −0.89 and −1.54, and the neighbour's predicted gradient is 28.8, close to the observed 23.1.
- An over-steep curve makes long-range pairs very costly. That magnifies the compaction bias everywhere, not just on chr2.

**2. Under the corrected curve, the chr2 cost roughly halves but doesn't vanish** ([`diag/contrib_norm.py`](diag/contrib_norm.py), [`tables/dumpN_g12.tsv`](tables/dumpN_g12.tsv), [`tables/dumpN_g16.tsv`](tables/dumpN_g16.tsv)):

| group | total, live | total, `--decayNorm` | own measured, `--decayNorm` | third-party measured, `--decayNorm` |
|---|---|---|---|---|
| g12 | −722 | −351 | **+172.3** | −480.9 |
| g16 | −220 | −89 | **−61.7** (−184.4 to fixed, +122.7 among moved) | 0 |

   The third-party stretch on g12 remains (chain0024–chain0041 −208). A correct decay curve doesn't remove the compaction bias, because the likelihood still has no expected-count term.

**3. chain0083.g16's profile fits the homolog order better than the current one.** Its observed gradient is 3.4, with a rough 95% range of 2.1–5.5 from Poisson counts of 47 and 27. The corrected curve predicts 16.4 for the current order and 8.6 for the homolog order. Both are steeper than observed, so the profile is flatter than either placement predicts.
   - **Possible explanations (none tested):** a uniform background, for example Hi-C reads from the 99.6%-identical h1 region mismapped to chain0007, which would flatten every gradient; chain0083's sequence lying further away still; or the decay curve's shape.
   - **The confirmed neighbour fits well**, and chain0089 is itself a shared chain. So "shared chains are noisy" isn't a sufficient explanation.
   - **What this does show:** the pair-only likelihood prefers the current order because it is closer, while the shape of the profile points the other way.

---

## 3. The options

| | Rule for a stage 3 move | Fixes chr2 | Protects a chain0031-like SV | Notes |
|---|---|---|---|---|
| **(a) Local only** | Only locally blind junctions may change. The global Hi-C change is reported, not capped. | Yes | **No** | Simplest. Relies on D12 to catch losses. |
| **(b) Global cap (as built)** | As (a), plus a Hi-C-only loss of under 20 per move | **No** (−722 / −220) | Yes | Blocked by stretch on h1 and by compaction on h2. |
| **(c) Middle (recommended)** | As (a), plus a veto computed only from the moved block's own measured pairs, with a test of profile *shape*, not pair-only likelihood | h1: yes (own pairs +172 to +304). h2: depends on the test (see 4) | Yes, if its interior pairs show orientation | Needs a test statistic I haven't built. |

**In every option:**
- homolog-set junctions are listed at D09 and passed to D12 as "set by homolog, not tested by Hi-C";
- the AGP gap evidence for them would be `unspecified` rather than `proximity_ligation`;
- graph links and telomere placement never change;
- homolog support only counts from the homolog's graph-joined runs.

**Separately from all three,** the root-cause fixes belong in IMPROVING:
- turn on `--decayNorm`, which changes orders genome-wide and needs a regression build;
- eventually, a count-based Hi-C model with an expected-count term, which would remove the compaction bias at its source and might make stage 3 unnecessary.

---

## 4. The open choice: what may veto a homolog-guided move

The middle option as I'd build it:

1. **Gate:** the move may only break or create junctions that are blind by the local test in 2.8.
2. **Evidence admitted to the veto:**
   - only pairs with at least one end in the *moved block*, meaning the minimal set of runs relocated or flipped (for chr2_h1, C alone; for chr2_h2, A and D C B);
   - only measured pairs: projected pairs are excluded, since they are copies;
   - only chains above the information cutoff.

   Pairs between two fixed runs are excluded. That removes the third-party stretch.
3. **The test: shape, not count.** For each moved run and each fixed informative run it has at least N pairs with, bin the pairs along the fixed run and normalise by the fixed run's own coverage. Compare a Poisson likelihood of the binned profile under the two placements:
   - expected counts come from the length-normalised decay curve;
   - a **free scale factor** per partner pair absorbs total pair count, so only the profile's shape matters, which removes the compaction bias;
   - possibly a background term per partner pair.

   The move is vetoed if the current placement wins by more than a threshold. In the same way, the move is vetoed if a moved run's own interior pairs prefer its current orientation (the chain0031 case).
4. **On a veto:** leave the order and report the junction as "homolog disagrees, Hi-C vetoes" for D12.

**What I expect:**
- **chr2_h1 passes:** C's own measured pairs already favour the move under both decay curves.
- **chr2_h2:** chain0083.g16's profile favours the homolog order (3.4 observed, against 8.6 predicted for the homolog order and 16.4 for the current one). But the counts are modest and the background question is open, so I can't promise the outcome. This is the case the test exists to judge.
- **chain0031 on chr7:** expected to keep its veto, because its 247 comes from its own pairs. I haven't run the shape test on it.

**What I'm unsure of:**
- whether a shape-only test with a free scale has enough power at these counts;
- whether a background term is needed, and how to fit it without letting it absorb real signal;
- whether "own pairs" is well-defined when a move is a multi-run rearrangement (for chr2_h1, "move C between run 2 and run 3" and "shift run 3 by 2.5 Mb" are the same order change; I've taken the smaller block as the moved one);
- whether the local-blindness gate should use measured pairs only. It does now, and I think it should.

---

## 5. Risks and assumptions

- **Collinearity at gaps:** homolog support assumes the haplotypes are collinear wherever the guard is allowed to act. A real SV whose breakpoints are locally blind *and* whose interior is also Hi-C-poor would be overwritten under any option. That case can't be detected by Hi-C today either. Reporting it as undetermined at D12 is the mitigation.
- **Wrong homolog graph joins:** a wrong graph join on the homolog would propagate. The support rule needs the join to lie inside a graph-joined run, and three collapsed hubs were broken by hand on 17Q015, so the risk is reduced but not zero.
- **Ploidy:** at ploidy 3 or more, homologs can disagree. The plan is that disagreement gives no support plus an alarm. It is untested; the triploid 13Q010 is the planned regression.
- **Interaction with the root-cause fix:** if `--decayNorm` or a count model is adopted later, the thresholds here will need re-calibrating.
- **Murcott:** Murcott raised the alarm and confirms the proposed order, but it is not an input to any rule.

---

## 6. Questions for the reviewer

1. Is the middle option sound in principle? That is: allowing homolog evidence at locally blind junctions, but letting the moved block's own measured pairs veto, judged by profile shape with a free scale. Or is there a simpler way to keep chain0031-type protection?
2. Would you test shape with a binned Poisson likelihood plus a free scale, as proposed, or with something else, for example a rank or regression test on the coverage-normalised profile? Should a background term be included?
3. Is the local power test (expected cross from the median graph-linked ratio, threshold 5) a reasonable definition of "Hi-C cannot see this junction"? Should it be quantile-based, for example the q10 ratio, to be conservative?
4. Should `--decayNorm` be made the default before or alongside this change? Turning it on alters orders genome-wide, while the guard is meant to be local.
5. Is there a case I've missed where homolog-guided ordering at a blind junction would erase something real that Hi-C *could* have seen?
6. For the chr2_h2 profile being flatter than either placement predicts: do you read that as a background or mismapping floor, as the block being further away still, or as a limit of the model?

---

## 7. Files

All paths are relative to this folder unless given in full.

| File | What it is |
|---|---|
| `scripts/hic_order.py` (the "draft stage 3" commit on branch `review/hic-blind-ordering`) | the worktree change to `scripts/hic_order.py`: runs and junctions tables, homolog lift, stage 3, the `--blindLLR` cap |
| [`diag/junction_power.py`](diag/junction_power.py) | local power test per junction |
| [`diag/contrib.py`](diag/contrib.py), [`contrib_dump.py`](diag/contrib_dump.py), [`contrib_norm.py`](diag/contrib_norm.py) | per-chain-pair likelihood difference between two orders (live decay; full dump; with `NORM=1`, length-normalised decay) |
| [`tables/junction_power.tsv`](tables/junction_power.tsv) | the local test for every junction |
| [`tables/report_only/`](tables/report_only/) | runs and junctions tables with stage 3 off (orders identical to live) |
| [`tables/uncapped_stage3/`](tables/uncapped_stage3/) | chr2 order, runs and homolog junctions with the cap removed |
| `tables/dump_*.tsv`, `tables/dumpN_*.tsv` | per-pair differences, live and normalised decay |

Assembly inputs, in the live work directory `/home/stewarz2/research/genomes/17Q015/agentssembler_workdir`:
- `12_shared/pairs.tsv.gz` (measured) and `12_shared/pairs.rescue_order.tsv.gz` (projected);
- `12_shared/by_chrom/c4.order.tsv` (live chr2 order), `12_shared/by_chrom/decay.tsv`, `12_shared/chain_stats.tsv`;
- `10_groups/alleles.blocks.tsv`, `16_validate/sv/sv_calls.tsv`, `16_validate/curation_targets.tsv`.

The profile and gradient numbers in 2.10 came from short inline scripts in this session. They are not saved as files. I can add them if you want to rerun them.
