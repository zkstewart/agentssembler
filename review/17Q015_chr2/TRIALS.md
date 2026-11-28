# Stage 3 trials: changes from the review, findings, and proposals

This document follows [REVIEW.md](REVIEW.md) (the case), [RESPONSE.md](RESPONSE.md) (the external review) and [REPLY.md](REPLY.md) (my first reply). It records:
- what was built on branch `review/hic-blind-ordering`;
- where it departs from the review's suggestions, and why;
- what the trials on 17Q015 found;
- what I propose to adopt.

The trial log, with the plan for 13Q010, is in [PLAN.md](PLAN.md).

**Where the code and data are:**
- `scripts/hic_order.py` (stage 3) and `scripts/hic_calibrate.py`;
- unit tests in `tests/test_units.py` (`test_stage3_*`);
- trial scripts in [`diag/`](diag/): `synth.py`, `run_s3.sh`, `run_order.sh`.

All trials read the live 17Q015 stage 09 inputs and wrote only to scratch. Nothing in the live work directory changed. Nothing is wired into stage 09 yet.

---

## 1. What was built

Stage 3 runs after the existing two ordering stages, per chromosome, and only with `--alleleBlocks`. It **proposes** orders and doesn't apply them unless `--applyHomolog` is given. Its output:
- a proposals table: the order before and after, the moved runs, homolog support before and after, and each veto term;
- a junctions table for the current and proposed orders: self and cross pairs, expected counts, blind/confirmed flags, homolog agree/contradict.

`hic_calibrate.py` measures, from measured pairs only:
- **the cross-pair ratio** cross/√(self_L·self_R) at graph-linked junctions, with windows kept inside the run;
- **two background levels** in units of the length-normalised decay curve: contacts between chromosomes, and contacts between homolog groups of one chromosome.

On 17Q015:

| quantity | value |
|---|---|
| linked-junction ratio q10 / q50 / q90 (57 junctions) | 0.0082 / 0.021 / 0.070 |
| inter-chromosome background, as % of cis contact at 1 / 5 / 10 / 20 / 25 Mb | 1.1 / 3.9 / 8.1 / 21 / 33 |
| between-homolog background | 1.55 × the inter-chromosome level |

The background levels agree with the review's independent estimate (1.5 / 5.2 / 10.3 / 23.0 / 31.9%) to within the difference in how coverage is defined.

---

## 2. What was taken from the review as suggested

| Review finding | Built as |
|---|---|
| 1. Broken and created junctions need different rules | A created junction need not be blind. It's refused if Hi-C could see it and shows too few pairs (q10 expectation ≥ 5 and P(X ≤ cross) < 0.01). |
| 2. Two-dimensional veto, one free scale per moved run | As described: Σ log f(d₁)/f(d₀) − K·log(W₁/W₀) over the moved run's own measured pairs, with W from coverage-weighted 1 Mb bins. Pairs between two moved runs get their own term. |
| 3. Fixed empirical background, not free per pair | f(d) = normalised decay + a fixed background from calibration. |
| 4. The blindness test: windows kept inside runs, observed cross counted, q90 not q10 | Built as suggested. One addition, below. |
| 6. Bugs in the first patch | All four fixed. The cap is now cumulative against the order before stage 3, and pairs of moves are searched for groups of up to 8 runs. The lookup walks into the run up to `--homWindow`. At ploidy 3 or more, a homolog whose graph-joined run holds both ends in another arrangement contradicts the junction, which then gets no support (and an alarm if another homolog agrees). |
| 7. `--decayNorm` | Tested on its own first (Trial 1). The veto always uses the normalised curve. |
| 8. Workflow risks | Stage 3 proposes and doesn't apply. The order before stage 3 is kept, with the evidence for each changed junction. |

---

## 3. Where I departed from the review, and why

### 3.1 A junction Hi-C doubts may be broken, not only a blind one

- **The review's rule:** a broken junction must have q90 expectation < 5 and cross ≤ 1.
- **Built:** a broken junction must have cross ≤ 1, and **either** q90 expectation < 5 (blind), **or** P(X ≤ cross | median expectation) < 0.2 (Hi-C doubts it).
- **Why:**
  - Under `--decayNorm`, stage 1 flips C in place. The junction between X and C then joins C's other end: 86 and 122 self pairs, 0 cross. The expected cross count is 2.1 at the median ratio and 7.2 at q90.
  - The review's rule calls it visible and refuses to break it. That locks C to X and blocks the chr2_h1 fix. With nothing else possible, stage 3 then proposed a wrong order (`rest D C' X S0 A B`).
  - A junction with no cross pairs where real adjacencies show about 2 is evidence *against* the adjacency, not for it. Refusing to break it protects nothing that Hi-C supports.
- **What still protects real SVs:** the veto. Where a junction has 2 or more cross pairs it stays unbreakable. That covers the chain0031|chain0013 case the review raised (10 cross pairs).
- **For the reviewer:** the 0.2 tail is a judgement call. It means "Hi-C would probably have shown a pair or two if this were real".

### 3.2 Runs with no homolog lift keep their sides, in place of "the moved block must gain support"

- **What the review raised:** insertion ejection (failure mode 1).
- **What I first built:** the plan's rule, that a created junction with no support is allowed only if the moved runs gain support overall.
- **Why that failed:** `test_stage3_no_ejection` showed it doesn't work. With order a1 I a3, and the homolog joining a1 directly to a3, stage 3 proposed `I a1 a3`. Moving the *flank* a1 past I joined a1|a3 with support, so the moved run (a1) gained support. The insertion I still ended up at the scaffold end.
- **Built instead:** a run that lifts to no homolog keeps every other run on the same side of it (allowing for reversal of the whole order). A created junction next to such a run needs no support, because it only means the run has a new neighbour, not a new place.
- **chr2_h2 is the case this must allow:** chain0250, the only assembled piece of S0 on h2, lifts nowhere; its allele chain0217 is in no group. It stays at the scaffold start, and its neighbour changes from D to A.
- **What it gives up:** stage 3 can never move a haplotype-specific block. I think that is correct, because no homolog evidence about its position exists.

### 3.3 The veto judges each moved run on all its own terms

- **The review's form:** a sum of terms, or a check of each term.
- **Built:** for each moved run, the sum of every term it is part of (its pairs with the fixed runs plus its pairs with other moved runs). A move is dropped if any run's sum, or the total, is below −`vetoLLR`.
- **Why:** in a synthetic inversion of chain0031 with 86 own pairs, a two-run move went through. chain0031's two terms were −9.6 and −9.7, each just inside the threshold, and the other moved run's +20.2 covered them in the total. Judged per run, chain0031 has −19.3 and the move is dropped. One run's gain should never pay for another's loss.

### 3.4 Moved runs chosen to keep the most bp still

The proposals report which runs moved, and the veto is computed over those runs. When a move can be described two ways, the moved set is now the one that leaves the most sequence still. On chr2_h1 that means "C moved", not "X S0 A B moved", which matches the review's "define M as the smaller set".

### 3.5 Shared-chain pairs stay in the veto at the between-homolog background

- **The review's concern:** shared chains mix contacts from both haplotypes (finding 5).
- **Two versions tried:** exclude pairs involving shared chains, or keep them with the between-homolog background level.
- **The result:** both versions give the same proposals on 17Q015. But with the exclusion, C on chr2_h1 has **no** usable veto pairs, because every informative chain in C is shared. The veto would then be blind exactly where it is being asked to judge.
- **I propose keeping them:** see section 5.

### 3.6 Changes made for testing

- `--orderIn` starts stage 3 from a given order and skips the search. The synthetic tests need it, because masking breakpoint pairs otherwise changes the stage 1 order, as it did for chain0031 and chain0040.
- `hic()`, which fills the runs table's LLR columns, now counts the pairs stage 2 counted (low-information and projected). The review traced the negative position LLRs to stage 2 spacers that this score ignored. **That was only part of it:** with those pairs counted, g12 run 3 still reads −1,598. Most of the negative values are the compaction bias of the pair-only likelihood. These columns are report-only, and no rule uses them.

---

## 4. What the trials found

### Trial 1: `--decayNorm` alone, all 9 chromosomes

- 15 of 18 groups are identical to the live build, as the review reported.
- The three that change are all at blind junctions:
  - **g04:** satellite chain0035 flips.
  - **g12 (chr2_h1):** C flips in place, still outside X.
  - **g16 (chr2_h2):** the runs rearrange and the order is still wrong.
- Correcting the decay curve doesn't fix chr2, but it disturbs nothing Hi-C can see.

### Trial 2: stage 3 proposals, all 9 chromosomes

Three variants: corrected decay with shared pairs kept, corrected decay with shared pairs excluded, and live decay with shared pairs kept.

- **Only chr2 gets proposals,** in every variant. No other group of the 18 has a proposal or an alarm.
- **Every variant proposes the same junctions,** and they are the hand-derived orders: chr2_h1 `X S0 A B C D rest`, chr2_h2 `A B C D rest`.

  | junction created | homolog support | measured cross pairs (expected at median) |
  |---|---|---|
  | chr2_h1 D→C (`chain0118+`/`chain0202-`) | 1 | 0 (0.0, blind) |
  | chr2_h1 C→B (`chain0185-`/`chain0260-`) | 1 | **16 (10.9): Hi-C confirms** |
  | chr2_h2 S0→A (`chain0250-`/`chain0241+`) | 0 (chain0250 has no lift) | 0 (blind) |
  | chr2_h2 D→rest side (`chain0093-`/`chain0171+`) | 1 | 0 (blind) |

- **Veto terms with shared pairs kept** (positive means the moved runs' own pairs favour the move):

  | group | decay | terms |
  |---|---|---|
  | g12, C moved | corrected | **+64.1** (n=223) |
  | g12, C moved | live | +67.4 |
  | g16, A and D C B moved | corrected | **−3.5** (n=674), **+20.6** (n=308), 0 between them |
  | g16, A and D C B moved | live | +1.5, +24.9, +36.2 |

  The smallest chr2 term is −3.5.

### Trial 3: synthetic inversions on real data

- **Method:**
  - mirror one run's allele mapping, so the collinear homolog says the run should flip;
  - mask measured pairs within 500 kb of its breakpoints, so the junctions are blind and only the veto can protect the run;
  - keep a fraction of the run's remaining pairs to other chains;
  - start from the live order.
- **Results**, as veto term with outcome at a threshold of 10:

  | run | size | 100% of own pairs | 30% | 10% | 3% |
  |---|---|---|---|---|---|
  | chain0031 | 4.66 Mb | −100.8, n=979, kept | −29.8, n=267, kept | −12.0, n=86, kept | **−4.0, n=25, flipped** |
  | chain0033 | 4.41 Mb | −409.5, n=3677, kept | −117.5, n=1063, kept | −35.5, n=367, kept | **−8.7, n=113, flipped** |
  | chain0044 | 2.58 Mb | −47.7, n=623, kept | **−9.9, n=202, flipped** | **−4.2, n=71, flipped** | **−1.7, n=24, flipped** |
  | chain0037 | 3.37 Mb | no homolog-supported move arises, so not a test | | | |

- **The veto's strength** is roughly proportional to the run's own pair count: about −0.08, −0.11 and −0.10 per pair for chain0044, chain0033 and chain0031 at full count. The per-pair value depends on how far the inversion moves pairs relative to the run's partners, so it varies by run.
- **The result is the same with shared pairs excluded** (−89.0, −409.8, −47.6 at full count). None of these runs is shared.
- **Ejection doesn't arise on real data.** Neither candidate insertion (g18 run 4, 0.99 Mb; g14 run 2, 0.50 Mb) has flanks that lift into one homolog run, even with `--homMaxDist` 2 Mb. So stage 3 has no reason to eject them. The rule is tested synthetically instead.

### Unit tests: a synthetic diploid built from a power-law contact model

| test | what it checks | result |
|---|---|---|
| `test_stage3_blind_homolog_order` | Junctions blind, a2 and a3 nearly pair-free, start order wrong. The homolog's run order is proposed and not applied. | passes |
| `test_stage3_keeps_inversion_hic_sees` | a2 truly inverted; the homolog is collinear. The veto refuses the flip. | passes |
| `test_stage3_no_ejection` | Insertion a2 with no allele, and the homolog joins a1 to a3. No proposal. | **failed before 3.2**, passes now |

The full suite passes: 62, with 1 skipped.

---

## 5. Proposals

### 5.1 Veto threshold: 5

**The trade-off:**

| threshold | chr2 fix | synthetic inversions protected |
|---|---|---|
| 10 (trialled) | passes, smallest term −3.5 | chain0031 ≥ 86 pairs, chain0033 ≥ 367, chain0044 at 623 only |
| **5 (proposed)** | passes, with a margin of 1.5 | adds chain0033 at 113 and chain0044 at 202; still not chain0031 at 25 or chain0044 at 71 |

**Why 5:**
- **The two errors aren't equally bad.**
  - **A veto that wrongly blocks a fix** leaves the assembly as it is today. It is reported as "Hi-C vetoes a homolog-supported order", with its terms, so someone can look at it.
  - **A veto that fails to protect a real SV** erases it silently. Both haplotypes become collinear, and the SV caller no longer sees a difference. The review stressed this (failure mode 2 and workflow risk 1).
- **The lower threshold roughly halves the pairs a real inversion needs to be protected:** to about 50–100 own pairs, for runs of these sizes.
- **chr2 still passes.** Its terms are either positive or −3.5. That margin is thin, but a blocked chr2 fix is visible and costs nothing beyond today.

**What a threshold can't do:** no threshold protects an inversion whose run has a few dozen own pairs. That limit (fewer than about 50–100 pairs, with breakpoints in satellite or collapsed sequence) belongs in the D09 guide, and every homolog-set junction should be listed at D12 as untested by Hi-C.

**An alternative for the reviewer:** a threshold that scales with the run's pair count, or a test against the run's own expected loss under inversion, would give a stated error rate in place of a fixed number. I haven't built it; 5 is the simple choice.

### 5.2 Shared-chain pairs: keep them, at the between-homolog background

- **Excluding them** leaves the veto blind on runs made of shared chains (chr2_h1's C: 0 usable pairs). Collapsed chains are exactly what makes these regions Hi-C-poor.
- **Keeping them** with a background 1.55 times the inter-chromosome level accounts for some of the cross-haplotype contacts, though not all. The review's own estimate is that the floor between homologs can be larger still: chain0127 has more contacts with the other haplotype than with its own.
- **I'd adopt `hombg` and note it as a known approximation.** A better estimate would measure the background separately for each shared chain, from its pairs to the other haplotype's specific chains. That goes to IMPROVING.

### 5.3 `--decayNorm` on by default, as its own change

- It fixes a real fault: the live curve falls with slope −3.45 at 10–25 Mb, and predicts the confirmed chr2_h2 neighbour's contact gradient 14 times too steep.
- On 17Q015 it changed only blind junctions.
- It should be its own commit, with its own comparison build. **13Q010 must pass first**, because it changes stage 1 orders genome-wide.

### 5.4 Stage 3 proposes; D09 decides

- Stage 3 writes proposals, not orders.
- At D09, the agent or user accepts or rejects each one through the existing `edits/order_edits.tsv`, with the proposal's evidence quoted.
- **Proposals file:** the order before and after, the moved runs, support before and after, and the veto terms.
- **Junctions file:** the cross pairs and expectations, and homolog agree/contradict counts.
- Applying proposals automatically (`--applyHomolog` in stage 09) waits until both 13Q010 and the synthetic tests have passed, and you agree.

### 5.5 Remaining items

- **The no-lift allowance:** a created junction next to a run with no homolog lift needs no support (3.2). On 17Q015 that covers chain0250 only. An unplaced allele could also make a large run lift nowhere; the side rule then stops it moving, which is the conservative outcome.
- **The ploidy ≥ 3 contradiction rule** is implemented but untested. 13Q010 is the test: PLAN.md, 13Q010 trials 2 and 3.
- **Search limits:** the pair-of-moves search runs only for groups of up to 8 runs. The largest chr2 group has 5. A group with more blind runs would get single moves only. That gets an alarm, not an error.
- **Before the rebuild (trial 4):**
  - **wiring:** in `stages/09_order.sh`, calibration from the stage 1–2 orders, then stage 3 per chromosome, then the merge of the proposals and junctions tables;
  - **reporting:** a `report.py` D09 table, and AGP gap evidence `unspecified` for homolog-set gaps;
  - **docs:** D09 and D12 guides, IMPROVING (reconciling the old "homolog synteny term" entry, plus the compaction-bias and per-chain background notes), and RECORD.

---

## 6. Questions for the reviewer

1. Is breaking junctions that Hi-C *doubts* (3.1) acceptable, given that the veto then carries the protection? Is 0.2 a sensible tail?
2. Does the no-lift side rule (3.2) cover the ejection risk you had in mind, or is there a form of it that the rule misses?
3. Veto threshold: 5, or a threshold that scales with pair count (5.1)?
4. Is the between-homolog background measured per group pair good enough for shared chains, or should it be per chain (5.2)?
