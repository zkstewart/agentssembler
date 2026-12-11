# The climb round cap and the random restarts in `hic_order.py`

Status: prototype on branch `hic-order-cap` (0.3.17), for external review. Written 2026-12-09.

## What this is about

Stage 09 orders the chains of each chromosome group with `scripts/hic_order.py`. The search is:

1. **Greedy insertion.** Chains are inserted longest first, each at its best position and orientation.
2. **Climb.** Local moves: any contiguous block moved to any position, in either orientation. This covers reinserting one chain, flipping a segment and reversing a segment. Each round scans the candidate moves in a fixed order and accepts the first one that raises the objective by more than 1e-6. So one round makes one move, and a round that finds no move ends the climb.
3. **Random restarts.** The same climb runs from random orders, each seeded from the group's name. The best order over all starts is kept. Restarts stop after `--patience` (3) in a row that don't beat the best, and never exceed `--starts` (40).
4. **Stage 2.** A climb that moves only blocks made entirely of low-information chains.

The objective is the Hi-C log-likelihood, plus `--linkBonus` (20,000 as stage 09 passes it; the script's default is 200) per honoured graph or read link between adjacent chain ends, plus `--telBonus` (20,000) per scaffold end whose telomeric chain end faces out.

Until 0.3.16 every climb stopped after 200 rounds, converged or not (`while improved and rounds < 200`). The prototype makes the cap scale with group size:

```
cap = max(--minRounds, --roundsPerChain × n)      defaults: max(200, 10 × n)
```

Here `n` is the number of chains in the climb's order. The log gains one line per group, printed only when a climb ended because of the cap: `# gNN: climbs stopped by the round cap (...): greedy 1, restart 2`. Nothing else changes.

The cap raises two questions this document asks the reviewer to answer:

1. **Should the random restarts be kept, given that on six of the seven genomes they have never beaten the greedy start?**
2. **What could replace them**, to give some assurance that the greedy climb has found the optimum, or at least a good optimum?

## Files given to the reviewer

| File | What it is |
|---|---|
| `PLAN.md` | This document |
| `hic_order.py` | The script at 0.3.17, the prototype. The search is in `main()`: `climb()`, the greedy insertion, the restarts and stage 2 |
| `cap.diff` | The prototype's whole change to `hic_order.py` against 0.3.16 |
| `order_kernel.c` | The C kernel added in 0.3.16. `ok_scan()` is one round of `climb()`, exactly as the Python loops do it (byte-identical output, checked). It is given for reference only, since the cap lives in Python |
| `climbs_w1.tsv` | Every climb on five past builds (weight 1), logged by the climb itself: build, chromosome file, group, kind of climb, chains in the order, low-information chains among them, rounds to converge with the cap lifted (a round count includes the final round that finds no move), and whether the 200 cap stopped it. The two 17Q015 builds are identical row for row, so summaries count one. (The version first sent for review was parsed from move traces and mislabelled the first restart as the greedy climb whenever the greedy climb made no move; corrected after review.) |

## Data evaluated

All genomes are from this project's own past builds. None of the reasoning here used a reference assembly.

| Genome | Builds | Groups per build | Chains per group | Data used |
|---|---|---|---|---|
| 13Q010 (plant) | 1 | 25 | up to 12 ordered | stored stage 09 inputs, rerun with move traces |
| 17Q015 (plant) | 2 | 16 | up to 34 | the same |
| 292 (plant) | 1 rerun; 2 more logs only | 17 | up to 56 | the same, and logs |
| WatsonsChoice (plant) | 1 rerun; 2 more logs only | 18 | up to 62 | the same, and logs |
| 14Q056 (plant) | logs only | 8 | small | stage 09 logs |
| Busk (plant) | 2 builds, logs only | 17 | small to medium | stage 09 logs |
| HG002 (human, diploid) | 1 | 46 | 10 to 402; 33 groups over 100 | first-pass logs, a seeded continuation to convergence, and homolog comparisons (below) |

"Rerun with move traces" means the stage 09 inputs (pairs, links, telomeres, groups) were run again with a test hook that writes every accepted move: group, climb kind, round, move and score. That gives the round count of every climb. The runs were made with the original 0.3.15 script and with the 0.3.16 kernel, at `--sharedPairWeight` 1 and 0.5: 81 chromosome runs, all byte-identical between the two scripts.

## Why the cap exists

The cap isn't needed for termination. Each accepted move raises the objective by more than 1e-6, and the number of orders is finite, so the climb always ends. The cap exists to bound run time.

A round costs up to about n³ candidate orders: block size × start × insert position × orientation, with each candidate scored from scratch: `total()` sums every chain pair, O(n²), with only the pair terms memoised. So a full scan is O(n⁵) for dense groups. A round that finds a move early is cheap. The last round, which confirms nothing improves, is a full scan. So the cap is meant to stop a climb that keeps finding tiny improvements from running for hours.

The fixed 200 was set when groups had 20 to 60 chains. It is a count of moves, so how much work it allows depends entirely on n, and how many moves a climb needs grows with n.

## How many rounds a climb needs

From `climbs_w1.tsv`: 390 climbs on 4 genomes (one 17Q015 build counted), groups of up to 62 chains, run with the cap lifted to 10⁶. Groups of fewer than 3 chains are left out of the ratios. (Corrected after review: the first table was built from move traces and mislabelled climbs.)

| Climb | Climbs | Rounds ÷ n, median | 90th percentile | Max | Most rounds |
|---|---|---|---|---|---|
| Greedy start | 76 | 0.32 | 0.79 | 1.18 | 65 |
| Random restart | 228 | 2.2 | 4.5 | 7.3 | 401 |
| Stage 2 (low-information only) | 32 | 0.20 | 0.44 | 0.57 | 20 |

A greedy start is already a reasonable order, so it needs few moves. 37 of 81 greedy climbs made no move at all. A random restart has to rebuild the whole order, and its rounds grow faster than n: the mean of rounds ÷ (n ln n) is 1.0 for groups of 3–35 chains and 1.2 for 36–62, so about 5n on the larger groups (280–330 rounds at 55–62 chains), and an expected 2,900 rounds or more at n = 400.

### Where the 200 cap stopped climbs

- **13Q010, 17Q015:** never. Every climb converged under 200.
- **292 (c6) and WatsonsChoice (c0, c6, c8):** restarts only. That was 9 climbs on 292 and 27 on WatsonsChoice, in groups of 38–62 chains. No greedy or stage 2 climb was stopped. With the cap lifted, all 8 affected runs gave **byte-identical orders**. The restarts converged in 208–435 rounds and none beat the greedy start. The only log change: in one group, two restarts now reached the greedy start's order, where before none did.
- **HG002:** in the first pass, the greedy climb itself was stopped in **15 of 46 groups** (181–402 chains). Every restart was stopped too, far below the greedy start. Those groups were run on to convergence by seeding the climb with the capped order and raising the cap; this was a diagnostic run, not pipeline code. The results:

| Group | Chains | Extra rounds to converge | Objective gain (main climb) |
|---|---|---|---|
| g01 | 402 | 298 | +922,897 |
| g02 | 397 | 207 | +556,202 |
| g08 | 283 | 213 | +427,698 |
| g03 | 305 | 121 | +298,223 |
| g25 | 216 | 143 | +286,579 |
| g05 | 304 | 73 | +214,993 |
| g17 | 207 | 78 | +185,943 |
| g12 | 360 | 77 | +129,046 |
| g22, g23, g10, g04, g13, g15, g06 | 181–300 | 21–98 | +27,298 to +93,675 |
| Groups that had converged (g07, g11, g16, g18, g26) | | 1–6 | 0 to +119 |

So a converged greedy climb needed at most 498 rounds for 402 chains, or 1.24 n, just above the largest greedy need measured on the smaller genomes (1.18 n). The seeded continuation started from the order after stage 2, which is why groups that had already converged still moved by 1–6 rounds.

The gain was checked independently of the objective. HG002's two homologs of each chromosome are ordered from separate groups, each from its own haplotype-informative Hi-C. The homologs should be collinear apart from real structural differences. Comparing each pair through allele blocks:
- **Before convergence:** 324 junctions had neighbours far apart in the homolog. Many pairs differed by 8–58 syntenic blocks.
- **After convergence:** 135 such junctions, and 93 after stage 09's later steps. Most pairs became fully collinear.

The "rearrangements" between homologs were almost all an artefact of the 200 cap. Afterwards, every hand-built alternative (homolog transplants, single block moves) scored lower than the converged order under the search's own objective.

### What the prototype changes and doesn't

- **Small groups:** with `max(200, 10 × n)`, every climb that converged under 200 gives the same result. That covers every climb on 13Q010 and 17Q015, and every greedy and stage 2 climb on all five reruns.
- **Restarts the old cap had stopped:** on 292 and WatsonsChoice these now converge, and the orders are unchanged, as shown above. A rerun of all 81 runs comparing 0.3.17 with 0.3.16 is in progress. The results so far: identical orders and logs, with traces differing only where restarts now run on.
- **HG002:** the greedy climbs now converge, which is the change wanted. The restarts would now converge too. That is the cost problem below.
- **Why 10 × n:** chosen from the largest measured need, 7.3 n (a restart). Greedy climbs need at most about 1.2 n. Restarts grow as n ln n, so at n = 400 a converged restart could need more than 10 × n. The floor of 200 is there only to keep past results byte-identical; below 20 chains it binds, and climbs there need at most 97 rounds.
- **Not tested:** whether 10 × n is enough above 62 chains for restarts. HG002 random restarts have never been run to convergence. An HPC job measuring this on HG002 groups of 84–95 chains is queued.

## The cost problem

The HG002 continuation cost, per group, before the 0.3.16 kernel's memo bound:

| Group | Chains | Extra rounds | Time | Peak memory |
|---|---|---|---|---|
| g01 | 402 | 298 | 15.1 h | 101 GB |
| g12 | 360 | 77 | 9.9 h | 101 GB |
| ~300-chain groups | ~300 | | 3–5 h | ~50 GB |

On g01 that is roughly 3 minutes per round, and a round late in a climb costs close to a full scan.

A random restart at n = 400 needs an expected 2,900 rounds or more. Early rounds are cheap (the first improving move is found quickly), so the pre-kernel late-round rate of 3 minutes overstates the total, and the kernel is 4–10× faster. Even so, each restart would cost tens of hours. With patience 3, at least 3 restarts run per group. So with a size-scaled cap, **the restarts on HG002 would dominate stage 09's run time by one to two orders of magnitude**.

Even on the small genomes, restarts are 95% of all accepted moves (12,007 of 12,647). The 0.3.16 kernel is 4–10× faster than the old Python, which doesn't change that ratio.

So the cap and the restart policy need deciding together. Raising the cap without changing the restarts makes the restarts unaffordable at human scale.

## Evidence on the restarts

**What they are for.** The docstring says: "a single block move can be blocked when two blocks must move together (e.g. both carry a telomere bonus)". The restarts are meant to escape local optima that the block-move neighbourhood can't leave.

**Outcomes.** These come from the stage 09 logs of every build available (11 builds, 6 genomes before HG002):

| | |
|---|---|
| Groups with restarts | 187 |
| Restarts run | 563 |
| Restarts that beat the greedy start | **2**, the same group (WatsonsChoice c7 g16, 39 chains) in two older builds: +881 and +1,224.5. The current WatsonsChoice build's restarts did not improve on that group |
| Groups where at least one restart reached the best order | 149 of 187 |

On HG002 (first pass, capped): 138 restarts, 0 improvements, and in 42 of 46 groups no restart reached the best order. That last figure is meaningless there, because the restarts were capped far below convergence.

**In the one group where a restart won,** the first restart converged in 197 rounds and beat the greedy start by 1,224.5. The next three restarts did not reach the winner's order in one build, and one of them did in the other. The difference is small, about one-sixteenth of a link bonus. Whether the winning order was more correct wasn't established.

**The diagnostic use.** D09's guide uses the log line ("restarts improved N, reached the best order M") as a stability signal. If restarts reach the kept order, the objective's optimum is well defined there. If no restart reaches it, the region is ambiguous and the order should be read with its LLRs. On WatsonsChoice (0.3.10 rebuild), the 5 groups with many rescued chains and shared copies were the ones no restart reproduced. That was a useful flag for chains whose placement was confounded.

**Where restarts didn't find better orders that existed:**
- **WatsonsChoice g17.** Stage 09's cross-check search (a second, ordinary search at `--sharedPairWeight` 0.5) found an order that scores **11,195 higher under the real objective**. It moved a 9-chain block from beyond an inward-facing telomere back inside the chromosome. The real search's restarts (patience 3) never found it.
- **HG002.** The converged orders were better than every hand-built homolog-guided alternative, but the first pass's restarts could not have shown that, because of the cap.

The one documented local optimum (g17) was escaped by searching a slightly different objective from the same greedy start, not by random restarts.

**What restarts cost in time:** 95% of accepted moves on the small projects. On 292, adding patience cut chr2's ordering from about 2 h to 6 min with the same orders.

## Options we see (for the reviewer to judge, not decided)

A. **Keep the restarts with their own budget.** For example, restarts keep the fixed 200 cap (or a lower per-chain factor) while greedy and stage 2 climbs get `max(200, 10 × n)`. This bounds their cost, but at large n they stay useless as a search and their "reached the best order" count is meaningless.

B. **Drop random restarts above some n,** or entirely. Replace the log line with another convergence or stability report.

C. **Replace random restarts with structured perturbations from the best order** (iterated local search). Kick the converged order and climb again from it. A kick could be:
- a double-block move or a block swap;
- a move of a block together with its telomere-bearing neighbour;
- a segment reversal that flips two linked blocks together;
- a random k-opt.

  Accept the result if it is better, with patience. Because the climb starts near the optimum, each re-climb needs about as many rounds as the greedy start (≤ 1.2 n measured) rather than about 5 n.

D. **Enlarge the neighbourhood.** Add compound moves that the block-move neighbourhood can't do in one step, such as two blocks moving together, or a 3-opt style exchange of two adjacent blocks with flips. Then the climb converges to a stronger kind of local optimum. This costs more per round.

E. **Different objectives from the same start,** as the cross-check does: `--sharedPairWeight` 0.5, or without link bonuses, or without telomere bonuses. Rescore each result under the real objective. This already found the one known local optimum.

F. **Homolog-seeded starts for diploids** (HG002): start a climb from the other homolog's converged arrangement transplanted onto this group's chains. This is only available when both homologs are assembled. It was tried on HG002 by hand and found nothing better once the climbs had converged.

G. **A certificate rather than a search.** After convergence, report how far the order is from losing: the position and orientation LLRs that stage 09 already writes, or the best score drop from any single move. Report this instead of a restart count.

A separate point: the climb is first-improvement with a fixed scan order. A best-improvement round costs the same as the final confirmation round. It would make the result independent of scan order and usually needs fewer rounds, but each round is a full scan. We haven't measured it.

## What we ask the reviewer

1. **Correctness of the prototype.** Read `cap.diff` against `hic_order.py`:
   - Does the cap behave as described for the greedy, restart and stage 2 climbs?
   - Is `n` the right size for stage 2, which climbs over the whole order but moves only low-information blocks?
   - Is "the last round still moved" the right test for a capped climb?
   - Can anything make past results differ where every climb converged under 200?
2. **Should the restarts be kept?** Use the evidence above: 2 wins in 563 restarts, both in one group with a small gain; 95% of the search's moves; unaffordable at human scale once the cap is lifted; and the diagnostic value of "reached the best order". Is there a reason to keep them that we have missed? If they are kept, what budget is sensible?
3. **What could replace them?** Rank options A–G, or others, by how much assurance they give that the greedy climb has found the optimum (or a good one) against what they cost at n = 50 and n = 400. Say which local optima the block-move neighbourhood structurally can't escape here: link bonuses and telomere bonuses acting as near-hard constraints. Say what the cheapest move or perturbation is that covers them.
4. **The cap itself.** Is a rounds cap the right control? Is `max(200, 10 × n)` sensible? Would a work budget (candidate evaluations) or a time budget be better? A constraint: the C kernel and the Python path do not evaluate exactly the same candidates (the kernel skips one redundant form of an adjacent swap), so a count of evaluations would differ between them, while a count of rounds does not.
5. **Validation.** What would you want to see before this becomes the default?

## Review outcome (2026-12-09)

Reviewer: Gemini 4 Neon (high), through `agy` in plan mode, given `PLAN.md`, `hic_order.py`, `cap.diff`, `order_kernel.c` and the first `climbs_w1.tsv`. The review is `REVIEW.md`; its line numbers refer to the files as sent, and the sections above have since been corrected.

**Accepted and fixed in this document:**
- The trace-parsing bug in the first `climbs_w1.tsv`: when the greedy climb made no move, the first restart was labelled greedy. The table was rebuilt from a per-climb log written by `climb()` itself. Greedy climbs need at most 1.18 n rounds (not 3.2 n), and restarts are 95% of accepted moves (not 92%).
- The two 17Q015 builds are identical, so summaries count one.
- Candidates are scored from scratch, O(n²) each, not incrementally. A full scan is O(n⁵) for dense groups.
- Restart rounds grow as about n ln n, not linearly. At n = 400 a converged restart could need more than 10 × n.
- Smaller fixes: the `--linkBonus` default, 13Q010's group sizes, the number of genomes, and the 97-round maximum below 20 chains.

**Checked and confirmed:**
- With the prototype, all 81 runs of the five builds (weights 1 and 0.5) give the same orders as 0.3.16. The only differences are move traces, plus one log line where two converged restarts now reach the kept order.
- In the per-climb rerun, orders with the cap lifted to 10⁶ equal the cap-200 orders on all 45 chromosome files.

**Accepted for the next version (not yet done):**
- The stage 2 cap should scale with the number of low-information chains, not with n. In the rerun, 25 of 81 stage 2 climbs had none, and their climb is a single confirming full scan that could be skipped.
- The capped-climb test flags a climb whose move number `cap` happened to land on an optimum. This is harmless, but the comment should say "reached the cap without a confirming round".
- `--minRounds` and `--roundsPerChain` need validating.

**Open, for the decision on restarts:**
- **Remove the restarts.** The reviewer recommends removing random restarts by default (`--starts 0`) and not keeping them under a low cap (option A, which it ranks last).
- **Replace them** with targeted escapes run once at convergence:
  - an inward-telomere uncovering move;
  - the one 3-opt reconnection the block-move neighbourhood lacks (reversing two adjacent blocks in place, `A B̄ C̄ D`), restricted to run boundaries;
  - kicks that force each unhonoured link adjacent;
  - a start from a search without link and telomere bonuses, rescored under the real objective;
  - feeding stage 09's existing `--sharedPairWeight 0.5` order back into a polish climb.
- **A certificate instead of the restart count.** Report the best non-improving move's margin, which the final confirming round can record at no extra cost, plus counts of honoured links and outward telomeres.
- **The cap.** Once restarts go, `max(200, 5 × n)` is enough for greedy climbs, with a guard against long runs of negligible gains.
- **Run time at n = 400.** The real bottleneck there is scoring each candidate from scratch, and delta scoring is the fix. Delta scoring would change the floating-point summation order, so it can't be byte-identical with past results.
- **Acid tests before any of this becomes the default:**
  - the WatsonsChoice g17 local optimum (+11,195), from a build other than trial44, which isn't stored locally;
  - the WatsonsChoice c7 g16 restart win;
  - planted traps on synthetic data;
  - a full HG002 run from scratch.

## Prototype 2: escapes instead of restarts (0.3.18, branch `hic-order-escapes`)

Built from the review's top recommendation, with two changes:
- the double reversal runs at every chain boundary, not only at run boundaries;
- the bonus-free start and the seeded climb from the half-weight cross-check order are left for later.

**What changed in `hic_order.py`:**
- `--starts` defaults to 0.
- Once the first climb converges, escapes are tried, each followed by a new climb, until none improves:
  1. **Telomere move.** A telomeric chain, alone or with its run when it ends one, goes to either scaffold end facing out. The block it strands either stays where it is or goes anywhere, in either orientation. This is O(n) candidates per telomeric chain.
  2. **Double in-place reversal.** `order[:i] + rev(order[i:j]) + rev(order[j:k]) + order[k:]` at every chain boundary, first improvement. It runs in C (`ok_dbl`), about n³/6 candidates.
  3. **Link kicks.** Climbs from the `--kicks` (4) best-scoring orders that honour one link the order doesn't. The order honours it by moving one end's run beside the other end, or the chain alone when it is inside its run.
- **Margin.** The climb's last round records the best candidate's score, so the margin costs nothing. Reversing the whole order is left out (it is the same scaffold), and in stage 1 so are blocks made only of low-information chains (they have no pairs there, so they tie). `ok_scan` returns it; ABI 3.
- **Log line.** One `search:` line per group: the escapes' gain by kind, the margin, links honoured of those present, and telomeric ends facing out. `report.py` summarises it.
- **Seeding.** `--seedOrder FILE` starts the first climb from a given order.
- **Old search.** `--noEscapes` with `--starts 40` gives back the 0.3.17 search.

**Checks:**
- Unit tests pass. They include a planted trap: four chains, links only, one wrongly honoured link. Every single block move ties, the plain climb stays, and the double reversal reaches the three-link order, identically in C and in Python. The kernel/Python identity test now covers the escapes and margins.
- `--starts 40 --noEscapes` gives the same orders and logs (apart from the new line) as 0.3.17 on all 54 chromosome runs: 13Q010, 17Q015, 292 and WatsonsChoice, at weights 1 and 0.5 where shared copies exist.
- The default gives the same orders as 0.3.17 on all 54 runs, in 798 s against 2,306 s. No escape improved any order there, which fits restarts never having won on these builds.
- Kernel and Python are byte-identical on two real 17Q015 chromosomes.

**Margins** (WatsonsChoice, 18 groups):
- 0.4 to 20,044.
- 0.0 in three groups. These are ties a chain with no pairs in its group can make (it was kept for a link or a telomere).

**The two WatsonsChoice cases** (2026-12-09). These come from the archived `agentssembler_workdir` build (2026-12-02), with stage 09 inputs extracted from its tarball; `--minWithin` was 123. 0.3.17 reproduces the stored orders of c7 and c8, including the restart win in g16. Scored under the real objective (stage 1, `--scoreOrders`):

| Group | 0.3.17 (restarts) | 0.3.18 (escapes) | Half-weight search |
|---|---|---|---|
| g15, g18 | same | same | same |
| g17 (61 chains) | −8,039,375.5 | **−8,028,195.6**: +11,179.9, two more links honoured, from a link kick (the climb from it gained 9,872.8 over the first climb) | the 0.3.18 order exactly |
| g16 (39 chains) | **−2,698,380.4** | −2,699,712.4 (−1,332.0) | the 0.3.17 order exactly |

- **g17:** the escapes found the known missed optimum, which three restarts had not.
- **g16:** they didn't. The two final orders differ by an 8-chain block reversed in place, and five of the eight chains are low-information. A plain climb started from 0.3.18's final order doesn't make that reversal, because stage 1 and stage 2 place those chains differently. In 0.3.17 the restart's order was already better in stage 1 (+1,224.5): a different stage 1 basin, which none of the escapes reaches.
- **The half-weight search** found the better order in both groups. Its order, climbed again under the real objective (the review's option E2, possible now with `--seedOrder`), would have covered both cases. That makes E2 the next escape to add.
- **Run time:** c7 took 33 s against 88 s, and c8 109 s against 274 s.

**Not yet tested:**
- HG002 scale: the cost of a double-reversal pass and of the kick climbs at 400 chains, and whether the escapes find anything there.

## Prototype 3: the seeded climb and the stage 2 cap (0.3.19)

**What changed:**
- **`--seedFrom FILE`.** After the escapes, the search also climbs from each group's order in FILE, with escapes, under the real objective, and keeps that order if it scores higher. The `search:` line reports the result.
- **Stage 09 on collapsed builds** now runs the half-weight cross-check first, then the real search with `--seedFrom` set to the cross-check's order, one chromosome at a time. Before, the two ran side by side. The cross-check's `better` verdict should no longer occur.
- **Stage 2's round cap** counts only its low-information chains, and a group without any skips stage 2 (it could move nothing).
- **Smaller fixes from the review:** `--minRounds`, `--roundsPerChain` and `--kicks` are validated, and the capped-climb comment is corrected.

**Checks:**
- Unit tests pass. A new one checks that `--seedFrom` with escapes off reaches the planted trap's three-link order (+40,000), and with escapes on reports "the same order".
- The stage 09 block was run with a stub `hic_order.py`:
  - on a collapsed build, the cross-check runs first and then the main search with `--seedFrom`;
  - on resume, only the missing main search runs;
  - on a non-collapsed build, there is neither.
- **WatsonsChoice `agentssembler_workdir`**, cross-check then seeded main:
  - g16: the seeded climb gains +1,224.5 and reaches the 0.3.17 restart order (the same scaffold, written in the other direction);
  - g17: it keeps the escapes' +11,179.9.

  So both known cases are now covered. c7 and c8 took 56 s and 201 s, against 88 s and 274 s for 0.3.17's search alone.
- **Four past genomes**, 36 chromosome runs at weight 1, with the cross-check first on the two collapsed builds: every group's order is the same scaffold as 0.3.17's, in 760 s in total. On the 22 runs with a cross-check, the seeded climb reached the same order 22 times, or a different order with exactly the same score 14 times. The search keeps its own order on a tie.

**Not yet tested:** HG002 scale.

## Prototype 4: integer scores, and whether delta scoring pays (0.3.20)

**Delta scoring, measured before building it.** A block move changes the pair terms between the block and every other chain, and between the skipped-over segment and the chains outside the moved span. Everything else keeps its memo key and could be reused.
- **Model** (`measure_delta.py`): over every candidate of one full scan, on 160 group-stage runs of five past builds, a full sum makes 1.9-2.0x as many pair lookups as a delta update. The ratio is the same at 5 and at 62 chains, and at pair densities 0.1 to 0.96, so it should hold at HG002's 400.
- **Real climbs:** a counting copy of the kernel, over all 36 weight-1 runs of four past builds (7.4 million candidates), counted 3.14e9 lookups by full sums against 1.45e9 by delta: 2.17x, at most 2.34x on any run. Scans that stop early on small blocks gain a little more, but full confirming scans dominate.
- So delta scoring would at best halve the scoring work, not the 3-10x first guessed. It is not built. (Superseded in 0.3.22: this scored each candidate on its own. Sums shared between candidates give about n / 2.6 times fewer lookups; see IMPROVING.)

**Integer scores.** Each pair term is rounded once to an integer in millionths (`pair_score`), bonuses likewise, and totals are integer sums divided once by 1e6. C and Python then agree in any order of addition, which any later change to how sums are formed (delta scoring included) can rely on. The memo's values stay 8 bytes, as int64.
- **Synthetic inputs** (`order_identity.py synth`, 3 seeds and every setting): orders, logs and `--scoreOrders`/`--orderIn` outputs are the same as 0.3.19. Random-order totals changed by at most 1.4e-5.
- **Past builds** (`order_identity.py shared --scores 0.001`, 81 runs of five builds, including the archived WatsonsChoice build): all 81 order files are byte-identical to 0.3.19. One log differs: WatsonsChoice (archived build) c4 g12 took 10 climb rounds instead of 11, the last move having gained less than the rounding.
- Kernel against Python: `test_order_kernel_identical` passes, as does the whole suite.
