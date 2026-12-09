# External Review: `hic_order.py` Round Cap and Random Restarts

## Executive Summary

1. **The prototype code in [cap.diff](cap.diff) is mechanically sound** (with one minor boundary imprecision in the `capped` test and an unnecessarily loose `n` for stage 2), and **cannot alter any past result where every climb converged under 200 rounds**.
2. **However, [PLAN.md](PLAN.md) contains several material factual errors that affect its sizing and cost conclusions:**
   - **Data-labelling bug in [climbs_w1.tsv](climbs_w1.tsv):** 39 of the 92 `"greedy"` rows (42%) are actually **Restart #1 mislabelled as `greedy`** whenever the greedy climb made 0 moves. The true greedy max on the small genomes is **`1.16 × n`** (not `3.2 × n`), and restarts account for **94.7%** of accepted moves (not 91.7%).
   - **Duplicate build:** `17Q015` is counted twice identically (66/66 rows match).
   - **Wrong algorithmic complexity assumption:** [PLAN.md](PLAN.md#L59) claims candidates are *"scored incrementally"*. They are not—both Python and C recompute `total()` from scratch in $O(n^2)$ per candidate, making a full scan $O(n^3 E) \approx O(n^5)$.
   - **Superlinear restart scaling:** Restart rounds scale as `~1.1–1.2 n ln(n)`, not linear `5n`; at `n = 400`, converged restarts will likely need `~2,800–4,300` rounds (exceeding even `10 × n`).
3. **Top recommendations (ranked by impact):**
   1. **Drop random restarts from the default search (`--starts 0`)**—do not keep them with a low cap (Option A).
   2. **Replace restarts with deterministic structural escapes at convergence (telomere-uncovering + full 3-opt double-reversal + unhonoured-link kick) plus one relaxed-prior homotopy start (`telBonus = linkBonus = 0` → real polish) and reuse of the existing `--sharedPairWeight 0.5` cross-check.** Total added cost: `~1.2–1.5×` one greedy climb at both `n = 50` and `n = 400` (vs `~15–40×` for converged restarts), while directly covering `WatsonsChoice g17` and all structural traps of the block-move neighbourhood.
   3. **Replace `"reached the best order"` with a zero-cost convergence certificate** (second-best block-move gap tracked during the final confirmation round, prior satisfaction counts, blind-run count, and agreement with the relaxed/cross-check start).
   4. **Tighten the round cap to `max(200, 5 × n)` for stage 1 and `max(200, 5 × n_low)` for stage 2** once restarts are dropped, and later address the real `n = 400` runtime bottleneck (non-incremental scoring).

---

## 1. Prototype Correctness & Fact-Check of `PLAN.md`

### 1.1 Code Audit of `cap.diff` vs `hic_order.py`

* **Does the cap act as described for greedy, restart, and stage 2 climbs?**
  Yes, with one minor CLI edge case. In [hic_order.py](hic_order.py#L302-L307):
  * `cap = max(a.minRounds, a.roundsPerChain * n)` ([L305](hic_order.py#L305)), with `n = len(order)` ([L304](hic_order.py#L304)).
  * Greedy calls `climb(order)` ([L340](hic_order.py#L340)) → `kind="greedy"`, `n = len(use)`.
  * Restarts call `climb(t, kind="restart")` ([L347](hic_order.py#L347)) when `len(order) > 2` ([L343](hic_order.py#L343)) → `n = len(use)`.
  * Stage 2 calls `climb(order, only_low=True, kind="stage 2")` ([L354](hic_order.py#L354)) → `n = len(order)` (all ordered chains).
  * Log line ([L356-L357](hic_order.py#L356-L357)) prints only when `capped` is non-empty, in fixed order `greedy, restart, stage 2`.
  * *Minor edge case:* `--minRounds` and `--roundsPerChain` ([L105-L106](hic_order.py#L105-L106)) are not validated to be `>= 1` (or `>= 0`). If both are `<= 0`, the `while` loop ([L306](hic_order.py#L306)) runs 0 times while `improved` remains `True` ([L303](hic_order.py#L303)), incrementing `capped[kind]` even for `n <= 1`.

* **Is `n` right for greedy, restart, and stage 2?**
  * **Greedy and restart:** Yes, `n = len(order) = len(use)` is right. Even though low-information chains contribute zero Hi-C pairs in stage 1 ([L215](hic_order.py#L215)), they still act as physical spacers and can carry links/telomeres, so stage 1 moves them.
  * **Stage 2:** `n = len(order)` is **overly loose**. Stage 2 (`only_low=True`) can only move contiguous blocks made *entirely* of `lowinfo` chains ([hic_order.py L319](hic_order.py#L319), [order_kernel.c L183](order_kernel.c#L183)). On a 400-chain chromosome with 10 low-information chains, `n = 400` grants 4,000 moves (400 moves per movable chain). Using `n_low = sum(c in lowinfo for c, _ in order)` in `cap = max(a.minRounds, a.roundsPerChain * n_low)` (and skipping the stage 2 call altogether when `n_low == 0`) matches the actual degrees of freedom while preserving the 200 floor.

* **Is `if improved:` ([L330](hic_order.py#L330)) the right test for a capped climb?**
  * **Practically acceptable, strictly has a 1-move boundary false positive.**
  * Look at [L306-L307](hic_order.py#L306-L307): a climb that takes $k$ accepted moves needs $k+1$ rounds (the $(k+1)$-th round confirms no move improves and sets `improved = False`).
  * If a climb makes **exactly `cap` accepted moves** and happens to land on a local optimum on move `cap`, the loop terminates at `rounds == cap` with `improved == True` without running round `cap + 1`. Line [L330](hic_order.py#L330) flags it as capped even though no further improving move exists.
  * **Do not** pay an extra $O(n^5)$ confirmation scan just to eliminate this rare boundary case. Instead, make the comment at [L330](hic_order.py#L330) accurate: *"reached the cap without a confirming zero-move round."*
  * Also note a minor terminology mismatch: the docstring ([L26-L27](hic_order.py#L26-L27)) and CLI help ([L105](hic_order.py#L105)) say *"this many accepted moves"*, whereas `rounds` (and `res[g]["it"]` logged at [L690](hic_order.py#L690)) counts **scans** (`accepted_moves + 1` on convergence; `cap` if stopped).

* **Can any past result change where every climb converged under 200 rounds?**
  * **No** (under default `--minRounds 200 --roundsPerChain 10`).
  * `cap = max(200, 10 * n) >= 200` always. Nothing inside `climb()`, `total()`, `ok_scan()`, greedy insertion, or restart RNG seeding (`zlib.crc32(g.encode())`, [L344](hic_order.py#L344)) changed. Any climb that exited under 0.3.16 with `improved == False` and `rounds <= 200` takes the exact same path, exits with `improved == False`, leaves `capped` empty, and prints nothing at [L356-L357](hic_order.py#L356-L357). Orders, LLRs, and stderr logs are guaranteed byte-identical.
  * *(Boundary footnote: a climb that previously stopped at `rounds == 200` with `improved == True` after landing on a local optimum on move 200 did not confirm convergence under 200; for `n > 20`, 0.3.17 runs round 201, producing the same order with `iterations 201` instead of `200`.)*

---

### 1.2 Factual Claims in `PLAN.md` That Are Wrong or Unsupported

| Location | Claim in `PLAN.md` | What the Code / TSV Actually Shows | Severity |
|---|---|---|---|
| [PLAN.md L69](PLAN.md#L69), [L94](PLAN.md#L94), [L107](PLAN.md#L107), [L124](PLAN.md#L124), [L167](PLAN.md#L167); [hic_order.py L28](hic_order.py#L28) | Greedy climbs needed median `0.71 n`, p90 `2.0 n`, max `3.2 n`; HG002 `g01` (`1.24 n`) is *"well inside the measured greedy range of up to 3.2 n"*; restarts are 92% of accepted moves (`13,064 / 14,246`). | **Wrong—trace mislabelling bug in [climbs_w1.tsv](climbs_w1.tsv).** With `--patience 3` ([hic_order.py L343-L350](hic_order.py#L343-L350)), every group with `chains >= 3` runs **at least 3** restarts. Yet **39 of 92 groups** (all with `chains <= 15`) have only 2 `restart` rows (and `13Q010 c10 g26`, `n=3`, has 1). Whenever the greedy climb made **0 moves**, the trace parser labelled Restart #1 as `"greedy"`. Examples: `13Q010 c8 g06` ([L76-L78](climbs_w1.tsv#L76-L78), `n=5`: `greedy=16`, restarts `8, 5` — the alleged `3.2 n` max!); `292 c4 g10` ([L254-L256](climbs_w1.tsv#L254-L256), `n=12`: `greedy=38`, restarts `27, 21`); `17Q015 c3 g11` ([L108-L110](climbs_w1.tsv#L108-L110), `n=15`: `greedy=33`, restarts `32, 45`). Among the 53 groups with 3 restarts (true move-making greedy climbs), greedy is **median `0.43 n`, p90 `0.78 n`, max `1.16 n`** (`292 c6 g17`, [L261](climbs_w1.tsv#L261)). HG002 `g01` (`1.24 n`) is actually the **new observed max**, not well inside `3.2 n`. Reassigning the 429 mislabelled moves raises restarts to **94.7%** (`13,493 / 14,246`) and drops true greedy to **4.3%** (`616`). | **High** |
| [PLAN.md L59](PLAN.md#L59) | *"A round costs up to about n³ candidate orders ... with each candidate scored incrementally."* | **False.** Both Python ([hic_order.py L325](hic_order.py#L325), [L234-L248](hic_order.py#L234-L248)) and the C kernel ([order_kernel.c L197](order_kernel.c#L197), [L131-L160](order_kernel.c#L131-L160)) call `total()` from scratch on every candidate—summing all $O(E) \le O(n^2)$ pairs every time. Only individual `pair_score()` bin evaluations are memoised. Thus a full scan is $O(n^3 E) \approx O(n^5)$, not $O(n^3)$. | **High** |
| [PLAN.md L73](PLAN.md#L73), [L107](PLAN.md#L107), [L122](PLAN.md#L122) | Restarts need *"about 5 n rounds. For g01 that is about 2,000 rounds, which at the measured rate is roughly 100 hours per restart"*; `10 × n` leaves headroom. | **Unsupported / internally flawed.** In [climbs_w1.tsv](climbs_w1.tsv), mean restart `rounds / n` grows superlinearly with `n`: `1.58` (`n=3–10`), `2.81` (`11–20`), `3.39` (`21–35`), `4.51` (`36–45`), `4.84` (`55–62`, max `7.27`). It tracks **`~1.1–1.2 n ln(n)`**, predicting `~2,800–3,000` mean rounds (`~4,300+` tail) at `n = 400`, which would exceed `10 × n`. Conversely, the `100 h` estimate applies the pre-kernel Python *late-stage* rate (`3 min/round`) to all rounds, ignoring cheap `size=1` early rounds and the 4–10× C kernel speedup. (The qualitative conclusion—restarts are unaffordable at `n = 400`—still holds.) | **High** |
| [PLAN.md L46](PLAN.md#L46), [L65](PLAN.md#L65) | *"From `climbs_w1.tsv`: 360 climbs on 5 projects"* | **Double-counted data.** `17Q015_agentssembler_workdir` ([L86-L151](climbs_w1.tsv#L86-L151)) and `17Q015_trial4_workdir` ([L152-L217](climbs_w1.tsv#L152-L217)) are **100% identical across all 66 rows**. That is 4 distinct genomes / 294 unique climbs. | **Medium** |
| [PLAN.md L14](PLAN.md#L14) | *"plus `--linkBonus` (20,000) ... plus `--telBonus` (20,000)"* | **Mismatch with script default.** In [hic_order.py L102](hic_order.py#L102), `--linkBonus` defaults to **`200.0`**, not `20,000` (whereas `--telBonus` at [L110](hic_order.py#L110) defaults to `20000.0`). Stage 09 presumably passes `--linkBonus 20000` externally, which `PLAN.md` should state explicitly. (Also, `--endLinks` help at [L101](hic_order.py#L101) mentions a `weight` column that [L195](hic_order.py#L195) ignores.) | **Medium** |
| [PLAN.md L107](PLAN.md#L107) | *"below 20 chains [the 200 floor] binds, and those climbs need at most about 64 rounds anyway."* | **False.** In [climbs_w1.tsv](climbs_w1.tsv), climbs with `n < 20` needed up to **81 rounds** (`WatsonsChoice c3 g07`, `n=19`, [L316](climbs_w1.tsv#L316)), and `n = 20` needed **97 rounds** (`c3 g05`, [L310](climbs_w1.tsv#L310)). `64` was accidentally copied from the greedy max (which occurred at `n = 55`). | **Low** |
| [PLAN.md L45](PLAN.md#L45), [L26](PLAN.md#L26), [L132](PLAN.md#L132) | `13Q010`: *"up to ~30"* chains per group; *"11 builds, 7 genomes before HG002"*. | `climbs_w1.tsv` has max **`12`** ordered chains for `13Q010` (while `17Q015=34`, `292=56`, `WatsonsChoice=62` match `climbs_w1.tsv` exactly—mixing ordered vs total chains in the same column). The table at [L45-L51](PLAN.md#L45-L51) lists **6** genomes before HG002 (7 including HG002, where restarts were unconverged), not 7 before HG002. | **Low** |
| [PLAN.md L70](PLAN.md#L70) vs [L78](PLAN.md#L78) vs [L105](PLAN.md#L105) | Table says max `400` rounds (17 capped in `climbs_w1.tsv`: 4 on 292, 13 on WatsonsChoice); [L78](PLAN.md#L78) says 9+27 capped and `208–435` rounds plus 1 log change; [L105](PLAN.md#L105) says *"identical orders and logs"*. | [L78](PLAN.md#L78) silently pools `w=1.0` and `w=0.5` runs (`8` chromosome runs), whereas [climbs_w1.tsv](climbs_w1.tsv) is `w=1.0` only. And [L105](PLAN.md#L105) conflicts with [L78](PLAN.md#L78) once the rerun hits that affected group. | **Low** |
| [PLAN.md L92](PLAN.md#L92) | *"Groups that had converged (g07, g11, g16, g18, g26): 1–6 extra rounds, 0 to +119."* | **Unexplained anomaly.** A truly converged group should take 0 moves (+0.0) in a seeded continuation. Likely caused either by `--maxPairs` subsampling order depending on the groups file ([hic_order.py L49-L50](hic_order.py#L49-L50), [L179](hic_order.py#L179), [L186-L187](hic_order.py#L186-L187)) or by seeding stage 1 from post-stage-2 `order.tsv` (pushing low-info chains back out). Should be explained before relying on continuation deltas. | **Low** |

---

## 2. Should Random Restarts Be Kept?

**Recommendation: No. Remove random restarts from the default search (set `--starts 0` by default).** Keep the `--starts` flag only as an opt-in diagnostic tool during transition, and delete it once the replacement below is validated.

### Why they fail as a search
1. **Almost zero return for ~95% of the work:** Across 563 restarts in 187 groups, restarts improved on greedy **twice** (0.36% of restarts; one single 39-chain group in two older builds, by `+881` and `+1,224.5`, ~6% of one link bonus, not reproduced on the current build), while burning **94.7%** of all accepted moves on small genomes (`13,493 / 14,246` after fixing the `climbs_w1.tsv` mislabelling).
2. **Structurally blind to the real traps:** In the one verified major local optimum (`WatsonsChoice g17`, `+11,195`), random restarts **failed**. Because `linkBonus` and `telBonus` (`+20,000` each) act as immediate attractors early in any climb from a random permutation, random starts get pulled into the same hard-constraint basins (or worse ones) after spending thousands of `size=1` moves rebuilding contiguity that greedy insertion already found in $O(n^2)$.
3. **Unaffordable at human scale:** Because restart rounds scale as `~1.1–1.2 n ln(n)` and each full scan costs $O(n^3 E)$, running `>= 3` converged restarts at `n = 400` is completely untenable. Keeping them with a low cap (Option A) is the worst option: it still wastes `600+` rounds per group (more than the greedy climb itself) while producing zero improvements and meaningless diagnostics.

### Why their diagnostic role does not justify keeping them
The `"reached the best order"` count ([hic_order.py L352](hic_order.py#L352)) has three fatal flaws as a stability signal:
1. **It collapses to 0 as `n` grows, even when the chromosome is rock-solid:** `r == canon(order)` tests exact permutation identity across all `n` chains. At `n = 400`, even 5 tiny independent ambiguous flips (`LLR ~ 2`) anywhere on the chromosome give a converged random start a $(1/2)^5 \approx 3\%$ chance of exact identity.
2. **It gives false reassurance on deep traps:** On `WatsonsChoice g17`, restarts failed to expose the `+11,195` missed optimum because they landed in the same basin.
3. **It is redundant with far cheaper, localized signals:** `orientation_llr`, `position_llr` ([L678-L688](hic_order.py#L678-L688)), and `run_llrs()` ([L383-L396](hic_order.py#L383-L396)) already pinpoint *which* chains/runs are ambiguous in $O(n^2)$ `total()` calls—1/200th of a single climb round at `n = 400`.

*Is there any missed reason to keep them?* Only one marginal case: on tiny groups (`n <= 20`), 3 restarts cost milliseconds and exact agreement still works. Even there, the targeted replacement in Section 3 is strictly more informative and does not require a size cliff.

---

## 3. Structural Local Optima and What Should Replace Restarts

### 3.1 What the Block-Move Neighbourhood Structurally Cannot Escape

The objective ([hic_order.py L191-L248](hic_order.py#L191-L248)) is:
$$F(\pi) = \sum_{m < q} \text{ps}(\pi_m, \pi_q, d_{mq}) + \sum_{m=0}^{n-2} B_{\text{link}}(\pi_m, \pi_{m+1}) + B_{\text{tel}}(\pi_0^{\text{left}}) + B_{\text{tel}}(\pi_{n-1}^{\text{right}})$$

One move of `climb()` ($\mathcal{N}_1$, [L316-L329](hic_order.py#L316-L329)) cuts one contiguous block $B$ and reinserts $B$ or $\bar{B}$ anywhere. From the structure of $F$ and $\mathcal{N}_1$, there are **four exact trap classes** that $\mathcal{N}_1$ cannot leave in one step:

1. **Inward-telomere stranding (the exact `WatsonsChoice g17` trap, [PLAN.md L148](PLAN.md#L148)):**
   State `[B, T_inward, R_1, R_2]` where a block `B` sits outside a telomeric chain `T` whose telomere faces *inward*.
   * Moving `B` into `R_1|R_2` leaves `T` at index 0 *still facing inward* (`+0` telBonus; can lose Hi-C).
   * Flipping `T` in place leaves `B` at index 0 (`+0` telBonus; breaks `T`–`R_1` orientation).
   * Reversing `[B, T]` together exposes `T` outward (`+20,000`), *unless* `T` is graph-linked to `R_1` (`-20,000` link loss) or leaving `B` jammed between `T` and `R_1` loses more Hi-C than `20,000`.
   * **Cheapest cover:** For each telomeric chain $t$ (typically 0–4 per group!), place $t$ (or $t$'s linked run) outward-facing at the scaffold end and test reinserting the stranded block $B$ (and $\bar{B}$) at every position. **Cost: $O(n)$ `total()` calls (< 0.01% of one confirmation round).**

2. **Double in-place reversal `A | B | C | D -> A | \bar{B} | \bar{C} | D` (the UNIQUE missing 3-opt move):**
   Splitting a chromosome at 3 breakpoints into `A | B | C | D` allows 8 reconnections. $\mathcal{N}_1$ covers **7 of the 8** (`A B C D`, `A \bar{B} C D`, `A B \bar{C} D`, `A \bar{C} \bar{B} D`, `A C B D`, `A C \bar{B} D`, `A \bar{C} B D`). The **only** missing 3-opt move is reversing two adjacent blocks independently without swapping them (`A \bar{B} \bar{C} D`). When `A`–`\bar{B}`, `\bar{B}`–`\bar{C}` (e.g., an unhonoured link), and `\bar{C}`–`D` are all favourable, flipping either `B` or `C` alone degrades two boundaries and fails.
   * **Cheapest cover:** One post-convergence pass over all $0 \le i < j < k \le n$ (or restricted to run boundaries $r \le n$, never splitting honoured links). Total candidates: $\binom{n+1}{3} \approx n^3/6$—**one-third of a single confirmation round** (and $\binom{r+1}{3}$, often 10–100× smaller, at run boundaries!).

3. **Competing/blocked graph links & telomere-locked exchanges (`2-block` barrier):**
   * *Note on docstring [L29](hic_order.py#L29):* Swapping two outward-facing telomeres `[T_1, M, T_2] -> [\bar{T}_2, M, \bar{T}_1]` is actually equivalent (by reverse-complement) to `[T_1, \bar{M}, T_2]`, which *is* in $\mathcal{N}_1$. True two-block barriers arise when:
     * **(a) Competing links:** False/alternative link `(A, B)` (`+20k`) is currently honoured while true links `(A, C)` and `(B, D)` (`+40k` total) are broken. Moving `C` to `A` or `B` to `D` alone gives net `0` link gain and can be blocked by Hi-C.
     * **(b) Interior non-adjacent block swap (4-opt):** `[T_1, X, M, Y, T_2] -> [T_1, Y, M, X, T_2]`, blocked if moving `X` alone across a long `M` temporarily degrades Hi-C.
   * **Cheapest cover:**
     * For (a): Enumerate **unhonoured links** in `bonus` (usually 0–5 per group), force the link adjacent by moving one run to the other, and re-climb. **Cost: `0` when all links are honoured; `~0.1–0.3 G` when any link is broken.**
     * For (b) + collapsed shared-copy valleys (`WatsonsChoice g17`): **Relaxed-prior homotopy start** (`telBonus = 0, linkBonus = 0` → climb → restore real priors → re-climb) + **reusing Stage 09's existing `--sharedPairWeight 0.5` search** followed by real-objective re-climb. Without `20,000`-point cliffs or collapsed-repeat wells, the smooth Hi-C decay guides the backbone into the right global basin before hard priors snap in.

4. **Shared-copy attraction wells:**
   Where shared copies (`copy` set, [L183](hic_order.py#L183)) dominate local gradients at `w = 1.0`. Covered directly by rescoring and re-climbing from the `--sharedPairWeight 0.5` order (which Stage 09 already computes!).

---

### 3.2 Ranked Evaluation of Replacement Options

Let **`1.0 G`** = cost of one greedy insertion + greedy `climb()` to convergence (`~25–60` rounds at `n = 50`; `~300–500` rounds at `n = 400`).

| Rank | Option | Assurance Against Traps | Cost at `n = 50` | Cost at `n = 400` | Verdict |
|---|---|---|---|---|---|
| **1** | **New: Targeted Post-Convergence Escapes (H) + Relaxed-Prior Start (E1) + Reuse `w=0.5` Cross-Check (E2) + Free Certificate (G)** | **Highest.** Deterministically eliminates Traps 1, 2, 3a; homotopy start (E1) & `w=0.5` (E2) bypass Traps 3b & 4; directly solves `WatsonsChoice g17`; provides a size-invariant stability certificate. | **`~1.2–1.6 G`** (vs `~15–20 G` for 3 restarts) | **`~1.1–1.5 G`** (vs `~15–40+ G` for 3 restarts) | **Top recommendation.** |
| **2** | **Option E alone** (Different objectives from greedy start: no-priors + `w=0.5`, rescored & re-climbed under real objective) | **High** for barrier/shared-copy traps (already solved `g17`); misses rare pure-Hi-C 3-opt double reversals unless paired with H. | `~1.2–2.2 G` | `~1.1–2.1 G` | Great backbone; pair with ultra-cheap H. |
| **3** | **Option G alone** (Free confirmation-round margin + LLRs + prior satisfaction counts) | **Zero search**, **high diagnostic** value. Immediately flags unplaced telomeres (`g17`), broken links, and weak runs. | `~0.00 G` (margin is free inside `ok_scan`; LLRs already computed) | `~0.00 G` | Essential replacement for the restart log line, not a standalone search. |
| **4** | **Option C** (ILS with targeted weak-junction double-bridge 4-opt kicks, 2–3 kicks) | **Moderate–High** if kicks target weak-LLR junctions; **Low** if random k-opt (wastes kicks on strong regions). | `~0.6–1.5 G` | `~0.5–1.5 G` | Good optional add-on if E+H ever misses a trap; overengineered if random. |
| **5** | **Option F** (Homolog-seeded start for diploids) | **Moderate** on diploids only; N/A on haploids/sex chromosomes and found nothing on converged HG002. | `~0.2–0.5 G` | `~0.2–0.5 G` | Optional extra seed only when `--alleleBlocks` is already supplied. |
| **6** | **Option B** (Drop restarts entirely, greedy + G only) | **Low–Moderate.** Fast, matches 186/187 past groups, but leaves `g17`-class telomere traps exposed. | `0.00 G` extra | `0.00 G` extra | Acceptable fallback only if H+E1 were somehow too slow (they aren't). |
| **7** | **Option D** (Enlarge neighbourhood *inside* every `climb()` round) | High per-round, but **overengineered and unaffordable**. General 2-block moves inside `climb()` push scans to $O(n^4 E)\text{–}O(n^5 E)$. | `~5–20 G` | `~50–500 G` | **Reject.** Run structural moves *once at convergence* (H), not inside every round. |
| **8** | **Best-improvement `climb()`** ([PLAN.md L177](PLAN.md#L177)) | Slightly cleaner trajectories, still same $\mathcal{N}_1$ traps. Without incremental scoring, turning every early round into a full $\frac{1}{2} n^3$ scan is **much slower** at `n = 400`. | `~2–4 G` | `~5–20 G` | **Reject** without incremental scoring. (See VND note below.) |
| **9** | **Option A** (Keep restarts with fixed 200 cap) | **Zero** at `n >= 100`; meaningless `reached = 0` diagnostic. | `~10–15 G` | `~1.5–3 G` wasted | **Reject.** Worst of all worlds. |

*(Speed bonus worth noting: inside `climb()` itself, scanning all $O(n^2)$ pure in-place reversals `pos == x, which == 1` right after `size == 1`—before general $O(n^3)$ `size >= 2` transpositions—is a classic Variable Neighbourhood Descent ordering that cuts full-scan rounds substantially at `n = 400`, though it changes scan order relative to 0.3.16.)*

---

### 3.3 Pseudocode for the Top Recommendation (H + E1 + G)

This drops directly into [hic_order.py L332-L358](hic_order.py#L332-L358) (plus a 3-line addition to `ok_scan` for the free second-best margin `margin`):

```python
def flip_seg(seg):
    return [(c, "-" if o == "+" else "+") for c, o in reversed(seg)]

def greedy_insert(use, score_fn):
    order = []
    for c in use:
        best = None
        for pos in range(len(order) + 1):
            for o in "+-":
                t = order[:pos] + [(c, o)] + order[pos:]
                s = score_fn(t)
                if best is None or s > best[0]:
                    best = (s, t)
        order = best[1]
    return order

def escape_pass(cur, order):
    """Run deterministic structural escapes ONCE at a block-move local optimum.
    Returns (improved, best_s, best_order). Total cost: < 0.05 G."""
    n = len(order)
    best_s, best_o = cur, order

    # 1. Telomere-uncovering + flip (covers WatsonsChoice g17): O(n) total() calls
    if tel and n > 2:
        for i, (c, o) in enumerate(order):
            call = tel.get(c, "--")
            if "T" not in call:
                continue
            # Try placing c outward-facing at LEFT end (moving stranded prefix order[:i])
            if i > 0:
                o_out = "+" if call[0] == "T" else "-"
                stranded = order[:i]
                rest = [(c, o_out)] + order[i + 1:]
                for pos in range(1, len(rest) + 1):  # keep c at index 0
                    for sg in (stranded, flip_seg(stranded)):
                        t = rest[:pos] + sg + rest[pos:]
                        s = total(t)
                        if s > best_s + 1e-6:
                            best_s, best_o = s, t
            # Symmetric: RIGHT end (moving stranded suffix order[i+1:])
            if i < n - 1:
                o_out = "+" if call[1] == "T" else "-"
                stranded = order[i + 1:]
                rest = order[:i] + [(c, o_out)]
                for pos in range(0, len(rest)):      # keep c at index -1
                    for sg in (stranded, flip_seg(stranded)):
                        t = rest[:pos] + sg + rest[pos:]
                        s = total(t)
                        if s > best_s + 1e-6:
                            best_s, best_o = s, t

    # 2. Double in-place reversal at run boundaries (completes full 3-opt):
    #    A | B | C | D -> A | rev(B) | rev(C) | D.
    #    Uses split_runs(order) so honoured end-links are never split; C(r+1, 3) <= n^3/6.
    if best_s <= cur + 1e-6:
        runs = split_runs(order)
        r = len(runs)
        if r >= 2:
            # Map run index to chain offset
            off = [0]
            for run in runs:
                off.append(off[-1] + len(run))
            for a_i in range(r - 1):
                for b_i in range(a_i + 1, r):
                    for c_i in range(b_i + 1, r + 1):
                        i, j, k = off[a_i], off[b_i], off[c_i]
                        t = order[:i] + flip_seg(order[i:j]) + flip_seg(order[j:k]) + order[k:]
                        s = total(t)
                        if s > best_s + 1e-6:
                            best_s, best_o = s, t
                            return True, best_s, best_o  # first-improvement -> re-climb

    return (best_s > cur + 1e-6), best_s, best_o

def unhonoured_link_kicks(order):
    """Yield kicked orders that force each currently-broken end-link in `bonus` adjacent."""
    in_ord = {c for c, _ in order}
    honoured = {frozenset(((i, oi), (j, "-" if oj == "+" else "+")))
                for (i, oi), (j, oj) in zip(order, order[1:])}
    runs = split_runs(order)
    for link in bonus:
        if link in honoured:
            continue
        (c1, e1), (c2, e2) = tuple(link)
        if c1 not in in_ord or c2 not in in_ord:
            continue
        # Move c2's run right after c1's run oriented so e1 faces e2
        # (and symmetrically c1's run before c2's run)
        # ... assemble kicked order and yield it (typically 0-3 links per group)

def polish(order, kind):
    """Alternate climb() and deterministic escape_pass() until neither improves."""
    cur, order, rounds, margin = climb(order, kind=kind)
    while True:
        hit, cur2, order2 = escape_pass(cur, order)
        if not hit:
            break
        cur, order, r2, margin = climb(order2, kind=kind)
        rounds += r2
    return cur, order, rounds, margin

# --- Stage 1 replacement ---
# Start 1: Standard greedy start + polish (real objective)
order0 = greedy_insert(use, total)
cur, order, it, margin = polish(order0, kind="greedy")
starts_agree = 0; starts_run = 0

# Start 2 (Option E1): Relaxed-prior homotopy start (Hi-C only -> real polish)
# Only needed when group actually has links or telomeres and n > 2
if len(order) > 2 and (has_links_in_group or has_tel_in_group):
    starts_run += 1
    order_hic = greedy_insert(use, hic_stage1)            # linkBonus=0, telBonus=0
    _, order_hic, _, _ = climb_hic_only(order_hic)        # smooth landscape, no 20k cliffs
    s_alt, t_alt, _, m_alt = polish(order_hic, kind="homotopy")
    if canon(t_alt) == canon(order):
        starts_agree += 1
    elif s_alt > cur + 1e-6:
        cur, order, margin = s_alt, t_alt, m_alt
        starts_agree = 0  # new winner

# Start 3 (optional): Unhonoured-link kicks (0 cost when all links are already honoured)
for kicked in unhonoured_link_kicks(order):
    s_k, t_k, _, m_k = polish(kicked, kind="link_kick")
    if s_k > cur + 1e-6:
        cur, order, margin = s_k, t_k, m_k

# Optional external seed (--seedOrder): feed Stage 09's w=0.5 cross-check order into polish()!
# Certificate log line (replaces "restarts ... reached the best order"):
# # gNN: polish_starts=1 agree=1 min_move_gap=412.3 tel=2/2 links=14/14 blind_runs=0
```

**Why this combination is so strong:**
* In `ok_scan()` ([order_kernel.c L199](order_kernel.c#L199)), tracking `if (s > best_non_imp) best_non_imp = s;` during a zero-move round gives `margin = cur - best_non_imp` (the **exact local-optimum margin over the entire block-move neighbourhood**) for **zero extra runtime**.
* Logging `tel=placed/present` and `links=honoured/present` would have immediately flagged `WatsonsChoice g17` (`tel=1/2` or `0/1`) even if it had somehow survived `escape_pass()`.
* Adding `--seedOrder` lets Stage 09 pass its already-computed `w=0.5` cross-check order into a single `polish()` pass (`~0.1–0.3 G`) so the real search directly inherits any global basin escape found at `w=0.5`.

---

## 4. Is `max(200, 10 × n)` the Right Control?

**No—not as the long-term control, though a deterministic rounds cap with lower multipliers is the right immediate safety valve.**

### What is wrong with `max(200, 10 × n)`
1. **It does not bound runtime across `n`:** Because `total_()` is $O(n^2)$ per candidate and a full scan is $O(n^3 E) \approx O(n^5)$, a linear cap `10 × n` allows **$O(n^6)$** work. At `n = 40`, `400` rounds takes milliseconds; at `n = 400`, `4,000` rounds would take days (hitting HPC wall-time limits long before the cap).
2. **`10 × n` is sized for random restarts, not greedy climbs:** Once restarts are dropped and the `climbs_w1.tsv` mislabelling bug is fixed, true greedy climbs never exceeded `1.16 × n` on small genomes or `1.24 × n` on HG002 (`n = 402`). `10 × n` is **8× larger** than any real greedy need.
3. **Stage 2 should scale with `n_low`, not `n`.**

### Comparing alternative controls
* **Wall-time budget:** **Do not use inside `climb()`.** It breaks determinism across cluster nodes, CPU loads, and C vs Python runs.
* **Candidate-evaluation budget:** Note that the C/Python mismatch cited in [PLAN.md L188](PLAN.md#L188) is actually **trivial to fix**—adding the exact 1-line adjacent-swap skip from [order_kernel.c L189](order_kernel.c#L189) to [hic_order.py L324](hic_order.py#L324) makes Python and C evaluate the exact same candidates (and speeds up Python ~30%). However, a fixed evaluation budget does not scale across `n` because a single confirmation scan grows as $\frac{1}{2} n^3$; you would have to express it as a multiple of full-scan equivalents (`K × n³ / 2`), which adds complexity for little gain once random restarts are gone.

### Recommended control (two parts)
1. **Immediate (deterministic, simple):**
   * Keep a **rounds cap**, lowered to **`max(200, 5 × n)`** for stage 1 climbs (still `4×` headroom over HG002's `1.24 × n` max) and **`max(200, 5 × n_low)`** for stage 2 (skipping stage 2 if `n_low == 0`).
   * Add a **late-stage diminishing-returns guard** to stop the exact failure mode [PLAN.md L59](PLAN.md#L59) worries about (hours spent chasing `1e-5` noise): once `rounds >= max(200, 2 * n)`, stop if the last 20 accepted moves collectively improved `cur` by `< 1.0` log-likelihood (remember `blindLLR = 20.0`, [L126](hic_order.py#L126)), and log that distinct stop reason along with the last move's `delta`. Because it only triggers past `max(200, 2 * n)`, it cannot alter any past converged run.
   * When `capped` fires ([L356](hic_order.py#L356)), also log `last_delta` so an operator immediately knows whether a capped climb was still making major structural progress or grinding on noise.
2. **Root-cause fix (next engineering step, separate PR):**
   * The real reason `n = 400` hurts is **not** `500` rounds—it is `order_kernel.c` recomputing $O(n^2)$ `total_()` from scratch on every candidate purely to preserve IEEE-754 scalar addition order ([order_kernel.c L8](order_kernel.c#L8)). In any block move `A B M C -> A M B C`, all pairs inside `A`, `B`, `M`, `C`, and between `A` and `C` have **unchanged** separations and orientations. Using **delta scoring** (e.g., with `int64_t` fixed-point scaled pair scores so addition is strictly associative and bit-reproducible!) would cut `n = 400` full-scan cost by an order of magnitude or more.

---

## 5. Validation Required Before Making This the Default

Ranked in execution order:

1. **Fix the trace analysis first (blocker for trusting any sizing claim):**
   * Re-generate [climbs_w1.tsv](climbs_w1.tsv) with `kind` emitted explicitly by `climb()` (recording 0-move climbs too) and deduplicate `17Q015`. Confirm the true greedy `rounds / n` distribution before citing numbers in `hic_order.py` docstrings ([L27-L28](hic_order.py#L27-L28)).
2. **Acid tests on the two known historical edge cases:**
   * **`WatsonsChoice g17`:** Verify that `greedy + escape_pass` (and/or the relaxed-prior homotopy start) directly recovers the `+11,195` order *without* relying on manual cross-check intervention.
   * **`WatsonsChoice c7 g16` (the two older builds where a restart won by `+881` and `+1,224.5`):** Check whether the replacement search matches or beats the old restart winner; if not, inspect *why* (which trap class it belonged to) before finalizing `--starts 0`.
3. **Full 81-run small-genome regression (`13Q010`, `17Q015`, `292`, `WatsonsChoice` at `w=1.0` and `w=0.5`):**
   * Verify every order is either byte-identical to 0.3.16 or strictly higher-scoring under the real objective, and verify C-kernel vs `--noKernel` bit-identity on all modified paths (including `margin` and any C-accelerated double-reversal scan).
4. **Full 46-group HG002 end-to-end benchmark (with the 0.3.16 C kernel, `--memoGB 4.0`):**
   * Cancel/deprioritize the queued `n = 84–95` random-restart HPC job if you drop restarts; spend that compute running the proposed replacement on **all 46 HG002 groups from scratch**.
   * Require: (a) **0 capped climbs** across all 46 groups; (b) total wall time and peak RSS within budget (check `KLOG` `NROT` memo rotations); (c) every group's objective ≥ the diagnostic converged continuation; (d) diploid homolog collinearity matches or improves on the `135` / `93` far-apart junctions; (e) resolve the unexplained `1–6` extra rounds (`0` to `+119`) seen in `g07, g11, g16, g18, g26` ([PLAN.md L92](PLAN.md#L92)).
5. **Planted synthetic trap tests (at `n = 40` and `n = 250`):**
   * Take real Hi-C matrices and plant (i) a block stranded outside an inward telomere, (ii) a double in-place reversal `A \bar{B} \bar{C} D`, and (iii) a competing false graph link. Verify plain greedy gets trapped while the replacement escapes every time.
6. **Edge-case unit tests & `D09` log-format check:**
   * Unit test `n = 0, 1, 2, 3`, `n_low = 0`, `n_low = n`, invalid `--minRounds <= 0` / `--roundsPerChain < 0`, and the `accepted_moves == cap` boundary.
   * Audit `D09` and any Stage 09 log scrapers for references to `"restarts ... reached the best order"` ([hic_order.py L352](hic_order.py#L352)) before switching to the new certificate log line.
