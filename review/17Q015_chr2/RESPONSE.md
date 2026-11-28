# Independent Critical Review: Homolog-Guided Ordering at Hi-C-Blind Junctions (`17Q015` chr2)

## Overall Verdict on Option (c)

**Conditionally sound in principle, but broken in three load-bearing details as specified in [REVIEW.md](REVIEW.md#L306-L335).**

The core idea—gating homolog-guided moves on local junction blindness, then letting the moved block's own measured Hi-C pairs veto using a scale-free profile test—solves the right problem and empirically separates `chr2_h1`/`chr2_h2` from `chain0031`-like inversions on 17Q015. However, **three specific parts of the current design will fail or backfire if built as written**:

1. **The "may only break or *create* blind junctions" gate blocks the `chr2_h1` fix itself** (`chain0185-|chain0260+` has expected cross `9.64 >= 5` and **15 observed cross pairs**, contradicting the `0–1` reported in [REVIEW.md](REVIEW.md#L94)).
2. **Literal 1D binning along the fixed run gives LLR = `0.0` for flipping `chain0031` (and every other single-chain run)**—losing the exact protection option (c) was invented to keep. You need a **2D `(moved, fixed)` conditional likelihood** with **one free scale per moved run across all fixed runs** (algebraically just `hic_order`'s own pair score minus $K \log(W_1/W_0)$).
3. **Omitting a background term creates a push-away ("anti-compaction") bias**, while **fitting a free background per pair absorbs real signal** (wiping out real vetoes). Calibrating a **fixed empirical background** from the sample's own inter-chromosomal pairs resolves both.

Before adopting stage 3, turn on `--decayNorm` (safe: 15/18 groups unchanged on 17Q015), fix the local blindness gate, and adopt the unified 2D + fixed-empirical-background formulation below.

---

## Numbered Findings (Most Important First)

### 1. [Disagree] Requiring *created* junctions to be blind blocks `chr2_h1` and is logically backwards (numerical error in `REVIEW.md` 2.3)

- **What I ran:** Computed `junction_power`-style ±500 kb window counts (both unrestricted and restricted to adjacent runs) on the proposed homolog orders in [tables/uncapped_stage3/c4.order.tsv](tables/uncapped_stage3/c4.order.tsv) using measured pairs in `/home/stewarz2/research/genomes/17Q015/agentssembler_workdir/12_shared/pairs.tsv.gz`.
- **Verified:**
  - On `g12` (`chr2_h1`), the proposed created junction **`chain0185-|chain0260+`** (C → B) has `self_left = 122`, `self_right = 2108`, **`cross = 15`**, `ratio = 0.030` (above the graph-linked median `0.019`), and **`expected = 0.019 * sqrt(122 * 2108) = 9.64`** (both unrestricted and run-restricted).
  - The other created junctions are blind (`g12 chain0118+|chain0202+`: `1, 0, 0`, exp `0.00`; `g16 chain0250-|chain0241-`: `0, 0, 0`; `g16 chain0122+|chain0168-`: `459, 4, 0`, exp `0.81`; `g16 chain0093-|chain0171-`: `0, 0, 0` run-restricted).
  - Why [REVIEW.md](REVIEW.md#L94) ("0–1 for the proposed ones") missed this: the immediate end chains (`chain0185`, `chain0253`, `chain0260`) have ~0 pairs, but `chain0231.g12` (312 kb left of the gap) and `chain0083.g12` (119 kb right of the gap) sit 431 kb apart inside the ±500 kb window and share 19 measured pairs (15 within ±500 kb; visible in [tables/dump_g12.tsv](tables/dump_g12.tsv#L62)).
- **Reasoning:** Under Section 4.1 as stated ([REVIEW.md](REVIEW.md#L310): *"the move may only break or create junctions that are blind"*), `g12` is rejected by its own created junction (`9.64 >= 5`). Worse, the symmetry between broken and created junctions is wrong:
  - A **broken** junction must be blind (Hi-C could not confirm the current adjacency).
  - A **created** junction should **not** have to be blind: if it is non-blind and *has* crossing pairs (`15` vs `9.64`), Hi-C is **confirming** the move. Only a non-blind created junction with *absent* crossing pairs (e.g., `expected >= 5` and `cross == 0`, or a one-sided Poisson tail rejection) should veto the move.

### 2. [Disagree] 1D binning along the fixed run gives zero protection for `chain0031`; a unified 2D conditional likelihood with one scale per moved run is both simpler and strictly stronger

- **Mathematical identity (verified algebraically):** For any binned matrix $k_{ab}$ with total $K = \sum_{a,b} k_{ab}$ and expected shape $w_{ab}(\theta) = \text{cov}(a)\,\text{cov}(b)\,\tilde{f}(d_{ab}(\theta))$, maximizing the Poisson log-likelihood $\sum_{a,b}[k_{ab}\log(\alpha w_{ab}) - \alpha w_{ab}]$ over a free scale $\alpha > 0$ gives $\hat{\alpha}(\theta) = K / W(\theta)$ where $W(\theta) = \sum_{a,b} w_{ab}(\theta)$, and reduces identically to a multinomial conditional log-likelihood:
  $$\Delta\ell_{\text{shape}}(\theta_1 \text{ vs } \theta_0) = \sum_{a,b} k_{ab}\log\frac{\tilde{f}(d_{ab}(\theta_1))}{\tilde{f}(d_{ab}(\theta_0))} - K\log\frac{W(\theta_1)}{W(\theta_0)}$$
  This is `hic_order`'s own pair score (using `--decayNorm` + background) minus a single normalization term $K \log(W_1/W_0)$ that removes compaction bias.
- **What I ran:** Evaluated 1D (`moved` collapsed to 1 bin, 2 Mb bins on `fixed`), 2D per-chain-pair, 2D per-run-pair (`2Dr`), and 2D with **one** free scale per moved run across all fixed runs (`2Dg`) on `g12`, `g16`, `g14` (`chain0031`), and all 32 informative runs ≥ 500 kb across 17Q015 (simulated in-place inversions and opposite-end moves), using measured pairs and `decayNorm` with marginal coverage (`marg_cov`).
- **Verified (`proposed - current`; positive favours move, negative vetoes):**

  | Case | `n` (M↔F) | `pairOnly` (`decayNorm`) | `1D_chain` (no bg) | `2Dr` (no bg) | `2Dr` (emp bg) | `2Dr` (free bg) | `2Dg` (emp bg, 1 scale/run) |
  |---|---:|---:|---:|---:|---:|---:|---:|
  | `g12` homolog (`M = C`) | 223 | +172.3 | +43.2 | +54.3 | +53.7 | +28.7 | **+46.5** |
  | `g12` homolog (`M = X S0 A B`) | 1557 | −418.9 | +25.1 | +97.2 | +90.6 | +23.6 | **+100.5** |
  | `g16` homolog (`M = A + D C B`) | 982 | −184.4 | +34.4 | +41.4 | +36.2 *(+66.7 w/ M–M)* | +0.3 | **+36.2** *(+66.7 w/ M–M)* |
  | `g16` flip `D C B` only | 835 | −61.0 | +32.5 | +70.4 | +64.0 | +10.4 | **+160.3** |
  | `g16` flip `A` only | 469 | −0.7 | +0.5 | +1.8 | +1.8 | +0.2 | **+1.6** |
  | `g14` **flip `chain0031` [SV]** | 1269 | −173.2 | **0.0** | −204.6 | −193.0 | −177.3 | **−208.7** |
  | `g14` **swap `chain0031↔0040` [SV]** | 1269 | −205.3 | −83.8 | −107.8 | −124.6 | −99.2 | **−154.7** |
  | `g14` **move `chain0031` to start [SV]** | 1269 | −1212.2 | −203.0 | −273.3 | −317.6 | −237.5 | **−597.7** |

- **Reasoning:**
  1. **1D binning fails on every single-chain inversion:** Flipping `chain0031` in place leaves its center-to-`chain0013` distances unchanged, so `1D_chain` scores **`0.0`** on `chain0031`, `chain0033`, `chain0044`, `chain0037`, `chain0021`, `chain0011`, and `chain0015`. Section 4.3 mentions a second ad-hoc check for "a moved run's own interior pairs"; **2D binning `(bin_moved, bin_fixed)` unifies both into one statistic** (or exact pair coordinates for the first term and binned $W(\theta)$ for the second).
  2. **One scale per moved run (`2Dg`) beats one scale per partner pair (`2Dr`):** Giving each `(moved_run, fixed_run)` its own $\alpha_{M,F}$ discards the contact *ratio* between different fixed runs (e.g., 500 pairs to `F1` vs 5 pairs to `F2`). Across the 32 simulated moves genome-wide, switching from `2Dr` to `2Dg` boosts translocation veto strength by 2×–25× while keeping `g12`/`g16` cleanly positive: e.g., `g14 chain0156` (0.50 Mb, `n=48`) jumps from −6.8 (`2Dr_e`) to **−73.3** (`2Dg_e`); `g12 C` moved to the wrong end jumps from −5.8 to **−144.8**; `g14 chain0048` from −144.4 to **−787.3**.
  3. **Bonus verification on `g06` run 6:** On `g06` (`chain0068+ chain0056+`, where a telomere on `chain0056+` confirms orientation), pair-only `decayNorm` still tries to flip it backwards by `+178.3` (compaction bias from richer `chain0056`), while `2Dr_e` reverses the sign to **−65.9**, agreeing with the telomere.

### 3. [Concern] Omitting a background term introduces push-away bias; fitting a *free* background absorbs real signal; use a *fixed* empirical background instead

- **What I ran:** Calibrated the global inter-chromosomal background rate from all 355,968 inter-chromosomal measured pairs among non-shared chains ($B_{\text{emp}} = 3.935 \times 10^{-8}$ pairs per `marg_a * marg_b`), calibrated the cis scale from `chain0007` internal pairs ($C_{\text{emp}} = 1.476 \times 10^{10}$), and ran 300-replicate multinomial power simulations along `chain0007` for `1.6 Mb vs 4.9 Mb` (as well as subsampling the real 816 `chain0031↔chain0013` pairs).
- **Verified:**
  - In this dataset, pure inter-chromosomal background is **1.5%** of expected cis contact at 1 Mb, **5.2%** at 5 Mb, **10.3%** at 10 Mb, **23.0%** at 20 Mb, and **31.9%** at 25 Mb.
  - **Without background (`none`), any real background floor biases the shape test toward pushing blocks *farther away*:** When the near placement (`1.6 Mb`) is actually **true** (a real SV!) under realistic 1× inter-chromosomal background, at `n = 364` the no-background test has median LLR(true − alt) = **`+0.50`**, only **13%** power at LLR > 5 (**1%** at > 10), and picks the **wrong** (4.9 Mb) placement **43%** of the time.
  - **With a *free* per-pair background (`free`), the background parameter absorbs real signal:**
    - On the same `1.6 vs 4.9 Mb` simulation (`n = 364`), power at > 5 is only **17%** (`free`) vs **57%** (`emp`). When `4.9 Mb` is true, power at > 5 collapses from **66%** (`emp`) to **2%** (`free`).
    - On real data, `free` flips `chain0083.g16` (`n = 387`) from `+28.40` (`emp`) to **`−2.99`** (`free`), and **completely erases** the real inversion veto on `g18` run 3 (`chain0096.g18`, 2.11 Mb, `n = 565`): `2Dr_emp = −20.0` → `2Dr_free = +0.1`.
  - **With a *fixed* empirical background (`emp`, zero extra free parameters per pair):** $\tilde{f}(d) = p_{\text{norm}}(d) + B_{\text{emp}}/C_{\text{emp}}$ raises `1.6 vs 4.9 Mb` power 4.4× (13% → 57% at > 5, median `+0.50` → `+5.60`) without absorbing real orientation signal (`chain0031` subsampling at `n=50`: 84% > 5, 49% > 10; at `n=100`: 100% > 5, 94% > 10).
  - **Coverage denominator caveat:** Along `chain0007`, `inter_chr_cov / self_cov` has CV = `0.408` vs `0.342` for `marg_cov` and `0.295` for `sqrt(self_cov)`. Within-chain `self_cov` scales roughly quadratically in local mappability/uniqueness ($m^2$), whereas external contacts scale linearly ($m^1$). Using `marg_cov` (or `sqrt(self_cov)`, recalibrating `B_emp` accordingly) is cleaner than `self_cov`, and for **shared chains** in `12_shared/pairs.tsv.gz`, `make_shared_copies.py` drops inter-chromosomal pairs while keeping 2× within-chain reads on each copy—distorting relative weights inside mixed runs like `g16` `D C B` unless shared chains' coverage is halved (or computed pre-split from `12_broken/pairs.tsv.gz`).

### 4. [Disagree] The local blindness test has three flaws: it ignores observed `cross` pairs, bleeds across unlinked gaps, and `q10` reverses conservatism

- **What I ran:** Audited [tables/junction_power.tsv](tables/junction_power.tsv) and [diag/junction_power.py](diag/junction_power.py), and recomputed `self_L`, `self_R`, `cross` restricting pairs to the two adjacent runs only.
- **Verified:**
  1. **Ignoring observed `cross` calls visibly supported junctions "blind":** On `g14` (`chr7`), [REVIEW.md](REVIEW.md#L231) notes that `chain0040-|chain0031-` is blind (`exp = 4.43, cross = 0`), but misses that `chain0031`'s *other* junction, **`chain0031-|chain0013+`**, is **also** called blind (`self_L = 117, self_R = 487, exp = 4.54 < 5`) **even though it has `cross = 10`** (ratio `0.042`, > 2× the graph-linked median).
  2. **Switching median (`0.019`) to `q10` (`0.0088`) makes the gate *less* conservative, not more:** Because `0.0088 * sqrt(self_L * self_R)` is 2.15× *smaller*, **more** junctions fall `< 5` and are declared blind—jumping from `33/47` to **`38/47`**, and falsely declaring `g12 chain0015+|chain0024-` (**54** cross pairs, `exp_q10 = 3.79`), `g01 chain0020+|chain0076-` (**19** cross pairs, `exp_q10 = 2.64`), and `g15 chain0044-|chain0064+` (**6** cross pairs, `exp_q10 = 4.83`) blind.
  3. **500 kb window bleeding across unlinked gaps:** [diag/junction_power.py](diag/junction_power.py#L30-L34) counts any pair in `[j−500kb, j)` and `[j, j+500kb)` across scaffold coordinates, even across another Hi-C gap. On 17Q015, this flips `g14 chain0235-|chain0164-` from blind (`0, 0` in adjacent runs) to non-blind (`self_R = 239, cross = 3, exp = 5.96`), and inflates `g16 chain0168+|chain0171-` `self_R` from `0` to `1703` (bleeding across the 202 kb unlinked `chain0171` into `chain0089.g16`). Restricting windows to the two adjacent runs fixes this cleanly (while legitimately keeping informative chains *graph-linked* inside the same run, as at `chain0185-|chain0260+`).
  4. **What conservative actually looks like:** Use a **high** quantile (e.g., `q90 = 0.063`, or a lower threshold like `exp_med < 2`) **AND** require low observed `cross` (e.g., `cross <= 1`). Verified on 17Q015: under `q90 * sqrt(self_L * self_R) < 5` (run-restricted) AND `cross <= 1`, **all 6 broken `chr2` junctions still qualify as blind** (`g12`: `2.90, 0.00`; `g16`: `0.00, 0.00, 0.00, 0.00`, all `cross = 0`), while **both** `chain0031` junctions on `chr7` are rejected as non-blind (`14.7` and `15.1`, plus `cross = 10`).

### 5. [Concern] Non-monotonic 3D chromatin structure and shared-chain pair mixing create real failure modes for a shape-only veto

- **What I ran:** Inspected 2D contact profiles on the genome-wide runs that behaved unexpectedly in our 32-run SV simulation (`g06 r5/r6`, `g18 r5`, `g12 r3`/`chain0041`) and extracted pre-copy pair counts from `/home/stewarz2/research/genomes/17Q015/agentssembler_workdir/12_broken/pairs.tsv.gz`.
- **Verified:**
  - **3D compartments / non-monotonic humps:** On `g06` (`chr4_h1`), `chain0056` (`r6`, 1,251 pairs with `r5`) peaks at `norm = 171.1` at bin 15 (0–2 Mb), dips to `16.4` at bin 13 (4–6 Mb), and **rises back to `81.9`** at bin 10 (10–12 Mb). Because of that bimodal hump, separating `r5` and `r6` by 5.5 Mb of low-info chains loses `−1,224` in pair-only score yet scores **`+7.5` (no veto!)** under `2Dr_emp` and `2Dg_emp`.
  - **Telomere / Rabl clustering:** On `g18` (`chr7_h2`), `chain0038` (3.31 Mb, telomere `-T` with 2,842 repeats confirming orientation) has *higher* coverage-normalized contacts to the rest of `g18` in its telomeric half (`483, 556, 532` per 10k `marg_cov`) than in its interior half (`386, 332, 389, 335`). Both `pair_only` (`+61.3`) and `2Dr_emp` (`+20.4`) favour flipping `chain0038` backwards; only the telomere bonus stops it.
  - **`chain0041` anomaly on `g12`:** `chain0041` (`X+S0`, 2.90 Mb, h1-only) has **841** trans-homolog pairs with `chain0007` (h2, peaking sharply at bins 8–11 of `chain0007`, 670 pairs)—more than its 658 cis pairs with `chain0024`—and its `chain0024` profile is flat/rising away from `D` (`b0/b4 = 0.99`). Consequently, flipping `g12` run 3 (`X S0 A B`) scores **`+103.9`** on `2Dr_emp` (no veto).
  - **Shared-chain trans-homolog mixing:** `/home/stewarz2/github/agentssembler/scripts/make_shared_copies.py` (lines 117–122) routes every pair between a collapsed chain (like `chain0083`) and a haplotype-specific chain (`chain0007`) onto that haplotype's copy, mixing cis (`h2↔h2`) and trans-homolog (`h1↔h2`) contacts. If a real haplotype-specific SV occurs in a region dominated by shared chains, the homolog's 3D contacts leak directly into the shape veto.
- **Inferred:** A shape-only veto is strong for clean monotonic orientation/transposition signals (`chain0031`, `chain0033`, `chain0044`, `chain0037`), but can both **miss** moderate distance shifts across bimodal 3D profiles and **falsely veto** legitimate fixes at regions with Rabl/compartment folding.

### 6. [Concern] Concrete code bugs in `hic_order.stage3.patch` and numerical discrepancies in `REVIEW.md`

- **Verified discrepancies in `REVIEW.md`:**
  1. **[REVIEW.md](REVIEW.md#L104) & [L153](REVIEW.md#L153) (`min` vs `max`):** Prose says *"both values under 20"* flags **39 of 65 runs, 215 Mb**. In fact, [hic_order.stage3.patch](hic_order.stage3.patch#L84) uses `min(x) < a.blindLLR` (**either** value under 20, matching the `--blindLLR` help text on [L14](hic_order.stage3.patch#L14)), which gives **39/65 (214.7 Mb)**. Requiring **both** (`max < 20`) gives **34/65 (145.5 Mb)**—excluding the 5 large runs whose position LLR went negative (`g06 r5`, `g16 r3`, `g16 r5`, `g05 r1`, `g14 r4`, totaling 69.2 Mb).
  2. **[REVIEW.md](REVIEW.md#L94):** *"0–1 for the proposed ones"* is wrong for `g12` `chain0185-|chain0260+` (**15** measured cross pairs in ±500 kb; Finding 1).
  3. **[REVIEW.md](REVIEW.md#L217):** `q90` of `cross/sqrt(self_L*self_R)` over the 63 graph-linked junctions with `self >= 100` is **`0.063`** (`0.06328` linear quantile; `0.058` looks like nearest-lower index `sorted[56]`).
  4. **Cause of all 14 negative-LLR runs ([REVIEW.md](REVIEW.md#L155-L157), left uninvestigated):** Verified every one in `tables/report_only/*.runs.tsv`:
     - **Stage-2 low-info spacers invisible to `hic()`** ([hic_order.stage3.patch](hic_order.stage3.patch#L45) sets `stage2[0] = False` while leaving Stage-2 low-info chains in the coordinate array, so jumping over a 0-pair spacer pulls flanking informative runs closer): accounts for `g16` r3/r4/r5 (`−59.7, −84.7, −84.7`, spacer `chain0171`), `g05` r1/r2 (`−422.5`, spacer `chain0158..0197`), `g14` r3/r4/r5 (`−34.0, −334.6, −727.5`, spacers `chain0164`, `chain0040`), and `g18` r2 (`−7.5`, low-info `chain0246` inside a 2-chain run).
     - **Telomere bonus overriding compaction bias or 3D folding:** `g06` r5/r6 (`−263.2`, telomere `chain0056+`), `g15` r4 (`−37.1`, telomere `chain0064+`), `g18` r5 (`−80.9`, telomere `chain0038+`), `g14` r1 (`−0.3`, telomere `chain0039+`).
- **Verified code bugs in [hic_order.stage3.patch](hic_order.stage3.patch):**
  - **Per-step cap drift ([L161, L164](hic_order.stage3.patch#L161-L164)):** `hc` is overwritten on every iteration, so `--blindLLR` (or any veto threshold) caps each step instead of cumulative loss relative to `hic0`.
  - **Single-segment greedy trap ([L147–L163](hic_order.stage3.patch#L147-L163)):** Requiring strict gain `ht <= hcur` per single segment move gets stuck when two adjacent inverted runs are both isolated from an anchor and need a 2-step flip (on `g16` it only escaped because Stage-2 `chain0171` happened to anchor `r3`'s flip first).
  - **`lift()` only reads the single terminal chain ([L106–L129](hic_order.stage3.patch#L106-L129)):** If a run ends with a short (< 300 kb) unaligned or repeat chain, `lift()` returns `{}` instead of walking up to `--homWindow` bp into the run.
  - **Ploidy ≥ 3 disagreement is unimplemented ([L136](hic_order.stage3.patch#L136)):** `support()` only counts agreeing homologs (`n += 1`); it never checks whether another homolog actively contradicts the join.

### 7. [Agree] Turn on `--decayNorm` now; a full count model fixes compaction bias but still does *not* make homolog-guided ordering unnecessary

- **What I ran:**
  1. Ran unmodified `/home/stewarz2/github/agentssembler/scripts/hic_order.py` with `--decayNorm` on all 9 chromosomes (`c0..c8`, outputs written only to scratch) and diffed all 18 groups against live orders.
  2. Exhaustively scored all 48 telomere-respecting run orders of `g12` and all 8 informative-run arrangements of `g16` under `live_pair`, `decayNorm_pair`, and a calibrated 1 Mb-binned **full Poisson count model** ($\mu_{ab} = C_{\text{emp}} m_a m_b p_{\text{norm}}(d_{ab}) + B_{\text{emp}} m_a m_b$, both raw `marg_cov` and with shared chains halved).
- **Verified:**
  - **`--decayNorm` across all 18 groups:** **15 of 18 groups are 100% identical** to live. Only 3 groups change, all at Hi-C-blind junctions: `g04` flips low-info satellite `chain0035` (live orientation LLR 1.9); `g12` flips `C` in place (still wrong: `C` stays outside `X S0 A B`); `g16` swaps `A` and `D C B` (still wrong and inverted).
  - **Exhaustive count model on `g12` and `g16`:**
    - `g12`: `homolog − live` flips from **`−635.3`** (live) and **`−308.6`** (`decayNorm`) to **`+132.9`** (`count_model` raw, homolog #2 behind `XS0AB- | C-` by `−10.9`) and **`+15.7`** (`count_model` with shared/2, homolog **#1** by `+12.1`).
    - `g16`: `homolog − live` flips from **`−167.2`** (live) and **`−61.7`** (`decayNorm`) to **`+219.8`** (`count_model` raw, homolog **#1**, but `A` flipped is only **`−1.9`** behind) and **`+104.4`** (`count_model` with shared/2, where wrong `DCB-+ | A-+` still beats homolog by `+64.0`).
- **Reasoning:** Fixing the likelihood model stops Hi-C from *actively penalizing* the right chr2 order (removing compaction bias), which is huge—but where Hi-C genuinely has no orientation/order power (`A` on `g16` differs by `0.6–1.9` LLR under every model; `g12`/`g16` top ranks still wobble with 2× shared-chain scaling and `chain0041` 3D anomalies), **homolog graph joins are still needed to break blind ties.**

### 8. [Agree] The core guardrails are right, but flag two workflow-level SV/error risks

- **Agree:** Using only *within-run* graph-joined homolog sequence prevents circular Hi-C reinforcement; preserving all graph links and telomere bonuses is essential; marking AGP gaps `unspecified` is honest. Also verified by applying [hic_order.stage3.patch](hic_order.stage3.patch) to a scratch copy and running on all 9 chromosomes (`c0..c8`): even uncapped (`--blindLLR 1e9`), **only `c4` (`g12`, `g16`) moves** across the entire 17Q015 genome.
- **Concern (two workflow risks):**
  1. **Silent SV erasure at D12:** Marking a junction "homolog-set, untested by Hi-C" does not prevent silent SV erasure in downstream SV discovery (`/home/stewarz2/research/genomes/17Q015/agentssembler_workdir/16_validate/sv/sv_calls.tsv` draws candidates from `sv/inv/merged.tsv` where homologs *disagree*). Once stage 3 forces collinearity across a real SV whose breakpoints are repetitive/blind (e.g., NAHR inversions < 1–2 Mb, where `docs/decisions/D12_sv_calls.md` already notes Hi-C cannot orient < 1 Mb), the haplotypes align `+ / + / +` and the SV disappears from candidate lists completely.
  2. **Error propagation before downstream audits:** Stage 3 runs at stage 09, *before* D15/D16 arm-phasing/tangle review, stage 12/13 readfill audits, and stage 15 depth/cross-link validation. Any unbroken collapsed hub (three had to be broken by hand on 17Q015; `16_validate/curation_targets.tsv` still flags `chain0045` on `chr4_h2`) or mis-chosen multi-hop bridge (`order_links.tsv` includes up to 12-hop bridges) on one haplotype gets copied onto the other haplotype and then looks "confirmed by both".

---

## Direct Answers to the Six Questions in REVIEW.md

### 1. Is option (c) sound in principle? Is there a simpler rule that keeps `chain0031`-type protection?

**Yes in principle, with three required fixes** (asymmetric broken/created junction gate; 2D binning instead of 1D; fixed empirical background).

**Simpler unified rule:** Replace the ad-hoc "1D fixed-run profile + separate interior-orientation check" with a **single 2D conditional log-likelihood with one free scale per moved run across all fixed runs**:

$$\Delta \ell(M) = \sum_{i \in M \leftrightarrow F} \left[\log \tilde{f}(d_i(\theta_1)) - \log \tilde{f}(d_i(\theta_0))\right] - K_{M \leftrightarrow F}\log\frac{W_{M \leftrightarrow F}(\theta_1)}{W_{M \leftrightarrow F}(\theta_0)}$$

where $\tilde{f}(d) = p_{\text{norm}}(d) + B_{\text{emp}}/C_{\text{emp}}$, $W_{M \leftrightarrow F}(\theta) = \sum_{a \in M, b \in F} \text{cov}(a)\,\text{cov}(b)\,\tilde{f}(d_{ab}(\theta))$ on ~1–2 Mb bins, and (for multi-run moves like `g16`) include moved-to-moved pairs across distinct moved runs with their own conditional term. It uses `hic_order`'s existing pair iterator, handles both position and orientation (including `chain0031` at **−208.7**), avoids compaction bias, passes `g12` (`+46.5` as `M=C`, `+100.5` as `M=run3`) and `g16` (`+36.2`, `+66.7` with M–M), and avoids the "moved-block" sign flip that plagues pair-only scoring. (For multi-run rearrangements, define `M` canonically as the smaller set of runs on one side of the cut, or score every run incident to a broken/created junction and veto if *any* run is strongly vetoed—both `M=C` and `M=run3` pass on `g12`.)

### 2. Binned Poisson likelihood + free scale vs rank/regression alternatives? Is a background term needed? Power at tens to hundreds of pairs?

- **Use the 2D conditional/profile Poisson likelihood, NOT rank or simple regression tests:**
  - **Rank tests (Spearman, Kendall, Mann-Whitney) fail structurally** for comparing two placements on the *same* side of a fixed run (like `chain0083.g16` at `1.6 Mb` vs `4.9 Mb` along `chain0007`), because both placements induce the **exact same monotonic rank order** of bins along `chain0007`—so any rank statistic is strictly identical for both placements.
  - **Linear/log-linear regression** breaks down on sparse bins with 0 counts (common at `n = 20–100`) and doesn't handle 2D `(moved, fixed)` geometry or uneven bin coverages as naturally as Poisson.
- **Background term: YES, fixed empirical—NOT free per pair.** Verified above: no background causes 43% wrong-sign push-away bias at `n = 364` (`1.6 vs 4.9 Mb`); a free per-pair background absorbs real signal (collapsing power to 2–17% and erasing `g18 r3`'s `−20.0` veto). A single global empirical ratio $B_{\text{emp}}/C_{\text{emp}}$ measured from inter-chromosomal pairs has zero per-pair degrees of freedom and fixes the bias cleanly.
- **Power at tens to hundreds of pairs (verified by simulation & subsampling):**
  - **Orientation / inversion of a multi-Mb block (`chain0031`-like):** **High power even at tens of pairs.** Subsampling `chain0031↔chain0013`: at `n = 50`, median LLR = `+9.8` (84% > 5, 49% > 10); at `n = 100`, median LLR = `+19.5` (100% > 5, 94% > 10).
  - **Distance shift on the same side (`1.6 vs 4.9 Mb` along a 26 Mb run):** **Low power below ~200 pairs, moderate at 300–400.** With `emp` bg: at `n = 50`, median LLR = `0.8–0.9` (0% > 5); at `n = 100`, median = `1.7–1.8` (2–3% > 5); at `n = 200`, median = `3.2–3.4` (26% > 5); at `n = 364`, median = `5.6–6.3` (57–66% > 5). This means a veto threshold around **10–20** will reliably protect multi-Mb inversions and major transpositions (tens to hundreds of pairs), but will *not* reliably catch a 1–3 Mb shift with < 200 pairs.

### 3. Is the local power test (`0.019 * sqrt(self_L * self_R) < 5`) a reasonable definition of "blind", and should it use `q10`?

**Partially reasonable in concept, flawed in three details, and `q10` goes the wrong direction:**

- **Do NOT use `q10`:** Lowering the ratio from `0.019` to `0.0088` shrinks expected cross by 2.15× and **expands** the blind set (`33/47 → 38/47`), wrongly marking `chain0015|chain0024` (54 cross pairs) and `chain0020|chain0076` (19 cross pairs) as blind.
- **Recommended local blindness rule for *broken* junctions:**
  1. Compute `self_L`, `self_R`, `cross` from **measured pairs only**, **restricted to the two adjacent runs** (stopping window bleed across unlinked gaps).
  2. Require **both** low expected cross under a *conservative (upper)* ratio or lower cap—e.g. `q90 * sqrt(self_L * self_R) < 5` (or `median * sqrt(self_L * self_R) < 2`)—**and** low observed cross (`cross <= 1` or `2`). On 17Q015, `q90 < 5` + `cross <= 1` keeps all 6 broken `chr2` gaps blind while excluding both `chain0031` junctions on `chr7`.
  3. For **created** junctions, drop the blindness requirement; instead, veto only if the created junction is non-blind *and* strongly contradicted by observed `cross` (e.g., `expected_q10 >= 5` and `cross == 0`, or Poisson $P(X \le \text{cross} \mid \lambda = \text{expected}_{q10}) < 0.01$).

### 4. Should `--decayNorm` be made the default before or alongside this change, and would fixing the likelihood make stage 3 unnecessary?

- **Turn `--decayNorm` on first (or alongside, as an independent prerequisite commit).** Verified on all 9 chromosomes of 17Q015: 15/18 groups are **completely unchanged**, and the only 3 changes are flips/swaps at already-blind junctions (`g04 chain0035`, `g12 C`, `g16 A/DCB`). It fixes a genuine bug (the live `−3.45` tail slope and 14× over-prediction of the `chain0089` gradient) with minimal blast radius, and option (c) requires the normalised curve anyway.
- **Fixing the likelihood model does NOT make homolog ordering unnecessary.** Verified: `--decayNorm` alone leaves both `chr2` haplotypes wrong. Even a full Poisson count model with expected-count and background terms (which flips `homolog − live` to positive on both haplotypes) still leaves `A`'s orientation on `g16` at a `0.6–1.9` LLR tie and remains sensitive to shared-chain 2× scaling and 3D chromatin anomalies (`chain0041`). You still need homolog graph joins where Hi-C has no signal.

### 5. Failure modes you haven't considered (erasing real SVs or spreading errors between haplotypes)

1. **Unilateral insertion / deletion / translocation ejection (`homMaxDist = 1 Mb`):** If h1 has a real haplotype-specific block (say 0.5–3 Mb) flanked by blind gaps, its two outer flanks lift within 1 Mb on the deletion haplotype h2 (`support = 1`). Stage 3 on h1 can **eject the real insertion to a scaffold end** (creating a support-0 junction) to stitch its flanks together.
2. **NAHR inversions at repetitive breakpoints (< 1–2 Mb or low-pair interior):** Inverted repeats are both a primary biological driver of inversions and a primary cause of graph breaks + locally blind Hi-C. Below ~1–2 Mb (or < 50–100 pairs), the shape test lacks power to veto; stage 3 will erase the inversion and remove it from `sv/inv/merged.tsv` (unlike today, where blind gaps fail loudly ~50% of the time).
3. **Support-0 collateral junctions:** A move gaining `+1` homolog support at one end can create an unverified support-0 junction elsewhere (as `chain0250-|chain0241+` on `g16`), potentially gluing two non-blind ends that Hi-C says do not belong together unless created junctions are checked.
4. **Shared-chain trans-homolog leakage in the veto:** Because `make_shared_copies.py` routes both haplotypes' contacts with a collapsed chain onto the specific partner's group, a real SV inside a shared-chain block has its Hi-C veto diluted by the collinear homolog's contacts.
5. **Stage-2 low-info chains acting as false anchors:** On `g16`, `chain0171` (placed purely by Stage-2 projected pairs, which themselves assume collinearity—see `scripts/rescue/project_rescued.py`) anchored `D C B`'s stage-3 flip. A mis-projected Stage-2 chain sitting in a gap can trigger or block stage-3 moves.
6. **Pre-audit error propagation:** Propagating a wrong multi-hop bridge (`order_links.tsv`) or unbroken collapsed hub from one haplotype to the other at stage 09 makes an assembly error look "confirmed by both haplotypes" before D15/D16/D18 audits run.

### 6. Reading of the `chr2_h2` contact profile being flatter than either placement predicts

**Primarily an additive inter-chromosomal + trans-homolog background floor (quantitatively reproduced from independent data), compounded by two smaller model/normalisation effects—NOT the block being farther away.**

- **Verified from `12_broken/pairs.tsv.gz` and `12_shared/pairs.tsv.gz`:**
  1. **Large background + trans-homolog floor (main driver):**
     - `chain0083` (shared, 2× collapsed) has **1,518** pairs to *other chromosomes* (**167** to `chain0001` on chr5 alone) and **292** pairs to `chain0024+chain0015` (h1), alongside its **364** pairs to `chain0007` (h2). Scaling `chain0001` (49.4 Mb) to `chain0007` (26.1 Mb) implies **~95–105** pure inter-chromosomal-level background pairs (~8–10 per 2 Mb bin), *plus* elevated **trans-homolog** contacts from h1's copy of `chain0083` to h2's `chain0007` (note h2-only `chain0127` has *more* trans-homolog pairs to `g12` [98] than cis pairs to `g16` [77], and h2-only `chain0100` is 1:1 [52 vs 57]).
     - This resolves the apparent paradox with `chain0089.g16` ([REVIEW.md](REVIEW.md#L281)): an **additive** floor of ~10–13 pairs/2 Mb bin barely dents `chain0089.g16`'s 203-pair peak at 0.2 Mb (S/B ≈ 16:1, observed gradient `23.1`), whereas at **4.9 Mb** (homolog placement of `chain0083.g16`, ~34 cis pairs in bin 12 on top of ~13 bg = `47`, vs ~4 cis + ~10 bg = `14`/bin in bins 0–1 → `47 / 14 = 3.36`), the **exact same additive floor cuts the predicted `8.6` gradient right down to the observed `3.37`**. Same for h2-only `chain0127` (`47` pairs to `chain0001` → ~3 bg/bin on `chain0007`; observed bins 0–1 = `2, 5`, bin 12 = `9`, gradient `2.49`).
  2. **Secondary effect — `chain0007`'s own decay is ~1.9–2.4× flatter than genome-wide `--decayNorm` at 4–6 Mb:** Verified from `chain0007`'s *own* within-chain pairs (bin 12 vs bins 0–11): internal gradients vs bins 0–1 are `12.9` at 2 Mb (`decayNorm`: `17.5`), **`4.0`** at 4 Mb (`decayNorm`: `9.5`), and **`3.3`** at 6 Mb (`decayNorm`: `6.3`).
  3. **Secondary effect — `self_cov` normalisation depresses near/far by ~1.45×:** True inter-chromosomal partners (`chain0001`, `chain0003`) are not flat along `chain0007` after dividing by `self_cov` (their `near/far` ratios are `0.60` and `0.80` because `self_cov` jumps 2.5× in bins 8–10 and inter-chromosomal raw density is ~1.5× higher in bins 0–3). Normalising by `inter_chr_cov` lifts `chain0083.g16`'s gradient from `3.37 → 5.06` (and `chain0089.g16` from `23.1 → 34.7`).

---

## What I Would Test Before Adopting

1. **Regression build with `--decayNorm` alone** on 17Q015 and at least one other diploid + triploid (`13Q010`), verifying `agp_compare.py` and `hic_crosstalk.py` before layering stage 3 on top.
2. **Synthetic SV spike-in benchmark on 17Q015 (and `13Q010`):** Artificially break graph links around real informative runs (`chain0031`, `chain0033`, `chain0044`, `chain0037`, `chain0048`) and artificially *invert* or *translocate* them on one haplotype (so the homolog disagrees across a blind gap, including masking 500 kb of flank pairs to simulate satellite breakpoints), and verify that the 2D `2Dg_emp` veto catches them—and measure the exact minimum run size and pair count where protection drops off.
3. **Unilateral insertion/deletion test:** Construct a synthetic 0.5–2 Mb haplotype-specific insertion flanked by blind gaps where the outer flanks lift within 1 Mb on the homolog, and verify stage 3 does **not** eject the insertion to a scaffold end (e.g., disallow moves that break/create a support-0 junction unless the displaced block itself gains support, or penalise creating support-0 junctions).
4. **Triploid disagreement test (`13Q010`):** Implement explicit homolog-contradiction checking in `support()` (zero support + alarm if one homolog agrees and another graph-joined homolog contradicts), and test on `13Q010`—including `13Q010 chr8_h2` from `docs/decisions/D10_curation.md`.
5. **Run stage 3 *before* Stage 2 (or exclude Stage-2 low-info runs from anchoring stage-3 lifts):** Verify on `g16` whether running stage 3 on Stage-1 runs alone (before `chain0171` is placed by projected pairs) still finds `A B C D rest`—which will directly test whether the greedy hill-climber gets trapped without `chain0171` anchoring `r3`'s flip.
6. **Cumulative veto check & multi-step search:** Fix the per-step `hc` bug so the veto always compares the candidate order against the **pre-stage-3** order, and test allowing paired flips (or simulated annealing / exhaustive search when ≤ 6 blind runs) so adjacent inverted blind runs don't trap the hill-climber.
7. **D12 integration check:** Ensure D12's report explicitly lists every `homolog`-set junction alongside the lengths of flanking runs and whether any raw-read tails or `sv_candidates` touch it, so a masked SV is visible even when homolog alignments are forced collinear.
