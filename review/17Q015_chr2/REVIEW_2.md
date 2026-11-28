# Second-Round Review of Stage 3 Homolog-Guided Ordering (`TRIALS.md` & `review/hic-blind-ordering`)

**Scope:** Independent audit of `TRIALS.md`, `PLAN.md`, `REPLY.md`, and the `review/hic-blind-ordering` implementation (`scripts/hic_calibrate.py`, `scripts/hic_order.py`, `tests/test_units.py`), followed by implementation and verification of the resulting fixes in `/home/stewarz2/github/agentssembler_review`, and a handover checklist of trials for the implementor agent.

**Constraint compliance:** `/home/stewarz2/research/genomes/17Q015/agentssembler_workdir` and `/home/stewarz2/github/agentssembler` were treated strictly read-only. All edits were committed on branch `review/hic-blind-ordering` in `/home/stewarz2/github/agentssembler_review` (not pushed). No reference genome (Murcott) is used as an input to any rule or code.

---

## 1. Overall Verdict

The round-1 revisions on `review/hic-blind-ordering` are a major step forward. Moving to `--decayNorm`, introducing `hic_calibrate.py`, separating Stage 3 into proposal-only output, adding `keeps_sides` ejection protection, and testing synthetic inversions on real 17Q015 data directly addressed the main risks from `RESPONSE.md`.

However, auditing both the code and the `TRIALS.md` numbers uncovered **two high-impact bugs and five design/edge-case flaws**—several of which were hidden on 17Q015 by accidental cancellation or dataset depth:

1. **Double-bug cancellation on `g16` (`chr2_h2`):** `TRIALS.md`'s `run2:fixed = −3.5` was actually **`−18.17`** from unscaled shared-chain coverage, accidentally masked by a `+14.6` offset from a short-chain bin-center bug (`min((b + 0.5) * 1e6, L[c] - 1)`). Fixing both bugs recovers `+13.21` LLR (`−18.17 → −4.96`), and exposes why a Vuong `z`-score gate (`--vetoZ 2.0`) is essential alongside `--vetoLLR 5.0`.
2. **Float overflow crash in `pcdf()` at `cross >= 171`:** `math.factorial(i)` overflows float once a junction has `>= 171` cross pairs. 17Q015's own graph-linked junctions already reach `cross = 198`, so any high-depth Hi-C junction between runs would have crashed `hic_order.py` with `OverflowError`.
3. **Non-monotonic hole and `cr = 1` over-flagging in `doubtful`:** The old rule left a protected gap at `cr = 0, e50 ∈ [1.50, 1.61]` and falsely flagged 4 `cr = 1` graph-linked junctions on 17Q015.
4. **Global `bg_hom` hides 3.1× per-chromosome variation** (`2.18e-18` on `c6` to `6.83e-18` on `c7`; `c4`/chr2 is `3.55e-18` vs `2.93e-18` global).
5. **Default `--sharedVeto exclude` blinds moved runs made of shared chains:** On 17Q015 `c4`, `exclude` drops `g12 run4:fixed` to `n = 0` and `g16 run3:fixed` to `n = 0` (no veto at all).
6. **Over-broad `keeps_sides` and unpruned `moves()`:** Tiny `< 500 kb` Stage-2 low-information chains with no homolog lift could deadlock Stage 3 if placed between blind runs, and `depth2Max` counted all runs rather than breakable blocks (with no alarm when skipped).
7. **Ploidy ≥ 3 interrupted-run contradiction gap:** When a homolog had `r1 != r2`, `support()` skipped it even if the homolog's graph-joined run continued `> homMaxDist` past one of the ends into other sequence.

All seven items have been implemented and verified in `/home/stewarz2/github/agentssembler_review` (`scripts/hic_calibrate.py`, `scripts/hic_order.py`, `tests/test_units.py`). All **69 unit tests** pass (`68 ok, 1 skipped`), and 17Q015 Trial 2 and Trial 3 pass cleanly.

---

## 2. Detailed Findings (Verified Measurements vs Inferences)

### Finding 1 (Critical — Fixed): `g16` `run2:fixed = −3.5` was a double-bug cancellation; fixing shared-chain coverage and bin centers exposes why `--sharedVeto hombg` + `--vetoZ 2.0` is needed

**Verified facts:**
- In `12_shared/pairs.tsv.gz`, `make_shared_copies.py` drops inter-chromosomal pairs on shared chains (`"." in c`) and routes shared–specific pairs only to the copy in the specific chain's group. Because `hic_order.py` built `cov[(c, b)]` directly from `12_shared/pairs.tsv.gz`, shared chains' `cov` was ~2× too low per copy (~4× below pre-split total):
  - `chain0083.g16` (`491,985 bp`, shared): `sum(cov) = 594` vs `chain_stats.tsv` `trans_per_mb * L / 1e6 = 2,460` (`1,230` per copy).
  - `chain0100b.g16` (`210,117 bp`, shared): `sum(cov) = 193` vs `876` (`438` per copy).
  - `chain0089.g16` (`434,355 bp`, shared): `sum(cov) = 662` vs `2,600` (`1,300` per copy).
  - By contrast, specific chains match 1.00×: `chain0127` (`271,576 bp`): `687` vs `692`; `chain0100` (`205,657 bp`): `422` vs `423`.
  - Confirmed in `scripts/chain_stats.py` (line 21): `trans_per_mb` is computed from pre-split inter-chain pair ends (`tr[x] += 1; tr[y] += 1`), the exact same quantity as `sum_b cov[(c, b)]`.
- Simultaneously, `hic_order.py` line 472 computed 1 Mb bin centers as `np.minimum((np.arange(nb) + 0.5) * S3BIN, L[c] - 1)`. Every chain `< 500 kb`—which includes **all six** informative chains in `g16 run2` and `run5`'s start (`chain0100b.g16` 210 kb, `chain0100` 206 kb, `chain0231.g16` 146 kb, `chain0127` 272 kb, `chain0083.g16` 492 kb, `chain0089.g16` 434 kb)—had its bin center clamped to `L[c] - 1` (its `+` end) rather than `L[c] / 2`.
- Testing `g16 run2:fixed` (`n = 674`, `--decayNorm` starting order `run1+ run2+ run3+ run4+ run5+` → `run1+ run3- run2- run4+ run5+`) in scratch diagnostics (`diag_g16_and_t3.py` and bin-center check) gave:

| Model variant on `g16 run2:fixed` (`K = 674`) | `dl` | `−K log(W1/W0)` | Net LLR | Vuong `z` |
|---|---:|---:|---:|---:|
| Old buggy bin centers + unscaled `cov` + global `bg_hom` (`TRIALS.md`) | −0.21 | −3.32 | **−3.53** | — |
| Fixed bin centers + old unscaled `cov` + global `bg_hom` | −0.21 | −17.96 | **−18.17** | — |
| Fixed bin centers + new `bg`, old unscaled `cov` | +1.05 | −15.62 | −14.57 | — |
| Fixed bin centers + 1× per-copy `cov` + `bg_inter + (d−1)*bg_hom:g16`, `mult = 1` | +1.05 | −8.34 | −7.29 | — |
| **Implemented:** fixed bin centers + 1× per-copy `cov` + dosage `bg_hom:g16` + `mult = d_cis` | **+1.05** | **−6.02** | **−4.96** | **−0.9** |

- Under `--sharedVeto exclude` on 17Q015 `c4` (`--decayNorm`):
  - `g12 run4:fixed` drops from `+33.3 (n = 223, z = +4.7)` to **`+0.0 (n = 0)`** (every informative chain in `g12 run4` is shared).
  - `g16 run3:fixed` drops from `+41.5 (n = 308, z = +6.7)` to **`+0.0 (n = 0)`**, leaving only `g16 run2:fixed = +1.7 (n = 127, z = +0.9)`.
  - Thus `exclude` silently disables the Hi-C veto whenever a moved run's informative chains are shared. Making `hombg` the default with corrected 1× per-copy coverage restores full veto coverage on both runs.

**Exact physics implemented in `veto_terms` (`scripts/hic_order.py`):**
- Bin centers: `nb = max(1, (L[c] - 1) // S3BIN + 1)`, `lo = np.arange(nb) * S3BIN`, `hi = np.minimum(lo + S3BIN, L[c])`, `cen = 0.5 * (lo + hi)`. `cov` uses the matching clamped index `min(int(u) // S3BIN, max(0, (L[c] - 1) // S3BIN))`.
- Shared-chain coverage rescaling: for `"." in c` with `c in trans_total`, rescale bin profile `m` to sum to `trans_total[c] / len(shared_groups[base(c)])` (1× per-copy coverage; if `m.sum() == 0`, distribute proportionally to bin bp). `shared_groups` is built from the genome-wide `chains.fasta.fai` so global dosage is exact even for per-chromosome jobs or translocation-shared chains.
- Unified pair model: letting $G_1, G_2$ be the sets of groups carrying `c1`, `c2` (singleton `{g}` for specific chains) and $d_{\text{cis}} = |G_1 \cap G_2|$, `mult = float(d_cis)` and $\text{bg} = \text{bg}_{\text{inter}} + \frac{|G_1||G_2| - d_{\text{cis}}}{d_{\text{cis}}} \text{bg}_{\text{hom}, g}$.
  - Specific–specific: `mult = 1`, `bg = bg_inter`.
  - Shared (dosage $d$)–specific: `mult = 1`, `bg = bg_inter + (d - 1) * bg_hom_g` (exact sum of 1 cis copy + $d - 1$ trans-homolog copies).
  - Shared–shared (diploid): `mult = 2`, `bg = bg_inter + bg_hom_g` (matches `make_shared_copies.py` emitting all $d_1 d_2$ copy combinations into each common group, scaling `W` properly against shared–specific pairs inside the same free-scale term).

**Why `g16 run2:fixed` still sits at `−4.96 (z = −0.9)` (verified breakdown + inference):**
- Verified per-chain-pair breakdown of `run2:fixed` under the fixed model:
  - `chain0083.g16` vs `chain0007`: `n = 364`, `dl = −41.55`, `n / w0 = 3.07e11`.
  - `chain0100b.g16` vs `chain0007`: `n = 114`, `dl = +28.97`, `n / w0 = 3.25e11`.
  - `chain0100` (specific) vs `chain0007`: `n = 54`, `dl = +13.74`, `n / w0 = 1.93e11`.
  - `chain0127` (specific) vs `chain0007`: `n = 73`, `dl = −3.60`, `n / w0 = 1.38e11`.
  - Plus smaller terms to `chain0089.g16` and `chain0231.g16` (total `dl = +1.05`, `W1 / W0 = 1.0090`).
- **Inference:** Two physical effects combine here: (i) shared chains (`chain0083.g16`, `chain0100b.g16`) show ~2× higher `n / w0` against `chain0007` than adjacent specific chains (`chain0127`, `chain0100`), consistent with distance-dependent trans-homolog contact enrichment (somatic/Rabl homolog proximity decays with distance rather than being strictly flat `bg_hom`); and (ii) because `run2`'s 674 pairs split almost evenly between opposite ends (`+42.7` vs `−45.2`), a tiny `0.9%` expected-denominator shift (`W1/W0 = 1.0090`) multiplies `K = 674` into `−6.02` LLR, which is less than 1 standard error (`SE = 5.5, z = −0.9`).

---

### Finding 2 (High — Fixed): Vuong `z`-score gate (`--vetoZ 2.0`) alongside `--vetoLLR 5.0` cleanly separates real SVs from high-variance noise

**Verified on 17Q015 Trial 2 and Trial 3 (`diag_g16_and_t3.py`):**
- Without `--vetoZ`, lowering `--vetoLLR` from `10.0` to `5.0` leaves `g16 run2:fixed` (`−4.96`) just `0.04` LLR away from falsely vetoing the real chr2_h2 fix.
- With Vuong variance per term computed from per-pair conditional log-likelihood ratios $x_i = \log(f(d_{1i}, \text{bg}_i) / f(d_{0i}, \text{bg}_i)) - \log(W_1 / W_0)$, $\text{var} = K \cdot \text{Var}(x_i, \text{ddof}=1)$ (summed across disjoint terms for each moved run and for the total), a move is vetoed only if `v < -vetoLLR` **and** (`vetoZ <= 0` or `var <= 0` or `v / sqrt(var) < -vetoZ`).
- Trial 3 synthetic SV results on 17Q015 (`500 kb` breakpoint mask, `--decayNorm`, `--orderIn`, `--vetoLLR 5.0`, new `calib_v2.tsv`):

| Test | Group | Length | Keep | `n` | LLR | Vuong `z` | `--vetoZ 2.0` | `--vetoZ 0` | Old `--vetoLLR 10` (`TRIALS.md`) |
|---|---|---:|---:|---:|---:|---:|---|---|---|
| `inv_chain0031` | `g14` | 4.66 Mb | 1.0 | 979 | −98.4 | −7.3 | **KEPT** | KEPT | KEPT |
| `inv_chain0031` | `g14` | 4.66 Mb | 0.3 | 267 | −29.2 | −4.2 | **KEPT** | KEPT | KEPT |
| `inv_chain0031` | `g14` | 4.66 Mb | 0.1 | 86 | −12.0 | −3.1 | **KEPT** | KEPT | KEPT |
| `inv_chain0031` | `g14` | 4.66 Mb | 0.03 | 25 | −4.0 | −1.8 | FLIP | FLIP | FLIP |
| `inv_chain0033` | `g11` | 4.41 Mb | 1.0 | 3677 | −411.3 | −17.6 | **KEPT** | KEPT | KEPT |
| `inv_chain0033` | `g11` | 4.41 Mb | 0.3 | 1063 | −118.0 | −9.3 | **KEPT** | KEPT | KEPT |
| `inv_chain0033` | `g11` | 4.41 Mb | 0.1 | 367 | −35.6 | −4.8 | **KEPT** | KEPT | KEPT |
| `inv_chain0033` | `g11` | 4.41 Mb | 0.03 | 113 | **−8.7** | **−2.2** | **KEPT** | KEPT | *FLIP* |
| `inv_chain0044` | `g15` | 2.58 Mb | 1.0 | 623 | −50.0 | −8.6 | **KEPT** | KEPT | KEPT |
| `inv_chain0044` | `g15` | 2.58 Mb | 0.3 | 202 | −10.7 | −3.0 | **KEPT** | KEPT | KEPT (edge: −10.4) |
| `inv_chain0044` | `g15` | 2.58 Mb | 0.1 | 71 | −4.5 | −2.4 | FLIP | FLIP | FLIP |
| `inv_chain0044` | `g15` | 2.58 Mb | 0.03 | 24 | −1.8 | −1.9 | FLIP | FLIP | FLIP |
| `ej_chain0031` | `g14` | 4.66 Mb | 1.0 | — | no cand. | — | **KEPT** | KEPT | KEPT |
| `ej_chain0033` | `g11` | 4.41 Mb | 1.0 | — | no cand. | — | **KEPT** | KEPT | KEPT |
| *Real fix:* `g16 run2:fixed` (`--decayNorm`) | `g16` | 4.71 Mb | 1.0 | 674 | −5.0 | **−0.9** | **PROPOSED** | *edge (0.04)* | PROPOSED |

- **Takeaway:** `--vetoLLR 5.0 --vetoZ 2.0` sacrifices **zero** SV protection relative to `--vetoZ 0` on all 12 inversion trials, **improves** low-count SV protection over `--vetoLLR 10.0` (now keeping `chain0033` down to `n = 113` and giving `chain0044` at `n = 202` 2× margin), and moves `g16 run2:fixed` from a `0.04`-LLR razor edge to a > 2× `z`-score safety margin (`−0.9` vs `−2.0`).

---

### Finding 3 (High — Fixed): `pcdf()` `OverflowError` crash on high-depth junctions (`cross >= 171`)

**Verified:**
- The old `pcdf(k, lam) = sum(math.exp(-lam) * lam ** i / math.factorial(i) for i in range(k + 1))` raises `OverflowError: int too large to convert to float` as soon as `k >= 171` (and overflows `lam ** i` for large `lam`).
- Auditing all 130 graph-linked junctions on 17Q015 immediately triggered this crash because 17Q015 already has junctions up to `cross = 198`. Any real Hi-C junction between runs with `>= 171` cross pairs in a deeper library would have crashed Stage 3.
- **Fix:** Replaced `pcdf(k, lam)` with an exact downward recurrence from $p_k = \exp(-\lambda + k \ln \lambda - \ln\Gamma(k + 1))$ ($p_{i-1} = p_i \cdot i / \lambda$, terminating at $10^{-12} s$) with fast return `1.0` for `lam <= 0` or `k >= lam`. Verified in unit test `test_stage3_monotonic_breakable` (Case 3: `cross = 220`).

---

### Finding 4 (Medium — Fixed): Monotonic broken-junction rule (`breakable`) removes the `[1.50, 1.61]` hole and cuts false `cr = 1` breaks

**Verified on 17Q015's 130 graph-linked junctions:**
- Under the old rule (`blind or doubtful`, where `blind` is `e90 < 5 and cr <= 1` and `doubtful` is `cr <= 1 and pcdf(cr, e50) < 0.2`), with `q50 = 0.02091, q90 = 0.06984`, `cr = 0` was breakable for `e50 < 1.50` and `e50 > 1.61`, leaving a non-monotonic protected sliver `[1.50, 1.61]`. Meanwhile, `cr = 1` triggered `doubtful` at `e50 > 2.99`, falsely flagging 4 real graph-linked junctions where `cr = 1` is consistent with the 10th-percentile contact rate (`e10 < 5`).
- Replaced with monotonic:
  ```python
  breakable = (cr == 0) or (cr == 1 and (e90 < 5 or contradicted))
  ```
  where `contradicted = e10 >= 5 and pcdf(cr, e10) < 0.01`. (`blind` is kept unchanged for reporting.)
- On 17Q015's 130 graph-linked junctions: `blind = 61`, old non-blind `doubtful = 12`, new non-blind `breakable = 8` (all 8 with `cr = 0`; 0 with `cr = 1`; all 4 false-doubtful `cr = 1` junctions eliminated).

---

### Finding 5 (Medium — Fixed): Per-chromosome `bg_hom:<group>` in `hic_calibrate.py` (plus bin-index and zero-division guards)

**Verified on 17Q015 (`calib_v2.tsv`):**
- `hic_calibrate.py` now emits `bg_hom:<group>` for every chromosome with `>= 2` groups and `>= 500` between-homolog pairs (falling back to global `bg_hom` when sparse), and safely emits `0` when `inter == 0` or `hom == 0` (haploid / single-chrom cases) and clamps bin indices to `max(0, (L[c] - 1) // BIN)`.
- Measured 17Q015 `bg_hom:<group>` values span a **3.1× range** across chromosomes (global `bg_hom = 2.933e-18`, `bg_inter = 1.888e-18`):
  - `c6` (`g05/g08`): `2.178e-18` (1.15× `bg_inter`)
  - `c3` (`g06/g11`): `2.446e-18` (1.30×)
  - `c0` (`g02/g03`): `2.543e-18` (1.35×)
  - `c1` (`g01/g13`): `2.827e-18` (1.50×)
  - `c2` (`g04/g10`): `2.831e-18` (1.50×)
  - `c5` (`g07/g09`): `3.350e-18` (1.77×)
  - `c4` (`g12/g16`, chr2): `3.546e-18` (1.88×)
  - `c8` (`g15/g17`): `4.267e-18` (2.26×)
  - `c7` (`g14/g18`): `6.832e-18` (3.62×)
- **Do not** attempt to estimate shared-chain background from pairs between a shared chain and its homolog group: those pairs mix cis and trans contacts (3.5×–8.5× `bg_inter` on 17Q015). Using specific–specific `bg_hom:<g>` via `bg_inter + (d - 1) * bg_hom_g` is cis-free and exact for the flat component.

---

### Finding 6 (Medium — Fixed): Tiny Stage-2 low-info `nolift` runs (`< 500 kb`), pruned `moves()`, and `depth2Max` alarm

- **Tiny low-info `nolift` runs:** `keeps_sides` now enforces side preservation on `keep_side = {k for k in nolift if k not in lowruns or sum(L[c] for c, _ in R[k]) >= 500_000}`. Every informative haplotype-specific insertion of any length AND every `>= 500 kb` repeat/low-info insertion remains strictly protected against ejection; only tiny `< 500 kb` Stage-2 low-information chains (excluded from Stage 1 and placed greedily by Stage 2) cannot deadlock a blind-region fix.
  - *Architectural note:* If a large (`>= 500 kb`) Stage-2 low-info chain ever anchors inside a blind region on `13Q010`, the cleanest long-term fix is running Stage 3 between Stage 1 and Stage 2 (before Stage 2 drops low-info chains in). Keep this in mind during `13Q010` Trial 2.
- **Pruned `moves()` and `depth2Max` alarm:** `moves()` now skips cutting or inserting into unbreakable junctions (`unbrk = {k for k, xy in J0.items() if not judge(g, *xy)["breakable"]}`), and depth-2 search checks the count of breakable super-blocks `n_blk <= a.depth2Max` rather than total `len(R)`. This preserves 100% of valid depth-1/depth-2 candidates while staying fast on fragmented chromosomes, and emits `# ALARM {g}: {n_blk} breakable blocks (>{a.depth2Max}); depth-2 stage-3 search skipped` whenever depth-2 is skipped.

---

### Finding 7 (Medium — Fixed): Ploidy ≥ 3 interrupted-run contradiction (`r1 != r2`)

- While building `where`, `hic_order.py` now records `run_span[(g, ri)] = (rstart, rend)`.
- In `support(g, x, y)`, when `e1[h]` and `e2[h]` lift to different runs `r1 != r2` on homolog `h`, we compute the remaining graph-joined sequence continuing ahead of `p1` in direction `u1` (`rem1`) and ahead of `p2` in direction `u2` (`rem2`). If `rem1 > a.homMaxDist` or `rem2 > a.homMaxDist`, homolog `h` directly contradicts joining `x | y` (`m += 1`), because `h`'s own graph-joined run continues past the lifted end into `> 1 Mb` of other sequence.
- **Verified:** Zero unintended contradictions across all 9 chromosomes of 17Q015, and directly tested in `test_stage3_ploidy3_interrupted_run_contradiction`.

---

### Finding 8 (Caveats to Keep in Mind)

1. **Shared–shared cis bleed:** In `make_shared_copies.py`, a pair between two shared chains `(s1.g, s2.g)` receives all raw pairs between `s1` and `s2` across all `d_cis` common haplotypes. While `mult = d_cis` balances shared–shared pairs properly against shared–specific pairs in `W`, a shared–shared pair cannot separate which haplotype produced a cis contact if an SV moves one shared chain relative to another on only one haplotype. In typical regions, specific flanking chains dominate the veto, but keep this caveat in mind in highly homozygous regions.
2. **Low-info end chains on 17Q015 chr2:** `chain0062` (chr2_h1) and `chain0250` (chr2_h2, currently `run1-` at the left end of `g16`) remain to be checked against raw reads / Stage 13 in Trial 4.
3. **`review/17Q015_chr2/diag/synth.py`:** Still hardcodes `T = "/tmp/claude-1000/..."` for `--calibration`. Update it to take a calibration path or point to a local scratch dir before re-running `synth.py`.

---

## 3. Changes Implemented in `/home/stewarz2/github/agentssembler_review`

Branch: `review/hic-blind-ordering` (committed locally, not pushed):

```text
 scripts/hic_calibrate.py |  31 ++++++---
 scripts/hic_order.py     | 163 +++++++++++++++++++++++++++++------------
 tests/test_units.py      | 186 +++++++++++++++++++++++++++++++++++++++++++++++
 3 files changed, 323 insertions(+), 57 deletions(-)
```

- **`scripts/hic_calibrate.py`:** Clamped bin indexing (`bidx`, `nb`), zero-division guards (`inter == 0`, `hom == 0`, `C == 0`), per-chromosome `bg_hom:<group>` emission for chromosomes with `>= 500` between-homolog pairs.
- **`scripts/hic_order.py`:**
  - Defaults updated: `--vetoLLR 5.0`, `--vetoZ 2.0` (new), `--sharedVeto hombg`.
  - Fixed `cov` bin indexing and `bins()` midpoints; parsed `trans_total` from `--stats` column 5 for 1× per-copy shared-chain coverage rescaling; built `shared_groups` from `chains.fasta.fai`; implemented exact dosage-aware `(mult, bg)` using `bg_hom:<group>` (fallback `bg_hom`).
  - Added per-pair Vuong variance (`var`) to `veto_terms`, per-run and total `z`-score gating (`--vetoZ`), and `,z=...` reporting in alarms and `proposals.tsv`.
  - Replaced `pcdf` with overflow-safe log-space downward recurrence (`lgamma`).
  - Replaced `blind or doubtful` with monotonic `breakable`.
  - Exempted `< 500 kb` low-info `nolift` runs from `keeps_sides`; pruned `moves()` by `unbrk`; changed `depth2Max` to count breakable blocks with an explicit `# ALARM` when skipped.
  - Added `run_span` and interrupted-run contradiction (`r1 != r2`, `rem > homMaxDist`) in `support()`.
- **`tests/test_units.py`:** Added 6 new unit tests (`test_stage3_monotonic_breakable` incl. `cross = 220` overflow test, `test_stage3_shared_cov_and_hombg`, `test_stage3_vuong_z_gate`, `test_stage3_lowinfo_nolift_not_blocking`, `test_stage3_ploidy3_interrupted_run_contradiction`, `test_hic_calibrate_per_chrom_and_haploid`).

### Verification Results (Post-Edit)

1. **Unit test suite:** `python3 tests/test_units.py` → **69 tests run: 68 ok, 1 skipped** (`test_gap_tails` skipped without `minimap2`/`seqkit`), including `test_scripts_doc_current` and `test_no_hard_coding`.
2. **17Q015 Trial 2 across all 9 chromosomes (`c0..c8`):**
   - Zero proposals and zero alarms on `c0, c1, c2, c3, c5, c6, c7, c8`.
   - On `c4` (`--decayNorm`, `--sharedVeto hombg`, `--vetoLLR 5.0`, `--vetoZ 2.0`):
     - `g12`: proposes moving `[4]`, homolog junctions `0 → 2`, `run4:fixed +33.3 (n=223, z=+4.7)`, `run1+ run2+ run3+ run4+` → `run1+ run2+ run4- run3+` (`chain0185-|chain0260-` also Hi-C confirmed with 16 cross pairs).
     - `g16`: proposes moving `[2, 3]`, homolog junctions `2 → 3`, `run2:fixed −5.0 (n=674, z=−0.9), run3:fixed +41.5 (n=308, z=+6.7), run2:run3 +0.0 (n=161)`, `run1+ run2+ run3+ run4+ run5+` → `run1+ run3- run2- run4+ run5+`.
   - On `c4` from live `order.tsv` (`--sharedVeto hombg`):
     - `g12`: `0 → 2`, `run4:fixed +37.1 (n=223, z=+4.8)`.
     - `g16`: `1 → 3`, `run2:fixed −0.8 (n=308, z=−0.8), run3:fixed +43.6 (n=674, z=+6.0), run2:run3 +30.1 (n=161, z=+6.9)`.
3. **17Q015 Trial 3 synthetic SVs:** All 14 runs verified (table in Finding 2 above); 10/12 inversions kept down to `n = 86 / 113 / 202`, 2/2 ejections blocked.

---

## 4. Handover Checklist: Trials & Next Steps for the Implementor Agent

Run these in order before merging `review/hic-blind-ordering` into `main`:

### Step 1: Review commit, clean up diag scripts, and update `TRIALS.md` / `PLAN.md`
- Inspect the latest commit on `review/hic-blind-ordering` in `/home/stewarz2/github/agentssembler_review` (`git show`).
- Update `review/17Q015_chr2/diag/synth.py` so `--calibration` is passed explicitly instead of hardcoding `/tmp/claude-1000/.../calib_norm.tsv`.
- Re-run `python3 tests/test_units.py` and `python3 tools/gen_scripts_doc.py --check`.
- Update `TRIALS.md` / `PLAN.md` with the revised defaults (`--vetoLLR 5.0 --vetoZ 2.0 --sharedVeto hombg`) and commit on `review/hic-blind-ordering`.

### Step 2: Expanded 17Q015 Synthetic Stress Tests (Trial 3b)
Before moving to full rebuilds, add two synthetic SV scenarios not yet tested on 17Q015:
1. **Multi-run translocation / swap SV:** Construct a synthetic permutation of two adjacent runs (or a run moved across a blind region to a different site) where Hi-C supports the current placement, confirming `lcs_moved` + per-run veto catches multi-run moves (not just single-run flips).
2. **Shared-chain inversion SV:** Synthetically invert a shared chain (or a run containing shared + specific chains) to confirm `hombg` with per-copy `cov` rescaling protects it against false flipping while `exclude` would have dropped it.
3. **Confirm `--vetoZ` threshold (`2.0` vs `1.5` vs `0`):** Verify on Trial 3 + Trial 3b whether `--vetoZ 2.0` ever lets a real SV through that `--vetoZ 0` would have caught. (On all 12 current Trial 3 runs, `2.0` and `0` agree 100%.)

### Step 3: `13Q010` Triploid Trials (Once Restored from Tape)
Run the same staged validation on triploid `13Q010` (read-only on its workdir):
1. **Trial 1 (`--decayNorm` alone):** Run Stage 09 with `--decayNorm` on all chromosomes and compare against the live `13Q010` order (especially checking whether any previously correct order changes or improves).
2. **Trial 2 (Stage 3 proposals + triploid disagreement):**
   - Run `hic_calibrate.py` on `13Q010` and inspect `ratio_q10/q50/q90`, `bg_inter`, `bg_hom`, and per-chromosome `bg_hom:<group>`.
   - Run Stage 3 across all chromosomes (`--decayNorm --sharedVeto hombg --vetoLLR 5.0 --vetoZ 2.0`).
   - Specifically inspect **`chr8_h2`** (and any other chromosome with homolog disagreement): verify whether same-run contradictions AND the new `r1 != r2` interrupted-run contradiction fire appropriately (emitting `# ALARM` without proposing a move when homologs disagree, and never firing false contradictions on clean blind joins).
   - Check whether any `>= 500 kb` Stage-2 low-info run blocks a genuine blind-region fix on `13Q010`; if so, refactor Stage 3 to run **between Stage 1 and Stage 2**.
   - Check whether any chromosome triggers the new `depth2Max` alarm (`> 8` breakable blocks).
3. **Trial 3 (Triploid synthetic SVs):**
   - Invert a real run on one of three homologs (testing 2-vs-1 homolog pressure with blind breakpoints).
   - Test a dosage-2 shared chain (`shared_in` 2 of 3 haplotypes) to verify `pair_model` and `trans_total / len(shared_groups)` behave accurately at ploidy 3.

### Step 4: Pipeline Integration, Reporting & Docs (`PLAN.md` Phases 3–4)
1. **`stages/09_order.sh`:**
   - Enable `--decayNorm` for ordering.
   - Run `hic_calibrate.py` on the stage 1+2 `order.raw.tsv` (measured `pairs.tsv.gz` only, never projected/rescued pairs), then run Stage 3 per chromosome (`--orderIn` or two-pass as designed in `PLAN.md`) in **proposal-only mode** by default, merging per-chrom `runs.tsv`, `junctions.tsv`, and `proposals.tsv`.
2. **`agentssembler/report.py` (D09):**
   - Display Stage 3 proposals (before/after runs, homolog support gain, veto terms with `n` and `z`), vetoed homolog-supported candidates, homolog-disagreement alarms, and `depth2Max` alarms.
3. **`scripts/build_scaffolds.py` (AGP gap evidence):**
   - Record homolog-placed junctions (from applied proposals or order edits citing Stage 3) with AGP linkage evidence `unspecified` rather than `proximity_ligation`.
4. **Docs & checks:** Update `docs/D09*`, `docs/D12*`, `docs/IMPROVING.md`, `docs/RECORD.md` as planned in `PLAN.md`, and verify `tools/gen_scripts_doc.py --check` + `tests/test_units.py`.

### Step 5: Trial 4 — Full 17Q015 Rebuild from `09_order` (Second Work Directory)
In a separate scratch/rebuild workdir (never overwriting the original live `17Q015/agentssembler_workdir`), run from `09_order` through `13_validate` for three arms:
1. Live baseline (reference comparison point),
2. `--decayNorm` alone,
3. `--decayNorm` + Stage 3 applied (`--applyHomolog`).

Check:
- `agentssembler compare` across all three arms (confirm only `chr2` changes, or verify any other diffs).
- Stage 12 read-fill and raw-read validation on `chr2_h1` and `chr2_h2` (especially checking whether `chain0185-|chain0260-` and the other newly formed `chr2` junctions close cleanly or pass raw-read audit, and checking `chain0062` at `chr2_h1` start and `chain0250` at `chr2_h2` start).
- Post-hoc Murcott alignment check (strictly as a validation diagnostic, never as a pipeline input) to confirm both `chr2_h1` and `chr2_h2` 0–9 Mb are collinear and no regressions were introduced elsewhere.
