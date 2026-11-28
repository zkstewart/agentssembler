# Trial plan: homolog-guided ordering at Hi-C-blind junctions

This plan was agreed with the user on 2026-11-28, after the external review ([RESPONSE.md](RESPONSE.md)) and my reply ([REPLY.md](REPLY.md)). This file is the record; if a session is compacted, resume from here.

**Branch:** `review/hic-blind-ordering`, worktree `/home/stewarz2/github/agentssembler_review`.

**Constraints:**
- Never touch the live work directories.
- Write trial outputs to scratch or a second work directory.
- Commit only to this branch, and never push unless asked.

## The design under trial (stage 3, second version)

**When stage 3 acts.**
- **Broken junctions:** a junction the move breaks must be blind. The test:
  - pairs are measured only, from windows restricted to the two adjacent runs (±500 kb);
  - q90 ratio (0.063) × √(self_L·self_R) < 5;
  - and cross ≤ 1.
- **Created junctions:** a created junction need not be blind. It vetoes the move if Hi-C could see it and contradicts it: expected cross at the q10 ratio ≥ 5, and P(X ≤ cross | that expectation) < 0.01.

**The veto.** A two-dimensional conditional log-likelihood of the moved runs' own pairs:
- **Pairs:** measured only, between the moved runs and the fixed runs, plus pairs between moved runs.
- **The score:** pair score minus K·log(W1/W0), with one free scale per moved run.
- **Decay and background:** the length-normalised decay, plus a fixed background level measured from inter-chromosomal pairs.
- **Two versions for shared chains:** (i) pairs involving shared chains left out of the veto; (ii) those pairs kept, with a higher background level.

**Homolog support.**
- **The lookup:** walk up to homWindow into the run, instead of reading only the run's last chain.
- **Junctions with no support:** a move must not create one unless the moved block itself gains support.
- **Ploidy ≥ 3:** a homolog that contradicts the join gives the junction no support and raises an alarm.

**Stage 3 code fixes:**
- the Hi-C-only score takes in the low-information chains placed by stage 2;
- the cap is cumulative from the order before stage 3;
- search up to 6 blind runs exhaustively, so two adjacent flips can't trap the climb.

**Output.** Stage 3 writes proposals, not edits: the moves, the order before stage 3, and the evidence for each changed junction. D09 accepts or rejects them, through the existing order edits. Moves are applied automatically only after both genomes and the synthetic tests pass, and only if the user agrees.

## 17Q015 trials (diploid)

1. **`--decayNorm` alone:** stage 09 on all 9 chromosomes, compared with the live orders. The reviewer reports 15 of 18 groups unchanged, with only g04 chain0035, g12 and g16 changing.
2. **Stage 3, second version, report-only:** all 9 chromosomes. Pass if:
   - only chr2 changes;
   - chr2_h1 comes out X S0 A B C D rest and chr2_h2 A B C D rest;
   - every junction the fix creates has homolog support or cross pairs;
   - the chain0031 flip, swap and move are vetoed.
3. **Synthetic SV tests on scratch copies of the stage 09 inputs:**
   - remove the graph links around informative runs (chain0031, 0033, 0044, 0037, 0048);
   - invert or move each on one haplotype, masking 500 kb of breakpoint pairs;
   - add a 0.5–2 Mb insertion on one haplotype, between blind gaps.

   Measure the smallest run size and pair count the veto still protects. These become the unit-test fixtures.
4. **Only after 1–3 are reported to the user:** rebuild from 09_order in a second work directory, then `agentssembler compare`, D12 and the raw-read audit. Check that the chr2_h1 start now leads into chain0062 and that chr2_h2's chain0250 is placed. Murcott is checked afterwards only.

**Builds to compare:** the baseline (the live directory), `--decayNorm` alone, and `--decayNorm` with stage 3. The `shared-pairs` branch is kept separate, as IMPROVING says.

## 13Q010 trials (triploid): do once the user restores the data

The 13Q010 folder isn't on this machine at present; the user is restoring it.

1. **Regression:** run 17Q015 trials 1 and 2 on 13Q010's existing stage 09 inputs.
   - **Why it's a good control:** the Hi-C allele rescue is off above ploidy 2, so there are no projected pairs, and the result shows whether stage 3 leaves an informative genome alone.
   - **Pass if:** no change outside blind junctions, and every proposal explained at its site.
2. **The contradiction rule at ploidy 3:** where one homolog supports a join and another contradicts it, the junction gets no support and an alarm. The test case is 13Q010 chr8_h2 in `docs/decisions/D10_curation.md`. Also list every blind junction where the three homologs disagree.
3. **A triploid synthetic SV:** two homologs agree and the third carries a real inversion or move across blind gaps, built with the 17Q015 trial 3 method. The veto, or the contradiction rule, must keep the third homolog's SV.
4. **Rebuild only if 1–3 pass:** then `agentssembler compare` against the 13Q010 rebuild of 2026, which RECORD lists as adopted at 0.3.7.

## Results

Append results here as each trial finishes.

### Trial 1: `--decayNorm` alone (2026-11-28)

The reviewer's numbers are confirmed: 15 of 18 groups are identical to the live orders. The three that change are all at blind junctions:
- **g04:** chain0035 flips.
- **g12:** C flips in place, and stays outside X.
- **g16:** the order rearranges and is still wrong; in the new order, B sits next to A.

### Trial 2: stage 3, second version, proposals only (2026-11-28)

**Calibration** (`scripts/hic_calibrate.py`):
- **Ratios:** linked-junction ratio q10 0.0082, q50 0.021, q90 0.070, from 57 junctions with windows kept inside runs.
- **Backgrounds:** in normalised-decay units, between chromosomes 1.1%, 3.9%, 8.1%, 21% and 33% of cis contact at 1, 5, 10, 20 and 25 Mb. Between homologs it is 1.55 times that.

**All 9 chromosomes, three variants** (`--decayNorm` with shared pairs kept at the homolog background; `--decayNorm` with shared pairs excluded; live decay with shared pairs kept):
- Only g12 and g16 get proposals. Every other group is unchanged.
- All variants propose the same junctions, which are the hand-derived order: chr2_h1 X S0 A B C D rest, chr2_h2 A B C D rest.
- **chr2_h1:** the created C→B junction (`chain0185-|chain0260-`) has homolog support and Hi-C confirmation, with 16 cross pairs against 10.9 expected at the median ratio. C's own veto term is +64 (n=223) with shared pairs kept, and 0 (n=0) with them excluded, since all of C's informative chains are shared.
- **chr2_h2:** homolog support goes from 2 to 3 (1 to 3 with live decay). Veto terms are −3.5 (n=674), +20.6 (n=308) and 0, with shared pairs kept.
- **chain0250:** no homolog lift (its allele chain0217 is unassigned). It stays at the scaffold start and gains a new neighbour (A), which the no-lift side rule allows.

**Rules changed from the review's version, and why:**
- **Breaking a junction:** a junction may be broken when Hi-C "doubts" it (cross ≤ 1 and P(X ≤ cross | median expectation) < 0.2), not only when it's blind at q90. Under `--decayNorm`, the X|C junction has 0 cross pairs where 2.1 are expected at the median ratio and 7.2 at q90. The q90-only rule called it visible and locked C to X. A junction with no cross pairs where some are expected is evidence against the adjacency, and the veto still protects any moved run.
- **No-lift runs:** a run with no homolog lift keeps every other run on the same side of it. This replaces "unsupported created junctions only if the moved runs gain support". That earlier rule let the synthetic insertion be ejected by moving its flank instead.
- **Per-run veto:** the veto judges each moved run on all its own terms. Otherwise another run's gain could cover its loss: chain0031 at 86 pairs slipped through in a 2-run move before this fix.

**Code fixes:**
- the lookup walks into the run;
- the veto is cumulative against the order before stage 3;
- every pair of moves is tried for groups of up to 8 runs;
- the weighted common subsequence picks the moved runs;
- `hic()` counts stage 2 pairs;
- the contradiction rule raises an alarm.

The negative position LLRs remain; they are report-only. With low-information and projected pairs counted, g12 run 3 is still −1,598. That is the compaction bias of the pair-only likelihood, not the spacer bug alone.

### Trial 3: synthetic tests (2026-11-28)

**Inversions** (`diag/synth.py`): the homolog's allele blocks of one run are mirrored, and breakpoint windows are masked so the junctions are blind. Stage 3 starts from the live order (`--orderIn`). Veto threshold 10.

| run | size | own pairs kept: veto term (outcome) |
|---|---|---|
| chain0031 | 4.66 Mb | 979: −101 (kept); 267: −30 (kept); 86: −12 (kept); 25: −4 (flipped) |
| chain0033 | 4.41 Mb | 3677: −410; 1063: −118; 367: −36 (all kept); 113: −8.7 (flipped) |
| chain0044 | 2.58 Mb | 623: −48 (kept); 202: −9.9, 71: −4.2, 24: −1.7 (flipped) |
| chain0037 | 3.37 Mb | no homolog-supported move arises, so it isn't a test |

So protection needs roughly 100–600 own pairs, depending on the run, at about −0.05 to −0.11 per pair. A threshold of 5 would protect chain0033 at 113 pairs and chain0044 at 202. The smallest chr2 term is −3.5, so a threshold of 5 would still pass chr2, but with little margin.

**Ejection:** on 17Q015 neither candidate insertion (g18 run 4, g14 run 2) has flanks that lift into one homolog run, so the trap can't arise on real data. It is covered by the unit test instead.

**Unit tests** (`tests/test_units.py`, all on a synthetic diploid):
- `test_stage3_blind_homolog_order`: a blind order is proposed in the homolog's order and not applied.
- `test_stage3_keeps_inversion_hic_sees`: a real inversion that Hi-C sees is vetoed.
- `test_stage3_no_ejection`: an insertion isn't ejected. This test failed before the no-lift rule.

The suite passes: 62, with 1 skipped.

**Still to do before trial 4:**
- wire stage 09: calibration, then stage 3 proposals, then D09 acceptance through order edits;
- a report.py table;
- docs (D09, D12, IMPROVING, RECORD);
- the user's choice of veto threshold, shared-pair rule and whether `--decayNorm` is on by default.

### Review 2 checked (2026-11-29)

The reviewer's commit `00ec2a0` was checked against [REVIEW_2.md](REVIEW_2.md), the stage 06 and 08 scripts, and reruns.

- **Tests:** 68 pass and 1 is skipped. `gen_scripts_doc.py --check` passes.
- **Shared-chain coverage:** `12_shared/chain_stats.tsv` rows for shared copies are copies of the pre-split `10_groups/chain_stats.tsv` row (made from `12_broken` pairs). So `trans_per_mb × L / dosage` is the right per-copy target.
- **Trial 2:** reproduced exactly with `calib_v2.tsv` (per-group `bg_hom`, g12/g16 3.55e-18, g14 6.83e-18):
  - only chr2 gets proposals, with the same junctions as before (same checksum), and there are no alarms;
  - g12 C: +33.3 (n=223, z=+4.7);
  - g16: −5.0 (n=674, z=−0.9) and +41.5 (n=308, z=+6.7);
  - live decay: +37.1; and −0.8, +43.6, +30.1.
- **Trial 3:** the inversions reproduce the reviewer's table to 0.1. `--vetoZ 2` and `--vetoZ 0` give the same outcome in all 12 cases. The protection floor at `--vetoLLR 5` is chain0031 ≥ 86 own pairs, chain0033 ≥ 113, chain0044 ≥ 202.
- **`diag/synth.py`:** now takes the calibration from `SYNTH_CALIB`, and `run_s3.sh` no longer names a scratch path.

**Notes from the check** (none blocks the plan):
- **`pcdf`:** it returns 1.0 for k ≥ λ, so it is a lower-tail test helper, not a CDF. That is safe for its one use (< 0.01).
- **Pruning in `moves()`:** it also drops two-step paths that break and then restore an unbreakable junction, so "100% of candidates" isn't strictly true. The final filters are unchanged.
- **The interrupted-run contradiction:** it applies at every ploidy, not only at 3 or more. It is conservative where a homolog run continues into sequence missing on this haplotype.
- **The exemption from `keeps_sides`:** low-information runs under 500 kb with no lift are now exempt. No 17Q015 case needed it. It relaxes the ejection guard for small satellites, so any proposal that moves such a run should be listed at D09; check this on 13Q010.
- **The Vuong variance:** it treats pairs as independent. Clustered pairs make |z| too large, so the gate is closer to `--vetoZ 0` and errs toward protecting.
- **Trial 4 naming:** REVIEW_2's Trial 4 says "through 13_validate". The stages are 13_rawreads and 15_validate, and D12 follows 15.

### `--decayNorm` as default: tested on both genomes (2026-11-29)

**Determinism:** without `--decayNorm`, the branch's `hic_order.py` reproduces all 27 live 13Q010 groups exactly, and all 18 live 17Q015 groups (Trial 1).

**Orders with `--decayNorm`:** 41 of 45 groups are identical. The 4 that change all change at Hi-C-blind placements:

| genome | group | change | reference check (diagnostic only) |
|---|---|---|---|
| 13Q010 | g12 | chain0124 moves to the far end; it is low-information, and its pairs are spread evenly along chain0017 with contacts to other chromosomes, so its position is not in its Hi-C; position LLR 303.6 → 0.6 | neutral (no reference hits) |
| 17Q015 | g04 | satellite chain0035 flips | neutral |
| 17Q015 | g12 (chr2_h1) | C flips in place | worse: up/down 1/32 → 14/19 |
| 17Q015 | g16 (chr2_h2) | B joins A (a correct adjacency) | slightly better: 5/26 → 4/27 |

**Stage 3 proposals are identical under either curve on both genomes.** On 17Q015 both curves give the hand-derived chr2 order. On 13Q010 neither proposes anything. (Stage 3's veto always uses the normalised curve.)

**Verdict: don't make `--decayNorm` the default for stages 1 and 2.**
- The model fix is real: it matches the confirmed neighbour's contact gradient.
- But it changes only placements Hi-C can't see, with no net gain on two genomes: one better, one worse, two neutral.
- Stage 3 now decides those placements.
- Changing the default would disturb comparisons with recorded builds for no measured benefit.
- It stays an option. Its evidence goes to IMPROVING, to revisit with a count-based Hi-C model.

### 13Q010 Trial 2: stage 3 proposals (2026-11-29)

**Inputs:** everything stage 09 needs is still present after the cleanup (pairs, chain stats, allele blocks, decay histogram, orders). Nothing had to be regenerated.

**Calibration** (`hic_calibrate.py`):
- linked-junction ratio q10 / q50 / q90: 0.040 / 0.081 / 0.159 (77 junctions), about 4× 17Q015's;
- `bg_inter`: 1.7% / 5.4% / 10.2% / 19.5% of cis contact at 1 / 5 / 10 / 20 Mb.

**There are no shared copies at ploidy 3** (no '.' chains). So the dosage-2 shared-chain test in REVIEW_2's 13Q010 Trial 3 can't be run on this data.

**Result:**
- No proposals, under either curve.
- Of 36 Hi-C-set junctions, 4 are blind, and none of those has homolog support.
- No depth-2 alarm.
- No large low-information run blocks anything.

**Contradiction alarms:**
- **g22 (chr1_h2) `chain0134|chain0010`:** Hi-C confirms the junction (219 cross pairs). g21 agrees: its ends lift 45 kb apart, facing each other. g23 contradicts by orientation: chain0010's start lifts facing away, about 150 kb from chain0134's end. This is the same-run rule, not the interrupted-run rule. Stage 3 rightly doesn't act. It is a possible small inversion near the start of chr1 on h3 relative to h1/h2, and it isn't in 13Q010's `sv_calls.tsv`.
- **g21 `chain0141|chain0178`:** Hi-C confirms it (35 cross pairs), and **both** other homologs contradict it. No alarm fires, because the alarm needs one homolog to agree. **The D09/D12 report should list every contradicted junction, not only the disagreements.**

### 13Q010 Trial 3: triploid synthetic inversions, with both homologs collinear (2026-11-29)

Before the informativeness gate (veto 5, z 2, 500 kb breakpoint masks):

| run | size | own pairs: veto (outcome) |
|---|---|---|
| chain0075 | 3.76 Mb | 7835: −147 kept; 780: −22 kept; 249: −4.8 **flipped**; 80: **flipped** |
| chain0081 | 3.36 Mb | 6746: −333; 677: −31; 218: −8.5 (all kept); 78: +0.4 **flipped** |
| chain0112 | 2.08 Mb | 3054: −23 kept; 311: −3.8 **flipped**; 91, 41: **flipped** |
| chain0086 | 3.17 Mb | 6152: **+22.0 (z +1.4) flipped**; at every fraction, **flipped** |

- **The veto is weaker per pair on 13Q010:** −0.008 to −0.05 per pair, against −0.08 to −0.11 on 17Q015.
- **chain0086 can't be protected by its pairs at all.** Unmasked, its Hi-C-only orientation LLR is 499, with 193 and 148 cross pairs at its junctions. Once 500 kb at each breakpoint is masked, its remaining pairs have the same profile toward partners on both sides: they peak 1.6–2.6 Mb along the chain. So the interior carries no orientation signal, and even the pair-only score prefers the flip (−197).
- **Protection depends on the run's interior gradient, not only its pair count.**
- **The masks matter:** with 100 kb masks, or none, the junctions keep their cross pairs, stay unbreakable, and no move is proposed.

### Informativeness gate: `--maxInformative 0.5` (2026-11-29)

**The rule:** stage 3 never moves a run with half or more of its bp in unique (unshared) chains at or above `--minWithin`.
- **chr2's moved runs** have 0% (chr2_h1 C), 10% (chr2_h2 D C B) and 0% (A) unique informative bp.
- **Every synthetic target** on both genomes is 100%.
- This matches the original brief: homolog evidence acts only where Hi-C can't see the runs.

**With the gate on:**
- the 17Q015 chr2 proposals are unchanged (both curves);
- 13Q010 has no proposals and the same alarm;
- **none of the 28 synthetic inversions** (12 on 17Q015, 16 on 13Q010, all fractions) is proposed, and each log reports "would move a run Hi-C can see".

**Tests:** the unit tests turn the gate off where they test later rules (`--maxInformative 1.01`). A new test, `test_stage3_never_moves_a_run_hic_can_see`, checks the gate itself. 69 pass and 1 is skipped.

**What the gate gives up:** a real inversion of a run made mostly of low-information sequence still depends on the veto, which can't see it either. Such SVs are undetectable by Hi-C in any case, and every homolog-set junction is listed for D12.

### Simplification (2026-11-29, agreed with the user)

**Removed:**
- the veto: the conditional likelihood of the moved runs' own pairs, the background levels, the per-copy shared-chain coverage, and the Vuong z gate, with their options (`--vetoLLR`, `--vetoZ`, `--sharedVeto`);
- `hic_calibrate.py` now writes only the three linked-junction ratio quantiles (and takes no chroms or decay files).

**Why:** with the informativeness gate, the veto never decided a case, real or synthetic. Where stage 3 acts (Hi-C-poor runs), it has almost no pairs to judge with. It was the most complex part and where both reviews found bugs, and it would have put n/z/LLR columns in front of the D09 agent for no decision.

**Changed:**
- `--maxInformative` 0.5 → **0.25**: the chr2 runs are at most 10%, and the synthetic targets 100%.
- **Every contradicted junction is now listed** (`# CONTRADICTED ...`), with its cross pairs and whether Hi-C confirms it or is blind, not only junctions where homologs disagree.
- **The proposals table lists each created junction's evidence** (`homolog` / `Hi-C` / `no-lift run`, support, cross pairs) in place of veto terms.

**Size:** `hic_order.py` goes from 748 to 651 lines (main has 259); `hic_calibrate.py` from 121 to 55.

**Rerun:**
- **Tests:** 66 pass and 1 is skipped. The veto tests were removed and the calibration test rewritten. The gate test, `test_stage3_never_moves_a_run_hic_can_see`, now carries the "real inversion is kept" case.
- **17Q015, all 9 chromosomes:** the chr2 proposals are unchanged (same junction checksum, e0b214a5). `CONTRADICTED` lists exactly the three wrong chr2 junctions in the live order: blind, with a homolog contradicting. That one line would have flagged chr2 at D09 on its own.
- **13Q010:** no proposals. `CONTRADICTED` lists g21 `chain0141|chain0178` (both homologs contradict, Hi-C confirms) and g22 `chain0134|chain0010` (one agrees, one contradicts, Hi-C confirms).
- **Synthetic inversions:** none of the 28 (both genomes, all pair fractions, no `--decayNorm`) is proposed; all are stopped by the gate.

### Stage 09 wiring (2026-11-29)

- **`settings.homolog_order`** (default true, ploidy 2 and up), exported as `AS_HOMOLOG_ORDER`.
- **`stages/09_order.sh`:** after stages 1–2 and `order.raw.tsv`, it runs:
  - `hic_calibrate.py` → `by_chrom/hic_calibration.tsv`;
  - stage 3 per chromosome (`--orderIn order.raw.tsv`, measured pairs first);
  - the merge into `order_runs.tsv`, `order_junctions.tsv`, `order_proposals.tsv`, `order_stage3.txt` (proposals, CONTRADICTED lines, gated moves) and `order_proposals.edits.tsv` (one ready `order` row per proposal).

  Then the order edits are applied as before, now also writing `order_homolog_junctions.tsv`.
- **`apply_order_edits.py`:**
  - a new `order` action sets a group's whole order (it must name each placed chain once), resets those rows' LLRs, and lists the adjacencies it creates;
  - `unplaced_in_group` rows now keep rank `.` and stay last (before, any edit renumbered them).
- **`build_scaffolds.py --homologJunctions`** (passed by stage 10 when the file has rows): those Hi-C gaps get AGP evidence `unspecified`. Gap kinds and everything downstream are unchanged.
- **The D09 report (`report.py`, `stage3_report`):**
  - proposals with their created-junction evidence and whether they are accepted, with an alarm for each one not accepted;
  - contradicted junctions Hi-C cannot see, as an alarm;
  - junctions Hi-C confirms, as D12 candidates;
  - contradictions an accepted edit removed, as resolved;
  - gated moves.
- **Docs:** D09 (stage 3 section and the `order` edit), D12 (homolog-set junctions are undetermined; contradicted Hi-C-confirmed junctions are candidates), SETTINGS (`homolog_order`), LAYOUT (the new outputs and the `order` action), IMPROVING (`--decayNorm` and the veto under "Not worth repeating", the synteny entry reconciled, the count-based likelihood as an open question). SCRIPTS is regenerated.
- **Tests:** `test_apply_order_edits_order` and `test_build_homolog_gap_evidence` added. 68 pass and 1 is skipped.

**Checked on a scratch work directory** (stage 09 inputs symlinked from 17Q015, the real `09_order.sh` with the live settings):
- 41 s for the whole stage;
- `order.raw.tsv` identical to live in all 18 groups;
- the same two chr2 proposals and three CONTRADICTED lines.

With both `order_proposals.edits.tsv` rows copied into `edits/order_edits.tsv` and the stage rerun:
- g12 and g16 are reordered, with the 5 created junctions in `order_homolog_junctions.tsv`;
- the report shows both proposals as accepted and the three contradictions as resolved, and raises no alarm.

### Trial 4: full 17Q015 rebuild with both chr2 proposals accepted (2026-11-29)

**Setup:**
- Work directory `/home/stewarz2/research/genomes/17Q015/trial4_workdir`: an rsync copy of the live directory without `archive/`. The live directory was not touched.
- Driver: this branch's `bin/agentssembler`; the run log is `../trial4_run.log`.
- `reset 09_order`, then the two `order_proposals.edits.tsv` rows were added to `edits/order_edits.tsv` (with full reasons) and the stage rerun.
- Every decision D09–D12 was recorded `--by claude`, each comparing against the live decision. The run stops at D13, which is the user's.

**Two defects the rebuild exposed, both fixed on this branch:**
- **fe7925a (AGP labelling):** the builder leaves out low-information chains, so a homolog-set adjacency can end up as a gap between other chains. The `unspecified` evidence now applies when either end of the gap is a homolog-set end.
- **bf12546 (LLRs after an `order` row):** the `order` action reset the LLRs of every chain in the group. chain0171 (202 kb, position LLR 994, never moved by stage 3) then fell below `--minLLR` and was built as `unplaced:hic_not_decisive`, so chr2_h2 lost 202 kb.
  - Chains the edit leaves in place (the bp-weighted longest common subsequence of chain and orientation) now keep their LLRs.
  - Only moved chains get 0, and only new adjacencies get `end_link edit`.
  - After the fix: `reset 09_order --keepDecision`; D17/D15/D16 were re-recorded (their inputs byte-identical); the order and the homolog junctions are unchanged.

**Result:** the final assembly is the live one with the chr2 0–9 Mb block reordered.
- Outside chr2, the final AGP (components and gaps) is identical to live, and so are the fasta index and all validation inputs.
- chr2_h1 and chr2_h2 keep their exact live lengths (35,593,602 and 32,952,907 bp).
- chr2_h2 6.27–32.95 and chr2_h1 9.07–35.59 are byte-identical to live.

| `agentssembler compare` | Trial 4 | live |
|---|---|---|
| assembly, telomeres, compleasm, gene copies, unplaced | identical | |
| inverted homolog blocks | 5 | 9 (the four chr2 ones gone) |
| depth, specific windows >1.5x | 0.49% (CV 0.196) | 0.78% (CV 0.202) |
| depth, shared windows: median, CV | 140.7, CV 0.179 | 136.0, CV 0.239 |
| depth, mixed windows: median, CV | 122.3, CV 0.175 | 113.7, CV 0.256 |
| chains reading 2x over ≥100 kb | 14 | 23 |
| 2x depth windows: chr2_h1, chr2_h2 (other scaffolds identical) | 16, 11 | 33, 29 |
| shared sequence: chr2_h1, chr2_h2 | 2.33 Mb, 2.63 Mb | 2.30 Mb, 2.28 Mb |

**chr2 0–9 Mb:**
- **h1 against h2:** chr2_h2 0–7.00 Mb aligns '+' to chr2_h1 3.08–9.87 Mb, split only at the homolog-set gap chr2_h1:5.58. chr2_h1 0–3.08 (X and S0) has no h2 counterpart; on h2, only chain0250 (128 kb, unplaced) is S0.
- **Murcott (post hoc, diagnostic only):**
  - chr2_h1 1.07–35.56 aligns '+' to 0.01–34.47; X (0–1.07) has no hit.
  - chr2_h2 0–12.35 aligns '+' to 2.00–13.97.
  - In live, each haplotype was three pieces, with h2 0–6.27 reversed.
- **D16 tail:** chain0185- now fills the C|B gap with a graph path (chain0200 > chain0196 > chain0127, 357 kb). That is independent graph support for the new adjacency.
- **Raw reads (D18):**
  - no spanning read at any of the four homolog-set gaps (as at their Hi-C-only predecessors);
  - tails only into the homolog: chr2_h1:5583711, 2 reads into the h2 allele utg000479l, which is ~50 kb longer;
  - the live alarm at chr2_h1:2563421 (11 of 17 tails into telomeric chain0062) is gone with the gap. chain0062 beyond the chr2_h1 start stays a D13 candidate. chr2_h1 has no telomere at its start, in both builds.
- **D12:**
  - the homolog_block_order row is `not_supported` and resolved;
  - the four homolog-set junctions are undetermined for SVs;
  - the other 9 rows were re-tested and are unchanged, including the chr2_h2 14.87–15.83 inversion (medium);
  - no Hi-C-confirmed contradicted junctions.

**Verdict:** with stage 3 wired in and its proposals accepted, the pipeline fixes the chr2 block order. Nothing else in the assembly changes, and the depth evenness on chr2 improves. Adopting the trial build in place of live is the user's D13 call. The 13Q010 rebuild is not needed: stage 3 proposes nothing there.

### chain0062 at the chr2_h1 start: raw reads across the fork (2026-11-29)

This asks whether the telomeric satellite chain0062 continues chr2_h1 past X. Full numbers are in RECORD, "Raw reads across a fork at a bare scaffold end"; the scripts are `diag/fork_constructs.py`, `fork_windows.py` and `fork_anchor.py`, with the inputs in the session scratchpad.

**Method:** the 6,970 raw reads that touch the region were aligned (lr:hq, `--eqx`, secondaries) to three constructs: X + utg000068l + chain0062, X + utg000068l + chain0063, and X + utg000067l + utg000340l (the current tip). Identity was compared in equal windows on each.

**Findings:**
- utg000067l and utg000068l are identical for 37.5 kb past X, and that stretch includes utg000068l's overlap with chain0062's end. So the live build's tail signal (11 of 17 tails into chain0062) is explained by shared sequence.
- Reads starting in X and crossing the divergence: 2 toward chain0062/0063, 3–5 toward the current tip.
- chain0062 and chain0063 are 98.4% identical.
- No read reaches chain0062's body.

**Verdict:** raw reads do not decide it. Trial 4's `curation_targets.tsv` row is updated; leaving it as is stays the recommendation for D13.

**For the process:** the useful part is the check on tails, not a new decision. Read tails into an unplaced chain can come from sequence the edge already shares with it. IMPROVING lists this under "Tested" and, as "Not yet tried", tails from forks inside chains.
