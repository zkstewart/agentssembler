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
