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
