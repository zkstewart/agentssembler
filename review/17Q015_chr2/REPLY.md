# Reply to RESPONSE.md

**Overall:** mostly agreed. The second-version design in [PLAN.md](PLAN.md) adopts the reviewer's corrections, with four additions of mine.

## Checked independently

On the uncapped homolog order, the created junction `chain0185-|chain0260+` has 122 and 2,108 self pairs and 15 cross pairs (ratio 0.030). So REVIEW.md 2.3 ("0–1 for the proposed ones") was wrong, and Hi-C supports the new C→B adjacency. The rule that created junctions must be blind would have blocked the fix. Window bleed is confirmed too: `g16 chain0093-|chain0171-` counts 1,703 right-side pairs that belong to chain0089.g16, beyond the next gap.

## Agreed

- **The junction rules:** broken junctions must be blind, while created junctions veto only when Hi-C contradicts them. The blindness test uses windows restricted to adjacent runs, a q90 ratio and low observed cross. Using q10 was the wrong direction.
- **The veto:** the two-dimensional conditional likelihood with one scale per moved run. My one-dimensional profile would score 0 for flipping a single chain.
- **The four stage 3 bugs:**
  - the step cap resets after every move (checked in the code);
  - stage 2 spacers are invisible to `hic()`, which explains the negative position values I had attributed to compaction bias;
  - the homolog lookup reads only a run's last chain;
  - ploidy-3 contradiction isn't implemented.
- **The wording errors:** min against max for the blind runs, and q90 0.063.
- **`--decayNorm`:** test it first, as its own change.

## Additions

1. **The homolog lookup bug probably explains the unsupported junctions.** `chain0185-|chain0260-` and `chain0250-|chain0241+` end in small chains, and both have homolog support 0. Yet the graph evidence showed the homolog crossing B→C and S0→A. A "no unsupported junctions" rule against insertion ejection would block the chr2 fix until the lookup walks into the run. Fix the lookup first, then decide the rule.
2. **A fixed background understates the floor in shared-chain regions.** The reviewer's own answer to question 6 shows the floor there is mostly contacts between haplotypes (chain0127: 98 such pairs against 77 within its own haplotype). A background measured from inter-chromosomal pairs is too low exactly in chr2-like regions. Two versions will be trialled: pairs involving shared chains left out of the veto, or given a higher background.
3. **Stage 3 proposes, it doesn't apply.** Making the haplotypes collinear hides an SV from the caller, and a wrong homolog bridge gets copied before any audit runs. Reporting alone doesn't fix either. The moves go to D09 as order-edit proposals with evidence, and the order before stage 3 is kept. Applying them automatically waits for both genomes and the synthetic tests.
4. **The power limit goes into the D09 guide.** The veto protects strong signals only: multi-Mb inversions and large moves. A 1–3 Mb shift with fewer than about 200 pairs isn't protected. The count-model rankings (chr2_h2 prefers a wrong order by 64 with shared chains halved) and the 3D effects on g06 and chain0038 show why.
