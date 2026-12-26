# How the verdicts are counted (written 2026-12-27, before key.tsv was opened for scoring)

- `scores.tsv` gets the `verdict` column (the rule as written) as the disputes won and lost. SCORING.md is not changed.
- The `near_exact` totals go beside them, as a separate measure. If the two would give a different answer to "at least as many won as lost", this genome's disputes are reported as not deciding that mark.
- "neither" and "cannot" are counted, and are won by nobody.
- Places that rest on the same pair of joins (P12, P13, P22; P04 and P16) are one piece of evidence. Each comparison counts its own places; the number of separate pieces is given in words.
- P17, P20 and P32 are filled in when the last jobs end. No other verdict may change after the key is opened, unless a check finds an error; then the change and its reason are listed here.

# What came out (added after the key was opened)

| Comparison | Places | Won | Lost | Neither | Cannot | Won/lost with near-exact overlaps |
|---|---|---|---|---|---|---|
| raw, B against A | 6 | 6 | 0 | 0 | 0 | 6 / 0 |
| guided, B against A | 4 | 2 | 0 | 0 | 2 | 2 / 0 |
| raw, C against B | 12 | 4 | 4 | 1 | 3 | 3 / 4 |
| guided, C against B | 10 | 5 | 3 | 0 | 2 | 1 / 1 |
| guided, B2 against B1 (noise) | 3 | 1 | 2 | 0 | 0 | 0 / 2 |

- **C against B, both levels:** 9 won and 7 lost by the rule as written, 4 and 5 with near-exact overlaps. The two answers differ, so by the rule above this genome does not decide the mark.
- P09 and P24 are places in both levels of C against B. P12 and P22 are one piece of evidence.
- P17, P20 and P32 depend on the check that a read must be anchored on both sides of the join. The brief asked for it, but the judge's rule as first written left it out. Without it these three turn round: B against A would be 5 to 1 (raw) and 1 to 1 (guided), and C against B 5 to 3 (raw).
- No verdict rests on reads: the identical stretches at the disputed joins are longer than nearly all of them.
