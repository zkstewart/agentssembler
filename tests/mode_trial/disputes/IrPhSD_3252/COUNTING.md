# How the verdicts are counted (written 2026-12-28, after the verdicts were in and before they were put together with key.tsv)

- The rules are those of the pilot (`../14Q044/COUNTING.md`). `scores.tsv` gets the `verdict` column as disputes won and lost, and the `near_exact` totals go beside it. If the two would give a different answer to "at least as many won as lost", this genome's disputes are reported as not deciding that mark.
- "neither" and "cannot" are counted, and are won by nobody.
- Each comparison counts its own places. The number of separate pieces of evidence, from the judge's groups in `METHOD.md`, is given in words.
- P39 and P45, where the judge says that the evidence points against one version but the rule gives no verdict, stay "cannot". They are named in words.
- `places.md` was printed too narrow at 21 places, found by the judge before any verdict. `places_wide.md` holds all 46 again, with X and Y as before; the verdicts rest on it. The orchestrator had seen the key by then, but no verdict existed.
- No verdict changes after this, unless a check finds an error; then the change and its reason are listed here.

# What came out (added after the key was put together with the verdicts)

| Comparison | Places | Won | Lost | Neither | Cannot | Won/lost with near-exact overlaps |
|---|---|---|---|---|---|---|
| raw, B against A | 1 | 0 | 0 | 0 | 1 | 1 / 0 |
| guided, B against A | 4 | 2 | 0 | 0 | 2 | 2 / 0 |
| raw, C against B | 28 | 2 | 2 | 0 | 24 | 2 / 2 |
| guided, C against B | 30 | 3 | 1 | 0 | 26 | 3 / 1 |

- **C against B, both levels:** 5 won and 3 lost, the same with near-exact overlaps. Won: P24, P26 (raw), P05, P09, P38 (guided). Lost: P03, P33 (raw), P41 (guided). P09 and P26 are one piece of evidence, and so are P33 and P41, which leaves 4 pieces to 2.
- **It hangs on one clause of the rule.** At P09, P24, P26 and P38 joint places chains by graph links and cluster leaves them out, and the brief lets a link decide "where only one version uses it". P33 is of that kind the other way. Without those five places C against B is 1 won (P05) and 2 lost (P03, P41).
- **B against A:** P40 and P41 are one piece of evidence, and both follow from hand edits: B's agent placed chain0047b on both haplotypes, and A's join of chain0047 to chain0012 came from the search only after A's agent had linked chain0012 to chain0002. They say little about search against count. With P28 undecided, this genome has no dispute that tests the ordering.
- **50 of the 58 comparisons of C and B cannot be told.** 12 of the 46 places are one swap of arms on one chromosome, and 6 are another. The haplotypes are identical there for longer than any read, so nothing the judge may use can say which grouping is right.
- **P39, P45:** no verdict by the rule; the evidence points against B at P39 (guided, against A) and against C at P45 (raw).
- No verdict rests on the read test. P33, P40 and P41 rest on reads across a cut unitig, the others on graph links.
