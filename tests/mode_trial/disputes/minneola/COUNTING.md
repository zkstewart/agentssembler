# How the verdicts are counted (written 2026-12-29, after the first verdicts were in and before they were put together with key.tsv)

- The rules are those of the genomes before (`../14Q044/COUNTING.md`, `../IrPhSD_3252/COUNTING.md`). "neither" and "cannot" are counted, and are won by nobody. `near_exact` totals go beside the verdicts.
- **What is new here:** the sheet was printed wide from the start, so one row can hold several places, and the judge's first `verdict` often repeats one finding at each of them (22 verdicts from about 7 questions, by its own count). At P16, P23 and P27 it says that the verdict comes from joins outside the chain the place is about. That is a fault of the sheet, not of the judge.
- So the judge was asked, still blind, for `own`: the verdict from the joins and the haplotype of the place's own chains alone, and for `question`, the same number where `own` rests on the same joins. **`own` goes into `scores.tsv` as disputes won and lost.** The first `verdict` is given beside it, and the number of separate questions won and lost is given too.
- If `own`, `verdict` and the count by separate questions would give different answers to "at least as many won as lost", this genome's disputes are reported as not deciding that mark.
- Evidence the judge may not use (Hi-C, the homolog) is reported apart, by the orchestrator, and changes no verdict. It bears on chain0052 (P03, P30) and on the join of chain0020 with chain0017 or chain0043 (P22, P32), where the judge says `cannot`. The orchestrator knew that evidence before the verdicts.
- No verdict changes after this, unless a check finds an error; then the change and its reason are listed here.

# What came out (added after the key was put together with the verdicts)

| Comparison | Places | Won | Lost | Cannot | Won/lost by the first `verdict` | Separate questions won/lost |
|---|---|---|---|---|---|---|
| raw, B against A | 6 | 0 | 0 | 6 | 0 / 0 | 0 / 0 |
| guided, B against A | 5 | 3 | 0 | 2 | 3 / 0 (4 / 0 near-exact) | 3 / 0 |
| raw, C against B | 11 | 2 | 2 | 7 | 6 / 1 | 2 / 2 |
| guided, C against B | 17 | 0 | 5 | 12 | 0 / 12 | 0 / 5 |

"Neither" was never given. Counted by `own`.

- **C against B, both levels:** 2 won and 7 lost by `own`, 6 and 13 by the first verdict, 2 and 7 by separate questions. All three give the same answer: more lost than won.
- **Raw C against B is even** by `own` (won P33, P36; lost P12, P18), and well ahead by the first verdict, since joint places chains by graph links that cluster leaves out. The guided builds turn that round: B's agent placed them, with the longer path limit (`hops: 15`) it chose at D09.
- **B against A, guided:** the three won (P14, P24, P28) are all on chr05, where A has gaps at places the path limit of 12 closed off and B's agent raised it. They show what `count` led its agent to do (its flags raised the case), not that `count` ordered these chains better by itself: raw A and B differ at six places and none can be told.
- P15, the 115 kb join of chain0002 to chain0058b that B has and A does not, stays "cannot" by the rule for one difference in 115,324 bases. With near-exact overlaps it is B's.
- No verdict rests on reads. The two haplotypes are identical there for longer than the reads.

# Evidence the judge could not use (by the orchestrator, changes no verdict)

- **chain0052, 2.3 Mb (P03, P30; C against B):** it belongs on chr06, where A and B have it, and not on chr08, where C has it. 111 Hi-C pairs with chain0015 of chr06_h1, 2.29 times those expected, against 20 pairs (1.69) with its neighbour chain0060 in C and less than 1.3 with chain0003. C's place follows chain0022, which the shared start joined wrongly (issues.tsv); all three agents say so in their hand-overs.
- **chain0020 with chain0017 (A, C) or with chain0043 (B) on chr09_h1 (P22, P32):** the evidence is for A and C. Hi-C of the outer 3 Mb of chain0020 falls from 1.1 to 1.3 times expected at the end of chain0017 to 0.65 at the start of chain0043, over 17 Mb; the homolog runs unbroken through that join; both ends lie in one tandem array. B's own agent calls its version probably backwards. `count` made the join of B, raw, in both arms that use it, and `search` made the other. **So the one large ordering difference between `search` and `count` on this genome goes to `search`,** though it cannot be counted as a dispute.
