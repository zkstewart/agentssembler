# 15_validate: Validation on final files

15_final_raw/14Q044.final.agp scaffolds=18 size=613.0Mb gaps=37 gap_bp=3700 contigs=55 ctgN50=18.32 scafN50=35.81

Telomeric ends 35 of 36; telomere to telomere 17 of 18.

compleasm h1: S:98.29%, 2757 D:1.07%, 30 F:0.14%, 4 I:0.00%, 0 M:0.50%, 14 N:2805

compleasm h1_unloc: S:98.50%, 2763 D:1.11%, 31 F:0.14%, 4 I:0.00%, 0 M:0.25%, 7 N:2805

compleasm h2: S:98.29%, 2757 D:0.78%, 22 F:0.25%, 7 I:0.00%, 0 M:0.68%, 19 N:2805

compleasm h2_unloc: S:98.40%, 2760 D:0.82%, 23 F:0.25%, 7 I:0.00%, 0 M:0.53%, 15 N:2805

compleasm unplaced: S:1.32%, 37 D:0.07%, 2 F:0.32%, 9 I:0.00%, 0 M:98.29%, 2757 N:2805

Complete per haplotype number: 99.36%, 99.07%; not complete in all sets 44.

Complete per set, best numbering: 98.86%, 99.57%; not complete in all sets 44.

set1: C.murc_hap1_01_h1 C.murc_hap1_02_h1 C.murc_hap1_03_h2 C.murc_hap1_04_h2 C.murc_hap1_05_h2 C.murc_hap1_06_h2 C.murc_hap1_07_h2 C.murc_hap1_08_h2 C.murc_hap1_09_h1

set2: C.murc_hap1_01_h2 C.murc_hap1_02_h2 C.murc_hap1_03_h1 C.murc_hap1_04_h1 C.murc_hap1_05_h1 C.murc_hap1_06_h1 C.murc_hap1_07_h1 C.murc_hap1_08_h1 C.murc_hap1_09_h2

Gene copies short of 2 per gene, on any scaffold: 44 of 5610 (0.78%), in 34 genes; 18 of them complete in unplaced; absent from all scaffolds 10.

Unlocalized scaffolds, part of the assembly handed over (leaving them out is the user's call, D13): Unlocalized: 18 chains, 3.58 Mb as 18 sequences (16_validate/unloc/14Q044.unloc.fasta); by phase: arbitrary_pair 2 (0.3 Mb), arbitrary_single 5 (0.7 Mb), opposite_placed 11 (2.6 Mb); left unplaced 4 (unloc.skipped.tsv); allele conflicts 0. Phase is not known for arbitrary_* sequences.

  C.murc_hap1_01_h1: 4 sequences, 0.70 Mb

  C.murc_hap1_01_h2: 2 sequences, 0.21 Mb

  C.murc_hap1_02_h2: 2 sequences, 0.29 Mb

  C.murc_hap1_06_h1: 2 sequences, 0.31 Mb

  C.murc_hap1_06_h2: 5 sequences, 0.90 Mb

  C.murc_hap1_08_h2: 2 sequences, 0.64 Mb

  C.murc_hap1_09_h1: 1 sequences, 0.51 Mb

Specific-pair homolog fraction: 0.1284

Inverted homolog blocks to test: 3 (sv/inv/merged.tsv, sv/bp_reads.tsv, sv/inversion_test.txt).

Hand the user the Juicebox files and the SV table (D13).

## Alarms

- C.murc_hap1_04_h2 is 2.3 Mb (7%) shorter than its longest homolog, with 1 gap: look behind, or say why not (D11).
- C.murc_hap1_08_h2 is 2.6 Mb (7%) shorter than its longest homolog, with 4 gaps: look behind, or say why not (D11).
- C.murc_hap1_09_h2 is 4.7 Mb (12%) shorter than its longest homolog, with 1 gap: look behind, or say why not (D11).
- Unplaced tangle of 6 chains, 3.11 Mb, graph contacts {'C.murc_hap1_02_h1': 25} (unplaced_components.txt). Report it; do not place it on this alone.
- Unplaced tangle of 7 chains, 1.21 Mb, graph contacts {'C.murc_hap1_06_h1': 14} (unplaced_components.txt). Report it; do not place it on this alone.

## Decisions

- D12: docs/decisions/D12_sv_calls.md
- D13: docs/decisions/D13_user_decisions.md
