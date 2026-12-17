# 15_validate: Validation on final files

15_final_raw/14Q044.final.agp scaffolds=18 size=616.2Mb gaps=32 gap_bp=3200 contigs=50 ctgN50=21.67 scafN50=35.81

Telomeric ends 35 of 36; telomere to telomere 17 of 18.

compleasm h1: S:98.93%, 2775 D:0.64%, 18 F:0.14%, 4 I:0.00%, 0 M:0.29%, 8 N:2805

compleasm h1_unloc: S:98.93%, 2775 D:0.64%, 18 F:0.14%, 4 I:0.00%, 0 M:0.29%, 8 N:2805

compleasm h2: S:98.61%, 2766 D:0.82%, 23 F:0.18%, 5 I:0.00%, 0 M:0.39%, 11 N:2805

compleasm h2_unloc: S:98.61%, 2766 D:0.82%, 23 F:0.18%, 5 I:0.00%, 0 M:0.39%, 11 N:2805

compleasm unplaced: S:0.50%, 14 D:0.00%, 0 F:0.18%, 5 I:0.00%, 0 M:99.32%, 2786 N:2805

Complete per haplotype number: 99.57%, 99.43%; not complete in all sets 28.

Complete per set, best numbering: 99.43%, 99.57%; not complete in all sets 28.

set1: C.murc_hap1_01_h1 C.murc_hap1_02_h1 C.murc_hap1_03_h2 C.murc_hap1_04_h1 C.murc_hap1_05_h2 C.murc_hap1_06_h2 C.murc_hap1_07_h2 C.murc_hap1_08_h2 C.murc_hap1_09_h1

set2: C.murc_hap1_01_h2 C.murc_hap1_02_h2 C.murc_hap1_03_h1 C.murc_hap1_04_h2 C.murc_hap1_05_h1 C.murc_hap1_06_h1 C.murc_hap1_07_h1 C.murc_hap1_08_h1 C.murc_hap1_09_h2

Gene copies short of 2 per gene, on any scaffold: 28 of 5610 (0.50%), in 19 genes; 3 of them complete in unplaced; absent from all scaffolds 9.

Unlocalized scaffolds, part of the assembly handed over (leaving them out is the user's call, D13): Unlocalized: 2 chains, 0.29 Mb as 2 sequences (16_validate/unloc/14Q044.unloc.fasta); by phase: opposite_placed 2 (0.3 Mb); left unplaced 4 (unloc.skipped.tsv); allele conflicts 0. Phase is not known for arbitrary_* sequences.

  C.murc_hap1_02_h2: 2 sequences, 0.29 Mb

Specific-pair homolog fraction: 0.1284

Inverted homolog blocks to test: 3 (sv/inv/merged.tsv, sv/bp_reads.tsv, sv/inversion_test.txt).

Hand the user the Juicebox files and the SV table (D13).

## Alarms

- 2 Hi-C gaps would close if two chains swapped homologs (13_scaffold/rescue_swaps.tsv): C.murc_hap1_05_h1:39143577 chain0021b (-) <-> chain0028 (-), C.murc_hap1_05_h1:39143577 chain0028b (-) <-> chain0021 (-). The graph links both pairs the other way. Neither the graph link nor a Hi-C allele call is proof where haplotypes are near-identical: read the junction reads. Hand the choice to D13, unless the user already answered at D16 (a swap is a group edit and `reset 08_bridges`).
- C.murc_hap1_01_h2 is 1.4 Mb (5%) shorter than its longest homolog, with 3 gaps: look behind, or say why not (D11).
- C.murc_hap1_08_h2 is 2.2 Mb (6%) shorter than its longest homolog, with 2 gaps: look behind, or say why not (D11).
- C.murc_hap1_09_h2 is 5.2 Mb (14%) shorter than its longest homolog, with 1 gap: look behind, or say why not (D11).
- Unplaced tangle of 6 chains, 3.11 Mb, graph contacts {'C.murc_hap1_02_h1': 25} (unplaced_components.txt). Report it; do not place it on this alone.
- Hand tables from before a reset: archive/20261217_101644/16_validate/sv/sv_calls.tsv, archive/20261217_181235/16_validate/sv/sv_calls.tsv, archive/20261217_101644/16_validate/curation_targets.tsv, archive/20261217_181235/16_validate/curation_targets.tsv. Re-test each row against this build and write the result in the new tables. Do not copy rows across: scaffold names and coordinates may have changed (D12, D13).

## Decisions

- D12: docs/decisions/D12_sv_calls.md
- D13: docs/decisions/D13_user_decisions.md
