# 12_fill: Read filling and final files

Outcomes: no_span/no 39, reads_overlap/yes 2, too_few_reads/no 2, inconsistent/no 1

15_final/14Q044.final.agp scaffolds=18 size=616.2Mb gaps=42 gap_bp=4200 contigs=60 ctgN50=18.32 scafN50=35.81

## Alarms

- C.murc_hap1_08_h2 is 2.0 Mb (6%) shorter than its longest homolog, with 5 gaps: look behind, or say why not (D11).
- C.murc_hap1_09_h2 is 5.2 Mb (14%) shorter than its longest homolog, with 1 gap: look behind, or say why not (D11).
- C.murc_hap1_01_h2:11078122 left edge: 2 of 3 q20 read tails enter unplaced_chain0188 (14_readfill/gap_tails.tsv). A candidate only: test the graph path, homolog and Hi-C (D11).

## Decisions

- D11: docs/decisions/D11_gap_closures.md
