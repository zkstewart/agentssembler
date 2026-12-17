# 13_rawreads: Raw reads at gaps, join audit

Joins audited: 2; suggested pass 2. Table: 17_raw_reads/audit.tsv.

gap: 44 sites; with a q20 spanning read: raw 5, corrected 5; median q20 spanners per site raw 0, corrected 0.

ctl: 1200 sites; with a q20 spanning read: raw 981, corrected 984; median q20 spanners per site raw 32, corrected 33.

## Alarms

- C.murc_hap1_01_h2:11078122 left edge: 3 of 5 q20 read tails enter unplaced_chain0188 (17_raw_reads/gap_tails.tsv). A candidate only: test the graph path, homolog and Hi-C (D11).
- 2 gap edges have read tails mostly entering another scaffold (17_raw_reads/gap_tails.tsv). Usually homologs at divergent ends, or repeats.

## Decisions

- D18: docs/decisions/D18_raw_read_joins.md
