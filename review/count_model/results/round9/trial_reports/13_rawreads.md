# 13_rawreads: Raw reads at gaps, join audit

Joins audited: 0; suggested pass 0. Table: 17_raw_reads/audit.tsv.

gap: 32 sites; with a q20 spanning read: raw 3, corrected 3; median q20 spanners per site raw 0, corrected 0.

ctl: 1081 sites; with a q20 spanning read: raw 856, corrected 858; median q20 spanners per site raw 32, corrected 33.

## Alarms

- 2 gap edges have read tails mostly entering another scaffold (17_raw_reads/gap_tails.tsv). Usually homologs at divergent ends, or repeats.

## Decisions

- D18: docs/decisions/D18_raw_read_joins.md
