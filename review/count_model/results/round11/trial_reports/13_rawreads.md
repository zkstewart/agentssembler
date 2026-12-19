# 13_rawreads: Raw reads at gaps, join audit

Joins audited: 0; suggested pass 0. Table: 17_raw_reads/audit.tsv.

gap: 25 sites; with a q20 spanning read: raw 3, corrected 3; median q20 spanners per site raw 0, corrected 0.

ctl: 844 sites; with a q20 spanning read: raw 667, corrected 670; median q20 spanners per site raw 31, corrected 33.

## Alarms

- 2 gap edges have read tails mostly entering another scaffold (17_raw_reads/gap_tails.tsv). Usually homologs at divergent ends, or repeats.

## Decisions

- D18: docs/decisions/D18_raw_read_joins.md
