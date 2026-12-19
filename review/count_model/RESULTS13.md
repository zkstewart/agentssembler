# Count model, thirteenth round: is the default path unchanged?

Run 2026-12-18 by Claude (Opus 5.5), as agreed with the user. It follows [RESULTS12.md](RESULTS12.md). The question: before `count-model` (b74c639, 0.3.36) is merged into main, does a build with the default settings (`group_method: cluster`, `order_method: search`) come out as it did?

**In short.** The regression specs could not answer this, so I compared `main` with `count-model` directly, on the user's instruction.
- **The regression specs.** The WatsonsChoice saved build is gone. The 13Q010 saved build survives in an archive, but its spec no longer replays past stage 06 on `main` or on this branch. Both causes are on `main`, from November, and not from this branch (below).
- **The comparison.** Two copies of the adopted 14Q044 build, reset to stage 09 and run to D12, one on `main` (38998e0, 0.3.33) and one on `count-model` (b74c639). They give byte-identical assemblies: scaffold and final AGPs and FASTAs, gaps, telomeres, stats, SV and dosage tables, and the Juicebox `.hic`. Both also equal the adopted build's final AGP, FASTA index, stats and telomeres.
- **What differs.** Only the expected changes: the new stage 9 files, and stage 13's counts of reads across gaps, which now ask for 60% matching bases. Two things the brief did not mention:
  - the 60% rule changes **corrected**-read counts at control sites as well as raw-read counts;
  - the stage 10 and 11 reports gain a line listing chains left out of the scaffolds.
- **Not covered.** No build available has both raw reads and an `overlap:N` row in `edits/order_links.tsv`. So stage 13's `17_raw_reads/overlap_join_reads.tsv` was not exercised (item 4).

## The regression specs (items 1 and 3)

**WatsonsChoice: the saved build is gone.** The spec replays `WatsonsChoice/unitig_assembly`, and [TESTING](../../docs/TESTING.md) already records its deletion. I looked again:
- On the user's machine, including `D:` and the WSL disk's `HISTORICAL/` folder (named by the user), only the later `connector_build` survives, in `HISTORICAL/WatsonsChoice.tar.gz` and unpacked beside it.
- Its inputs and seeded alignments are symlinks into the deleted `unitig_assembly`.
- I did not substitute it: it is a different build, with no spec.

**13Q010: the saved build survives, but the spec no longer replays it.**
- **Where it is:** `HISTORICAL/13Q010.tar.gz` holds `13Q010/unitig_assembly.tar.gz` (7 GB; 14.6 GB unpacked), with every compared file and seed.
- **Missing reads:** the corrected reads, raw BAM and Hi-C reads are gone (only their `.md5` files remain). So I ran `--missingReadsOk --to 11_build` at b74c639, as the last three runs of this spec did (2026-11-16 and 17; their logs are in the same archive: 17 same, 5 different or missing).
- **Local spec copy:** it points the Hi-C reads at empty stand-ins ([diff](results/round13/13Q010/spec_local.diff)). This is safe because `09_hic_map/pairs.tsv.gz` is seeded.
- **Reference:** the saved build's Busk hap1 is not on the machine. The current Busk hap1 differs (other chromosome lengths). Through stage 11 only the seeded alignment to the reference is read, and nothing checks it against the sequence, so the current file stood in for `init`.

It failed twice:

1. **Stage 05 needs a Hi-C BAM** ([log](results/round13/13Q010/regress.first.log)).
   - **Cause:** since 0ece9db (2026-11-19, the Hi-C allele rescue trial), stage 05 maps the Hi-C reads again to make `pairs.rescued.tsv.gz`, whatever the setting.
   - **Workaround:** at ploidy 3 the rescue is refused, and those pairs reach only a report line and a preview copy, none of the compared files. So I seeded an empty `09_hic_map/pairs.rescued.tsv.gz` and resumed.
2. **Stage 06 fails on a seeded mapping** ([log](results/round13/13Q010/regress.resumed.log)): `unitig_depth.py` meets `chain0274` in the seeded `11_ont_chains/ont_vs_chains.paf.gz`.
   - **Cause:** stage 04 now sets aside one more unitig. `utg000711l` (287 kb) moves from `07_chains2/kept2.txt` to `repeat_chains.txt`, leaving 274 final chains in place of 275, with every later chain renumbered.
   - **The commit:** a2d152d on `main` (2026-11-23, "repeat class from every copy in round2"). `round2.py` from just before it reproduces the saved `kept2.txt` byte for byte, and from a2d152d it reproduces this run's ([check](results/round13/13Q010/round2_a2d152d.txt)).
   - **Not this branch:** `main` (38998e0) replayed through stage 04 gives byte-identical stage 01-04 outputs to b74c639.
   - **Why it can't be worked around:** without the corrected reads the mapping cannot be redone, so this spec cannot pass stage 06 on any current code.

**Counts against [TESTING](../../docs/TESTING.md)'s table**:

| Genome | TESTING (last run) | This round |
|---|---|---|
| WatsonsChoice | 34 compared, 33 same, 1 different | not run: saved build deleted |
| 13Q010 (`--to 11_build`) | 19 compared, 17 same, 2 different | not reached: the run stops at stage 06, before the first compared file is final; the spec has not replayed since a2d152d (`main`, 2026-11-23) |

TESTING's results describe the spec before 0ece9db and a2d152d. To use it again, it needs the reads restored and its seeded mappings remade (or `06_chains`-`11_ont_chains` seeded from a run after a2d152d), or a new spec. I changed neither the spec nor the scripts.

## main against count-model on the adopted 14Q044 build (item 2)

**Setup** ([tools](results/round13/tools/)):
- Two jobs each copy `agentssembler_workdir` (40 GB; default grouping and order; built on 0.3.11) to `diag/count_model/r13/{main,branch}`.
- Each copy's reference is pointed at the byte-identical `reference_copy/` that the trial uses: `data/relative_reference/` was restored on 2026-12-16 with CRLF and 15 more scaffolds.
- Each runs `reset 09_order --keepDecision` and then `run`, on `main` (38998e0) or `count-model` (b74c639).
- [`replay.py`](results/round13/tools/replay.py) records the decisions the runs stop for (D16, D11, D18) with no `--set`. The adopted build's records of them are reason-only (`set: null`), and its edits are copied with it. It stops at D12/D13 without recording them.
- **Times:** 4 h 59 min and 5 h 02 min, each peaking at 14.8 GB.
- **The adopted build:** only read. Its Juicebox file keeps md5 c21a1b81, and its `versions.tsv` was last written 2026-12-06.

[`compare.py`](results/round13/tools/compare.py) compared every file the two copies wrote after stage 08. It leaves out `archive/` (the reset's copy of the adopted outputs), `logs/`, `state/` and `decisions/`, which hold time stamps. The [table](results/round13/14Q044/compare.main_vs_branch.tsv) lists every file except the compleasm `hmmer_output` files.

| | Files |
|---|---|
| Compared | 11,941 |
| Same, byte for byte | 274 |
| Only on count-model | 4 |
| Different | 11,663 |

Every difference, and where it comes from:

| Files | What differs | From |
|---|---|---|
| 11,631 compleasm `hmmer_output/*.out` | Two header lines: `# Current dir:` (`main/` or `branch/`) and `# Date:` | Not code: the work directory's name and the time |
| 13 logs (minimap2 `.paf.gz.log` ×4, compleasm ×5, `fill.log` ×2, `juicer_tools.log`) | Timings, temporary folder names, PBS job ids | Not code |
| 10 compleasm `full_table*.tsv` | The same rows; `Missing` rows in another order | Not code: compleasm is not deterministic, as `CLEANED.tsv` already notes |
| `16_validate/pairs.scaffold.tsv.gz`, `pairs.specific.tsv.gz` | Decompressed content identical (md5 of `zcat` equal); the gzip header holds the time | Not code |
| `17_raw_reads/cmp.spanners.tsv` | The same 2,245 rows in another order | `compare_reads.py` writes reads from a set, whose order follows Python's hash seed. Not a change in what is counted |
| `12_shared/written_twice.tsv`, `12_shared/overlap_joins.edits.tsv` | New | This branch: `written_twice.py --dovetails` at stage 09 (rounds 8 and 10, f89baae, 1061beb). The 7 rows are the 7 joins RESULTS11 made in the trial; nothing reads them unless a curator copies a row into `edits/order_links.tsv` |
| `12_shared/pre/14Q044.overlap_joins.tsv`, `13_scaffold/14Q044.graph.overlap_joins.tsv` | New, header only | This branch: the builder's list of `overlap:N` joins made (round 12, f1df8d2). None here |
| `17_raw_reads/cmp.sites.tsv` | 919 rows: `raw_spanq20` and `corr_spanq20` | This branch: 9adfe6c, a read counts as crossing a site at MAPQ 20 only if its alignments have ≥60% matching bases. [Rows](results/round13/14Q044/cmp.sites.changed.tsv) |
| `reports/09_order.md` | 2 new lines: the `written_twice.tsv` pairs | This branch, as above |
| `reports/10_arms_tails.md`, `reports/11_build.md` | 1 new line each: "Ordered, but left out because too little says where they belong": 5 chains, 1.2 Mb (`placement.tsv`, itself identical on both sides) | This branch: `report.py` (round 6, 367aa03). Report text only |
| `reports/13_rawreads.md` | The counts below | This branch, 9adfe6c |
| `reports/15_validate.md` | The name of the archive folder from the reset (`20261218_173141` against `173139`) | Not code: the two resets ran 2 s apart |

The [report differences](results/round13/14Q044/reports.main_vs_branch.diff) are given in full.

**Stage 13's counts with the 60% rule.** No count rose.

| | main | count-model |
|---|---|---|
| Gap sites (30) with a raw q20 spanner | 6 | 2 |
| Gap sites with a corrected q20 spanner | 2 | 2 |
| Control sites (1,078) with a raw q20 spanner | 965 | 855 |
| Median raw q20 spanners per control site | 36.5 | 31 |
| Control sites with a corrected q20 spanner | 956 | 859 |

- **Gap sites that lose every raw spanner:**
  - chr2_h1 at 9.21 Mb (5 reads);
  - chr4_h2 at 17.13 Mb (1 read);
  - chr8_h2 at 18.29 Mb (3 reads);
  - chr9_h2 at 27.81 Mb (5 reads).
- **The chr4_h2 read is the one the adopted build's D18 already set aside by hand:** a fold-back read whose middle crosses the gap with 674 matching bases over 26 kb.
- **chr6_h2 at 23.37 Mb** keeps 571 of 627.
- **Corrected reads.** The 60% test applies to `corr_spanq20` as well (the script's docstring says so). So the brief's "counts of raw reads across gaps" understates it: corrected spanners fall at 114 control sites, but at no gap site.

**Not exercised.** The adopted build's `edits/order_links.tsv` has no `overlap:N` row, which is the default path. So:
- the builder made no overlap join, which is why `overlap_joins.tsv` has a header only;
- stage 13 did not run `join_reads.py --overlaps`, and `17_raw_reads/overlap_join_reads.tsv` was not written.

## Item 4

Neither regression build reached stage 13. On the 14Q044 comparison, the one build here with raw reads, there is no `overlap:N` row, so stage 13 had nothing to write. The only work directory with both is the 14Q044 trial (seven `overlap:N` rows; RESULTS11). It was built on 1061beb, before stage 13 wrote that file. [RESULTS12](RESULTS12.md) ran `join_reads.py` on cut-outs of its alignments by hand, not through stage 13. Checking that stage 13 writes the file without an error would need stage 13 run on a copy of the trial at b74c639. I have not done that.

## What this shows and does not

- **Shown:** on a real diploid build with default settings, this branch changes no scaffold, sequence, gap, telomere or validation table from stage 09 on. It adds four files and some report lines, and lowers stage 13's spanner counts as intended.
- **Not shown:**
  - Stages 01-08 on real data (the copies kept the adopted build's stage 01-08 outputs). This branch changes `stages/07_group.sh`, but only for `group_method: joint`. The 13Q010 replay gave byte-identical stage 01-04 outputs on `main` and on this branch.
  - Ploidy above 2, and a collapsed sample.
  - The builder's overlap path, and stage 13's overlap check (item 4).
