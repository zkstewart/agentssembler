# 14Q044: status of this work directory (trial: count model)

**Status:** trial, rebuilt from stage 07 on 2026-12-17 (round 9) with agentssembler f89baae (0.3.34), then from stage 09 on 2026-12-18 (round 11) with 1061beb (0.3.35) to join seven overlaps, and run to D12; waiting on D13, which is the user's. **Not the current build.** The current, adopted build is `../agentssembler_workdir` (adopted by the user on 2026-12-06, D13). This trial was agreed by the user on 2026-12-16 to test `group_method: joint` (`group_joint.py`) and `order_method: count` (`order_count.py`) on a real build; nothing in `../agentssembler_workdir` is changed by it.

**What differs from the adopted build:**
- `config.yaml`: the adopted config with `settings.group_method: joint` and `settings.order_method: count` added, and `reference` pointed at `../reference_copy/murcott_hap1.fasta`: the restored `data/` copy differs in format (CRLF, 60 bp lines, 15 extra scaffolds), so the 9 chromosomes were rewritten as single-line LF sequence, which gives the adopted reference's md5 exactly (0cfe4be22a92a84f479e69e5e99e5a74). Nothing else.
- Code: agentssembler 0.3.33, commit 158ed75 (`../tools/agentssembler_158ed75/`) for stages 01-06 (and 07-08 until round 9); commit 367aa03 (`../tools/agentssembler_367aa03/`, same version number) was used for stages 09-15 in round 7; commit f89baae (`../tools/agentssembler_f89baae/`, 0.3.34) for stages 07-15 after `reset 07_group` in round 9 (connectors and chains with graph links alone are in no group; an unseen dead end no longer takes a chain end; `12_shared/written_twice.tsv`; builder `--minConf 20` for the count order); commit 1061beb (`../tools/agentssembler_1061beb/`, 0.3.35) for stages 09-15 after `reset 09_order --keepDecision` in round 11 (`12_shared/overlap_joins.edits.tsv`; the builder aligns `overlap:N` ends). The adopted build ran 0.3.11 (7e8ae38) for every stage, so every stage's code differs, not only 07 and 09. Stages 04-06 still gave byte-identical chains (`08_final_chains/chains.fasta` md5 3e7ab641, `12_broken` chains, AGP and links identical).
- D01, D03, D04 and the chain breaks (`edits/chain_breaks.txt`) are applied again from the adopted build so that the chains are the same. Group, order, link and tail edits are not copied: they are made from this build's own reports.

**Current files:** `15_final_raw/14Q044.final.agp` and its FASTA; `16_validate/` (compleasm, Juicebox files, SV tables).

**Numbers:** 18 scaffolds, 615.8 Mb, 25 gaps, contig N50 24.88 Mb, scaffold N50 35.81 Mb; telomeric ends 35 of 36; compleasm h1 S 98.97% D 0.61%, h2 S 98.79% D 0.64%; gene copies short of 2: 28 in 19 genes; unplaced 93 sequences, 12.17 Mb. `agentssembler compare` against the adopted build: `../diag/count_model/r11/compare.txt` (round 9: `../diag/count_model/r9/compare.txt`; round 7: `../diag/count_model/r7/compare.txt`; round 5: `../diag/count_model/compare.txt`). Scaffold names: only chr4's h1/h2 labels are swapped against the adopted build (this build's C.murc_hap1_04_h1 is the adopted C.murc_hap1_04_h2).

**Hand edits:**
- `group_edits.tsv`: chain0115 with chain0105 and chain0118 with chain0098 (the chain0115/chain0118 swap, from this build's graph links: 3 honoured against 2); chain0121 and chain0167 unassigned (copies of placed chains in the same group; chain0167's reason still says g03, it is g04 since round 9). The chain8071 row was removed in round 9 (connectors are in no group).
- `order_edits.tsv`: g03 order, the script's homolog proposal (chain0195 turned), taken again from round 9's `order_proposals.edits.tsv` (group numbers changed); it sets chain0195's confidence to 0, so the builder leaves chain0195 out. The chain8097 `unplace` row was removed in round 9.
- `order_links.tsv`: the seven `overlap:N` rows of round 11's `12_shared/overlap_joins.edits.tsv`, each checked at D10 (reasons in the rows; checks in `../diag/count_model/r11/joincheck/`): chain0028b-|chain0021b-, chain0077+|chain0044+, chain0136+|chain0080-, chain0035-|chain0001+, chain0055-|chain0099+ (in place of round 9's curated link, itself in place of the round-5 g10 order row), chain0137-|chain0174-, chain0085+|chain0043+. All seven say `joined` in `13_scaffold/build.log`. chain0174 and chain0196 were not regrouped.
- No accepted tails, flips, fill retries or join decisions. `chain_breaks.txt` copied from the adopted build (see above).

**SV calls:** `16_validate/sv/sv_calls.tsv` (11 rows; D12).

**Open for curation:** `16_validate/curation_targets.tsv` (15 rows), for D13; first among them the overlap joins of round 11. Juicebox coordinates of the regions to view: `../diag/count_model/r11/juicebox/trial.regions.jbat.tsv` (this build), `../diag/count_model/r9/juicebox/adopted.regions.jbat.tsv` (the adopted build); round-7 zoomed maps in `../diag/count_model/r7/maps/`.

**Unplaced sequence:** 93 sequences, 12.17 Mb; 1 chain (chain0195, 0.11 Mb) is `unplaced:hic_not_decisive` (the order row sets its confidence to 0); the chain0101 satellite tangle (6 chains, 3.11 Mb) stays unplaced.

**Code:** The agentssembler version and commit of each stage are in `state/versions.tsv` and `agentssembler status`.

**Re-runs:**
- Stage 07 first failed (my upload left out `scripts/review/`); re-run after re-uploading the code.
- Round 7: `reset 09_order` on 2026-12-17 (round-5 outputs from stage 09 on in `archive/20261217_101644`), then stages 09-15 with 367aa03; jobs 30827152, 30827391, 30827607, 30830316, 30834514.
- Round 9: `reset 07_group` on 2026-12-17 (round-7 outputs from stage 07 on in `archive/20261217_181235`; the first stage 09 run, before the g03 order row, in `archive/20261217_183649`), then stages 07-15 with f89baae; jobs 30844471, 30844700, 30845023, 30845207, 30845364, 30845556, 30847122, 30852400.
- Round 11: `reset 09_order --keepDecision` on 2026-12-18 to get `overlap_joins.edits.tsv` (round-9 outputs from stage 09 on in `archive/20261218_064911`), then again after the links were added (that run in `archive/20261218_073217`), then stages 09-15 with 1061beb; jobs 30873780, 30875131, 30875205, 30877101, 30881470; checks 30873999, 30877104.
- Stage 09: first run archived in `archive/20261216_203345`; re-run with the D09 order edits (the first edit run failed: an order row must name every placed chain, fixed by adding chain8097 and an `unplace` row).

**Anything not made by the driver:**
- Linked from `../agentssembler_workdir` (inputs byte-identical: unitig FASTA md5 209f714e602b5b30bfe34db022cff7ed, the `.target` of both mappings): `02_ont_map/ont_vs_unitigs.paf.gz`, `03_unitig_align/unitigs_self.paf.gz`, `03_unitig_align/unitigs_vs_ref.paf.gz` (symlinks; `.target` and `.log` copied).
- Linked: `09_hic_map/pairs.tsv.gz` and `pairs.rescued.tsv.gz` (the unitig-level Hi-C pairs; `.target` and logs copied).
- Copied from `../agentssembler_workdir`: `01_genes/` (compleasm on the same unitigs).
- `16_validate/sv/sv_calls.tsv` and `16_validate/curation_targets.tsv`, written by the agent at D12.
- Diagnostics outside this folder: `../diag/count_model/` (junction_reads.py and its tables, compare.txt); round 7 in `../diag/count_model/r7/` (decision reasons, raw-read recount of both builds, region maps); round 9 in `../diag/count_model/r9/` (decision reasons, junction recount, duplicated-gene trace); round 11 in `../diag/count_model/r11/` (decision reasons, overlap-join checks, raw reads through the joins, Juicebox coordinates).

**Limits:** raw reads have no MAPQ 20 spanners at any junction where this build and the adopted build differ, so they do not decide between them; nor at 11 of the 13 junctions of the chains newly placed in round 7. Raw reads cross 3 of the 7 overlap joins (26 reads); the other 4 overlaps (50-111 kb) are longer than any read placed there, and no read turns away at any of them.
