# 14Q044: status of this work directory (trial: count model)

**Status:** trial, rebuilt from stage 09 on 2026-12-17 (round 7) with agentssembler 367aa03 and run to D12; waiting on D13, which is the user's. **Not the current build.** The current, adopted build is `../agentssembler_workdir` (adopted by the user on 2026-12-06, D13). This trial was agreed by the user on 2026-12-16 to test `group_method: joint` (`group_joint.py`) and `order_method: count` (`order_count.py`) on a real build; nothing in `../agentssembler_workdir` is changed by it.

**What differs from the adopted build:**
- `config.yaml`: the adopted config with `settings.group_method: joint` and `settings.order_method: count` added, and `reference` pointed at `../reference_copy/murcott_hap1.fasta`: the restored `data/` copy differs in format (CRLF, 60 bp lines, 15 extra scaffolds), so the 9 chromosomes were rewritten as single-line LF sequence, which gives the adopted reference's md5 exactly (0cfe4be22a92a84f479e69e5e99e5a74). Nothing else.
- Code: agentssembler 0.3.33, commit 158ed75 (`../tools/agentssembler_158ed75/`) for stages 01-08; commit 367aa03 (`../tools/agentssembler_367aa03/`, same version number) for stages 09-15 after `reset 09_order` (builder `--minConf 20` for the count order, quieter Hi-C flags, stage 13 raw spanners need 60% matching bases). The adopted build ran 0.3.11 (7e8ae38) for every stage, so every stage's code differs, not only 07 and 09. Stages 04-06 still gave byte-identical chains (`08_final_chains/chains.fasta` md5 3e7ab641, `12_broken` chains, AGP and links identical).
- D01, D03, D04 and the chain breaks (`edits/chain_breaks.txt`) are applied again from the adopted build so that the chains are the same. Group, order, link and tail edits are not copied: they are made from this build's own reports.

**Current files:** `15_final_raw/14Q044.final.agp` and its FASTA; `16_validate/` (compleasm, Juicebox files, SV tables).

**Numbers:** 18 scaffolds, 616.2 Mb, 42 gaps, contig N50 18.32 Mb, scaffold N50 35.81 Mb; telomeric ends 35 of 36; compleasm h1 S 98.43%, h2 S 98.54%; gene copies short of 2: 30 in 21 genes; unplaced 97 sequences, 13.03 Mb. `agentssembler compare` against the adopted build: `../diag/count_model/r7/compare.txt` (round 5: `../diag/count_model/compare.txt`). Scaffold names: only chr4's h1/h2 labels are swapped against the adopted build (this build's C.murc_hap1_04_h1 is the adopted C.murc_hap1_04_h2).

**Hand edits:**
- `group_edits.tsv`: chain0115 with chain0105 and chain0118 with chain0098 (the chain0115/chain0118 swap, from this build's graph links: 3 honoured against 2); chain0121, chain0167 and chain8071 unassigned (copies of placed chains in the same group).
- `order_edits.tsv`: g04 order (the script's homolog proposal); chain8097 unplaced (its reason text still mentions the round-5 g10 order row, which was removed in round 7).
- `order_links.tsv`: chain0055- chain0099+ curated (homolog allele order), in place of the round-5 g10 order row; the search then gives g10 the same order and the builder keeps chain0099.
- No accepted tails, flips, fill retries or join decisions. `chain_breaks.txt` copied from the adopted build (see above).

**SV calls:** `16_validate/sv/sv_calls.tsv` (10 rows; D12).

**Open for curation:** `16_validate/curation_targets.tsv` (9 rows), for D13. Zoomed Hi-C maps of chr2_h1, chr9_h1 (chain0060) and the chr6 ends, for both builds: `../diag/count_model/r7/maps/`.

**Unplaced sequence:** 97 sequences, 13.03 Mb; 4 chains (0.62 Mb: chain0150, chain0182, chain0195, chain0196) are `unplaced:hic_not_decisive` under `--minConf 20`; the chain0101 satellite tangle (6 chains, 3.11 Mb) stays unplaced.

**Code:** The agentssembler version and commit of each stage are in `state/versions.tsv` and `agentssembler status`.

**Re-runs:**
- Stage 07 first failed (my upload left out `scripts/review/`); re-run after re-uploading the code.
- Round 7: `reset 09_order` on 2026-12-17 (round-5 outputs from stage 09 on in `archive/20261217_101644`), then stages 09-15 with 367aa03; jobs 30827152, 30827391, 30827607, 30830316, 30834514.
- Stage 09: first run archived in `archive/20261216_203345`; re-run with the D09 order edits (the first edit run failed: an order row must name every placed chain, fixed by adding chain8097 and an `unplace` row).

**Anything not made by the driver:**
- Linked from `../agentssembler_workdir` (inputs byte-identical: unitig FASTA md5 209f714e602b5b30bfe34db022cff7ed, the `.target` of both mappings): `02_ont_map/ont_vs_unitigs.paf.gz`, `03_unitig_align/unitigs_self.paf.gz`, `03_unitig_align/unitigs_vs_ref.paf.gz` (symlinks; `.target` and `.log` copied).
- Linked: `09_hic_map/pairs.tsv.gz` and `pairs.rescued.tsv.gz` (the unitig-level Hi-C pairs; `.target` and logs copied).
- Copied from `../agentssembler_workdir`: `01_genes/` (compleasm on the same unitigs).
- `16_validate/sv/sv_calls.tsv` and `16_validate/curation_targets.tsv`, written by the agent at D12.
- Diagnostics outside this folder: `../diag/count_model/` (junction_reads.py and its tables, compare.txt); round 7 in `../diag/count_model/r7/` (decision reasons, raw-read recount of both builds, region maps).

**Limits:** raw reads have no MAPQ 20 spanners at any junction where this build and the adopted build differ, so they do not decide between them; nor at 11 of the 13 junctions of the chains newly placed in round 7.
