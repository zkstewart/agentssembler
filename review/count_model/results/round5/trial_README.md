# 14Q044: status of this work directory (trial: count model)

**Status:** trial, run to D12 on 2026-12-17; waiting on D13, which is the user's. **Not the current build.** The current, adopted build is `../agentssembler_workdir` (adopted by the user on 2026-12-06, D13). This trial was agreed by the user on 2026-12-16 to test `group_method: joint` (`group_joint.py`) and `order_method: count` (`order_count.py`) on a real build; nothing in `../agentssembler_workdir` is changed by it.

**What differs from the adopted build:**
- `config.yaml`: the adopted config with `settings.group_method: joint` and `settings.order_method: count` added, and `reference` pointed at `../reference_copy/murcott_hap1.fasta`: the restored `data/` copy differs in format (CRLF, 60 bp lines, 15 extra scaffolds), so the 9 chromosomes were rewritten as single-line LF sequence, which gives the adopted reference's md5 exactly (0cfe4be22a92a84f479e69e5e99e5a74). Nothing else.
- Code: agentssembler 0.3.33, commit 158ed75 (`../tools/agentssembler_158ed75/`). The adopted build ran 0.3.11 (7e8ae38) for every stage, so every stage's code differs, not only 07 and 09. Stages 04-06 still gave byte-identical chains (`08_final_chains/chains.fasta` md5 3e7ab641, `12_broken` chains, AGP and links identical).
- D01, D03, D04 and the chain breaks (`edits/chain_breaks.txt`) are applied again from the adopted build so that the chains are the same. Group, order, link and tail edits are not copied: they are made from this build's own reports.

**Current files:** `15_final_raw/14Q044.final.agp` and its FASTA; `16_validate/` (compleasm, Juicebox files, SV tables).

**Numbers:** 18 scaffolds, 613.0 Mb, 37 gaps, contig N50 18.32 Mb, scaffold N50 35.81 Mb; telomeric ends 35 of 36; compleasm h1 S 98.29%, h2 S 98.29%; unplaced 106 sequences, 16.26 Mb. `agentssembler compare` against the adopted build: `../diag/count_model/compare.txt`. Scaffold names: only chr4's h1/h2 labels are swapped against the adopted build (this build's C.murc_hap1_04_h1 is the adopted C.murc_hap1_04_h2).

**Hand edits:**
- `group_edits.tsv`: chain0115 with chain0105 and chain0118 with chain0098 (the chain0115/chain0118 swap, from this build's graph links: 3 honoured against 2); chain0121, chain0167 and chain8071 unassigned (copies of placed chains in the same group).
- `order_edits.tsv`: g04 order (the script's homolog proposal); g10 order (chain0099 by the homolog allele order, restoring chain0143-chain8042-chain0141), with chain8097 unplaced.
- No order links, accepted tails, flips, fill retries or join decisions. `chain_breaks.txt` copied from the adopted build (see above).

**SV calls:** `16_validate/sv/sv_calls.tsv` (10 rows; D12).

**Open for curation:** `16_validate/curation_targets.tsv` (8 rows), for D13.

**Unplaced sequence:** 106 sequences, 16.26 Mb; 13 chains (3.86 Mb) are `unplaced:hic_not_decisive` because build_scaffolds' `--minLLR 500` is on the hic_order scale (only 18 of 220 chains reach it here), including chain0099 (1.04 Mb, 6 genes).

**Code:** The agentssembler version and commit of each stage are in `state/versions.tsv` and `agentssembler status`.

**Re-runs:**
- Stage 07 first failed (my upload left out `scripts/review/`); re-run after re-uploading the code.
- Stage 09: first run archived in `archive/20261216_203345`; re-run with the D09 order edits (the first edit run failed: an order row must name every placed chain, fixed by adding chain8097 and an `unplace` row).

**Anything not made by the driver:**
- Linked from `../agentssembler_workdir` (inputs byte-identical: unitig FASTA md5 209f714e602b5b30bfe34db022cff7ed, the `.target` of both mappings): `02_ont_map/ont_vs_unitigs.paf.gz`, `03_unitig_align/unitigs_self.paf.gz`, `03_unitig_align/unitigs_vs_ref.paf.gz` (symlinks; `.target` and `.log` copied).
- Linked: `09_hic_map/pairs.tsv.gz` and `pairs.rescued.tsv.gz` (the unitig-level Hi-C pairs; `.target` and logs copied).
- Copied from `../agentssembler_workdir`: `01_genes/` (compleasm on the same unitigs).
- `16_validate/sv/sv_calls.tsv` and `16_validate/curation_targets.tsv`, written by the agent at D12.
- Diagnostics outside this folder: `../diag/count_model/` (junction_reads.py and its tables, compare.txt).

**Limits:** raw reads have no MAPQ 20 spanners at any junction where this build and the adopted build differ, so they do not decide between them.
