# SAMPLE: status of this work directory

<!-- `agentssembler init` put this file here. Keep it current: it is the first thing the user, or the next agent, reads.
     Fill it in at D13 at the latest. Delete these comments as you go. Layout of everything else: docs/LAYOUT.md in the repository. -->

**Status:** in progress. <!-- At D13: "Adopted by the user on DATE (D13)", with their words. -->

**Current files:** <!-- 15_final_raw/SAMPLE.final.{fasta,agp} (15_final/ when there is no 15_final_raw/); at ploidy 2, 16_validate/unloc/SAMPLE.unloc.fasta (unlocalized scaffolds) and SAMPLE.unplaced_rest.fasta in place of SAMPLE.final.unplaced.fasta, unless the user left them out at D13. -->

**Numbers:** <!-- placed, unlocalized and unplaced Mb, gaps, contig N50, telomeric ends, compleasm per haplotype with and without its unlocalized scaffolds, from reports/15_validate.md. -->

**Hand edits:** <!-- one line per row in edits/, with what it did. Reasons live in edits/ and decisions/. -->

**SV calls:** `16_validate/sv/sv_calls.tsv`. <!-- one line of summary -->

**Open for curation:** `16_validate/curation_targets.tsv`. <!-- one line of summary -->

**Unplaced sequence:** <!-- how much, and what it mostly is -->

**Code:** <!-- leave as is unless the build ran on uncommitted code: then say what differed. --> The agentssembler version and commit of each stage are in `state/versions.tsv` and `agentssembler status`.

**Re-runs:** <!-- each `reset`: from which stage, why, and whether archive/ was kept or deleted. -->

**Anything not made by the driver:** <!-- seeded or linked mappings and where they came from; files or folders you added by hand. -->

**Limits:** <!-- what was not measured; that the reference shaped where you looked, if it did. -->
