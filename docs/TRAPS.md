# Traps

Each of these cost real time.

| # | Trap | What to do |
|---|---|---|
| T1 | `pkill -f pattern` from a command containing that pattern kills your own shell, and a `while pgrep -f pattern` loop in that command never ends, because it finds itself. Bracketing a letter does not help if the plain name appears elsewhere in the command | Kill by PID, in a command of its own |
| T2 | A failed command can leave a stale output that you read as new. This happened with crosstalk and with an SV table | Check timestamps, and never suppress errors on a metric step |
| T3 | `contact_map.py` groups file is one line per chromosome: `chr1<TAB>chr1_h1,chr1_h2`. Other layouts crash or overwrite | `15_validate` writes it for you. `--out` must exist |
| T4 | A chain in `-` orientation reverses coordinates: position x sits at scaffold `start + length - x` | Lift through the AGP; do not do it mentally |
| T5 | PAFs against `target.fasta` use pre-fill coordinates, which differ from final ones | Use the AGP the PAF was mapped to. Stage 15 remaps to final coordinates |
| T6 | A glob matching two PAFs passes an extra argument | Name files exactly |
| T7 | `minimap2 -c` costs about 50% more CPU. Depth and end links do not need it | Omit it unless you need identities |
| T8 | minimap2's PAF identity without `-c` is not an identity (0.958 for raw reads that are about 0.99 by CIGAR) | Do not report it as one |
| T9 | Haplotype numbers do not link across chromosomes | Never interpret `h1` across chromosomes |
| T10 | A process can look complete when its outputs come from an earlier order | `agentssembler reset` handles this; do not run a stage's scripts by hand on outdated inputs |
| T11 | A raw FASTA can fill the disk and crash the machine, more so when the work disk is a file on another drive | Stage 13 streams. Set `guard_path` |
| T12 | Corrected read IDs carry `:N` when a read was split | Strip it to match raw reads, and key spanning by ID and length so that two fragments do not count as one spanning read |
| T13 | Pooled depth ratios are dominated by repeat arrays | Report medians per site |
| T14 | A direction flag can leave a scaffold reversed against its homolog, which reads as a huge inversion | The `10_arms_tails` report flags it at D16, before reads are mapped; `11_build` and validation check again. Use `edits/flip.txt` |
| T15 | `chain_breaks.tsv`'s `cross_ratio` is 0 at satellites | Require two signals (D04) |
| T16 | `build_chains.py` numbering changes with any change upstream | Chain names apply to one run only. Never copy an edit file between samples, or across a change upstream. In `edits/group_edits.tsv` and `edits/order_links.tsv`, name a connector or arm as `utg:<unitig>` (with `+`/`-` for an end, read as the unitig's own end): it resolves to whichever chain holds that unitig, so the row survives a reset |
| T17 | A step skips when its output exists, so a partial output counts as finished. A failed command's output is moved to `.failed`, but a kill or a crash of the machine leaves it in place | After any interruption that was not a failed command, check the newest outputs before resuming |
| T18 | compleasm needs `miniprot` and `hmmsearch` on PATH | The driver adds compleasm's own directory to PATH, and stage 01 tests both. If they live elsewhere, put them on PATH yourself |
| T19 | Group and chromosome labels are numbered by size. A change upstream renumbers them, and an edit written against an old label silently moves a chain to another chromosome | Write `with:<chain>` in `group_edits.tsv`. After any reset above stage 07, compare groups by chain with the archived run. `with:` itself means the named chain's group or chromosome at stage 07, before any edit: name a chain no edit moves. On IrPhSD_3252 `shared with:` a chain the D05 edits had taken out of a mixed group sent two chains to the wrong chromosome; from 0.3.15 the stage 08 report lists such rows (`10_groups/final.with_moved.tsv`) |
| T20 | Inputs can vanish between stages, when someone frees disk space. `run` stops if one is missing, but only warns if one is empty, and an empty read file runs without error while changing the scaffolds | Tell the user which read sets must stay. Treat a surprise in the results as a question about the inputs first |
| T21 | Directory numbers are not stage numbers. Stage `06_evidence` has no `06_evidence/` directory, `06_chains/` belongs to stage 04, and `01_genes/` is compleasm on the unitigs (stage 01), not Hi-C. Looking for a stage's output by its number finds another stage's, or nothing | Use the table in [LAYOUT.md](LAYOUT.md) |
| T22 | A hand-made `_v2` copy of a directory is invisible to the stages, and later nobody can tell which copy is current. Builds made before the driver are full of them | `agentssembler reset`, which archives what it replaces. Record each re-run in the work directory's `README.md` |
| T23 | compleasm stopped at stage 01 on HG002 (primates_odb12, downloaded beforehand): it could not parse the `*_odb12.2` names of the placement files it fetches. They serve only automatic lineage selection | With an explicit `lineage`, create an empty `placement_files.done` in compleasm's library folder (beside the lineage folders) and run stage 01 again |
| T24 | `edits/order_edits.tsv` rows and the group column of `edits/accepted_tails.tsv` name groups by number. A regrouping renumbers them: an order row then names the wrong chains and stage 09 refuses it ("must name each of its N placed chains"), and a tail carried into a rescue variant brought its old group with it (292: tails at `chain0048+` and `chain0117.g13-` named groups that were other chromosomes after regrouping, and 9 rescue calls went to the wrong chromosome). An edit made after stage 07 is about one grouping | After any reset to stage 07 or before, compare groups by chain with the archived run, and rewrite order rows and tails against the new groups before stage 09 (T19) |
