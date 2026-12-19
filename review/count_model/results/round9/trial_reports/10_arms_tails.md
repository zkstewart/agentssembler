# 10_arms_tails: Arms and tail candidates

Pre-build placed 616.2 Mb.

Tail candidates: 0, 0.0 Mb; labels {}. Tests: 12_shared/tail_checks.tsv; passing 0.

Nothing is placed without edits/accepted_tails.tsv. Keep the tails.tsv columns; the reason goes in the decision.

Unplaced chains, off every tail, carrying genes short of a full set placed (12_shared/unplaced_genes.tsv): 2 chains, 2 genes; most: chain0155 1, chain0184 1. The cost of leaving them out, for the D16 tangle check; most stay unlocalized sequence (stage 15).

Ordered, but left out because too little says where they belong (12_shared/pre/14Q044.placement.tsv): 1 chains, 0.1 Mb: chain0195 0.11 Mb.

## Alarms

- 2 Hi-C gaps would close if two chains swapped homologs (12_shared/rescue_swaps.tsv): C.murc_hap1_05_h1:39143577 chain0021b (-) <-> chain0028 (-), C.murc_hap1_05_h1:39143577 chain0028b (-) <-> chain0021 (-). The graph links both pairs the other way. Neither the graph link nor a Hi-C allele call is proof where haplotypes are near-identical: read the junction reads. Ask the user now (D16): before the build a swap is a group edit and `reset 08_bridges` (stages 08-10); after it, the same swap also reruns stages 11-15.

## Decisions

- D16: docs/decisions/D16_tails.md
