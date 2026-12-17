# 11_build: Scaffolds

Scaffolds 18, 616.2 Mb. Junction types: {'bridge': 65, 'hic': 31, 'direct': 60, 'read': 1}.

Build log: 13_scaffold/build.log.

placed on the order's confidence, with few pairs, no overlap with a better placed chain and no telomere (about 1 in 8 is misplaced; inf is a hand-made link or a telomere further on; D09): chain0120 0.51 Mb (confidence 132), chain0099 1.04 Mb (confidence inf), chain0156 0.24 Mb (confidence 109), chain0176+chain0172+chain0144+chain0175 0.80 Mb (confidence 41)

Ordered, but left out because too little says where they belong (13_scaffold/14Q044.graph.placement.tsv): 1 chains, 0.1 Mb: chain0195 0.11 Mb.

## Alarms

- 2 Hi-C gaps would close if two chains swapped homologs (13_scaffold/rescue_swaps.tsv): C.murc_hap1_05_h1:39143577 chain0021b (-) <-> chain0028 (-), C.murc_hap1_05_h1:39143577 chain0028b (-) <-> chain0021 (-). The graph links both pairs the other way. Neither the graph link nor a Hi-C allele call is proof where haplotypes are near-identical: read the junction reads. Hand the choice to D13, unless the user already answered at D16 (a swap is a group edit and `reset 08_bridges`).

