# 07_group: Grouping

Groups: 18 of 18; assigned 621.3 Mb; unassigned 15.6 Mb; shared 0.0 Mb.

Size by group: g01 46.6, g02 45.4, g03 39.1, g04 38.7, g05 37.6, g06 37.4, g07 36.0, g08 35.9, g09 35.6, g10 34.0, g11 33.6, g12 33.0, g13 32.9, g14 32.2, g15 27.3, g16 26.1, g17 25.4, g18 24.4

Telomeric ends by group: g01 2, g02 2, g03 2, g04 2, g05 2, g06 2, g07 2, g08 2, g09 2, g10 2, g11 2, g12 2, g13 2, g14 2, g15 2, g16 2, g17 1, g18 2.

Connector chains (restored as possible bridge paths, not in any group): 97.

Identical alleles (under 0.05% different over 90% of the shorter, 100 kb or more), one in each of two groups: 11: chain0106/chain0108 831 kb, chain0132/chain0133 390 kb, chain0096/chain0138 358 kb, chain0091/chain0146 279 kb, chain0160/chain0162 224 kb, chain0153/chain0164 210 kb, chain0111/chain0181 154 kb, chain0030/chain0182 147 kb, .... Their own sequence cannot say which haplotype holds which. Two builds that differ only in that do not differ in sequence.

Unassigned with 2x depth in their middle third, candidates only; test each with review/hub_depth.py (D14): chain0165 (205x), chain0166 (257x).

Rescue left unassigned (10_groups/groups.rescued.tsv): redundant 2 (chain0193, chain0201). collapsed: a breakable 2x unique-read core, both haplotypes, for D06 to break (10_groups/hub_cores.tsv). redundant: a near-copy of sequence every group already holds.

Genes in the groups: Genes (compleasm, complete on the unitigs): 2795; short of 2 copies in the groups: 41; of these, with a copy on an unassigned chain: 14, on 16 chains, 2.7 Mb (10_groups/genes_placed.tsv). Rescue (groups.rescued.tsv): places 11 chains, 2.7 Mb; 4 of the 16 chains above; short genes made whole: 8 of 41.

Reference alarm table: 10_groups/eval_groups.txt. It says where to look, never what to change.

## Alarms

- c5: a part of 1.7 Mb is held to the rest by a score of only 12: it may be another chromosome's (chain0106, chain0108) (10_groups/hic_group.log, D05)
- c4: which haplotype 1.8 Mb belongs to is not known: turning it over together would lose only 1.0 (chain0098, chain0110) (10_groups/hic_group.log, D06)
- c6: which haplotype 1.2 Mb belongs to is not known: turning it over together would lose only 1.5 (chain0111, chain0128) (10_groups/hic_group.log, D06)
- 3 satellite chains of 500 kb or more unassigned, 2.6 Mb (over --maxRepeat): place them by graph links or alleles: chain0101 1.0 Mb, chain0102 1.0 Mb, chain0116 0.6 Mb (10_groups/hic_group.log, D05)
- 1 chains of 500 kb or more unassigned, 0.5 Mb; 0 of them have a set but no clear haplotype (10_groups/groups.margins.tsv, leans_to): chain0120 0.5 Mb (10_groups/hic_group.log, D05)
- 2 chains are near-identical copies (interior blocks at de <= 0.002 over >= 80%) of another chain in the same group (10_groups/group_copies.tsv): chain0121 (502 kb, -) in chain0036, g03, chain0167 (192 kb, -) in chain0142, g04. That is one haplotype's sequence twice. Unassign the shorter copy, or move it to the homolog where it is that haplotype's allele (D06, D14).

## Decisions

- D05: docs/decisions/D05_group_count.md
- D06: docs/decisions/D06_wrong_group.md
