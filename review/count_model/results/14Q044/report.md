# Count-based grouping and ordering against the build, 14Q044

agentssembler 0.3.33, commit e88d696d0500; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 0 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 24.3 | 205.9 | 7.8 | 5.5 | 18.1 |
| after edits | 9 | 18 | 20.7 | 208.7 | 7.0 | 5.5 | 18.0 |
| group_joint.py | 9 | 18 | 11.7 | 215.0 | 9.8 | 5.8 | 18.4 |

Warnings of group_joint.py:

- WARNING (D05): c4: a part of 1.8 Mb is held to the rest by a score of only 15: it may be another chromosome's (chain0098, chain0110)
- WARNING (D05): c5: a part of 1.7 Mb is held to the rest by a score of only 12: it may be another chromosome's (chain0106, chain0108)
- WARNING (D05): c7: a part of 2.8 Mb is held to the rest by a score of only 18: it may be another chromosome's (chain0065)
- WARNING (D05): 1 chains of 500 kb or more unassigned, 0.5 Mb; 0 of them have a set but no clear haplotype (GENOMES/14Q044/diag/count_model/out/groups.margins.tsv, leans_to): chain0120 0.5 Mb

### Chains placed otherwise than in after edits

117 chains: placed only by the new one 12.4 Mb, other haplotype 4.6 Mb, left out by the new one 3.3 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0095 | 1.09 | placed only by the new one | . | c4:g09 | 19.2 | 7.3 | C.murc_hap1_04 |
| chain0101 | 1.03 | left out by the new one | c2:g03 | leans c2:g03 | 6.2 | 2.4 | . |
| chain0111 | 0.73 | other haplotype | c7:g16 | c6:g15 | 56.1 | 27.5 | C.murc_hap1_01 |
| chain0115 | 0.62 | other haplotype | c3:g14 | c4:g09 | 38.7 | 17.6 | C.murc_hap1_04 |
| chain0118 | 0.54 | other haplotype | c3:g13 | c4:g10 | 17.9 | 31.5 | C.murc_hap1_04 |
| chain0120 | 0.51 | left out by the new one | c6:g06 | leans c5:g04 | 1.4 | 3.2 | C.murc_hap1_09 |
| chain0121 | 0.50 | placed only by the new one | . | c5:g04 | 5.4 | 6.6 | C.murc_hap1_04 |
| chain0127 | 0.46 | placed only by the new one | . | c2:g03 | 35.6 | 24.9 | C.murc_hap1_02 |
| chain0128 | 0.45 | other haplotype | c7:g15 | c6:g16 | 13.8 | 22.1 | C.murc_hap1_01 |
| chain0132 | 0.41 | other haplotype | c4:g08 | c1:g12 | 11.6 | 26.3 | C.murc_hap1_08 |
| chain0133 | 0.40 | other haplotype | c4:g09 | c1:g07 | 16.0 | 26.9 | C.murc_hap1_08 |
| chain0134 | 0.39 | placed only by the new one | . | c2:g05 | 13.7 | 28.1 | C.murc_hap1_02 |
| chain0135 | 0.39 | left out by the new one | c2:g03 | leans small_set:. | 0.0 | 0.0 | . |
| chain0137 | 0.37 | placed only by the new one | . | c6:g16 | 21.6 | 36.3 | C.murc_hap1_01 |
| chain0144 | 0.30 | left out by the new one | c8:g17 | leans c8:g17 | 2.2 | 5.5 | C.murc_hap1_06 |
| chain0147 | 0.28 | placed only by the new one | . | c0:g01 | 11.5 | 18.1 | C.murc_hap1_05 |
| chain0148 | 0.27 | placed only by the new one | . | c0:g01 | 70.2 | 6.7 | C.murc_hap1_05 |
| chain0151 | 0.26 | other haplotype | c8:g18 | c8:g17 | 4.3 | 5.5 | C.murc_hap1_06 |
| chain0152 | 0.26 | other haplotype | c8:g18 | c8:g17 | 7.3 | 8.9 | C.murc_hap1_06 |
| chain0153 | 0.25 | placed only by the new one | . | c0:g01 | 16.9 | 33.1 | C.murc_hap1_05 |
| chain0155 | 0.25 | other haplotype | c0:g01 | c0:g02 | 6.5 | 10.9 | C.murc_hap1_05 |
| chain0156 | 0.24 | other haplotype | c8:g17 | c8:g18 | 9.6 | 19.1 | C.murc_hap1_06 |
| chain0157 | 0.24 | placed only by the new one | . | c8:g17 | 74.1 | 8.0 | C.murc_hap1_06 |
| chain0162 | 0.22 | placed only by the new one | . | c1:g07 | 3.8 | 9.0 | C.murc_hap1_08 |
| chain0165 | 0.20 | left out by the new one | c6:g12 | leans c5:g11 | 48.3 | 2.1 | C.murc_hap1_05 |
| chain0167 | 0.19 | placed only by the new one | . | c2:g03 | 7.4 | 11.8 | . |
| chain0168 | 0.19 | left out by the new one | c8:g18 | leans c8:g18 | 1.0 | 0.8 | C.murc_hap1_06 |
| chain0169 | 0.19 | placed only by the new one | . | c8:g17 | 14.5 | 31.0 | C.murc_hap1_06 |
| chain0170 | 0.18 | placed only by the new one | . | c8:g17 | 5.7 | 8.5 | C.murc_hap1_06 |
| chain0171 | 0.17 | left out by the new one | c8:g18 | leans c8:g18 | 1.5 | 2.2 | C.murc_hap1_06 |
| chain0172 | 0.17 | left out by the new one | c8:g17 | leans c8:g17 | 1.2 | 1.5 | C.murc_hap1_06 |
| chain0174 | 0.17 | left out by the new one | c7:g15 | leans c6:g15 | 3.1 | 1.4 | C.murc_hap1_01 |
| chain0176 | 0.17 | left out by the new one | c8:g17 | leans c4:g10 | 0.2 | 0.8 | C.murc_hap1_06 |
| chain8002 | 0.17 | placed only by the new one | . | c6:g15 | 4.8 | 9.6 | C.murc_hap1_01 |
| chain8003 | 0.16 | placed only by the new one | . | c5:g11 | 7.0 | 14.0 | C.murc_hap1_09 |
| chain0180 | 0.15 | placed only by the new one | . | c6:g15 | 7.0 | 14.0 | C.murc_hap1_01 |
| chain0181 | 0.15 | other haplotype | c7:g15 | c6:g16 | 12.0 | 24.0 | C.murc_hap1_01 |
| chain0182 | 0.15 | placed only by the new one | . | c6:g15 | 9.8 | 23.0 | C.murc_hap1_01 |
| chain0183 | 0.15 | placed only by the new one | . | c8:g17 | 3.4 | 6.3 | C.murc_hap1_06 |
| chain8004 | 0.15 | placed only by the new one | . | c5:g11 | 15.5 | 31.0 | C.murc_hap1_09 |

### Chains placed otherwise than in hic_group.py

118 chains: placed only by the new one 16.0 Mb, other haplotype 3.4 Mb, left out by the new one 3.3 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0066 | 2.74 | placed only by the new one | . | c4:g10 | 34.3 | 10.3 | C.murc_hap1_04 |
| chain0095 | 1.09 | placed only by the new one | . | c4:g09 | 19.2 | 7.3 | C.murc_hap1_04 |
| chain0101 | 1.03 | left out by the new one | c2:g03 | leans c2:g03 | 6.2 | 2.4 | . |
| chain0111 | 0.73 | other haplotype | c7:g16 | c6:g15 | 56.1 | 27.5 | C.murc_hap1_01 |
| chain0115 | 0.62 | placed only by the new one | . | c4:g09 | 38.7 | 17.6 | C.murc_hap1_04 |
| chain0120 | 0.51 | left out by the new one | c6:g06 | leans c5:g04 | 1.4 | 3.2 | C.murc_hap1_09 |
| chain0127 | 0.46 | placed only by the new one | . | c2:g03 | 35.6 | 24.9 | C.murc_hap1_02 |
| chain0128 | 0.45 | other haplotype | c7:g15 | c6:g16 | 13.8 | 22.1 | C.murc_hap1_01 |
| chain0130 | 0.43 | placed only by the new one | . | c8:g18 | 60.3 | 7.5 | C.murc_hap1_03 |
| chain0132 | 0.41 | other haplotype | c4:g08 | c1:g12 | 11.6 | 26.3 | C.murc_hap1_08 |
| chain0133 | 0.40 | other haplotype | c4:g09 | c1:g07 | 16.0 | 26.9 | C.murc_hap1_08 |
| chain0134 | 0.39 | placed only by the new one | . | c2:g05 | 13.7 | 28.1 | C.murc_hap1_02 |
| chain0135 | 0.39 | left out by the new one | c2:g03 | leans small_set:. | 0.0 | 0.0 | . |
| chain0137 | 0.37 | placed only by the new one | . | c6:g16 | 21.6 | 36.3 | C.murc_hap1_01 |
| chain0144 | 0.30 | left out by the new one | c8:g17 | leans c8:g17 | 2.2 | 5.5 | C.murc_hap1_06 |
| chain0145 | 0.30 | placed only by the new one | . | c3:g13 | 42.9 | 69.1 | C.murc_hap1_03 |
| chain0147 | 0.28 | placed only by the new one | . | c0:g01 | 11.5 | 18.1 | C.murc_hap1_05 |
| chain0148 | 0.27 | placed only by the new one | . | c0:g01 | 70.2 | 6.7 | C.murc_hap1_05 |
| chain0151 | 0.26 | other haplotype | c8:g18 | c8:g17 | 4.3 | 5.5 | C.murc_hap1_06 |
| chain0152 | 0.26 | other haplotype | c8:g18 | c8:g17 | 7.3 | 8.9 | C.murc_hap1_06 |
| chain0153 | 0.25 | placed only by the new one | . | c0:g01 | 16.9 | 33.1 | C.murc_hap1_05 |
| chain0155 | 0.25 | other haplotype | c0:g01 | c0:g02 | 6.5 | 10.9 | C.murc_hap1_05 |
| chain0156 | 0.24 | other haplotype | c8:g17 | c8:g18 | 9.6 | 19.1 | C.murc_hap1_06 |
| chain0157 | 0.24 | placed only by the new one | . | c8:g17 | 74.1 | 8.0 | C.murc_hap1_06 |
| chain0162 | 0.22 | placed only by the new one | . | c1:g07 | 3.8 | 9.0 | C.murc_hap1_08 |
| chain0163 | 0.21 | placed only by the new one | . | c3:g14 | 32.8 | 43.9 | C.murc_hap1_03 |
| chain0165 | 0.20 | left out by the new one | c6:g12 | leans c5:g11 | 48.3 | 2.1 | C.murc_hap1_05 |
| chain0168 | 0.19 | left out by the new one | c8:g18 | leans c8:g18 | 1.0 | 0.8 | C.murc_hap1_06 |
| chain0169 | 0.19 | placed only by the new one | . | c8:g17 | 14.5 | 31.0 | C.murc_hap1_06 |
| chain0170 | 0.18 | placed only by the new one | . | c8:g17 | 5.7 | 8.5 | C.murc_hap1_06 |
| chain0171 | 0.17 | left out by the new one | c8:g18 | leans c8:g18 | 1.5 | 2.2 | C.murc_hap1_06 |
| chain0172 | 0.17 | left out by the new one | c8:g17 | leans c8:g17 | 1.2 | 1.5 | C.murc_hap1_06 |
| chain0174 | 0.17 | left out by the new one | c7:g15 | leans c6:g15 | 3.1 | 1.4 | C.murc_hap1_01 |
| chain0176 | 0.17 | left out by the new one | c8:g17 | leans c4:g10 | 0.2 | 0.8 | C.murc_hap1_06 |
| chain8002 | 0.17 | placed only by the new one | . | c6:g15 | 4.8 | 9.6 | C.murc_hap1_01 |
| chain8003 | 0.16 | placed only by the new one | . | c5:g11 | 7.0 | 14.0 | C.murc_hap1_09 |
| chain0180 | 0.15 | placed only by the new one | . | c6:g15 | 7.0 | 14.0 | C.murc_hap1_01 |
| chain0181 | 0.15 | other haplotype | c7:g15 | c6:g16 | 12.0 | 24.0 | C.murc_hap1_01 |
| chain0182 | 0.15 | placed only by the new one | . | c6:g15 | 9.8 | 23.0 | C.murc_hap1_01 |
| chain0183 | 0.15 | placed only by the new one | . | c8:g17 | 3.4 | 6.3 | C.murc_hap1_06 |

## Ordering

order_count.py took 7 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 162 | 112 | 35 | -6,416 | 114 of 127 |
| after edits | 162 | 112 | 35 | -1,074 | 119 of 127 |
| order_count.py | 162 | 112 | 35 | -1,034 | 118 of 127 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): uncertain 6, link_left_out 5, telomere_against_hic 4, homolog_against 2, few_pairs 1. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

17 of 144.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g03 | chain0067+\|chain0077- | 5.9 | 2 of 14.3 | 544 | chain0077:C.murc_hap1_02:3.0 |
| g03 | chain0067-\|chain0101- | 5.9 | 1 of 1.9 | 544 |  |
| g03 | chain0100+\|chain0135- | 389.6 | 706 of 10.5 | 544 |  |
| g06 | chain0009-\|chain0060- | 7.2 | 3 of 2.3 | 12 | chain0009:C.murc_hap1_09:24.2 chain0060:C.murc_hap1_04:0.3 |
| g06 | chain0036-\|chain0060+ | 7.2 | 0 of 2.4 | 12 | chain0036:C.murc_hap1_09:16.5 chain0060:C.murc_hap1_04:0.3 |
| g06 | chain0106+\|chain0195+ | 1.7 | 44 of 50.2 | 12 | chain0106:C.murc_hap1_09:13.6 chain0195:C.murc_hap1_09:14.0 |
| g06 | chain0120-\|chain0195- | 1.7 | 73 of 61.8 | 12 | chain0120:C.murc_hap1_09:14.4 chain0195:C.murc_hap1_09:14.0 |
| g14 | chain0055-\|chain0099- | 0.8 | 2 of 3.4 | 1 | chain0055:C.murc_hap1_04:2.1 chain0099:C.murc_hap1_04:0.3 |
| g14 | chain0066-\|chain0099+ | 0.8 | 0 of 0.2 | 1 | chain0066:C.murc_hap1_04:0.3 chain0099:C.murc_hap1_04:0.3 |
| g15 | chain0027+\|chain0037- | link | . | -1,034 | chain0027:C.murc_hap1_01:8.0 chain0037:C.murc_hap1_01:17.4 |
| g15 | chain0056+\|chain0150+ | 2.2 | 21 of 82.1 | -1,034 | chain0056:C.murc_hap1_01:2.7 chain0150:C.murc_hap1_01:13.3 |
| g15 | chain0117+\|chain0174+ | 2.2 | 0 of 4.7 | -1,034 | chain0117:C.murc_hap1_01:4.0 chain0174:C.murc_hap1_01:13.2 |
| g15 | chain0128-\|chain0181- | 399.8 | 318 of 391.6 | -1,034 | chain0128:C.murc_hap1_01:0.2 chain0181:C.murc_hap1_01:0.5 |
| g17 | chain0156+\|chain0190- | 18.2 | 39 of 70.1 | 443 | chain0156:C.murc_hap1_06:23.1 chain0190:C.murc_hap1_06:22.8 |
| g17 | chain0156-\|chain0176+ | 18.2 | 97 of 76.5 | 443 | chain0156:C.murc_hap1_06:23.1 chain0176:C.murc_hap1_06:23.4 |
| g18 | chain0146-\|chain0175- | 51.7 | 80 of 8.4 | 74 | chain0146:C.murc_hap1_06:24.6 chain0175:C.murc_hap1_06:23.8 |
| g18 | chain0152+\|chain0171- | 51.7 | 25 of 50.2 | 74 | chain0152:C.murc_hap1_06:23.1 chain0171:C.murc_hap1_06:23.5 |

### Junctions of order_count.py that are not in hic_order.py

20 of 144.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g03 | chain0067+\|chain0077- | 5.9 | 2 of 14.3 | 544 | chain0077:C.murc_hap1_02:3.0 |
| g03 | chain0067-\|chain0101- | 5.9 | 1 of 1.9 | 544 |  |
| g03 | chain0100+\|chain0135- | 389.6 | 706 of 10.5 | 544 |  |
| g06 | chain0009-\|chain0060- | 7.2 | 3 of 2.3 | 1,942 | chain0009:C.murc_hap1_09:24.2 chain0060:C.murc_hap1_04:0.3 |
| g06 | chain0036-\|chain0060+ | 7.2 | 0 of 2.4 | 1,942 | chain0036:C.murc_hap1_09:16.5 chain0060:C.murc_hap1_04:0.3 |
| g06 | chain0096+\|chain0120+ | 19.7 | 561 of 777.8 | 1,942 | chain0096:C.murc_hap1_09:15.9 chain0120:C.murc_hap1_09:14.4 |
| g06 | chain0106+\|chain0195+ | 1.7 | 44 of 50.2 | 1,942 | chain0106:C.murc_hap1_09:13.6 chain0195:C.murc_hap1_09:14.0 |
| g06 | chain0120-\|chain0195- | 1.7 | 73 of 61.8 | 1,942 | chain0120:C.murc_hap1_09:14.4 chain0195:C.murc_hap1_09:14.0 |
| g13 | chain0070+\|chain0093+ | 2385.2 | 0 of 0.2 | 3,412 | chain0070:C.murc_hap1_04:0.3 chain0093:C.murc_hap1_04:0.3 |
| g13 | chain0087+\|chain0118+ | 2385.2 | 633 of 581.8 | 3,412 | chain0087:C.murc_hap1_04:13.2 chain0118:C.murc_hap1_04:12.3 |
| g14 | chain0055-\|chain0099- | 0.8 | 2 of 3.4 | 1 | chain0055:C.murc_hap1_04:2.1 chain0099:C.murc_hap1_04:0.3 |
| g14 | chain0066-\|chain0099+ | 0.8 | 0 of 0.2 | 1 | chain0066:C.murc_hap1_04:0.3 chain0099:C.murc_hap1_04:0.3 |
| g15 | chain0027+\|chain0037- | link | . | -1,034 | chain0027:C.murc_hap1_01:8.0 chain0037:C.murc_hap1_01:17.4 |
| g15 | chain0056+\|chain0150+ | 2.2 | 21 of 82.1 | -1,034 | chain0056:C.murc_hap1_01:2.7 chain0150:C.murc_hap1_01:13.3 |
| g15 | chain0117+\|chain0174+ | 2.2 | 0 of 4.7 | -1,034 | chain0117:C.murc_hap1_01:4.0 chain0174:C.murc_hap1_01:13.2 |
| g15 | chain0128-\|chain0181- | 399.8 | 318 of 391.6 | -1,034 | chain0128:C.murc_hap1_01:0.2 chain0181:C.murc_hap1_01:0.5 |
| g17 | chain0156+\|chain0190- | 18.2 | 39 of 70.1 | 443 | chain0156:C.murc_hap1_06:23.1 chain0190:C.murc_hap1_06:22.8 |
| g17 | chain0156-\|chain0176+ | 18.2 | 97 of 76.5 | 443 | chain0156:C.murc_hap1_06:23.1 chain0176:C.murc_hap1_06:23.4 |
| g18 | chain0146-\|chain0175- | 51.7 | 80 of 8.4 | 74 | chain0146:C.murc_hap1_06:24.6 chain0175:C.murc_hap1_06:23.8 |
| g18 | chain0152+\|chain0171- | 51.7 | 25 of 50.2 | 74 | chain0152:C.murc_hap1_06:23.1 chain0171:C.murc_hap1_06:23.5 |

