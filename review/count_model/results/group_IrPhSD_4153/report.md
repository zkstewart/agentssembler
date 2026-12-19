# Count-based grouping and ordering against the build, IrPhSD_4153

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 0 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 19 | 176.7 | 94.6 | 1.1 | 21.9 | 31.2 |
| after edits | 9 | 18 | 54.8 | 108.1 | 1.0 | 9.8 | 9.0 |
| group_joint.py | 9 | 18 | 51.8 | 110.1 | 2.0 | 9.2 | 9.0 |

Warnings of group_joint.py:

- WARNING (D05): 2 small sets joined nothing, 6.4 Mb, left unassigned: 4.3 Mb (chain0068, chain0076, chain0124); 2.1 Mb (chain0093, chain0095, chain0149)
- WARNING (D05): c0: a part of 31.8 Mb is held to the rest by a score of only 29: it may be another chromosome's (chain0002)
- WARNING (D05): c1: a part of 5.3 Mb is held to the rest by a score of only 26: it may be another chromosome's (chain0030)
- WARNING (D05): c2: a part of 1.8 Mb is held to the rest by a score of only 23: it may be another chromosome's (chain0065, chain0256)
- WARNING (D05): c4: a part of 1.2 Mb is held to the rest by a score of only 6: it may be another chromosome's (chain0100, chain0118)
- WARNING (D06): chain0065 (1.7 Mb) is in c2 but aligns as an allele to c1 over 0.72 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 22)
- WARNING (D05): 4 chains of 500 kb or more unassigned, 4.7 Mb; 0 of them have a set but no clear haplotype (GENOMES/IrPhSD_4153/diag/count_model/group/groups.margins.tsv, leans_to): chain0068 1.5 Mb, chain0076 1.3 Mb, chain0093 1.0 Mb, chain0095 0.9 Mb

### Chains placed otherwise than in after edits

66 chains: placed only by the new one 9.1 Mb, left out by the new one 6.1 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0068 | 1.51 | left out by the new one | c0+c5:both | leans small_set | 15.2 | . | C.murc_hap1_09 |
| chain0076 | 1.33 | left out by the new one | c0+c5:both | leans small_set | 13.5 | . | C.murc_hap1_09 |
| chain0090 | 1.05 | placed only by the new one | . | c1:g05 | 10.9 | 6.3 | C.murc_hap1_09 |
| chain0093 | 0.99 | left out by the new one | c5:g12 | leans small_set:. | 16.5 | 32.9 | C.murc_hap1_05 |
| chain0095 | 0.87 | left out by the new one | c0:g02 | leans small_set:. | 15.7 | 31.1 | C.murc_hap1_05 |
| chain0100 | 0.68 | placed only by the new one | . | c4:g16 | 13.7 | 25.1 | C.murc_hap1_04 |
| chain0118 | 0.53 | placed only by the new one | . | c4:g15 | 13.4 | 25.8 | C.murc_hap1_04 |
| chain0124 | 0.44 | left out by the new one | c0+c5:both | leans small_set | 6.3 | . | C.murc_hap1_09 |
| chain0128 | 0.41 | placed only by the new one | . | c7:g17 | 34.3 | 24.5 | C.murc_hap1_07 |
| chain0130 | 0.38 | left out by the new one | c6:both | leans small_set | 10.6 | . | C.murc_hap1_02 |
| chain0133 | 0.36 | placed only by the new one | . | c7:g18 | 52.2 | 24.0 | C.murc_hap1_07 |
| chain0134 | 0.34 | left out by the new one | c0+c5:both | leans small_set | 8.2 | . | C.murc_hap1_05 |
| chain0135 | 0.34 | placed only by the new one | . | c3:g13 | 26.9 | 4.9 | C.murc_hap1_02 |
| chain0144 | 0.28 | placed only by the new one | . | c3:g14 | 17.8 | 24.3 | C.murc_hap1_02 |
| chain0145 | 0.27 | placed only by the new one | . | c3:g13 | 29.2 | 25.9 | C.murc_hap1_02 |
| chain0154 | 0.23 | placed only by the new one | . | c1:g05 | 4.1 | 4.3 | C.murc_hap1_08 |
| chain0155 | 0.23 | placed only by the new one | . | c2:g06 | 3.3 | 7.8 | C.murc_hap1_03 |
| chain0160 | 0.21 | placed only by the new one | . | c3:g13 | 7.0 | 7.0 | C.murc_hap1_02 |
| chain0167 | 0.19 | placed only by the new one | . | c7:g17 | 6.3 | 7.0 | C.murc_hap1_07 |
| chain0168 | 0.19 | placed only by the new one | . | c2:g06 | 6.4 | 15.0 | C.murc_hap1_03 |
| chain0180 | 0.18 | left out by the new one | c6:g18 | leans c3:g14 | 6.4 | 0.0 | C.murc_hap1_02 |
| chain0182 | 0.18 | placed only by the new one | . | c2:g06 | 3.5 | 7.0 | C.murc_hap1_03 |
| chain0193 | 0.16 | placed only by the new one | . | c3:g13 | 24.0 | 3.3 | C.murc_hap1_02 |
| chain0194 | 0.16 | placed only by the new one | . | c2:g06 | 3.1 | 7.0 | C.murc_hap1_03 |
| chain0206 | 0.15 | placed only by the new one | . | c3:g13 | 6.2 | 7.0 | C.murc_hap1_02 |
| chain0207 | 0.15 | placed only by the new one | . | c6:g07 | 7.5 | 8.1 | C.murc_hap1_09 |
| chain0211 | 0.15 | placed only by the new one | . | c3:g13 | 3.5 | 7.0 | C.murc_hap1_02 |
| chain0223 | 0.14 | placed only by the new one | . | c3:g13 | 3.3 | 7.0 | C.murc_hap1_05 |
| chain0227 | 0.14 | placed only by the new one | . | c4:g16 | 11.2 | 25.7 | C.murc_hap1_04 |
| chain0240 | 0.13 | placed only by the new one | . | c3:g13 | 6.3 | 7.0 | C.murc_hap1_02 |
| chain0241 | 0.13 | placed only by the new one | . | c7:g17 | 6.6 | 7.0 | C.murc_hap1_07 |
| chain0248 | 0.13 | placed only by the new one | . | c1:g02 | 11.8 | 20.3 | C.murc_hap1_03 |
| chain9003 | 0.13 | placed only by the new one | . | c3:g14 | 12.0 | 24.0 | C.murc_hap1_02 |
| chain0271 | 0.12 | placed only by the new one | . | c4:g15 | 15.6 | 24.0 | C.murc_hap1_04 |
| chain0274 | 0.11 | placed only by the new one | . | c6:g07 | 6.0 | 6.5 | C.murc_hap1_09 |
| chain8002 | 0.11 | placed only by the new one | . | c2:g04 | 17.2 | 34.3 | C.murc_hap1_03 |
| chain0282 | 0.10 | placed only by the new one | . | c2:g04 | 3.1 | 7.0 | C.murc_hap1_03 |
| chain0285 | 0.10 | placed only by the new one | . | c3:g13 | 3.1 | 7.0 | C.murc_hap1_02 |
| chain0288 | 0.10 | placed only by the new one | . | c3:g13 | 6.2 | 7.0 | C.murc_hap1_02 |
| chain0290 | 0.10 | placed only by the new one | . | c7:g17 | 7.0 | 7.0 | C.murc_hap1_07 |

### Chains placed otherwise than in hic_group.py

131 chains: placed only by the new one 127.2 Mb, other chromosome 21.5 Mb, other haplotype 6.5 Mb, left out by the new one 2.4 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 13.47 | other chromosome | c8:g13 | c6:g07 | 20.3 | 18.9 | C.murc_hap1_09 |
| chain0017 | 7.32 | placed only by the new one | . | c8:both | 51.9 | . | C.murc_hap1_06 |
| chain0020 | 6.79 | other chromosome | c9:g11 | c0:g01 | 26.0 | 29.4 | C.murc_hap1_05 |
| chain0021 | 6.63 | placed only by the new one | . | c4:both | 80.1 | . | C.murc_hap1_04 |
| chain0028 | 6.01 | placed only by the new one | . | c7:both | 97.0 | . | C.murc_hap1_07 |
| chain0029 | 5.55 | placed only by the new one | . | c5:both | 62.2 | . | C.murc_hap1_01 |
| chain0031 | 5.26 | other haplotype | c9:g11 | c2:g04 | 33.1 | 43.6 | C.murc_hap1_03 |
| chain0033 | 5.21 | placed only by the new one | . | c4:both | 68.1 | . | C.murc_hap1_04 |
| chain0036 | 4.60 | placed only by the new one | . | c3:both | 70.9 | . | C.murc_hap1_02 |
| chain0041 | 3.83 | placed only by the new one | . | c4:both | 67.5 | . | C.murc_hap1_04 |
| chain0042 | 3.73 | placed only by the new one | . | c8:both | 45.4 | . | C.murc_hap1_06 |
| chain0043 | 3.65 | placed only by the new one | . | c3:both | 86.2 | . | C.murc_hap1_02 |
| chain0046 | 3.11 | placed only by the new one | . | c3:both | 92.8 | . | C.murc_hap1_02 |
| chain0047 | 3.01 | placed only by the new one | . | c7:both | 107.8 | . | C.murc_hap1_07 |
| chain0048 | 2.95 | placed only by the new one | . | c8:both | 47.4 | . | C.murc_hap1_06 |
| chain0050 | 2.86 | placed only by the new one | . | c3:both | 84.4 | . | C.murc_hap1_02 |
| chain0051 | 2.85 | placed only by the new one | . | c3:both | 69.0 | . | C.murc_hap1_02 |
| chain0052 | 2.74 | placed only by the new one | . | c0:both | 44.0 | . | C.murc_hap1_05 |
| chain0053 | 2.66 | placed only by the new one | . | c7:both | 95.3 | . | C.murc_hap1_07 |
| chain0055 | 2.48 | placed only by the new one | . | c5:both | 55.3 | . | C.murc_hap1_01 |
| chain0057 | 2.35 | placed only by the new one | . | c3:both | 94.3 | . | C.murc_hap1_02 |
| chain0058 | 2.34 | placed only by the new one | . | c7:both | 100.2 | . | C.murc_hap1_07 |
| chain0059 | 2.27 | placed only by the new one | . | c4:both | 96.4 | . | C.murc_hap1_04 |
| chain0060 | 2.09 | placed only by the new one | . | c4:both | 86.9 | . | C.murc_hap1_04 |
| chain0061 | 1.89 | placed only by the new one | . | c7:both | 99.3 | . | C.murc_hap1_07 |
| chain0062 | 1.82 | placed only by the new one | . | c7:both | 103.0 | . | C.murc_hap1_07 |
| chain0063 | 1.81 | placed only by the new one | . | c6:both | 31.8 | . | C.murc_hap1_09 |
| chain0064 | 1.76 | placed only by the new one | . | c8:both | 53.1 | . | C.murc_hap1_06 |
| chain0066 | 1.65 | placed only by the new one | . | c5:both | 46.7 | . | C.murc_hap1_01 |
| chain0067 | 1.59 | placed only by the new one | . | c3:both | 72.9 | . | C.murc_hap1_02 |
| chain0070 | 1.47 | placed only by the new one | . | c7:both | 75.0 | . | C.murc_hap1_07 |
| chain0071 | 1.46 | placed only by the new one | . | c4:both | 65.2 | . | C.murc_hap1_04 |
| chain0072 | 1.46 | placed only by the new one | . | c6:both | 40.4 | . | C.murc_hap1_09 |
| chain0073 | 1.45 | placed only by the new one | . | c3:both | 82.1 | . | C.murc_hap1_02 |
| chain0075 | 1.36 | placed only by the new one | . | c4:both | 67.0 | . | C.murc_hap1_04 |
| chain0078 | 1.27 | placed only by the new one | . | c7:both | 47.9 | . | C.murc_hap1_07 |
| chain0079 | 1.25 | placed only by the new one | . | c8:both | 54.4 | . | C.murc_hap1_06 |
| chain0080 | 1.23 | other haplotype | c9:g11 | c2:g04 | 39.4 | 33.4 | C.murc_hap1_03 |
| chain0081 | 1.23 | other chromosome | c4:g14 | c4:g15 | 26.2 | 17.8 | C.murc_hap1_04 |
| chain0085 | 1.16 | placed only by the new one | . | c7:both | 87.1 | . | C.murc_hap1_07 |

