# Count-based grouping and ordering against the build, 17Q015

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 36.7 | 184.2 | 4.0 | 37.6 | 31.7 |
| after edits | 9 | 18 | 35.3 | 216.2 | 4.0 | 5.6 | 6.5 |
| group_joint.py | 9 | 18 | 59.2 | 207.8 | 4.6 | 1.3 | 4.2 |

Warnings of group_joint.py:

- WARNING (D05): c0: a part of 16.5 Mb is held to the rest by a score of only 19: it may be another chromosome's (chain0002)
- WARNING (D05): c1: a part of 6.5 Mb is held to the rest by a score of only 25: it may be another chromosome's (chain0027)
- WARNING (D05): c2: a part of 19.0 Mb is held to the rest by a score of only 24: it may be another chromosome's (chain0011)
- WARNING (D05): c3: a part of 5.5 Mb is held to the rest by a score of only 17: it may be another chromosome's (chain0029)
- WARNING (D05): c7: a part of 4.5 Mb is held to the rest by a score of only 30: it may be another chromosome's (chain0032)
- WARNING (D05): c8: a part of 2.6 Mb is held to the rest by a score of only 17: it may be another chromosome's (chain0044)

### Chains placed otherwise than in after edits

143 chains: left out by the new one 33.7 Mb, placed only by the new one 9.7 Mb, other haplotype 4.8 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0035 | 3.77 | left out by the new one | c2:g04 | leans c3:g08 | 12.7 | 2.9 | . |
| chain0040 | 2.93 | left out by the new one | c7:g14 | leans c6:g13 | 18.1 | 2.2 | . |
| chain0041 | 2.90 | left out by the new one | c4:g12 | leans c5:g16 | 58.4 | 0.3 | C.murc_hap1_02 |
| chain0042 | 2.85 | left out by the new one | c2:g04 | leans c3:g08 | 14.8 | 1.9 | . |
| chain0052 | 1.70 | left out by the new one | c3:g06 | leans c4:g06 | -1.0 | 2.1 | C.murc_hap1_08 |
| chain0053 | 1.68 | left out by the new one | c6:g08 | leans c2:g09 | 4.6 | 2.1 | . |
| chain0054 | 1.49 | left out by the new one | c6:g05 | leans c2:g04 | 9.3 | 2.3 | . |
| chain0055 | 1.43 | left out by the new one | c3:g06 | leans c4:g06 | 6.7 | 2.5 | . |
| chain0058 | 1.31 | left out by the new one | c3:g06 | leans c4:g06 | 6.5 | 1.2 | . |
| chain0059 | 1.20 | left out by the new one | c3:g11 | leans c4:g06 | 9.1 | 1.2 | . |
| chain0067 | 0.83 | left out by the new one | c3:g11 | leans c4:g11 | 14.8 | 1.0 | C.murc_hap1_08 |
| chain0069 | 0.80 | left out by the new one | c6:g05 | leans c2:g04 | 7.7 | 2.0 | C.murc_hap1_09 |
| chain0072 | 0.74 | left out by the new one | c6:g08 | leans c2:g09 | 5.9 | 2.6 | . |
| chain0073 | 0.69 | placed only by the new one | . | c3:g08 | 3.3 | 3.1 | . |
| chain0074 | 0.68 | left out by the new one | c2:g04 | leans c3:g08 | 12.2 | 1.6 | . |
| chain0080 | 0.56 | left out by the new one | c6:g08 | leans c2:g09 | 6.1 | 1.0 | . |
| chain0084 | 0.48 | placed only by the new one | . | c4:g06 | 6.8 | 4.9 | . |
| chain0085 | 0.48 | left out by the new one | c6:g08 | leans c2:g09 | 7.1 | 2.6 | C.murc_hap1_09 |
| chain0090 | 0.43 | left out by the new one | c4:g12 | leans c5:g10 | 25.3 | 0.1 | C.murc_hap1_02 |
| chain0092 | 0.43 | other haplotype | c4:g12 | c5:g10 | 4.2 | 8.2 | C.murc_hap1_02 |
| chain0094 | 0.42 | left out by the new one | c5:g09 | leans c4:g11 | 0.2 | 0.9 | C.murc_hap1_03 |
| chain0095 | 0.42 | placed only by the new one | . | c6:g13 | 79.9 | 11.3 | C.murc_hap1_07 |
| chain0098 | 0.38 | other haplotype | c1:g01 | c7:g12 | 5.1 | 6.9 | C.murc_hap1_01 |
| chain0102 | 0.35 | placed only by the new one | . | c2:g04 | 4.9 | 8.8 | C.murc_hap1_09 |
| chain0106 | 0.34 | placed only by the new one | . | c6:g13 | 3.5 | 7.0 | C.murc_hap1_07 |
| chain0107 | 0.34 | other haplotype | c4:g12 | c5:g10 | 5.0 | 8.0 | C.murc_hap1_02 |
| chain0110 | 0.32 | other haplotype | c8:g15 | c8:g18 | 30.4 | 8.5 | C.murc_hap1_06 |
| chain0111 | 0.32 | left out by the new one | c4:g12 | leans c5:g10 | 1.9 | 7.0 | C.murc_hap1_02 |
| chain0117 | 0.30 | left out by the new one | c7:g18 | leans c6:g15 | 16.9 | 2.9 | C.murc_hap1_07 |
| chain0119 | 0.29 | placed only by the new one | . | c2:g09 | 15.0 | 8.8 | C.murc_hap1_09 |
| chain0120 | 0.29 | left out by the new one | c3:g06 | leans c4:g06 | 69.0 | 0.0 | C.murc_hap1_04 |
| chain0122 | 0.28 | left out by the new one | c4:g16 | leans c5:g10 | 1.9 | 7.0 | C.murc_hap1_02 |
| chain0124 | 0.28 | placed only by the new one | . | c6:g13 | 89.7 | 9.7 | C.murc_hap1_07 |
| chain0128 | 0.26 | left out by the new one | c4:g16 | leans c8:g17 | 1.0 | 0.0 | C.murc_hap1_02 |
| chain0132 | 0.26 | other haplotype | c4:g12 | c5:g10 | 8.4 | 7.0 | C.murc_hap1_02 |
| chain0133 | 0.25 | placed only by the new one | . | c1:g03 | 6.1 | 8.1 | C.murc_hap1_03 |
| chain0134 | 0.25 | left out by the new one | c4:g16 | leans c5:g10 | 1.7 | 7.0 | C.murc_hap1_02 |
| chain0135 | 0.25 | left out by the new one | c3:g11 | leans c4:g06 | 3.5 | 0.0 | C.murc_hap1_04 |
| chain0136 | 0.25 | left out by the new one | c4:g12 | leans c1:g03 | 0.1 | 1.1 | C.murc_hap1_02 |
| chain0138 | 0.25 | left out by the new one | c4:g12 | leans c5:g10 | 1.4 | 7.0 | C.murc_hap1_02 |

### Chains placed otherwise than in hic_group.py

153 chains: left out by the new one 33.4 Mb, other chromosome 25.2 Mb, other haplotype 14.6 Mb, placed only by the new one 10.9 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0008 | 25.19 | other chromosome | c1:g01 | c8:g18 | 48.2 | 48.0 | C.murc_hap1_06 |
| chain0031 | 4.66 | other haplotype | c7:g14 | c6:g13 | 93.5 | 35.9 | C.murc_hap1_07 |
| chain0035 | 3.77 | left out by the new one | c2:g04 | leans c3:g08 | 12.7 | 2.9 | . |
| chain0039 | 3.17 | other haplotype | c7:g14 | c6:g13 | 75.8 | 27.0 | C.murc_hap1_07 |
| chain0040 | 2.93 | left out by the new one | c7:g14 | leans c6:g13 | 18.1 | 2.2 | . |
| chain0041 | 2.90 | left out by the new one | c4:g12 | leans c5:g16 | 58.4 | 0.3 | C.murc_hap1_02 |
| chain0042 | 2.85 | left out by the new one | c2:g04 | leans c3:g08 | 14.8 | 1.9 | . |
| chain0048 | 1.81 | other haplotype | c7:g14 | c6:g13 | 92.0 | 27.6 | C.murc_hap1_07 |
| chain0052 | 1.70 | left out by the new one | c3:g06 | leans c4:g06 | -1.0 | 2.1 | C.murc_hap1_08 |
| chain0053 | 1.68 | left out by the new one | c6:g08 | leans c2:g09 | 4.6 | 2.1 | . |
| chain0054 | 1.49 | left out by the new one | c6:g05 | leans c2:g04 | 9.3 | 2.3 | . |
| chain0055 | 1.43 | left out by the new one | c3:g06 | leans c4:g06 | 6.7 | 2.5 | . |
| chain0058 | 1.31 | left out by the new one | c3:g06 | leans c4:g06 | 6.5 | 1.2 | . |
| chain0059 | 1.20 | left out by the new one | c3:g11 | leans c4:g06 | 9.1 | 1.2 | . |
| chain0067 | 0.83 | left out by the new one | c3:g11 | leans c4:g11 | 14.8 | 1.0 | C.murc_hap1_08 |
| chain0069 | 0.80 | left out by the new one | c6:g05 | leans c2:g04 | 7.7 | 2.0 | C.murc_hap1_09 |
| chain0072 | 0.74 | left out by the new one | c6:g08 | leans c2:g09 | 5.9 | 2.6 | . |
| chain0073 | 0.69 | placed only by the new one | . | c3:g08 | 3.3 | 3.1 | . |
| chain0074 | 0.68 | left out by the new one | c2:g04 | leans c3:g08 | 12.2 | 1.6 | . |
| chain0080 | 0.56 | left out by the new one | c6:g08 | leans c2:g09 | 6.1 | 1.0 | . |
| chain0084 | 0.48 | placed only by the new one | . | c4:g06 | 6.8 | 4.9 | . |
| chain0085 | 0.48 | left out by the new one | c6:g08 | leans c2:g09 | 7.1 | 2.6 | C.murc_hap1_09 |
| chain0090 | 0.43 | left out by the new one | c4:g12 | leans c5:g10 | 25.3 | 0.1 | C.murc_hap1_02 |
| chain0092 | 0.43 | other haplotype | c4:g12 | c5:g10 | 4.2 | 8.2 | C.murc_hap1_02 |
| chain0094 | 0.42 | left out by the new one | c5:g09 | leans c4:g11 | 0.2 | 0.9 | C.murc_hap1_03 |
| chain0095 | 0.42 | placed only by the new one | . | c6:g13 | 79.9 | 11.3 | C.murc_hap1_07 |
| chain0098 | 0.38 | other haplotype | c1:g01 | c7:g12 | 5.1 | 6.9 | C.murc_hap1_01 |
| chain0102 | 0.35 | placed only by the new one | . | c2:g04 | 4.9 | 8.8 | C.murc_hap1_09 |
| chain0106 | 0.34 | placed only by the new one | . | c6:g13 | 3.5 | 7.0 | C.murc_hap1_07 |
| chain0107 | 0.34 | other haplotype | c4:g12 | c5:g10 | 5.0 | 8.0 | C.murc_hap1_02 |
| chain0110 | 0.32 | other haplotype | c8:g15 | c8:g18 | 30.4 | 8.5 | C.murc_hap1_06 |
| chain0111 | 0.32 | left out by the new one | c4:g12 | leans c5:g10 | 1.9 | 7.0 | C.murc_hap1_02 |
| chain0117 | 0.30 | left out by the new one | c7:g18 | leans c6:g15 | 16.9 | 2.9 | C.murc_hap1_07 |
| chain0119 | 0.29 | placed only by the new one | . | c2:g09 | 15.0 | 8.8 | C.murc_hap1_09 |
| chain0120 | 0.29 | left out by the new one | c3:g06 | leans c4:g06 | 69.0 | 0.0 | C.murc_hap1_04 |
| chain0122 | 0.28 | left out by the new one | c4:g16 | leans c5:g10 | 1.9 | 7.0 | C.murc_hap1_02 |
| chain0124 | 0.28 | placed only by the new one | . | c6:g13 | 89.7 | 9.7 | C.murc_hap1_07 |
| chain0128 | 0.26 | left out by the new one | c4:g16 | leans c8:g17 | 1.0 | 0.0 | C.murc_hap1_02 |
| chain0129 | 0.26 | placed only by the new one | . | c5:g10 | 60.7 | 5.5 | C.murc_hap1_02 |
| chain0132 | 0.26 | other haplotype | c4:g12 | c5:g10 | 8.4 | 7.0 | C.murc_hap1_02 |

