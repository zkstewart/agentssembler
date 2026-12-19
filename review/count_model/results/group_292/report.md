# Count-based grouping and ordering against the build, 292

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 2 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 72.1 | 164.5 | 7.8 | 21.3 | 70.4 |
| after edits | 9 | 18 | 65.6 | 168.9 | 8.3 | 19.8 | 68.5 |
| group_joint.py | 9 | 18 | 79.7 | 190.2 | 11.4 | 9.9 | 23.1 |

Warnings of group_joint.py:

- WARNING (D05): c0: a part of 21.0 Mb is held to the rest by a score of only 11: it may be another chromosome's (chain0036, chain0043, chain0044, chain0046, chain0076, chain0087)
- WARNING (D05): c1: a part of 1.3 Mb is held to the rest by a score of only 22: it may be another chromosome's (chain0083, chain0144, chain0171)
- WARNING (D05): c2: a part of 5.1 Mb is held to the rest by a score of only 25: it may be another chromosome's (chain0035)
- WARNING (D05): c4: a part of 2.0 Mb is held to the rest by a score of only 20: it may be another chromosome's (chain0078, chain0088, chain0251, chain0258)
- WARNING (D06): chain0059 (2.4 Mb) is in c2 but aligns as an allele to c8 over 1.39 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 7)
- WARNING (D06): chain8022 (0.1 Mb) is in c2 but aligns as an allele to c8 over 0.11 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 5)

### Chains placed otherwise than in after edits

230 chains: left out by the new one 48.7 Mb, placed only by the new one 34.7 Mb, other chromosome 10.8 Mb, other haplotype 0.5 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0018 | 9.70 | left out by the new one | c8:g03 | leans c8:g18 | 12.8 | 1.3 | C.murc_hap1_08 |
| chain0025 | 7.96 | left out by the new one | c7:g04 | leans c3:g07 | 7.6 | 2.2 | scaffold_13 |
| chain0032 | 5.84 | left out by the new one | c5:g11 | leans c7:g15 | 8.8 | 1.4 | C.murc_hap1_08 |
| chain0036 | 4.76 | other chromosome | c8:g09 | c0:g01 | 12.2 | 29.4 | C.murc_hap1_05 |
| chain0040 | 4.41 | left out by the new one | c8:g03 | leans c8:g18 | 11.4 | 2.6 | scaffold_17 |
| chain0046 | 4.13 | other chromosome | c8:g09 | c0:g01 | 19.4 | 30.9 | C.murc_hap1_05 |
| chain0050 | 3.62 | left out by the new one | c8:g03 | leans c8:g18 | 13.1 | 1.6 | scaffold_11 |
| chain0051 | 3.36 | left out by the new one | c7:g07 | leans c3:g09 | 6.3 | 1.9 | scaffold_14 |
| chain0055 | 3.03 | left out by the new one | c2:g13 | leans c2:g12 | 19.3 | 2.6 | scaffold_18 |
| chain0061 | 2.24 | left out by the new one | c0:g02 | leans c0:g01 | 3.1 | 0.4 | C.murc_hap1_08 |
| chain0068 | 1.68 | left out by the new one | c7:g07 | leans c3:g09 | 6.1 | 2.1 | C.murc_hap1_09 |
| chain0069 | 1.68 | placed only by the new one | . | c4:g08 | 19.0 | 5.2 | . |
| chain0070 | 1.54 | left out by the new one | c0:g02 | leans c0:g02 | -0.5 | 0.4 | scaffold_21 |
| chain0072 | 1.33 | left out by the new one | c8:g03 | leans c8:g18 | 13.3 | 1.7 | scaffold_12 |
| chain0075 | 1.02 | left out by the new one | c8:g03 | leans c8:g18 | 5.7 | 1.8 | scaffold_17 |
| chain0076 | 1.01 | other chromosome | c8:g09 | c0:g01 | 26.6 | 30.6 | C.murc_hap1_05 |
| chain0077 | 0.97 | left out by the new one | c0:g02 | leans c0:g01 | 4.9 | 0.1 | C.murc_hap1_08 |
| chain0079 | 0.95 | placed only by the new one | . | c1:g04 | 34.7 | 42.0 | C.murc_hap1_03 |
| chain0083 | 0.84 | placed only by the new one | . | c1:g05 | 15.1 | 28.5 | C.murc_hap1_03 |
| chain0084 | 0.82 | placed only by the new one | . | c6:g13 | 62.5 | 17.6 | C.murc_hap1_02 |
| chain0085 | 0.82 | placed only by the new one | . | c6:g16 | 75.4 | 31.1 | C.murc_hap1_02 |
| chain0090 | 0.72 | placed only by the new one | . | c2:g12 | 78.9 | 4.4 | C.murc_hap1_04 |
| chain0093 | 0.67 | placed only by the new one | . | c6:both | 124.7 | . | C.murc_hap1_02 |
| chain0095 | 0.62 | placed only by the new one | . | c6:both | 38.6 | . | C.murc_hap1_02 |
| chain0097 | 0.60 | other chromosome | c8:g09 | c0:g01 | 29.2 | 37.1 | C.murc_hap1_05 |
| chain0098 | 0.58 | placed only by the new one | . | c6:both | 114.9 | . | C.murc_hap1_02 |
| chain0101 | 0.55 | placed only by the new one | . | c6:g16 | 83.4 | 25.8 | C.murc_hap1_02 |
| chain0102 | 0.55 | placed only by the new one | . | c6:g16 | 75.4 | 7.4 | C.murc_hap1_02 |
| chain0105 | 0.46 | placed only by the new one | . | c6:g13 | 4.8 | 10.2 | C.murc_hap1_02 |
| chain0012b | 0.42 | left out by the new one | c3:both | leans c5:g11 | 52.4 | 0.3 | C.murc_hap1_01 |
| chain0106 | 0.42 | placed only by the new one | . | c6:g13 | 6.0 | 11.0 | C.murc_hap1_02 |
| chain0107 | 0.40 | placed only by the new one | . | c1:g05 | 63.3 | 9.1 | C.murc_hap1_03 |
| chain0111 | 0.38 | left out by the new one | c1:g08 | leans c4:g06 | 0.2 | 2.5 | . |
| chain0114 | 0.37 | placed only by the new one | . | c6:both | 103.5 | . | C.murc_hap1_02 |
| chain0115 | 0.37 | placed only by the new one | . | c6:g16 | 44.0 | 5.2 | C.murc_hap1_02 |
| chain0116 | 0.36 | placed only by the new one | . | c6:g13 | 8.1 | 24.0 | C.murc_hap1_02 |
| chain0119 | 0.35 | placed only by the new one | . | c6:g16 | 76.5 | 13.1 | C.murc_hap1_02 |
| chain0120 | 0.35 | placed only by the new one | . | c6:g16 | 8.3 | 9.1 | C.murc_hap1_02 |
| chain0122 | 0.33 | placed only by the new one | . | c1:both | 12.7 | . | C.murc_hap1_03 |
| chain0123 | 0.33 | placed only by the new one | . | c2:g03 | 4.5 | 12.8 | C.murc_hap1_04 |

### Chains placed otherwise than in hic_group.py

230 chains: left out by the new one 47.9 Mb, placed only by the new one 40.4 Mb, other chromosome 12.9 Mb, other haplotype 0.2 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0018 | 9.70 | left out by the new one | c8:g03 | leans c8:g18 | 12.8 | 1.3 | C.murc_hap1_08 |
| chain0025 | 7.96 | left out by the new one | c7:g04 | leans c3:g07 | 7.6 | 2.2 | scaffold_13 |
| chain0032 | 5.84 | left out by the new one | c5:g11 | leans c7:g15 | 8.8 | 1.4 | C.murc_hap1_08 |
| chain0036 | 4.76 | other chromosome | c8:g09 | c0:g01 | 12.2 | 29.4 | C.murc_hap1_05 |
| chain0040 | 4.41 | left out by the new one | c8:g03 | leans c8:g18 | 11.4 | 2.6 | scaffold_17 |
| chain0046 | 4.13 | other chromosome | c8:g09 | c0:g01 | 19.4 | 30.9 | C.murc_hap1_05 |
| chain0048 | 4.05 | other chromosome | c6:g17 | c1:g05 | 41.1 | 40.9 | C.murc_hap1_03 |
| chain0050 | 3.62 | left out by the new one | c8:g03 | leans c8:g18 | 13.1 | 1.6 | scaffold_11 |
| chain0051 | 3.36 | left out by the new one | c7:g07 | leans c3:g09 | 6.3 | 1.9 | scaffold_14 |
| chain0055 | 3.03 | left out by the new one | c2:g13 | leans c2:g12 | 19.3 | 2.6 | scaffold_18 |
| chain0061 | 2.24 | left out by the new one | c0:g02 | leans c0:g01 | 3.1 | 0.4 | C.murc_hap1_08 |
| chain0068 | 1.68 | left out by the new one | c7:g07 | leans c3:g09 | 6.1 | 2.1 | C.murc_hap1_09 |
| chain0069 | 1.68 | placed only by the new one | . | c4:g08 | 19.0 | 5.2 | . |
| chain0070 | 1.54 | left out by the new one | c0:g02 | leans c0:g02 | -0.5 | 0.4 | scaffold_21 |
| chain0072 | 1.33 | left out by the new one | c8:g03 | leans c8:g18 | 13.3 | 1.7 | scaffold_12 |
| chain0075 | 1.02 | left out by the new one | c8:g03 | leans c8:g18 | 5.7 | 1.8 | scaffold_17 |
| chain0076 | 1.01 | placed only by the new one | . | c0:g01 | 26.6 | 30.6 | C.murc_hap1_05 |
| chain0077 | 0.97 | left out by the new one | c0:g02 | leans c0:g01 | 4.9 | 0.1 | C.murc_hap1_08 |
| chain0078 | 0.96 | placed only by the new one | . | c4:g08 | 38.2 | 37.9 | C.murc_hap1_07 |
| chain0079 | 0.95 | placed only by the new one | . | c1:g04 | 34.7 | 42.0 | C.murc_hap1_03 |
| chain0083 | 0.84 | placed only by the new one | . | c1:g05 | 15.1 | 28.5 | C.murc_hap1_03 |
| chain0084 | 0.82 | placed only by the new one | . | c6:g13 | 62.5 | 17.6 | C.murc_hap1_02 |
| chain0085 | 0.82 | placed only by the new one | . | c6:g16 | 75.4 | 31.1 | C.murc_hap1_02 |
| chain0087 | 0.79 | placed only by the new one | . | c0:g02 | 27.0 | 33.0 | C.murc_hap1_05 |
| chain0088 | 0.79 | placed only by the new one | . | c4:g06 | 15.7 | 27.6 | C.murc_hap1_07 |
| chain0090 | 0.72 | placed only by the new one | . | c2:g12 | 78.9 | 4.4 | C.murc_hap1_04 |
| chain0093 | 0.67 | placed only by the new one | . | c6:both | 124.7 | . | C.murc_hap1_02 |
| chain0094 | 0.66 | placed only by the new one | . | c0:g02 | 18.9 | 29.2 | C.murc_hap1_05 |
| chain0095 | 0.62 | placed only by the new one | . | c6:both | 38.6 | . | C.murc_hap1_02 |
| chain0097 | 0.60 | placed only by the new one | . | c0:g01 | 29.2 | 37.1 | C.murc_hap1_05 |
| chain0098 | 0.58 | placed only by the new one | . | c6:both | 114.9 | . | C.murc_hap1_02 |
| chain0101 | 0.55 | placed only by the new one | . | c6:g16 | 83.4 | 25.8 | C.murc_hap1_02 |
| chain0102 | 0.55 | placed only by the new one | . | c6:g16 | 75.4 | 7.4 | C.murc_hap1_02 |
| chain0105 | 0.46 | placed only by the new one | . | c6:g13 | 4.8 | 10.2 | C.murc_hap1_02 |
| chain0012b | 0.42 | left out by the new one | c3:g12 | leans c5:g11 | 52.4 | 0.3 | C.murc_hap1_01 |
| chain0106 | 0.42 | placed only by the new one | . | c6:g13 | 6.0 | 11.0 | C.murc_hap1_02 |
| chain0107 | 0.40 | placed only by the new one | . | c1:g05 | 63.3 | 9.1 | C.murc_hap1_03 |
| chain0111 | 0.38 | left out by the new one | c1:g08 | leans c4:g06 | 0.2 | 2.5 | . |
| chain0114 | 0.37 | placed only by the new one | . | c6:both | 103.5 | . | C.murc_hap1_02 |
| chain0115 | 0.37 | placed only by the new one | . | c6:g16 | 44.0 | 5.2 | C.murc_hap1_02 |

