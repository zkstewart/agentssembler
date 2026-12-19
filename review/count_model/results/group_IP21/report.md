# Count-based grouping and ordering against the build, IP21

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 100.9 | 119.2 | 0.3 | 59.7 | . |
| after edits | 9 | 18 | 100.7 | 164.1 | 4.5 | 10.5 | . |
| group_joint.py | 9 | 18 | 55.2 | 170.7 | 7.8 | 15.5 | . |

Warnings of group_joint.py:

- WARNING (D05): c0: a part of 45.5 Mb is held to the rest by a score of only 3: it may be another chromosome's (chain0001, chain0049, chain0070, chain0077, chain0078, chain0082)
- WARNING (D05): c1: a part of 12.2 Mb is held to the rest by a score of only 25: it may be another chromosome's (chain0017)
- WARNING (D05): c2: a part of 2.7 Mb is held to the rest by a score of only 16: it may be another chromosome's (chain0064, chain0104, chain0191, chain0248)
- WARNING (D05): c3: a part of 2.0 Mb is held to the rest by a score of only 23: it may be another chromosome's (chain0061)
- WARNING (D05): c4: a part of 32.8 Mb is held to the rest by a score of only 27: it may be another chromosome's (chain0003, chain0080)
- WARNING (D05): c5: a part of 7.4 Mb is held to the rest by a score of only 24: it may be another chromosome's (chain0026)
- WARNING (D05): c6: a part of 3.5 Mb is held to the rest by a score of only 14: it may be another chromosome's (chain0048)
- WARNING (D05): c7: a part of 1.0 Mb is held to the rest by a score of only 13: it may be another chromosome's (chain0081, chain0179)
- WARNING (D06): chain0048 (3.5 Mb) is in c6 but aligns as an allele to c7 over 2.13 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 14)
- WARNING (D06): chain0080 (0.8 Mb) is in c4 but aligns as an allele to c0 over 0.73 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 4)
- WARNING (D06): chain0084 (0.7 Mb) is in c6 but aligns as an allele to c7 over 0.56 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 9)
- WARNING (D05): 3 chains of 500 kb or more unassigned, 1.6 Mb; 1 of them have a set but no clear haplotype (GENOMES/IP21/diag/count_model/group/groups.margins.tsv, leans_to): chain0087 0.6 Mb, chain0089 0.5 Mb, chain0092 0.5 Mb

### Chains placed otherwise than in after edits

136 chains: placed only by the new one 46.3 Mb, other haplotype 18.6 Mb, other chromosome 4.4 Mb, left out by the new one 0.8 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.61 | other haplotype | c1:g03 | c0:g01 | 10.7 | 16.2 | . |
| chain0025 | 7.48 | placed only by the new one | . | c6:g08 | 21.7 | 7.5 | . |
| chain0043 | 4.40 | other chromosome | c7:g14 | c7:g15 | 19.1 | 8.0 | . |
| chain0053 | 3.04 | placed only by the new one | . | c3:g12 | 3.7 | 5.2 | . |
| chain0054 | 3.01 | placed only by the new one | . | c6:g07 | 14.2 | 5.8 | . |
| chain0056 | 2.49 | placed only by the new one | . | c6:g07 | 11.7 | 4.7 | . |
| chain0068 | 1.68 | placed only by the new one | . | c1:g06 | 8.6 | 10.9 | . |
| chain0074 | 0.95 | placed only by the new one | . | c7:g15 | 24.1 | 27.8 | . |
| chain0076 | 0.88 | placed only by the new one | . | c7:both | 59.0 | . | . |
| chain0077 | 0.86 | placed only by the new one | . | c0:g03 | 18.0 | 33.0 | . |
| chain0078 | 0.84 | placed only by the new one | . | c0:g01 | 21.3 | 31.5 | . |
| chain0079 | 0.83 | placed only by the new one | . | c7:both | 48.9 | . | . |
| chain0081 | 0.78 | placed only by the new one | . | c7:g16 | 8.6 | 6.8 | . |
| chain0082 | 0.77 | placed only by the new one | . | c0:g03 | 13.6 | 32.4 | . |
| chain0083 | 0.74 | placed only by the new one | . | c0:g01 | 17.0 | 31.8 | . |
| chain0084 | 0.71 | placed only by the new one | . | c6:g08 | 8.8 | 6.8 | . |
| chain0085 | 0.69 | placed only by the new one | . | c3:both | 52.2 | . | . |
| chain0088 | 0.56 | placed only by the new one | . | c7:g15 | 35.1 | 3.7 | . |
| chain0090 | 0.54 | placed only by the new one | . | c7:g15 | 7.6 | 8.7 | . |
| chain0091 | 0.54 | placed only by the new one | . | c3:g12 | 42.5 | 12.1 | . |
| chain0093 | 0.51 | placed only by the new one | . | c3:g12 | 45.3 | 4.2 | . |
| chain0095 | 0.50 | placed only by the new one | . | c7:g15 | 3.4 | 7.5 | . |
| chain0096 | 0.49 | placed only by the new one | . | c7:both | 43.1 | . | . |
| chain0101 | 0.47 | placed only by the new one | . | c7:g16 | 11.8 | 24.0 | . |
| chain0110 | 0.39 | placed only by the new one | . | c3:g05 | 7.8 | 17.0 | . |
| chain0117 | 0.37 | placed only by the new one | . | c2:g04 | 16.8 | 8.0 | . |
| chain0119 | 0.36 | placed only by the new one | . | c6:g08 | 5.3 | 5.6 | . |
| chain0121 | 0.36 | placed only by the new one | . | c7:g16 | 7.3 | 17.0 | . |
| chain0123 | 0.34 | placed only by the new one | . | c7:g16 | 4.2 | 7.2 | . |
| chain0126 | 0.33 | placed only by the new one | . | c7:g16 | 3.5 | 7.0 | . |
| chain0128 | 0.32 | placed only by the new one | . | c7:g16 | 10.8 | 3.9 | . |
| chain0138 | 0.28 | left out by the new one | c9:g16 | leans c7:g16 | 0.6 | 0.5 | . |
| chain0142 | 0.28 | left out by the new one | c9:g16 | leans c5:g13 | 0.1 | 0.5 | . |
| chain0149 | 0.26 | placed only by the new one | . | c7:g15 | 21.2 | 9.2 | . |
| chain0152 | 0.26 | placed only by the new one | . | c7:g16 | 3.5 | 7.5 | . |
| chain0157 | 0.25 | placed only by the new one | . | c7:g16 | 6.4 | 14.0 | . |
| chain0158 | 0.25 | placed only by the new one | . | c6:g08 | 3.5 | 7.0 | . |
| chain0161 | 0.24 | placed only by the new one | . | c7:g16 | 14.6 | 5.8 | . |
| chain0166 | 0.24 | left out by the new one | c9:both | leans c7:g15 | 4.9 | 2.2 | . |
| chain0169 | 0.23 | placed only by the new one | . | c1:g02 | 3.5 | 7.0 | . |

### Chains placed otherwise than in hic_group.py

151 chains: other chromosome 74.8 Mb, placed only by the new one 46.5 Mb, other haplotype 18.6 Mb, left out by the new one 0.8 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.61 | other haplotype | c1:g03 | c0:g01 | 10.7 | 16.2 | . |
| chain0012 | 14.66 | other chromosome | c0:g01 | c6:g07 | 51.4 | 61.4 | . |
| chain0016 | 12.42 | other chromosome | c0:g02 | c7:g15 | 62.6 | 59.6 | . |
| chain0021 | 9.47 | other chromosome | c0:g01 | c6:g07 | 40.0 | 51.2 | . |
| chain0022 | 8.54 | other chromosome | c7:g18 | c0:g03 | 24.9 | 38.2 | . |
| chain0025 | 7.48 | placed only by the new one | . | c6:g08 | 21.7 | 7.5 | . |
| chain0038 | 5.34 | other chromosome | c0:g02 | c7:g15 | 32.4 | 30.9 | . |
| chain0043 | 4.40 | other chromosome | c0:g02 | c7:g15 | 19.1 | 8.0 | . |
| chain0045 | 3.75 | other chromosome | c0:g01 | c6:g07 | 31.6 | 29.0 | . |
| chain0048 | 3.49 | other chromosome | c0:g01 | c6:g07 | 13.6 | 6.6 | . |
| chain0049 | 3.45 | other chromosome | c0:g02 | c0:g03 | 25.7 | 64.7 | . |
| chain0050 | 3.42 | other chromosome | c0:g02 | c2:g10 | 58.3 | 37.6 | . |
| chain0053 | 3.04 | placed only by the new one | . | c3:g12 | 3.7 | 5.2 | . |
| chain0054 | 3.01 | placed only by the new one | . | c6:g07 | 14.2 | 5.8 | . |
| chain0056 | 2.49 | placed only by the new one | . | c6:g07 | 11.7 | 4.7 | . |
| chain0066 | 1.81 | other chromosome | c0:g02 | c2:g10 | 30.6 | 40.5 | . |
| chain0068 | 1.68 | placed only by the new one | . | c1:g06 | 8.6 | 10.9 | . |
| chain0069 | 1.55 | other chromosome | c0:g02 | c2:g10 | 33.8 | 42.2 | . |
| chain0073 | 0.97 | other chromosome | c5:g04 | c2:g04 | 13.4 | 12.8 | . |
| chain0074 | 0.95 | placed only by the new one | . | c7:g15 | 24.1 | 27.8 | . |
| chain0076 | 0.88 | placed only by the new one | . | c7:both | 59.0 | . | . |
| chain0077 | 0.86 | placed only by the new one | . | c0:g03 | 18.0 | 33.0 | . |
| chain0078 | 0.84 | placed only by the new one | . | c0:g01 | 21.3 | 31.5 | . |
| chain0079 | 0.83 | placed only by the new one | . | c7:both | 48.9 | . | . |
| chain0080 | 0.80 | other chromosome | c1:g05 | c4:g11 | 3.5 | 3.1 | . |
| chain0081 | 0.78 | placed only by the new one | . | c7:g16 | 8.6 | 6.8 | . |
| chain0082 | 0.77 | placed only by the new one | . | c0:g03 | 13.6 | 32.4 | . |
| chain0083 | 0.74 | placed only by the new one | . | c0:g01 | 17.0 | 31.8 | . |
| chain0084 | 0.71 | placed only by the new one | . | c6:g08 | 8.8 | 6.8 | . |
| chain0085 | 0.69 | placed only by the new one | . | c3:both | 52.2 | . | . |
| chain0088 | 0.56 | placed only by the new one | . | c7:g15 | 35.1 | 3.7 | . |
| chain0090 | 0.54 | placed only by the new one | . | c7:g15 | 7.6 | 8.7 | . |
| chain0091 | 0.54 | placed only by the new one | . | c3:g12 | 42.5 | 12.1 | . |
| chain0093 | 0.51 | placed only by the new one | . | c3:g12 | 45.3 | 4.2 | . |
| chain0094 | 0.51 | other chromosome | c0:g02 | c6:g08 | 32.5 | 28.5 | . |
| chain0095 | 0.50 | placed only by the new one | . | c7:g15 | 3.4 | 7.5 | . |
| chain0096 | 0.49 | placed only by the new one | . | c7:both | 43.1 | . | . |
| chain0101 | 0.47 | placed only by the new one | . | c7:g16 | 11.8 | 24.0 | . |
| chain0110 | 0.39 | placed only by the new one | . | c3:g05 | 7.8 | 17.0 | . |
| chain0116 | 0.37 | placed only by the new one | . | c4:g09 | 18.5 | 24.3 | . |

