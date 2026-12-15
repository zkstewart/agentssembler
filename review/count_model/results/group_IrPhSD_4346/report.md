# Count-based grouping and ordering against the build, IrPhSD_4346

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 8 | 16 | 90.6 | 125.2 | 1.3 | 65.6 | . |
| after edits | 9 | 18 | 87.9 | 182.3 | 0.7 | 9.1 | . |
| group_joint.py | 9 | 18 | 55.3 | 187.9 | 3.7 | 8.8 | . |

Warnings of group_joint.py:

- WARNING (D05): two sets of 61.1 and 12.0 Mb were joined (c2) because there were more sets than chromosomes: their Hi-C is 1.08 x background, only 4.7 standard errors above it
- WARNING (D05): 1 small sets joined nothing, 3.6 Mb, left unassigned: 3.6 Mb (chain0060, chain0063, chain0103)
- WARNING (D05): c0: a part of 24.2 Mb is held to the rest by a score of only 3: it may be another chromosome's (chain0016, chain0020, chain0056)
- WARNING (D05): c1: a part of 2.0 Mb is held to the rest by a score of only 10: it may be another chromosome's (chain0051)
- WARNING (D05): c2: a part of 12.0 Mb is held to the rest by a score of only -18: it may be another chromosome's (chain0039, chain0041, chain0088, chain0089, chain0097, chain0128)
- WARNING (D05): c3: a part of 5.1 Mb is held to the rest by a score of only 13: it may be another chromosome's (chain0038)
- WARNING (D05): c4: a part of 1.4 Mb is held to the rest by a score of only 16: it may be another chromosome's (chain0071, chain0073)
- WARNING (D05): c5: a part of 2.1 Mb is held to the rest by a score of only 5: it may be another chromosome's (chain0077, chain0080, chain0092, chain0102)
- WARNING (D05): c6: a part of 1.1 Mb is held to the rest by a score of only 26: it may be another chromosome's (chain0136, chain0212, chain0221, chain0235, chain0252, chain0065c)
- WARNING (D05): c7: a part of 23.2 Mb is held to the rest by a score of only 19: it may be another chromosome's (chain0005, chain0150)
- WARNING (D05): 2 chains of 500 kb or more unassigned, 2.9 Mb; 0 of them have a set but no clear haplotype (GENOMES/IrPhSD_4346/diag/count_model/group/groups.margins.tsv, leans_to): chain0060 1.5 Mb, chain0063 1.4 Mb

### Chains placed otherwise than in after edits

160 chains: placed only by the new one 35.7 Mb, other haplotype 28.3 Mb, other chromosome 28.2 Mb, left out by the new one 3.2 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 16.97 | other haplotype | c6:g16 | c8:g18 | 19.6 | 42.4 | . |
| chain0016 | 11.84 | other chromosome | c6:g16 | c0:g01 | 7.7 | 19.9 | . |
| chain0020 | 10.67 | other chromosome | c6:g09 | c0:g02 | 8.2 | 42.3 | . |
| chain0030 | 6.50 | placed only by the new one | . | c3:g05 | 21.1 | 10.0 | . |
| chain0032 | 5.77 | other haplotype | c5:g15 | c6:g16 | 38.8 | 24.8 | . |
| chain0033 | 5.66 | other chromosome | c6:g16 | c0:g01 | 21.5 | 30.8 | . |
| chain0036 | 5.45 | other haplotype | c5:g01 | c6:g14 | 20.3 | 31.3 | . |
| chain0057 | 1.67 | placed only by the new one | . | c3:g08 | 6.6 | 5.3 | . |
| chain0060 | 1.48 | left out by the new one | c5:g01 | leans small_set:. | 11.0 | 23.3 | . |
| chain0061 | 1.44 | placed only by the new one | . | c3:g08 | 6.8 | 7.1 | . |
| chain0063 | 1.41 | left out by the new one | c5:g15 | leans small_set:. | 12.4 | 25.4 | . |
| chain0066 | 0.95 | placed only by the new one | . | c6:both | 30.8 | . | . |
| chain0071 | 0.72 | placed only by the new one | . | c4:g10 | 18.9 | 30.1 | . |
| chain0073 | 0.69 | placed only by the new one | . | c4:g09 | 20.3 | 29.3 | . |
| chain0065 | 0.68 | placed only by the new one | . | c6:g14 | 47.3 | 27.3 | . |
| chain0075 | 0.67 | placed only by the new one | . | c6:g16 | 48.3 | 25.8 | . |
| chain0077 | 0.65 | placed only by the new one | . | c5:g12 | 13.0 | 30.0 | . |
| chain0080 | 0.62 | placed only by the new one | . | c5:g11 | 16.3 | 25.8 | . |
| chain0081 | 0.61 | placed only by the new one | . | c6:both | 14.3 | . | . |
| chain0083 | 0.54 | placed only by the new one | . | c6:both | 66.4 | . | . |
| chain0086 | 0.49 | placed only by the new one | . | c6:g14 | 23.0 | 6.4 | . |
| chain0089 | 0.46 | placed only by the new one | . | c2:g07 | 12.1 | 20.1 | . |
| chain0092 | 0.43 | placed only by the new one | . | c5:g11 | 9.0 | 19.4 | . |
| chain0096 | 0.42 | placed only by the new one | . | c6:both | 48.6 | . | . |
| chain0097 | 0.42 | placed only by the new one | . | c2:g04 | 14.9 | 33.2 | . |
| chain0102 | 0.40 | placed only by the new one | . | c5:g12 | 15.3 | 34.2 | . |
| chain0105 | 0.39 | placed only by the new one | . | c6:both | 27.5 | . | . |
| chain0106 | 0.38 | placed only by the new one | . | c5:both | 45.4 | . | . |
| chain0110 | 0.37 | placed only by the new one | . | c6:both | 50.0 | . | . |
| chain0111 | 0.36 | placed only by the new one | . | c5:g11 | 32.0 | 16.2 | . |
| chain0113 | 0.34 | placed only by the new one | . | c6:both | 33.1 | . | . |
| chain0115 | 0.34 | placed only by the new one | . | c6:both | 26.9 | . | . |
| chain0116 | 0.32 | placed only by the new one | . | c5:both | 58.6 | . | . |
| chain0065b | 0.31 | placed only by the new one | . | c6:both | 74.3 | . | . |
| chain0120 | 0.31 | placed only by the new one | . | c6:both | 52.1 | . | . |
| chain0121 | 0.31 | placed only by the new one | . | c5:both | 41.3 | . | . |
| chain0122 | 0.31 | placed only by the new one | . | c2:g04 | 33.2 | 29.4 | . |
| chain0128 | 0.30 | placed only by the new one | . | c2:both | 8.2 | . | . |
| chain0129 | 0.30 | placed only by the new one | . | c6:both | 41.1 | . | . |
| chain0130 | 0.29 | placed only by the new one | . | c2:g07 | 31.2 | 44.2 | . |

### Chains placed otherwise than in hic_group.py

181 chains: other chromosome 128.0 Mb, placed only by the new one 38.2 Mb, other haplotype 34.8 Mb, left out by the new one 2.9 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0007 | 18.11 | other chromosome | c5:g01 | c5:g12 | 71.4 | 33.2 | . |
| chain0011 | 16.85 | other chromosome | c7:g08 | c5:g11 | 73.0 | 37.3 | . |
| chain0014 | 12.74 | other haplotype | c5:g01 | c6:g16 | 57.2 | 27.0 | . |
| chain0016 | 11.84 | other chromosome | c5:g01 | c0:g01 | 7.7 | 19.9 | . |
| chain0019 | 10.70 | other chromosome | c1:g03 | c1:g03 | 18.8 | 12.2 | . |
| chain0020 | 10.67 | other chromosome | c6:g09 | c0:g02 | 8.2 | 42.3 | . |
| chain0022 | 9.91 | other chromosome | c5:g01 | c3:g08 | 35.6 | 50.8 | . |
| chain0024 | 9.73 | other chromosome | c5:g01 | c3:g08 | 39.3 | 57.3 | . |
| chain0029 | 6.85 | other chromosome | c7:g08 | c5:g11 | 65.8 | 41.3 | . |
| chain0028 | 6.60 | other chromosome | c5:g01 | c5:g12 | 49.5 | 20.5 | . |
| chain0030 | 6.50 | placed only by the new one | . | c3:g05 | 21.1 | 10.0 | . |
| chain0031 | 6.25 | other chromosome | c5:g01 | c0:g02 | 21.7 | 46.8 | . |
| chain0032 | 5.77 | other haplotype | c5:g15 | c6:g16 | 38.8 | 24.8 | . |
| chain0033 | 5.66 | other haplotype | c0:g02 | c0:g01 | 21.5 | 30.8 | . |
| chain0034 | 5.59 | other chromosome | c1:g03 | c1:g03 | 23.9 | 21.9 | . |
| chain0036 | 5.45 | other haplotype | c5:g01 | c6:g14 | 20.3 | 31.3 | . |
| chain0038 | 5.06 | other haplotype | c7:g08 | c3:g08 | 13.0 | 23.2 | . |
| chain0040 | 4.95 | other chromosome | c5:g01 | c3:g08 | 41.1 | 57.4 | . |
| chain0041 | 4.95 | other chromosome | c5:g01 | c2:g04 | 20.2 | 31.1 | . |
| chain0055 | 1.71 | other chromosome | c7:g08 | c5:g11 | 22.5 | 38.3 | . |
| chain0056 | 1.71 | other chromosome | c1:g10 | c0:g01 | 7.6 | 12.0 | . |
| chain0057 | 1.67 | placed only by the new one | . | c3:g08 | 6.6 | 5.3 | . |
| chain0060 | 1.48 | left out by the new one | c5:g01 | leans small_set:. | 11.0 | 23.3 | . |
| chain0061 | 1.44 | placed only by the new one | . | c3:g08 | 6.8 | 7.1 | . |
| chain0063 | 1.41 | left out by the new one | c5:g15 | leans small_set:. | 12.4 | 25.4 | . |
| chain0066 | 0.95 | placed only by the new one | . | c6:both | 30.8 | . | . |
| chain0068 | 0.84 | other chromosome | c7:g11 | c5:g12 | 18.9 | 23.7 | . |
| chain0071 | 0.72 | placed only by the new one | . | c4:g10 | 18.9 | 30.1 | . |
| chain0073 | 0.69 | placed only by the new one | . | c4:g09 | 20.3 | 29.3 | . |
| chain0065 | 0.68 | placed only by the new one | . | c6:g14 | 47.3 | 27.3 | . |
| chain0075 | 0.67 | placed only by the new one | . | c6:g16 | 48.3 | 25.8 | . |
| chain0077 | 0.65 | placed only by the new one | . | c5:g12 | 13.0 | 30.0 | . |
| chain0079 | 0.62 | other chromosome | c5:g15 | c3:g05 | 28.1 | 29.1 | . |
| chain0080 | 0.62 | placed only by the new one | . | c5:g11 | 16.3 | 25.8 | . |
| chain0081 | 0.61 | placed only by the new one | . | c6:both | 14.3 | . | . |
| chain0083 | 0.54 | placed only by the new one | . | c6:both | 66.4 | . | . |
| chain0084 | 0.54 | placed only by the new one | . | c6:both | 28.0 | . | . |
| chain0086 | 0.49 | placed only by the new one | . | c6:g14 | 23.0 | 6.4 | . |
| chain0088 | 0.47 | placed only by the new one | . | c2:both | 15.6 | . | . |
| chain0089 | 0.46 | placed only by the new one | . | c2:g07 | 12.1 | 20.1 | . |

