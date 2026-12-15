# Count-based grouping and ordering against the build, irma

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 89.8 | 156.6 | 0.8 | 36.2 | . |
| after edits | 9 | 18 | 91.2 | 189.7 | 0.8 | 0.9 | . |
| group_joint.py | 9 | 18 | 45.6 | 197.9 | 4.0 | 1.9 | . |

Warnings of group_joint.py:

- WARNING (D05): two sets of 14.3 and 63.2 Mb were joined (c1) because there were more sets than chromosomes: their Hi-C is 1.12 x background, only 4.7 standard errors above it
- WARNING (D05): c1: a part of 14.3 Mb is held to the rest by a score of only -14: it may be another chromosome's (chain0029, chain0039, chain0062, chain0097, chain0142, chain0175)
- WARNING (D05): c2: a part of 16.2 Mb is held to the rest by a score of only 17: it may be another chromosome's (chain0013)
- WARNING (D05): c4: a part of 17.1 Mb is held to the rest by a score of only 21: it may be another chromosome's (chain0012, chain0182)
- WARNING (D05): c5: a part of 4.7 Mb is held to the rest by a score of only 25: it may be another chromosome's (chain0041)
- WARNING (D05): c7: a part of 2.2 Mb is held to the rest by a score of only 9: it may be another chromosome's (chain0055)

### Chains placed otherwise than in after edits

163 chains: placed only by the new one 49.3 Mb, left out by the new one 3.6 Mb, other haplotype 0.5 Mb, other chromosome 0.2 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0025 | 7.18 | placed only by the new one | . | c5:g07 | 16.9 | 6.3 | . |
| chain0029 | 6.75 | placed only by the new one | . | c1:g05 | 32.2 | 53.8 | . |
| chain0039 | 4.82 | placed only by the new one | . | c1:g06 | 14.7 | 38.9 | . |
| chain0049 | 2.97 | placed only by the new one | . | c5:g08 | 11.9 | 5.0 | . |
| chain0058 | 1.83 | placed only by the new one | . | c3:g09 | 3.5 | 3.7 | . |
| chain0063 | 1.56 | placed only by the new one | . | c5:g08 | 9.1 | 4.0 | . |
| chain0066 | 1.43 | placed only by the new one | . | c2:g10 | 10.1 | 3.6 | . |
| chain0070 | 1.16 | placed only by the new one | . | c6:g12 | 5.4 | 4.7 | . |
| chain0073 | 0.99 | placed only by the new one | . | c8:g18 | 59.5 | 24.4 | . |
| chain0081 | 0.78 | placed only by the new one | . | c8:g15 | 30.7 | 33.3 | . |
| chain0082 | 0.76 | placed only by the new one | . | c5:g08 | 8.7 | 4.2 | . |
| chain0085 | 0.64 | placed only by the new one | . | c8:both | 61.1 | . | . |
| chain0087 | 0.57 | placed only by the new one | . | c8:g18 | 6.0 | 7.0 | . |
| chain0092 | 0.50 | placed only by the new one | . | c8:both | 60.6 | . | . |
| chain0096 | 0.45 | placed only by the new one | . | c6:g12 | 50.1 | 7.2 | . |
| chain0097 | 0.44 | placed only by the new one | . | c1:both | 3.1 | . | . |
| chain0098 | 0.44 | placed only by the new one | . | c8:both | 52.4 | . | . |
| chain0106 | 0.37 | placed only by the new one | . | c6:g12 | 11.2 | 24.0 | . |
| chain0108 | 0.36 | placed only by the new one | . | c8:g15 | 6.0 | 7.0 | . |
| chain0113 | 0.34 | placed only by the new one | . | c8:g15 | 12.9 | 3.9 | . |
| chain0093 | 0.33 | placed only by the new one | . | c8:g18 | 28.3 | 18.7 | . |
| chain0120 | 0.32 | placed only by the new one | . | c8:g15 | 47.4 | 5.1 | . |
| chain0123 | 0.32 | placed only by the new one | . | c8:both | 9.1 | . | . |
| chain0128 | 0.30 | placed only by the new one | . | c8:g15 | 18.3 | 35.6 | . |
| chain0129 | 0.30 | left out by the new one | c3:both | leans c1:g06 | 48.9 | 2.3 | . |
| chain0132 | 0.29 | placed only by the new one | . | c1:g06 | 11.1 | 24.0 | . |
| chain0134 | 0.27 | left out by the new one | c2:g05 | leans c6:g12 | 56.5 | 2.4 | . |
| chain0140 | 0.26 | placed only by the new one | . | c8:g15 | 4.4 | 7.7 | . |
| chain0145 | 0.25 | placed only by the new one | . | c0:g01 | 6.3 | 14.0 | . |
| chain0149 | 0.24 | placed only by the new one | . | c8:g15 | 9.1 | 4.2 | . |
| chain0150 | 0.24 | placed only by the new one | . | c8:g15 | 5.3 | 12.2 | . |
| chain0152 | 0.24 | placed only by the new one | . | c8:g18 | 3.5 | 7.0 | . |
| chain0154 | 0.23 | placed only by the new one | . | c8:both | 15.1 | . | . |
| chain0160 | 0.22 | placed only by the new one | . | c8:g15 | 3.5 | 7.5 | . |
| chain0162 | 0.22 | placed only by the new one | . | c8:g18 | 6.3 | 14.0 | . |
| chain0163 | 0.22 | left out by the new one | c0:g02 | leans c5:g08 | 0.0 | 0.4 | . |
| chain0166 | 0.22 | placed only by the new one | . | c8:g18 | 15.1 | 7.3 | . |
| chain0167 | 0.21 | placed only by the new one | . | c0:g02 | 8.3 | 24.0 | . |
| chain0168 | 0.21 | left out by the new one | c5:g17 | leans c8:g15 | 1.0 | 7.0 | . |
| chain0171 | 0.20 | placed only by the new one | . | c6:g14 | 3.5 | 7.0 | . |

### Chains placed otherwise than in hic_group.py

170 chains: placed only by the new one 44.9 Mb, other chromosome 42.5 Mb, other haplotype 30.5 Mb, left out by the new one 0.7 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0011 | 17.17 | other haplotype | c1:g01 | c5:g08 | 56.7 | 87.7 | . |
| chain0012 | 16.87 | other chromosome | c1:g01 | c4:g11 | 21.3 | 46.5 | . |
| chain0016 | 13.46 | other chromosome | c1:g01 | c4:g11 | 30.2 | 57.3 | . |
| chain0021 | 8.34 | other haplotype | c1:g01 | c5:g08 | 26.6 | 42.9 | . |
| chain0025 | 7.18 | placed only by the new one | . | c5:g07 | 16.9 | 6.3 | . |
| chain0029 | 6.75 | other chromosome | c2:g05 | c1:g05 | 32.2 | 53.8 | . |
| chain0039 | 4.82 | other chromosome | c1:g01 | c1:g06 | 14.7 | 38.9 | . |
| chain0041 | 4.68 | other haplotype | c1:g01 | c5:g08 | 25.0 | 45.9 | . |
| chain0049 | 2.97 | placed only by the new one | . | c5:g08 | 11.9 | 5.0 | . |
| chain0058 | 1.83 | placed only by the new one | . | c3:g09 | 3.5 | 3.7 | . |
| chain0063 | 1.56 | placed only by the new one | . | c5:g08 | 9.1 | 4.0 | . |
| chain0066 | 1.43 | placed only by the new one | . | c2:g10 | 10.1 | 3.6 | . |
| chain0070 | 1.16 | placed only by the new one | . | c6:g12 | 5.4 | 4.7 | . |
| chain0073 | 0.99 | placed only by the new one | . | c8:g18 | 59.5 | 24.4 | . |
| chain0075 | 0.91 | placed only by the new one | . | c0:g01 | 31.5 | 49.6 | . |
| chain0080 | 0.79 | placed only by the new one | . | c0:g02 | 23.0 | 32.7 | . |
| chain0081 | 0.78 | placed only by the new one | . | c8:g15 | 30.7 | 33.3 | . |
| chain0082 | 0.76 | placed only by the new one | . | c5:g08 | 8.7 | 4.2 | . |
| chain0083 | 0.74 | placed only by the new one | . | c8:both | 40.5 | . | . |
| chain0084 | 0.72 | placed only by the new one | . | c0:g02 | 30.6 | 49.9 | . |
| chain0085 | 0.64 | placed only by the new one | . | c8:both | 61.1 | . | . |
| chain0086 | 0.61 | placed only by the new one | . | c0:g01 | 23.5 | 35.9 | . |
| chain0087 | 0.57 | placed only by the new one | . | c8:g18 | 6.0 | 7.0 | . |
| chain0089 | 0.56 | placed only by the new one | . | c8:both | 26.4 | . | . |
| chain0092 | 0.50 | placed only by the new one | . | c8:both | 60.6 | . | . |
| chain0096 | 0.45 | placed only by the new one | . | c6:g12 | 50.1 | 7.2 | . |
| chain0097 | 0.44 | placed only by the new one | . | c1:both | 3.1 | . | . |
| chain0098 | 0.44 | placed only by the new one | . | c8:both | 52.4 | . | . |
| chain0100 | 0.43 | placed only by the new one | . | c6:both | 63.4 | . | . |
| chain0104 | 0.41 | placed only by the new one | . | c8:both | 34.1 | . | . |
| chain0106 | 0.37 | placed only by the new one | . | c6:g12 | 11.2 | 24.0 | . |
| chain0108 | 0.36 | placed only by the new one | . | c8:g15 | 6.0 | 7.0 | . |
| chain0111 | 0.36 | other chromosome | c1:g10 | c4:g13 | 7.0 | 13.8 | . |
| chain0113 | 0.34 | placed only by the new one | . | c8:g15 | 12.9 | 3.9 | . |
| chain0093 | 0.33 | placed only by the new one | . | c8:g18 | 28.3 | 18.7 | . |
| chain0120 | 0.32 | placed only by the new one | . | c8:g15 | 47.4 | 5.1 | . |
| chain0123 | 0.32 | placed only by the new one | . | c8:both | 9.1 | . | . |
| chain0128 | 0.30 | placed only by the new one | . | c8:g15 | 18.3 | 35.6 | . |
| chain0132 | 0.29 | other chromosome | c2:g12 | c1:g06 | 11.1 | 24.0 | . |
| chain0134 | 0.27 | left out by the new one | c2:g05 | leans c6:g12 | 56.5 | 2.4 | . |

