# Count-based grouping and ordering against the build, HG002

agentssembler 0.3.33, commit ecb2ca040433; 23 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 23 sets, 46 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 24 | 46 | 46.6 | 2678.1 | 2.3 | 159.6 | . |
| after edits | 24 | 46 | 46.6 | 2722.0 | 2.3 | 115.7 | . |
| group_joint.py | 17 | 33 | 285.0 | 2726.9 | 6.9 | 70.7 | . |

Warnings of group_joint.py:

- WARNING (D05): c16 has one haplotype's chains only, 0.1 Mb, though they have alleles
- WARNING (D05): 17 chromosome sets for 23 chromosomes: a set holds two chromosomes, or a chromosome has too little Hi-C to form one
- WARNING (D05): 1 small sets joined nothing, 0.9 Mb, left unassigned: 0.9 Mb (chain0079)
- WARNING (D05): c0: a part of 2.5 Mb is held to the rest by a score of only 23: it may be another chromosome's (chain0066)
- WARNING (D05): c2: a part of 28.0 Mb is held to the rest by a score of only 24: it may be another chromosome's (chain0054)
- WARNING (D05): c4: a part of 90.4 Mb is held to the rest by a score of only 14: it may be another chromosome's (chain0030)
- WARNING (D05): c6: a part of 49.4 Mb is held to the rest by a score of only 8: it may be another chromosome's (chain0046)
- WARNING (D05): c7: a part of 121.2 Mb is held to the rest by a score of only 5: it may be another chromosome's (chain0043, chain0044)
- WARNING (D05): c14: a part of 37.8 Mb is held to the rest by a score of only 21: it may be another chromosome's (chain0053)
- WARNING (D06): chain0069 (2.1 Mb) is in c4 but aligns as an allele to c14 over 1.01 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 38)
- WARNING (D06): chain0080 (0.8 Mb) is in c0 but aligns as an allele to c1 over 0.82 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 9)
- WARNING (D06): chain0078 (0.9 Mb) is in c14 but aligns as an allele to c3 over 0.39 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 6)
- WARNING (D06): chain0098 (0.2 Mb) is in c4 but aligns as an allele to c0 over 0.20 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 12)
- WARNING (D06): chain0097 (0.2 Mb) is in c4 but aligns as an allele to c0 over 0.20 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 5)
- WARNING (D06): chain8004 (0.2 Mb) is in c4 but aligns as an allele to c14 over 0.14 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 8)
- WARNING (D06): chain0125 (0.2 Mb) is in c4 but aligns as an allele to c14 over 0.13 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 12)
- WARNING (D06): chain0114 (0.2 Mb) is in c4 but aligns as an allele to c14 over 0.10 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 10)
- WARNING (D05): 6 chains of 500 kb or more unassigned, 159.9 Mb; 5 of them have a set but no clear haplotype (GENOMES/human/diag/count_model/group/groups.margins.tsv, leans_to): chain0033 84.1 Mb, chain0036 68.7 Mb, chain0066 2.5 Mb, chain0068 2.3 Mb, chain0072 1.5 Mb, chain0079 0.9 Mb

### Chains placed otherwise than in after edits

58 chains: left out by the new one 244.7 Mb, other haplotype 124.9 Mb, placed only by the new one 6.4 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0033 | 84.13 | left out by the new one | c21:g34 | leans c16:. | 6.9 | 0.0 | . |
| chain0036 | 68.71 | left out by the new one | c21:g34 | leans c16:g33 | 6.9 | 0.0 | . |
| chain0040 | 62.43 | left out by the new one | c22:g41 | leans c0:g01 | 33.1 | 0.2 | . |
| chain0043 | 60.76 | other haplotype | c6:g11 | c7:g15 | 10.2 | 25.0 | . |
| chain0044 | 60.41 | other haplotype | c6:g12 | c7:g16 | 18.4 | 24.3 | . |
| chain0059 | 4.23 | left out by the new one | c20:g45 | leans c0:g01 | 10.7 | 1.0 | . |
| chain0060 | 3.73 | other haplotype | c13:g29 | c4:g09 | 5.5 | 5.0 | . |
| chain0061 | 3.66 | left out by the new one | c12:g26 | leans c14:g29 | 6.9 | 0.1 | . |
| chain0062 | 3.52 | left out by the new one | c13:g28 | leans c4:g12 | 7.0 | 0.8 | . |
| chain0063 | 3.46 | left out by the new one | c13:g29 | leans c4:g12 | 12.8 | 0.2 | . |
| chain0064 | 2.98 | left out by the new one | c17:g32 | leans c0:g01 | 5.0 | 0.7 | . |
| chain0065 | 2.59 | left out by the new one | c20:g46 | leans c0:g01 | 25.1 | 1.2 | . |
| chain0066 | 2.45 | left out by the new one | c23:g38 | leans c0:g01 | 13.1 | 1.6 | . |
| chain0068 | 2.26 | left out by the new one | c17:g30 | leans c4:g12 | 5.5 | 2.7 | . |
| chain0071 | 1.58 | left out by the new one | c6:g11 | leans c7:g16 | 7.7 | 0.0 | . |
| chain0072 | 1.49 | left out by the new one | c21:g34 | leans c16:. | 13.8 | 0.0 | . |
| chain0078 | 0.90 | placed only by the new one | . | c14:both | 5.9 | . | . |
| chain0079 | 0.88 | left out by the new one | c13:both | leans small_set | 0.0 | . | . |
| chain0080 | 0.83 | placed only by the new one | . | c0:g02 | 9.0 | 15.1 | . |
| chain0090 | 0.29 | placed only by the new one | . | c0:g01 | 9.6 | 7.5 | . |
| chain0091 | 0.28 | placed only by the new one | . | c0:g02 | 12.0 | 24.0 | . |
| chain0092 | 0.27 | placed only by the new one | . | c1:g04 | 11.1 | 23.9 | . |
| chain0096 | 0.24 | placed only by the new one | . | c2:g06 | 6.1 | 8.2 | . |
| chain0097 | 0.23 | placed only by the new one | . | c4:g09 | 5.4 | 24.0 | . |
| chain0098 | 0.23 | placed only by the new one | . | c4:g09 | 12.0 | 24.0 | . |
| chain0099 | 0.23 | placed only by the new one | . | c3:g08 | 13.0 | 24.3 | . |
| chain0100 | 0.22 | placed only by the new one | . | c0:g02 | 15.1 | 25.6 | . |
| chain0104 | 0.20 | placed only by the new one | . | c14:g30 | 3.5 | 7.0 | . |
| chain0105 | 0.19 | left out by the new one | c12:g27 | leans c14:g29 | 6.7 | 0.2 | . |
| chain0106 | 0.19 | placed only by the new one | . | c14:both | 7.6 | . | . |
| chain0107 | 0.18 | placed only by the new one | . | c0:g02 | 12.0 | 24.5 | . |
| chain0114 | 0.17 | placed only by the new one | . | c4:g12 | 10.3 | 44.7 | . |
| chain0117 | 0.17 | placed only by the new one | . | c0:g02 | 15.5 | 31.0 | . |
| chain0125 | 0.16 | placed only by the new one | . | c4:g09 | 12.0 | 24.0 | . |
| chain0129 | 0.15 | placed only by the new one | . | c9:g19 | 12.0 | 24.0 | . |
| chain8002 | 0.15 | placed only by the new one | . | c4:g12 | 14.9 | 47.6 | . |
| chain8004 | 0.15 | placed only by the new one | . | c4:g09 | 8.5 | 17.0 | . |
| chain0132 | 0.13 | left out by the new one | c3:g08 | leans c5:g11 | 6.1 | 0.0 | . |
| chain0133 | 0.13 | placed only by the new one | . | c3:g08 | 11.9 | 23.9 | . |
| chain0139 | 0.11 | placed only by the new one | . | c7:g15 | 11.9 | 24.0 | . |

### Chains placed otherwise than in hic_group.py

58 chains: left out by the new one 244.7 Mb, other haplotype 124.9 Mb, placed only by the new one 6.4 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0033 | 84.13 | left out by the new one | c21:g34 | leans c16:. | 6.9 | 0.0 | . |
| chain0036 | 68.71 | left out by the new one | c21:g38 | leans c16:g33 | 6.9 | 0.0 | . |
| chain0040 | 62.43 | left out by the new one | c22:g41 | leans c0:g01 | 33.1 | 0.2 | . |
| chain0043 | 60.76 | other haplotype | c6:g11 | c7:g15 | 10.2 | 25.0 | . |
| chain0044 | 60.41 | other haplotype | c6:g12 | c7:g16 | 18.4 | 24.3 | . |
| chain0059 | 4.23 | left out by the new one | c20:g45 | leans c0:g01 | 10.7 | 1.0 | . |
| chain0060 | 3.73 | other haplotype | c13:g29 | c4:g09 | 5.5 | 5.0 | . |
| chain0061 | 3.66 | left out by the new one | c12:g26 | leans c14:g29 | 6.9 | 0.1 | . |
| chain0062 | 3.52 | left out by the new one | c13:g28 | leans c4:g12 | 7.0 | 0.8 | . |
| chain0063 | 3.46 | left out by the new one | c13:g29 | leans c4:g12 | 12.8 | 0.2 | . |
| chain0064 | 2.98 | left out by the new one | c17:g32 | leans c0:g01 | 5.0 | 0.7 | . |
| chain0065 | 2.59 | left out by the new one | c20:g46 | leans c0:g01 | 25.1 | 1.2 | . |
| chain0066 | 2.45 | left out by the new one | c15:g24 | leans c0:g01 | 13.1 | 1.6 | . |
| chain0068 | 2.26 | left out by the new one | c17:g30 | leans c4:g12 | 5.5 | 2.7 | . |
| chain0071 | 1.58 | left out by the new one | c6:g11 | leans c7:g16 | 7.7 | 0.0 | . |
| chain0072 | 1.49 | left out by the new one | c21:g38 | leans c16:. | 13.8 | 0.0 | . |
| chain0078 | 0.90 | placed only by the new one | . | c14:both | 5.9 | . | . |
| chain0079 | 0.88 | left out by the new one | c13:both | leans small_set | 0.0 | . | . |
| chain0080 | 0.83 | placed only by the new one | . | c0:g02 | 9.0 | 15.1 | . |
| chain0090 | 0.29 | placed only by the new one | . | c0:g01 | 9.6 | 7.5 | . |
| chain0091 | 0.28 | placed only by the new one | . | c0:g02 | 12.0 | 24.0 | . |
| chain0092 | 0.27 | placed only by the new one | . | c1:g04 | 11.1 | 23.9 | . |
| chain0096 | 0.24 | placed only by the new one | . | c2:g06 | 6.1 | 8.2 | . |
| chain0097 | 0.23 | placed only by the new one | . | c4:g09 | 5.4 | 24.0 | . |
| chain0098 | 0.23 | placed only by the new one | . | c4:g09 | 12.0 | 24.0 | . |
| chain0099 | 0.23 | placed only by the new one | . | c3:g08 | 13.0 | 24.3 | . |
| chain0100 | 0.22 | placed only by the new one | . | c0:g02 | 15.1 | 25.6 | . |
| chain0104 | 0.20 | placed only by the new one | . | c14:g30 | 3.5 | 7.0 | . |
| chain0105 | 0.19 | left out by the new one | c12:g27 | leans c14:g29 | 6.7 | 0.2 | . |
| chain0106 | 0.19 | placed only by the new one | . | c14:both | 7.6 | . | . |
| chain0107 | 0.18 | placed only by the new one | . | c0:g02 | 12.0 | 24.5 | . |
| chain0114 | 0.17 | placed only by the new one | . | c4:g12 | 10.3 | 44.7 | . |
| chain0117 | 0.17 | placed only by the new one | . | c0:g02 | 15.5 | 31.0 | . |
| chain0125 | 0.16 | placed only by the new one | . | c4:g09 | 12.0 | 24.0 | . |
| chain0129 | 0.15 | placed only by the new one | . | c9:g19 | 12.0 | 24.0 | . |
| chain8002 | 0.15 | placed only by the new one | . | c4:g12 | 14.9 | 47.6 | . |
| chain8004 | 0.15 | placed only by the new one | . | c4:g09 | 8.5 | 17.0 | . |
| chain0132 | 0.13 | left out by the new one | c3:g08 | leans c5:g11 | 6.1 | 0.0 | . |
| chain0133 | 0.13 | placed only by the new one | . | c3:g08 | 11.9 | 23.9 | . |
| chain0139 | 0.11 | placed only by the new one | . | c7:g15 | 11.9 | 24.0 | . |

