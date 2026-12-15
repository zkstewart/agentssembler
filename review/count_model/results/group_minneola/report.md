# Count-based grouping and ordering against the build, minneola

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 6 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 130.6 | 127.5 | 0.2 | 43.8 | . |
| after edits | 9 | 18 | 134.3 | 166.7 | 0.1 | 3.0 | . |
| group_joint.py | 10 | 19 | 73.9 | 174.2 | 6.4 | 1.7 | . |

Warnings of group_joint.py:

- WARNING (D05): c9 has alleles for only 0% of its own sequence, so it is one haplotype with no homolog: right for X, Y, Z or W; otherwise its homolog is missing or in another set
- WARNING (D05): 10 chromosome sets for 9 chromosomes: a chromosome is in two sets, or a set is contamination
- WARNING (D05): 1 small sets joined nothing, 0.5 Mb, left unassigned: 0.5 Mb (chain0179, chain0209)
- WARNING (D05): c0: a part of 2.3 Mb is held to the rest by a score of only 11: it may be another chromosome's (chain0052)
- WARNING (D05): c1: a part of 3.4 Mb is held to the rest by a score of only 22: it may be another chromosome's (chain0062, chain0071, chain0139, chain0245, chain0253)
- WARNING (D05): c2: a part of 1.1 Mb is held to the rest by a score of only 14: it may be another chromosome's (chain0103, chain0140, chain0247)
- WARNING (D05): c4: a part of 2.8 Mb is held to the rest by a score of only 18: it may be another chromosome's (chain0048, chain0336)
- WARNING (D05): c5: a part of 2.3 Mb is held to the rest by a score of only 23: it may be another chromosome's (chain0058, chain0132, chain0229)
- WARNING (D05): c6: a part of 2.9 Mb is held to the rest by a score of only 3: it may be another chromosome's (chain0065, chain0066, chain0353)
- WARNING (D05): c7: a part of 15.3 Mb is held to the rest by a score of only 15: it may be another chromosome's (chain0013)
- WARNING (D05): c8: a part of 8.7 Mb is held to the rest by a score of only 20: it may be another chromosome's (chain0028, chain0212)
- WARNING (D05): 2 chains of 500 kb or more unassigned, 1.1 Mb; 1 of them have a set but no clear haplotype (GENOMES/minneola/diag/count_model/group/groups.margins.tsv, leans_to): chain0091 0.6 Mb, chain0103 0.5 Mb

### Chains placed otherwise than in after edits

372 chains: placed only by the new one 64.0 Mb, left out by the new one 3.7 Mb, other chromosome 2.6 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0051 | 2.39 | left out by the new one | c8:g17 | leans c5:g09 | 22.1 | 1.2 | . |
| chain0052 | 2.28 | other chromosome | c9:g16 | c0:g01 | 5.0 | 27.3 | . |
| chain0055 | 1.93 | placed only by the new one | . | c0:g06 | 13.7 | 3.4 | . |
| chain0062 | 1.46 | placed only by the new one | . | c1:g02 | 14.1 | 33.3 | . |
| chain0065 | 1.40 | placed only by the new one | . | c6:g15 | 12.5 | 23.5 | . |
| chain0066 | 1.31 | placed only by the new one | . | c6:g14 | 12.1 | 25.7 | . |
| chain0068 | 1.29 | left out by the new one | c5:g10 | leans c4:g16 | 15.2 | 2.6 | . |
| chain0071 | 1.22 | placed only by the new one | . | c1:g04 | 14.0 | 28.9 | . |
| chain0078 | 0.86 | placed only by the new one | . | c9:g17 | 143.1 | . | . |
| chain0080 | 0.82 | placed only by the new one | . | c1:both | 67.6 | . | . |
| chain0082 | 0.76 | placed only by the new one | . | c9:g17 | 140.0 | . | . |
| chain0086 | 0.72 | placed only by the new one | . | c1:both | 51.7 | . | . |
| chain0089 | 0.63 | placed only by the new one | . | c2:both | 46.7 | . | . |
| chain0093 | 0.59 | placed only by the new one | . | c1:g04 | 37.5 | 18.3 | . |
| chain0100 | 0.52 | placed only by the new one | . | c9:g17 | 97.7 | . | . |
| chain0101 | 0.52 | placed only by the new one | . | c6:g15 | 6.6 | 7.0 | . |
| chain0102 | 0.52 | placed only by the new one | . | c9:g17 | 87.3 | . | . |
| chain0105 | 0.47 | placed only by the new one | . | c1:both | 48.4 | . | . |
| chain0107 | 0.47 | placed only by the new one | . | c9:g17 | 82.7 | . | . |
| chain0109 | 0.46 | placed only by the new one | . | c9:g17 | 98.7 | . | . |
| chain0112 | 0.45 | placed only by the new one | . | c1:g02 | 11.7 | 3.4 | . |
| chain0114 | 0.43 | placed only by the new one | . | c9:g17 | 90.4 | . | . |
| chain0115 | 0.42 | placed only by the new one | . | c1:g04 | 10.0 | 4.9 | . |
| chain0116 | 0.41 | placed only by the new one | . | c1:both | 40.1 | . | . |
| chain0118 | 0.41 | placed only by the new one | . | c9:g17 | 75.7 | . | . |
| chain0120 | 0.40 | placed only by the new one | . | c1:both | 14.6 | . | . |
| chain0125 | 0.38 | placed only by the new one | . | c1:g02 | 36.0 | 5.0 | . |
| chain0090 | 0.37 | placed only by the new one | . | c1:g02 | 19.3 | 8.8 | . |
| chain0126 | 0.37 | placed only by the new one | . | c9:g17 | 78.8 | . | . |
| chain0127 | 0.37 | placed only by the new one | . | c2:g05 | 8.0 | 17.0 | . |
| chain0128 | 0.37 | placed only by the new one | . | c9:g17 | 74.5 | . | . |
| chain0130 | 0.36 | placed only by the new one | . | c1:g02 | 16.5 | 5.3 | . |
| chain0133 | 0.36 | placed only by the new one | . | c9:g17 | 84.4 | . | . |
| chain0134 | 0.35 | placed only by the new one | . | c1:g02 | 8.3 | 17.7 | . |
| chain0135 | 0.35 | placed only by the new one | . | c9:g17 | 53.2 | . | . |
| chain0137 | 0.35 | placed only by the new one | . | c9:g17 | 70.5 | . | . |
| chain0138 | 0.35 | placed only by the new one | . | c2:g03 | 3.5 | 7.0 | . |
| chain0139 | 0.35 | placed only by the new one | . | c1:g02 | 7.1 | 16.6 | . |
| chain0141 | 0.35 | placed only by the new one | . | c9:g17 | 63.8 | . | . |
| chain0143 | 0.34 | placed only by the new one | . | c9:g17 | 83.0 | . | . |

### Chains placed otherwise than in hic_group.py

384 chains: other chromosome 65.4 Mb, placed only by the new one 60.3 Mb, other haplotype 28.6 Mb, left out by the new one 3.7 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0002 | 28.40 | other chromosome | c1:g01 | c5:g10 | 56.4 | 97.4 | . |
| chain0008 | 19.37 | other haplotype | c1:g01 | c6:g15 | 23.5 | 26.0 | . |
| chain0025 | 8.86 | other chromosome | c1:g01 | c8:g19 | 32.1 | 37.8 | . |
| chain0028 | 8.48 | other chromosome | c1:g01 | c8:g19 | 18.4 | 25.2 | . |
| chain0031 | 7.84 | other haplotype | c1:g01 | c6:g15 | 21.9 | 33.2 | . |
| chain0033 | 6.30 | other chromosome | c1:g01 | c8:g19 | 22.2 | 29.5 | . |
| chain0038 | 5.04 | other chromosome | c1:g01 | c1:g02 | 25.0 | 27.5 | . |
| chain0051 | 2.39 | left out by the new one | c1:g01 | leans c5:g09 | 22.1 | 1.2 | . |
| chain0052 | 2.28 | other chromosome | c9:g16 | c0:g01 | 5.0 | 27.3 | . |
| chain0055 | 1.93 | placed only by the new one | . | c0:g06 | 13.7 | 3.4 | . |
| chain0058 | 1.74 | other chromosome | c1:g01 | c5:g10 | 14.1 | 23.1 | . |
| chain0062 | 1.46 | other chromosome | c7:g17 | c1:g02 | 14.1 | 33.3 | . |
| chain0065 | 1.40 | other haplotype | c1:g08 | c6:g15 | 12.5 | 23.5 | . |
| chain0066 | 1.31 | other chromosome | c7:g18 | c6:g14 | 12.1 | 25.7 | . |
| chain0068 | 1.29 | left out by the new one | c5:g10 | leans c4:g16 | 15.2 | 2.6 | . |
| chain0071 | 1.22 | other chromosome | c1:g01 | c1:g04 | 14.0 | 28.9 | . |
| chain0078 | 0.86 | placed only by the new one | . | c9:g17 | 143.1 | . | . |
| chain0080 | 0.82 | placed only by the new one | . | c1:both | 67.6 | . | . |
| chain0082 | 0.76 | placed only by the new one | . | c9:g17 | 140.0 | . | . |
| chain0086 | 0.72 | placed only by the new one | . | c1:both | 51.7 | . | . |
| chain0088 | 0.64 | placed only by the new one | . | c1:both | 23.5 | . | . |
| chain0089 | 0.63 | placed only by the new one | . | c2:both | 46.7 | . | . |
| chain0093 | 0.59 | placed only by the new one | . | c1:g04 | 37.5 | 18.3 | . |
| chain0100 | 0.52 | placed only by the new one | . | c9:g17 | 97.7 | . | . |
| chain0101 | 0.52 | placed only by the new one | . | c6:g15 | 6.6 | 7.0 | . |
| chain0102 | 0.52 | placed only by the new one | . | c9:g17 | 87.3 | . | . |
| chain0105 | 0.47 | placed only by the new one | . | c1:both | 48.4 | . | . |
| chain0107 | 0.47 | placed only by the new one | . | c9:g17 | 82.7 | . | . |
| chain0108 | 0.46 | placed only by the new one | . | c6:both | 19.7 | . | . |
| chain0109 | 0.46 | placed only by the new one | . | c9:g17 | 98.7 | . | . |
| chain0112 | 0.45 | placed only by the new one | . | c1:g02 | 11.7 | 3.4 | . |
| chain0114 | 0.43 | placed only by the new one | . | c9:g17 | 90.4 | . | . |
| chain0115 | 0.42 | placed only by the new one | . | c1:g04 | 10.0 | 4.9 | . |
| chain0116 | 0.41 | placed only by the new one | . | c1:both | 40.1 | . | . |
| chain0118 | 0.41 | placed only by the new one | . | c9:g17 | 75.7 | . | . |
| chain0120 | 0.40 | placed only by the new one | . | c1:both | 14.6 | . | . |
| chain0125 | 0.38 | placed only by the new one | . | c1:g02 | 36.0 | 5.0 | . |
| chain0090 | 0.37 | placed only by the new one | . | c1:g02 | 19.3 | 8.8 | . |
| chain0126 | 0.37 | placed only by the new one | . | c9:g17 | 78.8 | . | . |
| chain0127 | 0.37 | placed only by the new one | . | c2:g05 | 8.0 | 17.0 | . |

