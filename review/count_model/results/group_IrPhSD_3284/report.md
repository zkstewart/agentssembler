# Count-based grouping and ordering against the build, IrPhSD_3284

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 19 | 43.1 | 186.0 | 6.7 | 16.6 | . |
| after edits | 9 | 18 | 41.8 | 186.0 | 6.7 | 16.6 | . |
| group_joint.py | 9 | 18 | 54.2 | 184.6 | 6.9 | 14.2 | . |

Warnings of group_joint.py:

- WARNING (D05): c0: a part of 1.9 Mb is held to the rest by a score of only 9: it may be another chromosome's (chain0052, chain0122)
- WARNING (D05): c3: a part of 13.5 Mb is held to the rest by a score of only 17: it may be another chromosome's (chain0018)
- WARNING (D05): c4: a part of 1.0 Mb is held to the rest by a score of only 21: it may be another chromosome's (chain0061)
- WARNING (D05): c5: a part of 17.7 Mb is held to the rest by a score of only 14: it may be another chromosome's (chain0013)
- WARNING (D06): chain0046 (2.3 Mb) is in c3 but aligns as an allele to c0 over 1.84 Mb: a translocated or duplicated segment, or it is in the wrong set (margin 10)
- WARNING (D05): 4 chains of 500 kb or more unassigned, 2.1 Mb; 4 of them have a set but no clear haplotype (GENOMES/IrPhSD_3284/diag/count_model/group/groups.margins.tsv, leans_to): chain0082 0.6 Mb, chain0087 0.5 Mb, chain0088 0.5 Mb, chain0091 0.5 Mb

### Chains placed otherwise than in after edits

165 chains: left out by the new one 23.5 Mb, placed only by the new one 11.0 Mb, other haplotype 2.5 Mb, other chromosome 1.5 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0052 | 1.51 | other chromosome | c6:g04 | c0:g02 | 7.8 | 26.1 | . |
| chain0056 | 1.19 | left out by the new one | c1:g09 | leans c6:g14 | 7.0 | 1.8 | . |
| chain0057 | 1.16 | left out by the new one | c1:g09 | leans c6:g14 | 4.3 | 0.7 | . |
| chain0062 | 1.01 | left out by the new one | c1:g09 | leans c6:g13 | 5.5 | 0.2 | . |
| chain0063 | 0.99 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 1.7 | . |
| chain0070 | 0.79 | left out by the new one | c2:g11 | leans c5:g11 | 22.6 | 2.9 | . |
| chain0073 | 0.78 | left out by the new one | c1:g09 | leans c6:g14 | 4.0 | 2.0 | . |
| chain0074 | 0.72 | placed only by the new one | . | c2:both | 42.6 | . | . |
| chain0075 | 0.67 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 1.5 | . |
| chain0079 | 0.61 | placed only by the new one | . | c7:g18 | 13.8 | 4.9 | . |
| chain0082 | 0.58 | left out by the new one | c4:g17 | leans c7:g16 | 7.6 | 2.7 | . |
| chain0087 | 0.54 | left out by the new one | c4:g18 | leans c7:g16 | 3.4 | 0.9 | . |
| chain0088 | 0.53 | left out by the new one | c4:g18 | leans c7:g16 | 5.5 | 0.0 | . |
| chain0091 | 0.50 | left out by the new one | c4:g17 | leans c7:g16 | 4.6 | 0.9 | . |
| chain0092 | 0.49 | left out by the new one | c1:g12 | leans c6:g14 | 8.1 | 0.2 | . |
| chain0098 | 0.45 | left out by the new one | c1:g09 | leans c6:g14 | 3.9 | 1.3 | . |
| chain0100 | 0.45 | left out by the new one | c7:g05 | leans c1:g05 | 5.2 | 2.1 | . |
| chain0101 | 0.44 | left out by the new one | c4:g17 | leans c7:g18 | 3.8 | 1.0 | . |
| chain0071b | 0.43 | left out by the new one | c1:g09 | leans c6:g13 | 27.4 | 1.1 | . |
| chain0103 | 0.43 | left out by the new one | c4:g18 | leans c4:g07 | 1.1 | 1.0 | . |
| chain0104 | 0.43 | other haplotype | c1:g12 | c6:g14 | 5.9 | 10.6 | . |
| chain0107 | 0.42 | left out by the new one | c6:g04 | leans c3:g06 | 4.9 | 0.9 | . |
| chain0108 | 0.42 | left out by the new one | c4:g17 | leans c4:g07 | 0.4 | 1.0 | . |
| chain0110 | 0.42 | placed only by the new one | . | c1:g05 | 4.6 | 3.5 | . |
| chain0112 | 0.41 | left out by the new one | c7:g05 | leans c1:g05 | 6.3 | 2.9 | . |
| chain0113 | 0.41 | placed only by the new one | . | c2:g04 | 8.7 | 8.2 | . |
| chain0120 | 0.38 | left out by the new one | c6:g07 | leans c3:g08 | 7.4 | 2.9 | . |
| chain0122 | 0.37 | placed only by the new one | . | c0:g02 | 3.1 | 3.5 | . |
| chain0126 | 0.36 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 0.6 | . |
| chain0127 | 0.35 | left out by the new one | c4:both | leans c7:g18 | 77.7 | 2.1 | . |
| chain0133 | 0.32 | left out by the new one | c7:g05 | leans c1:g05 | 5.0 | 2.6 | . |
| chain0134 | 0.32 | left out by the new one | c4:g18 | leans c7:g16 | 6.5 | 0.9 | . |
| chain0139 | 0.31 | left out by the new one | c4:g18 | leans c7:g16 | 0.9 | 0.0 | . |
| chain0142 | 0.29 | left out by the new one | c4:g18 | leans c7:g18 | 0.1 | 0.9 | . |
| chain0144 | 0.29 | left out by the new one | c4:g17 | leans c7:g16 | 1.6 | 1.0 | . |
| chain0147 | 0.28 | placed only by the new one | . | c0:g01 | 3.5 | 14.0 | . |
| chain0149 | 0.27 | other haplotype | c4:g17 | c7:g18 | 4.8 | 8.0 | . |
| chain0157 | 0.26 | placed only by the new one | . | c0:g01 | 3.5 | 14.0 | . |
| chain0114b | 0.25 | other haplotype | c4:g18 | c7:g16 | 5.7 | 7.0 | . |
| chain0161 | 0.25 | other haplotype | c4:g18 | c7:g16 | 3.6 | 7.0 | . |

### Chains placed otherwise than in hic_group.py

162 chains: left out by the new one 22.5 Mb, placed only by the new one 11.4 Mb, other haplotype 4.2 Mb, other chromosome 1.5 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0051 | 1.71 | other haplotype | c5:g19 | c2:g10 | 36.3 | 16.2 | . |
| chain0052 | 1.51 | other chromosome | c6:g04 | c0:g02 | 7.8 | 26.1 | . |
| chain0056 | 1.19 | left out by the new one | c1:g09 | leans c6:g14 | 7.0 | 1.8 | . |
| chain0057 | 1.16 | left out by the new one | c1:g09 | leans c6:g14 | 4.3 | 0.7 | . |
| chain0062 | 1.01 | left out by the new one | c1:g09 | leans c6:g13 | 5.5 | 0.2 | . |
| chain0063 | 0.99 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 1.7 | . |
| chain0070 | 0.79 | left out by the new one | c2:g11 | leans c5:g11 | 22.6 | 2.9 | . |
| chain0073 | 0.78 | left out by the new one | c1:g09 | leans c6:g14 | 4.0 | 2.0 | . |
| chain0074 | 0.72 | placed only by the new one | . | c2:both | 42.6 | . | . |
| chain0075 | 0.67 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 1.5 | . |
| chain0079 | 0.61 | placed only by the new one | . | c7:g18 | 13.8 | 4.9 | . |
| chain0082 | 0.58 | left out by the new one | c4:g17 | leans c7:g16 | 7.6 | 2.7 | . |
| chain0087 | 0.54 | left out by the new one | c4:g18 | leans c7:g16 | 3.4 | 0.9 | . |
| chain0088 | 0.53 | left out by the new one | c4:g18 | leans c7:g16 | 5.5 | 0.0 | . |
| chain0091 | 0.50 | left out by the new one | c4:g17 | leans c7:g16 | 4.6 | 0.9 | . |
| chain0092 | 0.49 | left out by the new one | c1:g12 | leans c6:g14 | 8.1 | 0.2 | . |
| chain0098 | 0.45 | left out by the new one | c1:g09 | leans c6:g14 | 3.9 | 1.3 | . |
| chain0100 | 0.45 | left out by the new one | c7:g05 | leans c1:g05 | 5.2 | 2.1 | . |
| chain0101 | 0.44 | left out by the new one | c4:g17 | leans c7:g18 | 3.8 | 1.0 | . |
| chain0071b | 0.43 | left out by the new one | c1:g09 | leans c6:g13 | 27.4 | 1.1 | . |
| chain0103 | 0.43 | left out by the new one | c4:g18 | leans c4:g07 | 1.1 | 1.0 | . |
| chain0104 | 0.43 | other haplotype | c1:g12 | c6:g14 | 5.9 | 10.6 | . |
| chain0107 | 0.42 | left out by the new one | c6:g04 | leans c3:g06 | 4.9 | 0.9 | . |
| chain0108 | 0.42 | left out by the new one | c4:g17 | leans c4:g07 | 0.4 | 1.0 | . |
| chain0110 | 0.42 | placed only by the new one | . | c1:g05 | 4.6 | 3.5 | . |
| chain0112 | 0.41 | left out by the new one | c7:g05 | leans c1:g05 | 6.3 | 2.9 | . |
| chain0113 | 0.41 | placed only by the new one | . | c2:g04 | 8.7 | 8.2 | . |
| chain0119 | 0.38 | placed only by the new one | . | c7:g16 | 88.4 | 11.5 | . |
| chain0120 | 0.38 | left out by the new one | c6:g07 | leans c3:g08 | 7.4 | 2.9 | . |
| chain0122 | 0.37 | placed only by the new one | . | c0:g02 | 3.1 | 3.5 | . |
| chain0126 | 0.36 | left out by the new one | c1:g12 | leans c6:g13 | 5.0 | 0.6 | . |
| chain0127 | 0.35 | left out by the new one | c4:g18 | leans c7:g18 | 77.7 | 2.1 | . |
| chain0133 | 0.32 | left out by the new one | c7:g05 | leans c1:g05 | 5.0 | 2.6 | . |
| chain0134 | 0.32 | left out by the new one | c4:g18 | leans c7:g16 | 6.5 | 0.9 | . |
| chain0139 | 0.31 | left out by the new one | c4:g18 | leans c7:g16 | 0.9 | 0.0 | . |
| chain0142 | 0.29 | left out by the new one | c4:g18 | leans c7:g18 | 0.1 | 0.9 | . |
| chain0144 | 0.29 | left out by the new one | c4:g17 | leans c7:g16 | 1.6 | 1.0 | . |
| chain0147 | 0.28 | placed only by the new one | . | c0:g01 | 3.5 | 14.0 | . |
| chain0149 | 0.27 | other haplotype | c4:g17 | c7:g18 | 4.8 | 8.0 | . |
| chain0157 | 0.26 | placed only by the new one | . | c0:g01 | 3.5 | 14.0 | . |

