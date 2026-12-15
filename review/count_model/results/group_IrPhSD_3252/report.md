# Count-based grouping and ordering against the build, IrPhSD_3252

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 193.5 | 70.1 | 0.2 | 41.3 | . |
| after edits | 9 | 18 | 77.5 | 111.9 | 0.3 | 1.1 | . |
| group_joint.py | 9 | 18 | 80.8 | 112.3 | 1.4 | 1.0 | . |

Warnings of group_joint.py:

- WARNING (D05): c0: a part of 1.1 Mb is held to the rest by a score of only 15: it may be another chromosome's (chain0095)
- WARNING (D05): c1: a part of 2.4 Mb is held to the rest by a score of only 15: it may be another chromosome's (chain0001b)
- WARNING (D05): 1 chains of 500 kb or more unassigned, 0.5 Mb; 1 of them have a set but no clear haplotype (GENOMES/IrPhSD_3252/diag/count_model/group/groups.margins.tsv, leans_to): chain0127 0.5 Mb

### Chains placed otherwise than in after edits

70 chains: left out by the new one 17.1 Mb, placed only by the new one 13.8 Mb, other haplotype 3.3 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0035 | 4.16 | left out by the new one | c5:g10 | leans c4:g17 | 71.2 | 0.3 | . |
| chain0046 | 3.30 | left out by the new one | c3:g09 | leans c5:g11 | 40.1 | 1.0 | . |
| chain0047 | 3.16 | left out by the new one | c2:g03 | leans c1:g02 | 27.6 | 0.0 | . |
| chain0065 | 2.12 | left out by the new one | c3:g09 | leans c5:g12 | 54.8 | 0.4 | . |
| chain0079 | 1.58 | placed only by the new one | . | c0:both | 75.0 | . | . |
| chain0083 | 1.46 | left out by the new one | c3:g09 | leans c5:g12 | 33.0 | 0.3 | . |
| chain0087 | 1.36 | other haplotype | c5:g15 | c4:g17 | 82.6 | 23.4 | . |
| chain0088 | 1.31 | other haplotype | c5:g10 | c4:g15 | 79.2 | 25.9 | . |
| chain0105 | 0.93 | placed only by the new one | . | c0:both | 62.3 | . | . |
| chain0114 | 0.83 | placed only by the new one | . | c7:g06 | 22.2 | 13.7 | . |
| chain0117 | 0.80 | placed only by the new one | . | c7:g05 | 22.3 | 11.6 | . |
| chain0119 | 0.72 | placed only by the new one | . | c2:both | 76.0 | . | . |
| chain0124 | 0.63 | placed only by the new one | . | c0:both | 10.3 | . | . |
| chain0126 | 0.53 | placed only by the new one | . | c3:g10 | 51.4 | 27.1 | . |
| chain0127 | 0.51 | left out by the new one | c5:both | leans c4:g17 | 28.9 | 1.4 | . |
| chain0129 | 0.49 | placed only by the new one | . | c0:both | 15.4 | . | . |
| chain0137 | 0.41 | placed only by the new one | . | c2:both | 87.4 | . | . |
| chain0138 | 0.40 | placed only by the new one | . | c4:both | 67.6 | . | . |
| chain0140 | 0.39 | other haplotype | c4:g13 | c0:g16 | 51.7 | 4.0 | . |
| chain0149 | 0.33 | left out by the new one | c9:g01 | leans c6:g08 | 15.1 | 2.0 | . |
| chain0151 | 0.32 | placed only by the new one | . | c3:g10 | 4.1 | 10.1 | . |
| chain0161 | 0.27 | left out by the new one | c7:g16 | leans c3:g10 | 0.7 | 0.0 | . |
| chain0164 | 0.27 | placed only by the new one | . | c4:g15 | 45.5 | 3.2 | . |
| chain0165 | 0.27 | placed only by the new one | . | c4:g15 | 15.5 | 24.0 | . |
| chain0166 | 0.27 | placed only by the new one | . | c4:g15 | 6.8 | 7.0 | . |
| chain0167 | 0.27 | placed only by the new one | . | c7:g05 | 3.2 | 6.6 | . |
| chain0001c | 0.26 | left out by the new one | c2:g03 | leans c1:g02 | 3.4 | 0.4 | . |
| chain0177 | 0.26 | placed only by the new one | . | c0:g16 | 5.7 | 7.0 | . |
| chain0178 | 0.26 | left out by the new one | c1:both | leans c8:g09 | 36.0 | 2.1 | . |
| chain0191 | 0.24 | left out by the new one | c1:both | leans c8:g09 | 17.5 | 3.0 | . |
| chain0196 | 0.23 | left out by the new one | c7:g17 | leans c2:g14 | 1.7 | 7.0 | . |
| chain0198 | 0.23 | placed only by the new one | . | c3:g03 | 4.1 | 6.6 | . |
| chain0201 | 0.23 | placed only by the new one | . | c4:g15 | 7.0 | 7.0 | . |
| chain0202 | 0.23 | other haplotype | c9:g07 | c6:g04 | 15.0 | 23.6 | . |
| chain0203 | 0.23 | placed only by the new one | . | c4:g15 | 6.4 | 7.0 | . |
| chain0212 | 0.22 | left out by the new one | c7:g16 | leans c8:g07 | 0.0 | 0.4 | . |
| chain0213 | 0.22 | placed only by the new one | . | c5:g12 | 16.6 | 25.1 | . |
| chain0219 | 0.22 | placed only by the new one | . | c0:g16 | 6.4 | 7.0 | . |
| chain0226 | 0.21 | left out by the new one | c9:g07 | leans c6:g08 | 6.5 | 0.0 | . |
| chain0235 | 0.20 | left out by the new one | c9:g01 | leans c6:g08 | 7.0 | 0.0 | . |

### Chains placed otherwise than in hic_group.py

128 chains: placed only by the new one 127.8 Mb, other chromosome 53.9 Mb, other haplotype 27.4 Mb, left out by the new one 15.1 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0006 | 18.01 | other chromosome | c0:g01 | c6:g04 | 56.8 | 38.8 | . |
| chain0008 | 12.79 | other chromosome | c0:g01 | c3:g10 | 73.7 | 33.3 | . |
| chain0013 | 11.01 | other haplotype | c0:g01 | c7:g06 | 59.8 | 30.5 | . |
| chain0014 | 8.14 | placed only by the new one | . | c0:both | 115.6 | . | . |
| chain0015 | 7.83 | placed only by the new one | . | c0:both | 140.5 | . | . |
| chain0016 | 7.77 | other chromosome | c0:g01 | c3:g10 | 88.7 | 56.1 | . |
| chain0019 | 6.50 | placed only by the new one | . | c0:both | 112.6 | . | . |
| chain0020 | 6.32 | placed only by the new one | . | c2:both | 109.4 | . | . |
| chain0021 | 5.80 | placed only by the new one | . | c5:both | 56.0 | . | . |
| chain0024 | 4.94 | other chromosome | c6:g12 | c7:g06 | 47.8 | 36.2 | . |
| chain0026 | 4.90 | other haplotype | c6:g12 | c2:g13 | 49.0 | 26.8 | . |
| chain0028 | 4.62 | placed only by the new one | . | c2:both | 117.0 | . | . |
| chain0030 | 4.55 | placed only by the new one | . | c5:both | 54.9 | . | . |
| chain0031 | 4.54 | other haplotype | c0:g01 | c7:g06 | 55.5 | 44.5 | . |
| chain0034 | 4.28 | other chromosome | c0:g01 | c6:g04 | 73.7 | 49.3 | . |
| chain0035 | 4.16 | left out by the new one | c5:g10 | leans c4:g17 | 71.2 | 0.3 | . |
| chain0036 | 4.13 | placed only by the new one | . | c4:both | 93.2 | . | . |
| chain0037 | 4.13 | placed only by the new one | . | c4:both | 94.6 | . | . |
| chain0041 | 3.86 | other haplotype | c0:g01 | c7:g06 | 63.5 | 29.3 | . |
| chain0045 | 3.38 | placed only by the new one | . | c0:both | 97.1 | . | . |
| chain0046 | 3.30 | left out by the new one | c3:g09 | leans c5:g11 | 40.1 | 1.0 | . |
| chain0047 | 3.16 | left out by the new one | c2:g02 | leans c1:g02 | 27.6 | 0.0 | . |
| chain0048 | 3.01 | placed only by the new one | . | c4:both | 103.9 | . | . |
| chain0052 | 2.84 | placed only by the new one | . | c0:both | 82.4 | . | . |
| chain0054 | 2.72 | placed only by the new one | . | c0:both | 124.3 | . | . |
| chain0056 | 2.70 | placed only by the new one | . | c4:both | 115.2 | . | . |
| chain0057 | 2.66 | placed only by the new one | . | c5:both | 43.4 | . | . |
| chain0059 | 2.55 | placed only by the new one | . | c3:both | 90.9 | . | . |
| chain0061 | 2.43 | placed only by the new one | . | c3:both | 78.1 | . | . |
| chain0001b | 2.36 | placed only by the new one | . | c1:both | 15.5 | . | . |
| chain0062 | 2.24 | other chromosome | c0:g01 | c4:g15 | 63.4 | 24.1 | . |
| chain0064 | 2.12 | placed only by the new one | . | c4:both | 84.2 | . | . |
| chain0065 | 2.12 | left out by the new one | c3:g09 | leans c5:g12 | 54.8 | 0.4 | . |
| chain0066 | 2.12 | placed only by the new one | . | c2:both | 121.1 | . | . |
| chain0067 | 2.10 | placed only by the new one | . | c2:both | 101.7 | . | . |
| chain0069 | 2.06 | placed only by the new one | . | c3:both | 81.9 | . | . |
| chain0070 | 2.01 | placed only by the new one | . | c5:both | 40.5 | . | . |
| chain0072 | 1.91 | placed only by the new one | . | c2:both | 104.4 | . | . |
| chain0073 | 1.77 | placed only by the new one | . | c0:both | 77.1 | . | . |
| chain0074 | 1.77 | placed only by the new one | . | c4:both | 79.0 | . | . |

