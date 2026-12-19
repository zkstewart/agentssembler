# Count-based grouping and ordering against the build, IP21

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 0 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 100.9 | 119.2 | 0.3 | 59.7 | . |
| after edits | 9 | 18 | 100.7 | 164.1 | 4.5 | 10.5 | . |
| group_joint.py | 9 | 18 | 71.0 | 166.3 | 3.3 | 11.4 | . |

Warnings of group_joint.py:

- WARNING (D05): 1 small sets joined nothing, 8.1 Mb, left unassigned: 8.1 Mb (chain0049, chain0070, chain0077)
- WARNING (D05): c0: a part of 27.2 Mb is held to the rest by a score of only 12: it may be another chromosome's (chain0009, chain0022)
- WARNING (D05): c6: a part of 3.5 Mb is held to the rest by a score of only 11: it may be another chromosome's (chain0048)
- WARNING (D06): 32 chains, 3.5 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/IP21/diag/count_model/round3/IP21_local/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0174 0.2 Mb, chain0183 0.2 Mb, chain0194 0.2 Mb, chain8005 0.2 Mb, chain0221 0.2 Mb, chain8011 0.2 Mb, chain8015 0.2 Mb, chain8017 0.2 Mb
- WARNING (D05): 12 chains of 500 kb or more unassigned, 14.7 Mb; 2 of them have a set but no clear haplotype (GENOMES/IP21/diag/count_model/round3/IP21_local/groups.margins.tsv, leans_to): chain0048 3.5 Mb, chain0049 3.5 Mb, chain0070 1.3 Mb, chain0077 0.9 Mb, chain0078 0.8 Mb, chain0080 0.8 Mb, chain0081 0.8 Mb, chain0082 0.8 Mb

### Chains placed otherwise than in after edits

102 chains: placed only by the new one 39.4 Mb, other haplotype 18.6 Mb, left out by the new one 9.6 Mb, other chromosome 4.4 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.61 | other haplotype | c1:g03 | c0:g01 | 23.3 | 35.4 | . |
| chain0025 | 7.48 | placed only by the new one | . | c6:g08 | 21.9 | 7.8 | . |
| chain0043 | 4.40 | other chromosome | c7:g14 | c7:g15 | 11.5 | 6.2 | . |
| chain0048 | 3.49 | left out by the new one | c7:g01 | leans c6:g09 | 1.4 | 8.7 | . |
| chain0049 | 3.45 | left out by the new one | c1:g03 | leans small_set:. | 22.1 | 52.0 | . |
| chain0053 | 3.04 | placed only by the new one | . | c3:g12 | 3.9 | 5.4 | . |
| chain0054 | 3.01 | placed only by the new one | . | c6:g09 | 14.5 | 6.2 | . |
| chain0056 | 2.49 | placed only by the new one | . | c6:g09 | 11.6 | 5.1 | . |
| chain0068 | 1.68 | placed only by the new one | . | c1:g06 | 8.6 | 11.3 | . |
| chain0070 | 1.31 | left out by the new one | c1:g05 | leans small_set:. | 10.9 | 26.5 | . |
| chain0074 | 0.95 | placed only by the new one | . | c7:g15 | 19.3 | 26.2 | . |
| chain0076 | 0.88 | placed only by the new one | . | c7:both | 53.7 | . | . |
| chain0079 | 0.83 | placed only by the new one | . | c7:both | 46.9 | . | . |
| chain0080 | 0.80 | left out by the new one | c6:g08 | leans c0:g01 | 0.2 | 22.3 | . |
| chain0084 | 0.71 | placed only by the new one | . | c6:g08 | 8.8 | 7.8 | . |
| chain0085 | 0.69 | placed only by the new one | . | c3:both | 50.6 | . | . |
| chain0088 | 0.56 | placed only by the new one | . | c7:g15 | 34.7 | 9.1 | . |
| chain0090 | 0.54 | placed only by the new one | . | c7:g15 | 7.4 | 9.4 | . |
| chain0091 | 0.54 | placed only by the new one | . | c3:g12 | 40.0 | 12.0 | . |
| chain0093 | 0.51 | placed only by the new one | . | c3:g12 | 44.1 | 3.8 | . |
| chain0095 | 0.50 | placed only by the new one | . | c7:g15 | 3.4 | 7.5 | . |
| chain0096 | 0.49 | placed only by the new one | . | c7:both | 41.8 | . | . |
| chain0101 | 0.47 | placed only by the new one | . | c7:g17 | 11.8 | 24.0 | . |
| chain0104 | 0.46 | placed only by the new one | . | c2:both | 3.3 | . | . |
| chain0110 | 0.39 | placed only by the new one | . | c3:g03 | 7.7 | 17.0 | . |
| chain0117 | 0.37 | placed only by the new one | . | c2:g04 | 15.8 | 8.3 | . |
| chain0119 | 0.36 | placed only by the new one | . | c6:g08 | 7.8 | 6.7 | . |
| chain0121 | 0.36 | placed only by the new one | . | c7:g17 | 7.2 | 17.0 | . |
| chain0123 | 0.34 | placed only by the new one | . | c7:g17 | 4.5 | 8.1 | . |
| chain0126 | 0.33 | placed only by the new one | . | c7:g17 | 3.5 | 7.0 | . |
| chain0128 | 0.32 | placed only by the new one | . | c7:g17 | 10.2 | 4.6 | . |
| chain0138 | 0.28 | left out by the new one | c9:g16 | leans c7:g17 | 0.6 | 0.6 | . |
| chain0142 | 0.28 | left out by the new one | c9:g16 | leans c5:g13 | 0.1 | 0.6 | . |
| chain0149 | 0.26 | placed only by the new one | . | c7:g15 | 22.3 | 11.2 | . |
| chain0152 | 0.26 | placed only by the new one | . | c7:g17 | 3.5 | 7.6 | . |
| chain0157 | 0.25 | placed only by the new one | . | c7:g17 | 6.3 | 14.0 | . |
| chain0158 | 0.25 | placed only by the new one | . | c6:g08 | 3.5 | 7.0 | . |
| chain0161 | 0.24 | placed only by the new one | . | c7:g17 | 15.2 | 5.4 | . |
| chain0165 | 0.24 | placed only by the new one | . | c7:g17 | 7.6 | 3.0 | . |
| chain0169 | 0.23 | placed only by the new one | . | c1:g02 | 3.5 | 7.0 | . |

### Chains placed otherwise than in hic_group.py

116 chains: other chromosome 66.8 Mb, placed only by the new one 39.8 Mb, other haplotype 18.8 Mb, left out by the new one 9.8 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.61 | other haplotype | c1:g03 | c0:g01 | 23.3 | 35.4 | . |
| chain0012 | 14.66 | other chromosome | c0:g01 | c6:g09 | 77.0 | 119.7 | . |
| chain0016 | 12.42 | other chromosome | c0:g02 | c7:g15 | 91.3 | 117.2 | . |
| chain0021 | 9.47 | other chromosome | c0:g01 | c6:g09 | 53.9 | 85.0 | . |
| chain0022 | 8.54 | other chromosome | c7:g18 | c0:g05 | 36.7 | 70.3 | . |
| chain0025 | 7.48 | placed only by the new one | . | c6:g08 | 21.9 | 7.8 | . |
| chain0038 | 5.34 | other chromosome | c0:g02 | c7:g15 | 39.2 | 51.1 | . |
| chain0043 | 4.40 | other chromosome | c0:g02 | c7:g15 | 11.5 | 6.2 | . |
| chain0045 | 3.75 | other chromosome | c0:g01 | c6:g09 | 31.2 | 31.1 | . |
| chain0048 | 3.49 | left out by the new one | c0:g01 | leans c6:g09 | 1.4 | 8.7 | . |
| chain0049 | 3.45 | left out by the new one | c0:g02 | leans small_set:. | 22.1 | 52.0 | . |
| chain0050 | 3.42 | other chromosome | c0:g02 | c2:g10 | 64.3 | 53.3 | . |
| chain0053 | 3.04 | placed only by the new one | . | c3:g12 | 3.9 | 5.4 | . |
| chain0054 | 3.01 | placed only by the new one | . | c6:g09 | 14.5 | 6.2 | . |
| chain0056 | 2.49 | placed only by the new one | . | c6:g09 | 11.6 | 5.1 | . |
| chain0066 | 1.81 | other chromosome | c0:g02 | c2:g10 | 34.0 | 49.4 | . |
| chain0068 | 1.68 | placed only by the new one | . | c1:g06 | 8.6 | 11.3 | . |
| chain0069 | 1.55 | other chromosome | c0:g02 | c2:g10 | 37.3 | 49.9 | . |
| chain0070 | 1.31 | left out by the new one | c1:g05 | leans small_set:. | 10.9 | 26.5 | . |
| chain0073 | 0.97 | other chromosome | c5:g04 | c2:g04 | 12.7 | 13.5 | . |
| chain0074 | 0.95 | placed only by the new one | . | c7:g15 | 19.3 | 26.2 | . |
| chain0076 | 0.88 | placed only by the new one | . | c7:both | 53.7 | . | . |
| chain0079 | 0.83 | placed only by the new one | . | c7:both | 46.9 | . | . |
| chain0080 | 0.80 | left out by the new one | c1:g05 | leans c0:g01 | 0.2 | 22.3 | . |
| chain0084 | 0.71 | placed only by the new one | . | c6:g08 | 8.8 | 7.8 | . |
| chain0085 | 0.69 | placed only by the new one | . | c3:both | 50.6 | . | . |
| chain0088 | 0.56 | placed only by the new one | . | c7:g15 | 34.7 | 9.1 | . |
| chain0090 | 0.54 | placed only by the new one | . | c7:g15 | 7.4 | 9.4 | . |
| chain0091 | 0.54 | placed only by the new one | . | c3:g12 | 40.0 | 12.0 | . |
| chain0093 | 0.51 | placed only by the new one | . | c3:g12 | 44.1 | 3.8 | . |
| chain0094 | 0.51 | other chromosome | c0:g02 | c6:g08 | 31.2 | 28.7 | . |
| chain0095 | 0.50 | placed only by the new one | . | c7:g15 | 3.4 | 7.5 | . |
| chain0096 | 0.49 | placed only by the new one | . | c7:both | 41.8 | . | . |
| chain0101 | 0.47 | placed only by the new one | . | c7:g17 | 11.8 | 24.0 | . |
| chain0104 | 0.46 | placed only by the new one | . | c2:both | 3.3 | . | . |
| chain0110 | 0.39 | placed only by the new one | . | c3:g03 | 7.7 | 17.0 | . |
| chain0116 | 0.37 | placed only by the new one | . | c4:g07 | 15.9 | 24.1 | . |
| chain0117 | 0.37 | placed only by the new one | . | c2:g04 | 15.8 | 8.3 | . |
| chain0119 | 0.36 | placed only by the new one | . | c6:g08 | 7.8 | 6.7 | . |
| chain0121 | 0.36 | placed only by the new one | . | c7:g17 | 7.2 | 17.0 | . |

