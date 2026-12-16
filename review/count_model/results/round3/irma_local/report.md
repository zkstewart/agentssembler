# Count-based grouping and ordering against the build, irma

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 0 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 89.8 | 156.6 | 0.8 | 36.2 | . |
| after edits | 9 | 18 | 91.2 | 189.7 | 0.8 | 0.9 | . |
| group_joint.py | 9 | 18 | 47.0 | 197.5 | 1.1 | 2.1 | . |

Warnings of group_joint.py:

- WARNING (D05): two sets of 63.2 and 14.3 Mb were joined (c1) because there were more sets than chromosomes: their Hi-C is 1.12 x background, only 4.7 standard errors above it
- WARNING (D05): c1: a part of 14.3 Mb is held to the rest by a score of only -15: it may be another chromosome's (chain0029, chain0039, chain0062, chain0097, chain0142, chain0175)
- WARNING (D06): c8: which haplotype 1.2 Mb belongs to is not known: turning it over together would lose only 1.4 (chain0112, chain0138, chain0155, chain0172, chain0185)
- WARNING (D06): 29 chains, 3.0 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/irma/diag/count_model/round3/irma_local/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0150 0.2 Mb, chain0178 0.2 Mb, chain0195 0.2 Mb, chain0212 0.2 Mb, chain0218 0.2 Mb, chain0259 0.1 Mb, chain0261 0.1 Mb, chain8009 0.1 Mb

### Chains placed otherwise than in after edits

140 chains: placed only by the new one 48.3 Mb, other haplotype 10.8 Mb, left out by the new one 4.0 Mb, other chromosome 0.2 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0025 | 7.18 | placed only by the new one | . | c5:g07 | 16.7 | 7.0 | . |
| chain0029 | 6.75 | placed only by the new one | . | c1:g06 | 45.3 | 81.1 | . |
| chain0035 | 5.89 | other haplotype | c3:g08 | c1:g05 | 96.1 | 53.0 | . |
| chain0039 | 4.82 | placed only by the new one | . | c1:g05 | 23.5 | 61.6 | . |
| chain0040 | 4.79 | other haplotype | c3:g07 | c1:g06 | 108.1 | 49.3 | . |
| chain0049 | 2.97 | placed only by the new one | . | c5:g09 | 12.0 | 5.3 | . |
| chain0058 | 1.83 | placed only by the new one | . | c3:g08 | 3.5 | 3.8 | . |
| chain0060 | 1.69 | placed only by the new one | . | c3:g08 | 6.1 | 3.0 | . |
| chain0063 | 1.56 | placed only by the new one | . | c5:g09 | 9.0 | 4.2 | . |
| chain0066 | 1.43 | placed only by the new one | . | c2:g10 | 10.2 | 3.8 | . |
| chain0070 | 1.16 | placed only by the new one | . | c6:g12 | 5.6 | 5.0 | . |
| chain0073 | 0.99 | placed only by the new one | . | c8:g18 | 59.3 | 24.9 | . |
| chain0081 | 0.78 | placed only by the new one | . | c8:g15 | 30.8 | 33.9 | . |
| chain0082 | 0.76 | placed only by the new one | . | c5:g09 | 8.6 | 4.5 | . |
| chain0085 | 0.64 | placed only by the new one | . | c8:both | 61.7 | . | . |
| chain0087 | 0.57 | placed only by the new one | . | c8:g18 | 6.0 | 7.0 | . |
| chain0092 | 0.50 | placed only by the new one | . | c8:both | 61.6 | . | . |
| chain0096 | 0.45 | placed only by the new one | . | c6:g12 | 49.9 | 7.3 | . |
| chain0098 | 0.44 | placed only by the new one | . | c8:both | 52.4 | . | . |
| chain0106 | 0.37 | placed only by the new one | . | c6:g12 | 11.1 | 24.0 | . |
| chain0108 | 0.36 | placed only by the new one | . | c8:g15 | 6.0 | 7.0 | . |
| chain0113 | 0.34 | placed only by the new one | . | c8:g15 | 13.0 | 4.2 | . |
| chain0093 | 0.33 | placed only by the new one | . | c8:g18 | 28.3 | 18.5 | . |
| chain0120 | 0.32 | placed only by the new one | . | c8:g15 | 47.9 | 5.5 | . |
| chain0123 | 0.32 | placed only by the new one | . | c8:both | 8.4 | . | . |
| chain0128 | 0.30 | placed only by the new one | . | c8:g15 | 18.4 | 35.7 | . |
| chain0129 | 0.30 | left out by the new one | c3:both | leans c1:g06 | 48.3 | 1.1 | . |
| chain0132 | 0.29 | placed only by the new one | . | c1:g05 | 11.0 | 24.0 | . |
| chain0134 | 0.27 | left out by the new one | c2:g05 | leans c6:g12 | 57.3 | 2.8 | . |
| chain0140 | 0.26 | placed only by the new one | . | c8:g15 | 4.4 | 7.7 | . |
| chain0142 | 0.26 | placed only by the new one | . | c1:g06 | 3.1 | 8.0 | . |
| chain0145 | 0.25 | placed only by the new one | . | c0:g01 | 6.2 | 14.0 | . |
| chain0146 | 0.25 | placed only by the new one | . | c8:g18 | 10.6 | 3.0 | . |
| chain0149 | 0.24 | placed only by the new one | . | c8:g15 | 9.0 | 4.5 | . |
| chain0152 | 0.24 | placed only by the new one | . | c8:g18 | 3.5 | 7.0 | . |
| chain0154 | 0.23 | placed only by the new one | . | c8:both | 15.2 | . | . |
| chain0160 | 0.22 | placed only by the new one | . | c8:g15 | 3.5 | 7.5 | . |
| chain0162 | 0.22 | placed only by the new one | . | c8:g18 | 6.2 | 14.0 | . |
| chain0163 | 0.22 | left out by the new one | c0:g02 | leans c5:g09 | 0.0 | 0.5 | . |
| chain0166 | 0.22 | placed only by the new one | . | c8:g18 | 15.1 | 7.4 | . |

### Chains placed otherwise than in hic_group.py

145 chains: placed only by the new one 43.6 Mb, other chromosome 42.5 Mb, other haplotype 41.0 Mb, left out by the new one 0.8 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0011 | 17.17 | other haplotype | c1:g01 | c5:g09 | 86.9 | 156.7 | . |
| chain0012 | 16.87 | other chromosome | c1:g01 | c4:g11 | 43.8 | 92.6 | . |
| chain0016 | 13.46 | other chromosome | c1:g01 | c4:g11 | 55.7 | 109.0 | . |
| chain0021 | 8.34 | other haplotype | c1:g01 | c5:g09 | 39.5 | 68.4 | . |
| chain0025 | 7.18 | placed only by the new one | . | c5:g07 | 16.7 | 7.0 | . |
| chain0029 | 6.75 | other chromosome | c2:g05 | c1:g06 | 45.3 | 81.1 | . |
| chain0035 | 5.89 | other haplotype | c3:g08 | c1:g05 | 96.1 | 53.0 | . |
| chain0039 | 4.82 | other chromosome | c1:g01 | c1:g05 | 23.5 | 61.6 | . |
| chain0040 | 4.79 | other haplotype | c3:g07 | c1:g06 | 108.1 | 49.3 | . |
| chain0041 | 4.68 | other haplotype | c1:g01 | c5:g09 | 38.1 | 71.3 | . |
| chain0049 | 2.97 | placed only by the new one | . | c5:g09 | 12.0 | 5.3 | . |
| chain0058 | 1.83 | placed only by the new one | . | c3:g08 | 3.5 | 3.8 | . |
| chain0060 | 1.69 | placed only by the new one | . | c3:g08 | 6.1 | 3.0 | . |
| chain0063 | 1.56 | placed only by the new one | . | c5:g09 | 9.0 | 4.2 | . |
| chain0066 | 1.43 | placed only by the new one | . | c2:g10 | 10.2 | 3.8 | . |
| chain0070 | 1.16 | placed only by the new one | . | c6:g12 | 5.6 | 5.0 | . |
| chain0073 | 0.99 | placed only by the new one | . | c8:g18 | 59.3 | 24.9 | . |
| chain0075 | 0.91 | placed only by the new one | . | c0:g01 | 31.7 | 50.0 | . |
| chain0080 | 0.79 | placed only by the new one | . | c0:g02 | 22.9 | 32.7 | . |
| chain0081 | 0.78 | placed only by the new one | . | c8:g15 | 30.8 | 33.9 | . |
| chain0082 | 0.76 | placed only by the new one | . | c5:g09 | 8.6 | 4.5 | . |
| chain0083 | 0.74 | placed only by the new one | . | c8:both | 40.5 | . | . |
| chain0084 | 0.72 | placed only by the new one | . | c0:g02 | 30.6 | 50.3 | . |
| chain0085 | 0.64 | placed only by the new one | . | c8:both | 61.7 | . | . |
| chain0086 | 0.61 | placed only by the new one | . | c0:g01 | 23.9 | 36.4 | . |
| chain0087 | 0.57 | placed only by the new one | . | c8:g18 | 6.0 | 7.0 | . |
| chain0089 | 0.56 | placed only by the new one | . | c8:both | 26.5 | . | . |
| chain0092 | 0.50 | placed only by the new one | . | c8:both | 61.6 | . | . |
| chain0096 | 0.45 | placed only by the new one | . | c6:g12 | 49.9 | 7.3 | . |
| chain0098 | 0.44 | placed only by the new one | . | c8:both | 52.4 | . | . |
| chain0100 | 0.43 | placed only by the new one | . | c6:both | 63.6 | . | . |
| chain0104 | 0.41 | placed only by the new one | . | c8:both | 34.2 | . | . |
| chain0106 | 0.37 | placed only by the new one | . | c6:g12 | 11.1 | 24.0 | . |
| chain0108 | 0.36 | placed only by the new one | . | c8:g15 | 6.0 | 7.0 | . |
| chain0111 | 0.36 | other chromosome | c1:g10 | c4:g13 | 7.1 | 13.8 | . |
| chain0113 | 0.34 | placed only by the new one | . | c8:g15 | 13.0 | 4.2 | . |
| chain0093 | 0.33 | placed only by the new one | . | c8:g18 | 28.3 | 18.5 | . |
| chain0120 | 0.32 | placed only by the new one | . | c8:g15 | 47.9 | 5.5 | . |
| chain0123 | 0.32 | placed only by the new one | . | c8:both | 8.4 | . | . |
| chain0128 | 0.30 | placed only by the new one | . | c8:g15 | 18.4 | 35.7 | . |

