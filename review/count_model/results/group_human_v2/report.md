# Count-based grouping and ordering against the build, HG002

agentssembler 0.3.33, commit ecb2ca040433; 23 chromosomes, ploidy 2

## Grouping

group_joint.py took 225 s. Expected: 23 sets, 46 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 25 | 46 | 533.6 | 2246.0 | 55.1 | 279.6 | . |
| after edits | 23 | 46 | 542.3 | 2381.3 | 49.6 | 131.4 | . |
| group_joint.py | 1 | 2 | 269.7 | 228.2 | 2621.4 | 0.0 | . |

Warnings of group_joint.py:

- WARNING (D05): c0's haplotypes differ in size, 5851.1 and 344.8 Mb with shared chains: a chain on the wrong one, or a large haplotype-specific region
- WARNING (D05): 1 chromosome sets for 23 chromosomes: a set holds two chromosomes, or a chromosome has too little Hi-C to form one
- WARNING (D05): 7 chains of 500 kb or more unassigned, 5.7 Mb; 7 of them have a set but no clear haplotype (GENOMES/human_v2/diag/count_model/group/groups.margins.tsv, leans_to): chain001015 1.4 Mb, chain002059 0.9 Mb, chain002524 0.8 Mb, chain002577 0.7 Mb, chain002683 0.7 Mb, chain003225 0.6 Mb, chain003674 0.5 Mb

### Chains placed otherwise than in after edits

3859 chains: placed only by the new one 352.8 Mb, left out by the new one 80.3 Mb, other haplotype 72.6 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain000006 | 17.81 | placed only by the new one | . | c0:g01 | 2169.8 | 301.9 | . |
| chain000044 | 5.20 | other haplotype | c20:g43 | c0:g02 | 272.0 | 13.0 | . |
| chain000102 | 3.90 | placed only by the new one | . | c0:g01 | 1886.7 | 385.7 | . |
| chain000193 | 2.92 | placed only by the new one | . | c0:g02 | 552.3 | 16.1 | . |
| chain000205 | 2.85 | other haplotype | c20:g43 | c0:g02 | 670.2 | 13.8 | . |
| chain000291 | 2.47 | other haplotype | c12:g29 | c0:g02 | 802.0 | 62.9 | . |
| chain000382 | 2.24 | placed only by the new one | . | c0:g01 | 3397.7 | 533.8 | . |
| chain000406 | 2.18 | placed only by the new one | . | c0:g01 | 3112.4 | 504.7 | . |
| chain000476 | 2.05 | placed only by the new one | . | c0:g02 | 161.0 | 3.8 | . |
| chain000509 | 2.00 | other haplotype | c3:g08 | c0:g02 | 1218.6 | 29.3 | . |
| chain000618 | 1.87 | other haplotype | c3:g08 | c0:g02 | 1043.0 | 12.8 | . |
| chain000750 | 1.68 | left out by the new one | c22:g45 | leans c0:g02 | 144.0 | 0.6 | . |
| chain000891 | 1.53 | other haplotype | c21:g31 | c0:g02 | 201.1 | 6.5 | . |
| chain000939 | 1.49 | placed only by the new one | . | c0:g01 | 48.4 | 12.9 | . |
| chain001015 | 1.43 | left out by the new one | c21:g41 | leans c0:g02 | 172.7 | 0.5 | . |
| chain001066 | 1.39 | other haplotype | c12:g30 | c0:g02 | 598.0 | 108.4 | . |
| chain001265 | 1.27 | other haplotype | c3:g08 | c0:g02 | 785.2 | 38.3 | . |
| chain001371 | 1.20 | other haplotype | c3:g06 | c0:g02 | 936.2 | 53.5 | . |
| chain001468 | 1.17 | placed only by the new one | . | c0:g01 | 1664.2 | 306.8 | . |
| chain001507 | 1.15 | placed only by the new one | . | c0:g01 | 1040.0 | 80.9 | . |
| chain001522 | 1.14 | other haplotype | c18:g44 | c0:g02 | 1193.4 | 25.6 | . |
| chain001532 | 1.13 | placed only by the new one | . | c0:g01 | 23.4 | 3.8 | . |
| chain001547 | 1.13 | placed only by the new one | . | c0:g01 | 1495.6 | 210.1 | . |
| chain001552 | 1.13 | placed only by the new one | . | c0:g01 | 1549.8 | 228.7 | . |
| chain001590 | 1.11 | placed only by the new one | . | c0:g02 | 395.0 | 50.0 | . |
| chain001604 | 1.10 | placed only by the new one | . | c0:g01 | 7096.5 | 818.2 | . |
| chain001621 | 1.09 | placed only by the new one | . | c0:g01 | 1940.8 | 304.4 | . |
| chain001696 | 1.06 | placed only by the new one | . | c0:g01 | 766.7 | 128.2 | . |
| chain001713 | 1.05 | placed only by the new one | . | c0:g01 | 2028.8 | 335.6 | . |
| chain001739 | 1.04 | placed only by the new one | . | c0:g01 | 1732.9 | 292.0 | . |
| chain001757 | 1.03 | placed only by the new one | . | c0:g01 | 71.5 | 10.6 | . |
| chain001775 | 1.02 | placed only by the new one | . | c0:g01 | 899.5 | 94.2 | . |
| chain001852 | 1.00 | placed only by the new one | . | c0:g01 | 1114.5 | 149.8 | . |
| chain001915 | 0.97 | placed only by the new one | . | c0:g01 | 1168.9 | 184.6 | . |
| chain001927 | 0.97 | other haplotype | c8:g21 | c0:g02 | 772.4 | 15.7 | . |
| chain001949 | 0.96 | placed only by the new one | . | c0:g02 | 397.4 | 27.8 | . |
| chain001985 | 0.94 | placed only by the new one | . | c0:g01 | 1399.9 | 213.9 | . |
| chain002034 | 0.93 | other haplotype | c21:g41 | c0:g02 | 273.1 | 74.8 | . |
| chain002059 | 0.92 | left out by the new one | c7:g16 | leans c0:g01 | 912.6 | 2.1 | . |
| chain002150 | 0.89 | placed only by the new one | . | c0:g01 | 409.3 | 75.7 | . |

### Chains placed otherwise than in hic_group.py

3903 chains: placed only by the new one 345.7 Mb, left out by the new one 81.8 Mb, other haplotype 74.0 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain000006 | 17.81 | placed only by the new one | . | c0:g01 | 2169.8 | 301.9 | . |
| chain000044 | 5.20 | other haplotype | c20:g43 | c0:g02 | 272.0 | 13.0 | . |
| chain000193 | 2.92 | placed only by the new one | . | c0:g02 | 552.3 | 16.1 | . |
| chain000205 | 2.85 | other haplotype | c20:g43 | c0:g02 | 670.2 | 13.8 | . |
| chain000291 | 2.47 | other haplotype | c12:g29 | c0:g02 | 802.0 | 62.9 | . |
| chain000476 | 2.05 | placed only by the new one | . | c0:g02 | 161.0 | 3.8 | . |
| chain000509 | 2.00 | other haplotype | c3:g08 | c0:g02 | 1218.6 | 29.3 | . |
| chain000618 | 1.87 | other haplotype | c3:g08 | c0:g02 | 1043.0 | 12.8 | . |
| chain000750 | 1.68 | left out by the new one | c4:g09 | leans c0:g02 | 144.0 | 0.6 | . |
| chain000891 | 1.53 | other haplotype | c4:g09 | c0:g02 | 201.1 | 6.5 | . |
| chain000939 | 1.49 | placed only by the new one | . | c0:g01 | 48.4 | 12.9 | . |
| chain001015 | 1.43 | left out by the new one | c4:g14 | leans c0:g02 | 172.7 | 0.5 | . |
| chain001066 | 1.39 | other haplotype | c12:g30 | c0:g02 | 598.0 | 108.4 | . |
| chain001265 | 1.27 | other haplotype | c3:g08 | c0:g02 | 785.2 | 38.3 | . |
| chain001371 | 1.20 | other haplotype | c3:g06 | c0:g02 | 936.2 | 53.5 | . |
| chain001468 | 1.17 | placed only by the new one | . | c0:g01 | 1664.2 | 306.8 | . |
| chain001507 | 1.15 | placed only by the new one | . | c0:g01 | 1040.0 | 80.9 | . |
| chain001522 | 1.14 | other haplotype | c18:g44 | c0:g02 | 1193.4 | 25.6 | . |
| chain001532 | 1.13 | placed only by the new one | . | c0:g01 | 23.4 | 3.8 | . |
| chain001547 | 1.13 | placed only by the new one | . | c0:g01 | 1495.6 | 210.1 | . |
| chain001552 | 1.13 | placed only by the new one | . | c0:g01 | 1549.8 | 228.7 | . |
| chain001590 | 1.11 | placed only by the new one | . | c0:g02 | 395.0 | 50.0 | . |
| chain001604 | 1.10 | placed only by the new one | . | c0:g01 | 7096.5 | 818.2 | . |
| chain001621 | 1.09 | placed only by the new one | . | c0:g01 | 1940.8 | 304.4 | . |
| chain001696 | 1.06 | placed only by the new one | . | c0:g01 | 766.7 | 128.2 | . |
| chain001713 | 1.05 | placed only by the new one | . | c0:g01 | 2028.8 | 335.6 | . |
| chain001739 | 1.04 | placed only by the new one | . | c0:g01 | 1732.9 | 292.0 | . |
| chain001757 | 1.03 | placed only by the new one | . | c0:g01 | 71.5 | 10.6 | . |
| chain001775 | 1.02 | placed only by the new one | . | c0:g01 | 899.5 | 94.2 | . |
| chain001852 | 1.00 | placed only by the new one | . | c0:g01 | 1114.5 | 149.8 | . |
| chain001915 | 0.97 | placed only by the new one | . | c0:g01 | 1168.9 | 184.6 | . |
| chain001927 | 0.97 | other haplotype | c8:g21 | c0:g02 | 772.4 | 15.7 | . |
| chain001949 | 0.96 | placed only by the new one | . | c0:g02 | 397.4 | 27.8 | . |
| chain001985 | 0.94 | placed only by the new one | . | c0:g01 | 1399.9 | 213.9 | . |
| chain002034 | 0.93 | other haplotype | c4:g14 | c0:g02 | 273.1 | 74.8 | . |
| chain002059 | 0.92 | left out by the new one | c7:g16 | leans c0:g01 | 912.6 | 2.1 | . |
| chain002150 | 0.89 | placed only by the new one | . | c0:g01 | 409.3 | 75.7 | . |
| chain002162 | 0.88 | other haplotype | c14:g28 | c0:g02 | 74.9 | 63.5 | . |
| chain002168 | 0.88 | placed only by the new one | . | c0:g01 | 1188.7 | 94.7 | . |
| chain002223 | 0.87 | other haplotype | c2:g05 | c0:g02 | 949.6 | 11.0 | . |

