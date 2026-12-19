# Count-based grouping and ordering against the build, 17Q015

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 1 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 10 | 18 | 36.7 | 184.2 | 4.0 | 37.6 | 31.7 |
| after edits | 9 | 18 | 35.3 | 216.2 | 4.0 | 5.6 | 6.5 |
| group_joint.py | 9 | 18 | 64.8 | 207.3 | 1.1 | 1.2 | 3.2 |

Warnings of group_joint.py:

- WARNING (D06): c1: which haplotype 13.1 Mb belongs to is not known: turning it over together would lose only 2.9 (chain0026, chain0027)
- WARNING (D06): c5: which haplotype 2.3 Mb belongs to is not known: turning it over together would lose only 1.9 (chain0091, chain0127, chain0129, chain0144, chain0154, chain0100b)
- WARNING (D06): c6: which haplotype 1.1 Mb belongs to is not known: turning it over together would lose only 0.6 (chain0095, chain0124, chain0166, chain0173)
- WARNING (D06): 26 chains, 3.8 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/17Q015/diag/count_model/round3/17Q015_trial4/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0093 0.4 Mb, chain0098 0.4 Mb, chain0170 0.2 Mb, chain0174 0.2 Mb, chain0180 0.2 Mb, chain0196 0.2 Mb, chain0201 0.2 Mb, chain0202 0.2 Mb

### Chains placed otherwise than in after edits

139 chains: left out by the new one 38.2 Mb, placed only by the new one 8.7 Mb, other haplotype 3.0 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0035 | 3.77 | left out by the new one | c2:g04 | leans c3:g08 | 12.7 | 2.8 | . |
| chain0040 | 2.93 | left out by the new one | c7:g14 | leans c6:g13 | 17.9 | 2.1 | . |
| chain0041 | 2.90 | left out by the new one | c4:g12 | leans c5:g16 | 58.6 | 0.8 | C.murc_hap1_02 |
| chain0042 | 2.85 | left out by the new one | c2:g04 | leans c3:g08 | 14.8 | 2.0 | . |
| chain0052 | 1.70 | left out by the new one | c3:g06 | leans c4:g06 | -1.0 | 1.8 | C.murc_hap1_08 |
| chain0053 | 1.68 | left out by the new one | c6:g08 | leans c2:g09 | 4.6 | 2.1 | . |
| chain0054 | 1.49 | left out by the new one | c6:g05 | leans c2:g04 | 9.2 | 2.1 | . |
| chain0055 | 1.43 | left out by the new one | c3:g06 | leans c4:g06 | 6.6 | 2.5 | . |
| chain0058 | 1.31 | left out by the new one | c3:g06 | leans c4:g06 | 6.5 | 1.3 | . |
| chain0059 | 1.20 | left out by the new one | c3:g11 | leans c4:g06 | 9.0 | 1.2 | . |
| chain0064 | 0.93 | left out by the new one | c8:g15 | leans c8:g18 | 12.8 | 2.9 | C.murc_hap1_09 |
| chain0067 | 0.83 | left out by the new one | c3:g11 | leans c4:g11 | 14.8 | 1.0 | C.murc_hap1_08 |
| chain0069 | 0.80 | left out by the new one | c6:g05 | leans c2:g04 | 7.6 | 1.9 | C.murc_hap1_09 |
| chain0072 | 0.74 | left out by the new one | c6:g08 | leans c2:g09 | 5.8 | 2.5 | . |
| chain0073 | 0.69 | placed only by the new one | . | c3:g08 | 3.3 | 3.0 | . |
| chain0074 | 0.68 | left out by the new one | c2:g04 | leans c3:g08 | 12.2 | 1.7 | . |
| chain0075 | 0.65 | left out by the new one | c2:g10 | leans c3:g07 | 12.3 | 3.0 | . |
| chain0080 | 0.56 | left out by the new one | c6:g08 | leans c2:g09 | 6.0 | 1.0 | . |
| chain0084 | 0.48 | placed only by the new one | . | c4:g06 | 6.8 | 4.9 | . |
| chain0085 | 0.48 | left out by the new one | c6:g08 | leans c2:g09 | 7.1 | 2.7 | C.murc_hap1_09 |
| chain0090 | 0.43 | left out by the new one | c4:g12 | leans c5:g10 | 25.3 | 0.0 | C.murc_hap1_02 |
| chain0092 | 0.43 | other haplotype | c4:g12 | c5:g10 | 4.2 | 8.2 | C.murc_hap1_02 |
| chain0093 | 0.42 | left out by the new one | c4:g16 | leans c5:g10 | 3.5 | 7.0 | C.murc_hap1_02 |
| chain0094 | 0.42 | left out by the new one | c5:g09 | leans c4:g11 | 0.1 | 0.9 | C.murc_hap1_03 |
| chain0095 | 0.42 | placed only by the new one | . | c6:g13 | 79.9 | 11.4 | C.murc_hap1_07 |
| chain0098 | 0.38 | left out by the new one | c1:g01 | leans c7:g12 | 5.1 | 6.9 | C.murc_hap1_01 |
| chain0102 | 0.35 | placed only by the new one | . | c2:g04 | 5.0 | 8.8 | C.murc_hap1_09 |
| chain0106 | 0.34 | placed only by the new one | . | c6:g13 | 3.5 | 7.0 | C.murc_hap1_07 |
| chain0107 | 0.34 | other haplotype | c4:g12 | c5:g10 | 5.0 | 8.0 | C.murc_hap1_02 |
| chain0110 | 0.32 | other haplotype | c8:g15 | c8:g17 | 30.4 | 8.4 | C.murc_hap1_06 |
| chain0111 | 0.32 | left out by the new one | c4:g12 | leans c5:g10 | 1.8 | 7.0 | C.murc_hap1_02 |
| chain0117 | 0.30 | left out by the new one | c7:g18 | leans c6:g15 | 16.6 | 2.9 | C.murc_hap1_07 |
| chain0119 | 0.29 | placed only by the new one | . | c2:g09 | 15.0 | 8.8 | C.murc_hap1_09 |
| chain0120 | 0.29 | left out by the new one | c3:g06 | leans c4:g06 | 69.0 | 0.0 | C.murc_hap1_04 |
| chain0122 | 0.28 | left out by the new one | c4:g16 | leans c5:g10 | 1.8 | 7.0 | C.murc_hap1_02 |
| chain0124 | 0.28 | placed only by the new one | . | c6:g13 | 89.8 | 9.8 | C.murc_hap1_07 |
| chain0128 | 0.26 | left out by the new one | c4:g16 | leans c8:g18 | 1.0 | 0.0 | C.murc_hap1_02 |
| chain0132 | 0.26 | other haplotype | c4:g12 | c5:g10 | 8.4 | 7.0 | C.murc_hap1_02 |
| chain0133 | 0.25 | placed only by the new one | . | c1:g03 | 6.0 | 7.9 | C.murc_hap1_03 |
| chain0134 | 0.25 | left out by the new one | c4:g16 | leans c5:g10 | 1.7 | 7.0 | C.murc_hap1_02 |

### Chains placed otherwise than in hic_group.py

150 chains: left out by the new one 37.9 Mb, other chromosome 25.2 Mb, other haplotype 13.0 Mb, placed only by the new one 9.8 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0008 | 25.19 | other chromosome | c1:g01 | c8:g17 | 79.9 | 111.4 | C.murc_hap1_06 |
| chain0031 | 4.66 | other haplotype | c7:g14 | c6:g13 | 105.8 | 60.6 | C.murc_hap1_07 |
| chain0035 | 3.77 | left out by the new one | c2:g04 | leans c3:g08 | 12.7 | 2.8 | . |
| chain0039 | 3.17 | other haplotype | c7:g14 | c6:g13 | 84.4 | 44.0 | C.murc_hap1_07 |
| chain0040 | 2.93 | left out by the new one | c7:g14 | leans c6:g13 | 17.9 | 2.1 | . |
| chain0041 | 2.90 | left out by the new one | c4:g12 | leans c5:g16 | 58.6 | 0.8 | C.murc_hap1_02 |
| chain0042 | 2.85 | left out by the new one | c2:g04 | leans c3:g08 | 14.8 | 2.0 | . |
| chain0048 | 1.81 | other haplotype | c7:g14 | c6:g13 | 91.9 | 27.3 | C.murc_hap1_07 |
| chain0052 | 1.70 | left out by the new one | c3:g06 | leans c4:g06 | -1.0 | 1.8 | C.murc_hap1_08 |
| chain0053 | 1.68 | left out by the new one | c6:g08 | leans c2:g09 | 4.6 | 2.1 | . |
| chain0054 | 1.49 | left out by the new one | c6:g05 | leans c2:g04 | 9.2 | 2.1 | . |
| chain0055 | 1.43 | left out by the new one | c3:g06 | leans c4:g06 | 6.6 | 2.5 | . |
| chain0058 | 1.31 | left out by the new one | c3:g06 | leans c4:g06 | 6.5 | 1.3 | . |
| chain0059 | 1.20 | left out by the new one | c3:g11 | leans c4:g06 | 9.0 | 1.2 | . |
| chain0064 | 0.93 | left out by the new one | c8:g15 | leans c8:g18 | 12.8 | 2.9 | C.murc_hap1_09 |
| chain0067 | 0.83 | left out by the new one | c3:g11 | leans c4:g11 | 14.8 | 1.0 | C.murc_hap1_08 |
| chain0069 | 0.80 | left out by the new one | c6:g05 | leans c2:g04 | 7.6 | 1.9 | C.murc_hap1_09 |
| chain0072 | 0.74 | left out by the new one | c6:g08 | leans c2:g09 | 5.8 | 2.5 | . |
| chain0073 | 0.69 | placed only by the new one | . | c3:g08 | 3.3 | 3.0 | . |
| chain0074 | 0.68 | left out by the new one | c2:g04 | leans c3:g08 | 12.2 | 1.7 | . |
| chain0075 | 0.65 | left out by the new one | c2:g10 | leans c3:g07 | 12.3 | 3.0 | . |
| chain0080 | 0.56 | left out by the new one | c6:g08 | leans c2:g09 | 6.0 | 1.0 | . |
| chain0084 | 0.48 | placed only by the new one | . | c4:g06 | 6.8 | 4.9 | . |
| chain0085 | 0.48 | left out by the new one | c6:g08 | leans c2:g09 | 7.1 | 2.7 | C.murc_hap1_09 |
| chain0090 | 0.43 | left out by the new one | c4:g12 | leans c5:g10 | 25.3 | 0.0 | C.murc_hap1_02 |
| chain0092 | 0.43 | other haplotype | c4:g12 | c5:g10 | 4.2 | 8.2 | C.murc_hap1_02 |
| chain0093 | 0.42 | left out by the new one | c4:g16 | leans c5:g10 | 3.5 | 7.0 | C.murc_hap1_02 |
| chain0094 | 0.42 | left out by the new one | c5:g09 | leans c4:g11 | 0.1 | 0.9 | C.murc_hap1_03 |
| chain0095 | 0.42 | placed only by the new one | . | c6:g13 | 79.9 | 11.4 | C.murc_hap1_07 |
| chain0098 | 0.38 | left out by the new one | c1:g01 | leans c7:g12 | 5.1 | 6.9 | C.murc_hap1_01 |
| chain0102 | 0.35 | placed only by the new one | . | c2:g04 | 5.0 | 8.8 | C.murc_hap1_09 |
| chain0106 | 0.34 | placed only by the new one | . | c6:g13 | 3.5 | 7.0 | C.murc_hap1_07 |
| chain0107 | 0.34 | other haplotype | c4:g12 | c5:g10 | 5.0 | 8.0 | C.murc_hap1_02 |
| chain0110 | 0.32 | other haplotype | c8:g15 | c8:g17 | 30.4 | 8.4 | C.murc_hap1_06 |
| chain0111 | 0.32 | left out by the new one | c4:g12 | leans c5:g10 | 1.8 | 7.0 | C.murc_hap1_02 |
| chain0117 | 0.30 | left out by the new one | c7:g18 | leans c6:g15 | 16.6 | 2.9 | C.murc_hap1_07 |
| chain0119 | 0.29 | placed only by the new one | . | c2:g09 | 15.0 | 8.8 | C.murc_hap1_09 |
| chain0120 | 0.29 | left out by the new one | c3:g06 | leans c4:g06 | 69.0 | 0.0 | C.murc_hap1_04 |
| chain0122 | 0.28 | left out by the new one | c4:g16 | leans c5:g10 | 1.8 | 7.0 | C.murc_hap1_02 |
| chain0124 | 0.28 | placed only by the new one | . | c6:g13 | 89.8 | 9.8 | C.murc_hap1_07 |

## Ordering

order_count.py took 8 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 195 | 130 | 27 | -3,116 | 147 of 157 |
| after edits | 195 | 130 | 27 | -325 | 151 of 157 |
| order_count.py | 195 | 130 | 27 | 0 | 152 of 157 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): uncertain 23, telomere_against_hic 2, link_against_hic 2, pile_up 2, few_pairs 1, link_left_out 1. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

13 of 177.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g04 | chain0017-\|chain0035- | 0.2 | 0 of 0.8 | 0 | chain0017:C.murc_hap1_08:24.2 |
| g04 | chain0035+\|chain0074+ | 0.2 | 0 of 0.5 | 0 |  |
| g05 | chain0011+\|chain0057+ | 6.5 | 0 of 0.3 | 299 | chain0011:C.murc_hap1_09:24.3 chain0057:C.murc_hap1_09:0.0 |
| g05 | chain0011-\|chain0054+ | 0.6 | 2 of 11.2 | 299 | chain0011:C.murc_hap1_09:24.3 |
| g05 | chain0021-\|chain0069- | 0.0 | 0 of 0.2 | 299 | chain0021:C.murc_hap1_09:8.5 chain0069:C.murc_hap1_09:32.3 |
| g05 | chain0054-\|chain0069+ | 0.0 | 0 of 0.3 | 299 | chain0069:C.murc_hap1_09:32.3 |
| g06 | chain0010+\|chain0058+ | 0.1 | 0 of 0.8 | 1 | chain0010:C.murc_hap1_04:11.8 |
| g06 | chain0052+\|chain0058- | 0.1 | 1 of 0.7 | 1 | chain0052:C.murc_hap1_08:31.4 |
| g07 | chain0109-\|chain0189+ | 7.1 | 85 of 65.5 | 14 | chain0109:C.murc_hap1_03:0.2 chain0189:C.murc_hap1_03:0.5 |
| g07 | chain0189-\|chain0198+ | link | . | 14 | chain0189:C.murc_hap1_03:0.5 chain0198:C.murc_hap1_03:0.7 |
| g08 | chain0037-\|chain0080+ | 0.1 | 0 of 6.7 | 10 | chain0037:C.murc_hap1_09:1.5 |
| g08 | chain0072+\|chain0085- | 0.1 | 0 of 0.4 | 10 | chain0085:C.murc_hap1_09:31.2 |
| g08 | chain0080-\|chain0208+ | 0.1 | 0 of 1.5 | 10 | chain0208:C.murc_hap1_09:3.6 |

### Junctions of order_count.py that are not in hic_order.py

18 of 177.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g04 | chain0017-\|chain0035- | 0.2 | 0 of 0.8 | 0 | chain0017:C.murc_hap1_08:24.2 |
| g04 | chain0035+\|chain0074+ | 0.2 | 0 of 0.5 | 0 |  |
| g05 | chain0011+\|chain0057+ | 6.5 | 0 of 0.3 | 299 | chain0011:C.murc_hap1_09:24.3 chain0057:C.murc_hap1_09:0.0 |
| g05 | chain0011-\|chain0054+ | 0.6 | 2 of 11.2 | 299 | chain0011:C.murc_hap1_09:24.3 |
| g05 | chain0021-\|chain0069- | 0.0 | 0 of 0.2 | 299 | chain0021:C.murc_hap1_09:8.5 chain0069:C.murc_hap1_09:32.3 |
| g05 | chain0054-\|chain0069+ | 0.0 | 0 of 0.3 | 299 | chain0069:C.murc_hap1_09:32.3 |
| g06 | chain0010+\|chain0058+ | 0.1 | 0 of 0.8 | 1 | chain0010:C.murc_hap1_04:11.8 |
| g06 | chain0052+\|chain0058- | 0.1 | 1 of 0.7 | 1 | chain0052:C.murc_hap1_08:31.4 |
| g07 | chain0109-\|chain0189+ | 7.1 | 85 of 65.5 | 14 | chain0109:C.murc_hap1_03:0.2 chain0189:C.murc_hap1_03:0.5 |
| g07 | chain0189-\|chain0198+ | link | . | 14 | chain0189:C.murc_hap1_03:0.5 chain0198:C.murc_hap1_03:0.7 |
| g08 | chain0037-\|chain0080+ | 0.1 | 0 of 6.7 | 10 | chain0037:C.murc_hap1_09:1.5 |
| g08 | chain0072+\|chain0085- | 0.1 | 0 of 0.4 | 10 | chain0085:C.murc_hap1_09:31.2 |
| g08 | chain0080-\|chain0208+ | 0.1 | 0 of 1.5 | 10 | chain0208:C.murc_hap1_09:3.6 |
| g12 | chain0118+\|chain0202- | 188.2 | 20 of 27.8 | 1,300 | chain0118:C.murc_hap1_02:7.4 chain0202:C.murc_hap1_02:7.0 |
| g12 | chain0185-\|chain0260- | 188.2 | 3 of 4.5 | 1,300 | chain0185:C.murc_hap1_02:5.0 chain0260:C.murc_hap1_02:4.4 |
| g16 | chain0093-\|chain0171+ | 4.1 | 159 of 175.1 | 1,491 | chain0093:C.murc_hap1_02:7.9 chain0171:C.murc_hap1_02:8.3 |
| g16 | chain0122+\|chain0168+ | 17.8 | 28 of 21.3 | 1,491 | chain0122:C.murc_hap1_02:3.4 chain0168:C.murc_hap1_02:3.6 |
| g16 | chain0241+\|chain0250- | 0.2 | 2 of 2.5 | 1,491 | chain0241:C.murc_hap1_02:2.1 chain0250:C.murc_hap1_02:1.8 |

