# Count-based grouping and ordering against the build, 292

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 4 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 47.3 | 175.3 | 9.1 | 21.5 | 70.6 |
| after edits | 9 | 18 | 42.7 | 178.9 | 9.4 | 20.1 | 68.7 |
| group_joint.py | 9 | 18 | 104.6 | 175.2 | 2.3 | 7.4 | 49.1 |

Warnings of group_joint.py:

- WARNING (D05): c2's haplotypes differ in size, 37.4 and 16.7 Mb with shared chains: a chain on the wrong one, or a large haplotype-specific region
- WARNING (D05): c2: a part of 21.0 Mb is held to the rest by a score of only -37: it may be another chromosome's (chain0036, chain0043, chain0044, chain0046, chain0076, chain0087)
- WARNING (D06): 88 chains, 7.9 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/292/diag/count_model/round3/292_rebuild/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0106 0.4 Mb, chain0179 0.2 Mb, chain0183 0.2 Mb, chain8002 0.2 Mb, chain0249 0.1 Mb, chain8008 0.1 Mb, chain0265 0.1 Mb, chain8010 0.1 Mb
- WARNING (D05): 2 chains of 500 kb or more unassigned, 23.7 Mb; 0 of them have a set but no clear haplotype (GENOMES/292/diag/count_model/round3/292_rebuild/groups.margins.tsv, leans_to): chain0009 18.6 Mb, chain0034 5.1 Mb

### Chains placed otherwise than in after edits

188 chains: left out by the new one 78.0 Mb, placed only by the new one 16.1 Mb, other chromosome 10.5 Mb, other haplotype 5.5 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.62 | left out by the new one | c8:g03 | leans c2:g18 | -6.1 | 36.1 | C.murc_hap1_08 |
| chain0018 | 9.70 | left out by the new one | c8:g03 | leans c2:g18 | -14.5 | 1.0 | C.murc_hap1_08 |
| chain0025 | 7.96 | left out by the new one | c7:g04 | leans c4:g08 | 5.1 | 2.4 | scaffold_13 |
| chain0032 | 5.84 | left out by the new one | c5:g11 | leans c8:g14 | 3.6 | 2.0 | C.murc_hap1_08 |
| chain0034 | 5.06 | left out by the new one | c8:g03 | leans c2:g18 | -7.5 | 8.9 | C.murc_hap1_04 |
| chain0043 | 4.34 | other chromosome | c0:g01 | c2:g18 | 8.6 | 50.5 | C.murc_hap1_05 |
| chain0044 | 4.21 | other chromosome | c0:g01 | c2:g18 | 14.4 | 45.2 | C.murc_hap1_05 |
| chain0050 | 3.62 | left out by the new one | c8:g03 | leans c2:g18 | 8.5 | 1.9 | scaffold_11 |
| chain0051 | 3.36 | left out by the new one | c7:g07 | leans c4:g10 | 4.1 | 2.4 | scaffold_14 |
| chain0061 | 2.24 | left out by the new one | c0:g02 | leans c0:g01 | 5.8 | 0.6 | C.murc_hap1_08 |
| chain0065 | 1.90 | placed only by the new one | . | c2:g18 | 10.0 | 5.0 | scaffold_11 |
| chain0068 | 1.68 | left out by the new one | c7:g07 | leans c4:g10 | 4.1 | 2.6 | C.murc_hap1_09 |
| chain0069 | 1.68 | placed only by the new one | . | c5:g09 | 17.9 | 6.2 | . |
| chain0070 | 1.54 | left out by the new one | c0:g02 | leans c0:g01 | -0.3 | 0.1 | scaffold_21 |
| chain0072 | 1.33 | left out by the new one | c8:g03 | leans c2:g18 | 8.6 | 1.6 | scaffold_12 |
| chain0075 | 1.02 | left out by the new one | c8:g03 | leans c2:g18 | 4.1 | 2.2 | scaffold_17 |
| chain0077 | 0.97 | left out by the new one | c0:g02 | leans c0:g01 | 6.2 | 1.0 | C.murc_hap1_08 |
| chain0079 | 0.95 | placed only by the new one | . | c1:g03 | 35.2 | 47.3 | C.murc_hap1_03 |
| chain0083 | 0.84 | placed only by the new one | . | c1:g05 | 29.2 | 30.7 | C.murc_hap1_03 |
| chain0087 | 0.79 | other chromosome | c0:g01 | c2:g18 | 16.8 | 28.1 | C.murc_hap1_05 |
| chain0093 | 0.67 | placed only by the new one | . | c7:both | 124.1 | . | C.murc_hap1_02 |
| chain0094 | 0.66 | other chromosome | c0:g01 | c2:g18 | 19.0 | 29.2 | C.murc_hap1_05 |
| chain0095 | 0.62 | placed only by the new one | . | c7:both | 39.3 | . | C.murc_hap1_02 |
| chain0098 | 0.58 | placed only by the new one | . | c7:both | 124.7 | . | C.murc_hap1_02 |
| chain0105 | 0.46 | other haplotype | c6:g17 | c7:g17 | 4.8 | 10.3 | C.murc_hap1_02 |
| chain0012b | 0.42 | left out by the new one | c3:both | leans c6:g13 | 50.0 | 1.2 | C.murc_hap1_01 |
| chain0106 | 0.42 | left out by the new one | c6:g18 | leans c7:g17 | 6.1 | 11.0 | C.murc_hap1_02 |
| chain0107 | 0.40 | other haplotype | c4:g06 | c1:g05 | 60.8 | 11.1 | C.murc_hap1_03 |
| chain0109 | 0.40 | left out by the new one | c6:g17 | leans c1:g03 | 1.7 | 1.6 | C.murc_hap1_02 |
| chain0111 | 0.38 | left out by the new one | c1:g08 | leans c5:g07 | 0.4 | 2.6 | . |
| chain0114 | 0.37 | placed only by the new one | . | c7:both | 103.7 | . | C.murc_hap1_02 |
| chain0118 | 0.35 | left out by the new one | c6:g18 | leans c2:g06 | 0.8 | 0.5 | C.murc_hap1_02 |
| chain0120 | 0.35 | other haplotype | c6:g18 | c7:g16 | 6.7 | 7.1 | C.murc_hap1_02 |
| chain0102 | 0.34 | other haplotype | c6:g17 | c7:g17 | 6.0 | 12.0 | C.murc_hap1_02 |
| chain0090b | 0.33 | left out by the new one | c2:g13 | leans c3:g11 | 0.1 | 1.1 | C.murc_hap1_04 |
| chain0121 | 0.33 | left out by the new one | c6:g18 | leans c8:g14 | 0.4 | 0.0 | C.murc_hap1_02 |
| chain0122 | 0.33 | placed only by the new one | . | c1:both | 13.1 | . | C.murc_hap1_03 |
| chain0123 | 0.33 | left out by the new one | c2:g05 | leans c0:g02 | 0.3 | 0.8 | C.murc_hap1_04 |
| chain0101b | 0.32 | placed only by the new one | . | c7:both | 91.4 | . | C.murc_hap1_02 |
| chain0125 | 0.32 | left out by the new one | c6:g18 | leans c7:g17 | 8.7 | 0.5 | C.murc_hap1_02 |

### Chains placed otherwise than in hic_group.py

189 chains: left out by the new one 77.2 Mb, placed only by the new one 19.9 Mb, other chromosome 12.8 Mb, other haplotype 6.9 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0009 | 18.62 | left out by the new one | c8:g03 | leans c2:g18 | -6.1 | 36.1 | C.murc_hap1_08 |
| chain0018 | 9.70 | left out by the new one | c8:g03 | leans c2:g18 | -14.5 | 1.0 | C.murc_hap1_08 |
| chain0025 | 7.96 | left out by the new one | c7:g04 | leans c4:g08 | 5.1 | 2.4 | scaffold_13 |
| chain0032 | 5.84 | left out by the new one | c5:g11 | leans c8:g14 | 3.6 | 2.0 | C.murc_hap1_08 |
| chain0034 | 5.06 | left out by the new one | c8:g03 | leans c2:g18 | -7.5 | 8.9 | C.murc_hap1_04 |
| chain0043 | 4.34 | other chromosome | c0:g01 | c2:g18 | 8.6 | 50.5 | C.murc_hap1_05 |
| chain0044 | 4.21 | other chromosome | c0:g01 | c2:g18 | 14.4 | 45.2 | C.murc_hap1_05 |
| chain0048 | 4.05 | other chromosome | c6:g17 | c1:g05 | 59.0 | 69.8 | C.murc_hap1_03 |
| chain0050 | 3.62 | left out by the new one | c8:g03 | leans c2:g18 | 8.5 | 1.9 | scaffold_11 |
| chain0051 | 3.36 | left out by the new one | c7:g07 | leans c4:g10 | 4.1 | 2.4 | scaffold_14 |
| chain0061 | 2.24 | left out by the new one | c0:g02 | leans c0:g01 | 5.8 | 0.6 | C.murc_hap1_08 |
| chain0065 | 1.90 | placed only by the new one | . | c2:g18 | 10.0 | 5.0 | scaffold_11 |
| chain0068 | 1.68 | left out by the new one | c7:g07 | leans c4:g10 | 4.1 | 2.6 | C.murc_hap1_09 |
| chain0069 | 1.68 | placed only by the new one | . | c5:g09 | 17.9 | 6.2 | . |
| chain0070 | 1.54 | left out by the new one | c0:g02 | leans c0:g01 | -0.3 | 0.1 | scaffold_21 |
| chain0072 | 1.33 | left out by the new one | c8:g03 | leans c2:g18 | 8.6 | 1.6 | scaffold_12 |
| chain0075 | 1.02 | left out by the new one | c8:g03 | leans c2:g18 | 4.1 | 2.2 | scaffold_17 |
| chain0076 | 1.01 | placed only by the new one | . | c2:g06 | 38.3 | 41.8 | C.murc_hap1_05 |
| chain0077 | 0.97 | left out by the new one | c0:g02 | leans c0:g01 | 6.2 | 1.0 | C.murc_hap1_08 |
| chain0078 | 0.96 | other haplotype | c1:g08 | c5:g09 | 46.0 | 43.6 | C.murc_hap1_07 |
| chain0079 | 0.95 | placed only by the new one | . | c1:g03 | 35.2 | 47.3 | C.murc_hap1_03 |
| chain0083 | 0.84 | placed only by the new one | . | c1:g05 | 29.2 | 30.7 | C.murc_hap1_03 |
| chain0087 | 0.79 | placed only by the new one | . | c2:g18 | 16.8 | 28.1 | C.murc_hap1_05 |
| chain0088 | 0.79 | other haplotype | c1:g15 | c5:g07 | 26.1 | 33.8 | C.murc_hap1_07 |
| chain0093 | 0.67 | placed only by the new one | . | c7:both | 124.1 | . | C.murc_hap1_02 |
| chain0094 | 0.66 | placed only by the new one | . | c2:g18 | 19.0 | 29.2 | C.murc_hap1_05 |
| chain0095 | 0.62 | placed only by the new one | . | c7:both | 39.3 | . | C.murc_hap1_02 |
| chain0097 | 0.60 | placed only by the new one | . | c2:g06 | 33.6 | 43.9 | C.murc_hap1_05 |
| chain0098 | 0.58 | placed only by the new one | . | c7:both | 124.7 | . | C.murc_hap1_02 |
| chain0105 | 0.46 | other haplotype | c6:g17 | c7:g17 | 4.8 | 10.3 | C.murc_hap1_02 |
| chain0012b | 0.42 | left out by the new one | c3:g12 | leans c6:g13 | 50.0 | 1.2 | C.murc_hap1_01 |
| chain0106 | 0.42 | left out by the new one | c6:g18 | leans c7:g17 | 6.1 | 11.0 | C.murc_hap1_02 |
| chain0109 | 0.40 | left out by the new one | c6:g17 | leans c1:g03 | 1.7 | 1.6 | C.murc_hap1_02 |
| chain0111 | 0.38 | left out by the new one | c1:g08 | leans c5:g07 | 0.4 | 2.6 | . |
| chain0114 | 0.37 | placed only by the new one | . | c7:both | 103.7 | . | C.murc_hap1_02 |
| chain0118 | 0.35 | left out by the new one | c6:g18 | leans c2:g06 | 0.8 | 0.5 | C.murc_hap1_02 |
| chain0120 | 0.35 | other haplotype | c6:g18 | c7:g16 | 6.7 | 7.1 | C.murc_hap1_02 |
| chain0102 | 0.34 | other haplotype | c6:g17 | c7:g17 | 6.0 | 12.0 | C.murc_hap1_02 |
| chain0090b | 0.33 | left out by the new one | c2:g13 | leans c3:g11 | 0.1 | 1.1 | C.murc_hap1_04 |
| chain0121 | 0.33 | left out by the new one | c6:g18 | leans c8:g14 | 0.4 | 0.0 | C.murc_hap1_02 |

## Ordering

order_count.py took 10 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 247 | 178 | 29 | -12,538 | 185 of 200 |
| after edits | 241 | 178 | 27 | -12,538 | 186 of 199 |
| order_count.py | 247 | 178 | 29 | 0 | 191 of 200 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): homolog_against 80, pile_up 15, uncertain 12, few_pairs 11, link_against_hic 7, telomere_against_hic 3. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

26 of 229.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g02 | chain0061+\|chain0077- | 0.0 | 0 of 0.1 | 0 | chain0061:C.murc_hap1_08:33.0 chain0077:C.murc_hap1_08:32.5 |
| g02 | chain0070+\|chain0077+ | 0.0 | 0 of 0.5 | 0 | chain0070:scaffold_21:0.6 chain0077:C.murc_hap1_08:32.5 |
| g03 | chain0009+\|chain0075+ | 0.0 | 0 of 4.0 | 0 | chain0009:C.murc_hap1_08:18.4 chain0075:scaffold_17:0.6 |
| g03 | chain0009-\|chain0040- | 0.8 | 0 of 0.1 | 0 | chain0009:C.murc_hap1_08:18.4 chain0040:scaffold_17:1.6 |
| g03 | chain0018+\|chain0075- | 0.0 | 0 of 3.3 | 0 | chain0018:C.murc_hap1_08:28.5 chain0075:scaffold_17:0.6 |
| g03 | chain0034-\|chain0040+ | 0.8 | 0 of 3.5 | 0 | chain0034:C.murc_hap1_04:1.9 chain0040:scaffold_17:1.6 |
| g06 | chain0049+\|chain0290+ | 575.4 | 0 of 1.7 | 0 | chain0049:C.murc_hap1_03:3.8 chain0290:scaffold_18:0.5 |
| g07 | chain0002-\|chain0068- | 1.4 | 0 of 0.4 | 2 | chain0002:C.murc_hap1_09:20.3 chain0068:C.murc_hap1_09:31.9 |
| g07 | chain0051+\|chain0068+ | 1.4 | 1 of 0.7 | 2 | chain0051:scaffold_14:1.1 chain0068:C.murc_hap1_09:31.9 |
| g10 | chain0048+\|chain0194+ | 0.0 | 0 of 1.7 | 0 | chain0048:C.murc_hap1_03:4.7 chain0194:C.murc_hap1_03:34.2 |
| g12 | chain0022+\|chain0086- | 685.4 | 4 of 2.7 | 0 | chain0022:C.murc_hap1_01:24.6 chain0086:C.murc_hap1_03:0.0 |
| g15 | chain0014-\|chain0110+ | 33.5 | 9 of 6.8 | 47 | chain0014:C.murc_hap1_07:20.0 chain0110:C.murc_hap1_07:26.4 |
| g17 | chain0010+\|chain0135b+ | 261.6 | 53 of 36.3 | 6,218 | chain0010:C.murc_hap1_02:22.1 chain0135b:C.murc_hap1_02:13.2 |
| g17 | chain0096.g17+\|chain0231+ | 111.7 | 0 of 20.8 | 6,218 | chain0096.g17:C.murc_hap1_02:32.3 chain0231:C.murc_hap1_02:6.8 |
| g17 | chain0101b.g17+\|chain0182+ | 127.0 | 33 of 136.9 | 6,218 | chain0101b.g17:C.murc_hap1_02:2.0 chain0182:C.murc_hap1_02:3.3 |
| g17 | chain0102+\|chain0249- | 58.8 | 39 of 72.4 | 6,218 | chain0102:C.murc_hap1_02:9.4 chain0249:C.murc_hap1_02:9.8 |
| g17 | chain0154-\|chain0175+ | 194.7 | 4 of 121.1 | 6,218 | chain0154:C.murc_hap1_02:6.0 chain0175:C.murc_hap1_02:7.0 |
| g17 | chain0170-\|chain0304- | 66.6 | 12 of 33.6 | 6,218 | chain0170:C.murc_hap1_02:2.6 chain0304:C.murc_hap1_02:3.6 |
| g17 | chain0177+\|chain0236- | 58.8 | 93 of 484.3 | 6,218 | chain0177:C.murc_hap1_02:10.3 chain0236:C.murc_hap1_02:10.5 |
| g18 | chain0093.g18+\|chain0141+ | 5.5 | 61 of 472.4 | 6,272 | chain0093.g18:C.murc_hap1_02:10.8 chain0141:C.murc_hap1_02:12.1 |
| g18 | chain0096.g18+\|chain0148+ | 41.1 | 5 of 109.7 | 6,272 | chain0096.g18:C.murc_hap1_02:32.3 chain0148:C.murc_hap1_02:6.7 |
| g18 | chain0101b.g18+\|chain0255- | 31.1 | 0 of 53.1 | 6,272 | chain0101b.g18:C.murc_hap1_02:2.0 chain0255:C.murc_hap1_03:5.8 |
| g18 | chain0118+\|chain0216- | 161.5 | 138 of 215.2 | 6,272 | chain0118:C.murc_hap1_02:8.2 chain0216:C.murc_hap1_02:7.9 |
| g18 | chain0119b+\|chain0252- | 93.5 | 1 of 277.1 | 6,272 | chain0119b:C.murc_hap1_02:11.7 chain0252:C.murc_hap1_02:7.0 |
| g18 | chain0120+\|chain0138- | 41.1 | 40 of 170.5 | 6,272 | chain0120:C.murc_hap1_02:32.0 chain0138:C.murc_hap1_02:31.6 |
| g18 | chain0135.g18+\|chain0237- | 93.5 | 137 of 238.5 | 6,272 | chain0135.g18:C.murc_hap1_02:13.0 chain0237:C.murc_hap1_02:13.3 |

### Junctions of order_count.py that are not in hic_order.py

20 of 229.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g03 | chain0009+\|chain0075+ | 0.0 | 0 of 4.0 | 0 | chain0009:C.murc_hap1_08:18.4 chain0075:scaffold_17:0.6 |
| g03 | chain0009-\|chain0040- | 0.8 | 0 of 0.1 | 0 | chain0009:C.murc_hap1_08:18.4 chain0040:scaffold_17:1.6 |
| g03 | chain0018+\|chain0075- | 0.0 | 0 of 3.3 | 0 | chain0018:C.murc_hap1_08:28.5 chain0075:scaffold_17:0.6 |
| g07 | chain0002-\|chain0068- | 1.4 | 0 of 0.4 | 2 | chain0002:C.murc_hap1_09:20.3 chain0068:C.murc_hap1_09:31.9 |
| g07 | chain0051+\|chain0068+ | 1.4 | 1 of 0.7 | 2 | chain0051:scaffold_14:1.1 chain0068:C.murc_hap1_09:31.9 |
| g15 | chain0014-\|chain0110+ | 33.5 | 9 of 6.8 | 47 | chain0014:C.murc_hap1_07:20.0 chain0110:C.murc_hap1_07:26.4 |
| g17 | chain0010+\|chain0135b+ | 261.6 | 53 of 36.3 | 6,218 | chain0010:C.murc_hap1_02:22.1 chain0135b:C.murc_hap1_02:13.2 |
| g17 | chain0096.g17+\|chain0231+ | 111.7 | 0 of 20.8 | 6,218 | chain0096.g17:C.murc_hap1_02:32.3 chain0231:C.murc_hap1_02:6.8 |
| g17 | chain0101b.g17+\|chain0182+ | 127.0 | 33 of 136.9 | 6,218 | chain0101b.g17:C.murc_hap1_02:2.0 chain0182:C.murc_hap1_02:3.3 |
| g17 | chain0102+\|chain0249- | 58.8 | 39 of 72.4 | 6,218 | chain0102:C.murc_hap1_02:9.4 chain0249:C.murc_hap1_02:9.8 |
| g17 | chain0154-\|chain0175+ | 194.7 | 4 of 121.1 | 6,218 | chain0154:C.murc_hap1_02:6.0 chain0175:C.murc_hap1_02:7.0 |
| g17 | chain0170-\|chain0304- | 66.6 | 12 of 33.6 | 6,218 | chain0170:C.murc_hap1_02:2.6 chain0304:C.murc_hap1_02:3.6 |
| g17 | chain0177+\|chain0236- | 58.8 | 93 of 484.3 | 6,218 | chain0177:C.murc_hap1_02:10.3 chain0236:C.murc_hap1_02:10.5 |
| g18 | chain0093.g18+\|chain0141+ | 5.5 | 61 of 472.4 | 6,272 | chain0093.g18:C.murc_hap1_02:10.8 chain0141:C.murc_hap1_02:12.1 |
| g18 | chain0096.g18+\|chain0148+ | 41.1 | 5 of 109.7 | 6,272 | chain0096.g18:C.murc_hap1_02:32.3 chain0148:C.murc_hap1_02:6.7 |
| g18 | chain0101b.g18+\|chain0255- | 31.1 | 0 of 53.1 | 6,272 | chain0101b.g18:C.murc_hap1_02:2.0 chain0255:C.murc_hap1_03:5.8 |
| g18 | chain0118+\|chain0216- | 161.5 | 138 of 215.2 | 6,272 | chain0118:C.murc_hap1_02:8.2 chain0216:C.murc_hap1_02:7.9 |
| g18 | chain0119b+\|chain0252- | 93.5 | 1 of 277.1 | 6,272 | chain0119b:C.murc_hap1_02:11.7 chain0252:C.murc_hap1_02:7.0 |
| g18 | chain0120+\|chain0138- | 41.1 | 40 of 170.5 | 6,272 | chain0120:C.murc_hap1_02:32.0 chain0138:C.murc_hap1_02:31.6 |
| g18 | chain0135.g18+\|chain0237- | 93.5 | 137 of 238.5 | 6,272 | chain0135.g18:C.murc_hap1_02:13.0 chain0237:C.murc_hap1_02:13.3 |

