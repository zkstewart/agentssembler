# Count-based grouping and ordering against the build, WatsonsChoice

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 8 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 25.0 | 220.3 | 8.0 | 1.9 | 51.3 |
| after edits | 9 | 18 | 23.3 | 220.4 | 7.9 | 1.9 | 51.3 |
| group_joint.py | 9 | 18 | 32.6 | 215.0 | 8.3 | 1.7 | 106.3 |

Warnings of group_joint.py:

- WARNING (D05): 1 small sets joined nothing, 1.3 Mb, left unassigned: 1.3 Mb (chain0187, chain0191, chain0223)
- WARNING (D06): 30 chains, 2.6 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/WatsonsChoice/diag/count_model/round3/WatsonsChoice_trial44/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0296 0.2 Mb, chain0300 0.2 Mb, chain0337 0.1 Mb, chain0340 0.1 Mb, chain0348 0.1 Mb, chain0351 0.1 Mb, chain0398 0.1 Mb, chain0418 0.1 Mb

### Chains placed otherwise than in after edits

246 chains: left out by the new one 18.3 Mb, other chromosome 10.8 Mb, other haplotype 10.2 Mb, placed only by the new one 9.0 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0060 | 3.58 | other haplotype | c8:g18 | c6:g18 | 156.1 | 43.3 | C.murc_hap1_03 |
| chain0061 | 3.58 | other haplotype | c8:g17 | c6:g17 | 168.3 | 47.3 | C.murc_hap1_03 |
| chain0090 | 2.35 | other chromosome | c8:g17 | c8:g15 | 40.5 | 44.5 | C.murc_hap1_03 |
| chain0095 | 2.18 | other chromosome | c8:g18 | c8:g16 | 49.7 | 44.0 | C.murc_hap1_03 |
| chain0097 | 2.04 | other chromosome | c8:g18 | c8:g16 | 63.0 | 39.6 | C.murc_hap1_03 |
| chain0098 | 2.01 | other chromosome | c8:g17 | c8:g15 | 66.8 | 41.0 | C.murc_hap1_03 |
| chain0131 | 1.07 | other chromosome | c8:g17 | c8:g15 | 52.6 | 29.9 | C.murc_hap1_03 |
| chain0132 | 1.05 | other chromosome | c8:g18 | c8:g16 | 63.0 | 28.2 | C.murc_hap1_03 |
| chain0168 | 0.53 | placed only by the new one | . | c0:g02 | 179.0 | 25.4 | C.murc_hap1_09 |
| chain0177 | 0.49 | placed only by the new one | . | c8:both | 12.5 | . | C.murc_hap1_03 |
| chain0178 | 0.48 | placed only by the new one | . | c8:both | 58.4 | . | C.murc_hap1_03 |
| chain0187 | 0.43 | left out by the new one | c8:g18 | leans small_set:. | 25.3 | 24.0 | C.murc_hap1_03 |
| chain0191 | 0.40 | left out by the new one | c8:g17 | leans small_set:. | 22.8 | 24.0 | C.murc_hap1_03 |
| chain0208 | 0.33 | placed only by the new one | . | c8:both | 72.5 | . | C.murc_hap1_03 |
| chain0215 | 0.31 | other haplotype | c4:g11 | c4:g10 | 111.5 | 24.9 | C.murc_hap1_01 |
| chain0220 | 0.30 | placed only by the new one | . | c2:g07 | 8.7 | 4.5 | . |
| chain0223 | 0.27 | left out by the new one | c8:both | leans small_set | 27.7 | . | C.murc_hap1_03 |
| chain0180 | 0.26 | left out by the new one | c5:g13 | leans c7:g12 | 115.8 | 2.5 | C.murc_hap1_06 |
| chain0224 | 0.26 | placed only by the new one | . | c2:g05 | 3.4 | 4.2 | . |
| chain0228 | 0.25 | placed only by the new one | . | c2:g07 | 9.0 | 5.0 | . |
| chain0229 | 0.25 | placed only by the new one | . | c8:both | 79.0 | . | C.murc_hap1_03 |
| chain0230 | 0.25 | left out by the new one | c8:g17 | leans c8:g16 | 5.7 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.25 | left out by the new one | c8:g18 | leans c8:g16 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0234 | 0.24 | left out by the new one | c0:g02 | leans c1:g04 | 2.4 | 3.3 | C.murc_hap1_05 |
| chain0236 | 0.23 | left out by the new one | c4:g11 | leans c4:g10 | 11.7 | 2.1 | C.murc_hap1_01 |
| chain0237 | 0.23 | placed only by the new one | . | c4:g10 | 141.8 | 26.5 | C.murc_hap1_01 |
| chain0238 | 0.23 | placed only by the new one | . | c8:both | 63.0 | . | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c8:g15 | 2.8 | 1.5 | C.murc_hap1_03 |
| chain0241 | 0.23 | other haplotype | c0:g01 | c1:g04 | 247.7 | 16.1 | C.murc_hap1_05 |
| chain0242 | 0.23 | left out by the new one | c8:g17 | leans c6:g18 | 6.7 | 0.0 | C.murc_hap1_03 |
| chain0247 | 0.22 | left out by the new one | c8:both | leans small_set | 10.2 | . | C.murc_hap1_03 |
| chain0250 | 0.22 | other haplotype | c8:g17 | c6:g17 | 8.6 | 7.0 | C.murc_hap1_03 |
| chain0251 | 0.21 | left out by the new one | c6:g10 | leans c0:g02 | 10.5 | 3.0 | C.murc_hap1_09 |
| chain0253 | 0.21 | left out by the new one | c8:both | leans c6:g17 | 152.8 | 0.6 | C.murc_hap1_03 |
| chain0254 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 10.1 | 0.0 | C.murc_hap1_03 |
| chain0256 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 12.6 | 0.0 | C.murc_hap1_03 |
| chain0257 | 0.20 | left out by the new one | c8:g17 | leans c6:g18 | 3.5 | 0.0 | C.murc_hap1_03 |
| chain0266 | 0.19 | left out by the new one | c6:g10 | leans c5:g14 | 1.3 | 1.6 | C.murc_hap1_08 |
| chain0267 | 0.19 | placed only by the new one | . | c8:g16 | 5.5 | 3.9 | C.murc_hap1_03 |
| chain0273 | 0.18 | other haplotype | c8:g18 | c6:g18 | 23.4 | 41.4 | C.murc_hap1_03 |

### Chains placed otherwise than in hic_group.py

241 chains: left out by the new one 17.1 Mb, other chromosome 10.8 Mb, other haplotype 10.3 Mb, placed only by the new one 9.5 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0060 | 3.58 | other haplotype | c8:g18 | c6:g18 | 156.1 | 43.3 | C.murc_hap1_03 |
| chain0061 | 3.58 | other haplotype | c8:g17 | c6:g17 | 168.3 | 47.3 | C.murc_hap1_03 |
| chain0090 | 2.35 | other chromosome | c8:g17 | c8:g15 | 40.5 | 44.5 | C.murc_hap1_03 |
| chain0095 | 2.18 | other chromosome | c8:g18 | c8:g16 | 49.7 | 44.0 | C.murc_hap1_03 |
| chain0097 | 2.04 | other chromosome | c8:g18 | c8:g16 | 63.0 | 39.6 | C.murc_hap1_03 |
| chain0098 | 2.01 | other chromosome | c8:g17 | c8:g15 | 66.8 | 41.0 | C.murc_hap1_03 |
| chain0131 | 1.07 | other chromosome | c8:g17 | c8:g15 | 52.6 | 29.9 | C.murc_hap1_03 |
| chain0132 | 1.05 | other chromosome | c8:g18 | c8:g16 | 63.0 | 28.2 | C.murc_hap1_03 |
| chain0168 | 0.53 | placed only by the new one | . | c0:g02 | 179.0 | 25.4 | C.murc_hap1_09 |
| chain0177 | 0.49 | placed only by the new one | . | c8:both | 12.5 | . | C.murc_hap1_03 |
| chain0178 | 0.48 | placed only by the new one | . | c8:both | 58.4 | . | C.murc_hap1_03 |
| chain0187 | 0.43 | left out by the new one | c8:g18 | leans small_set:. | 25.3 | 24.0 | C.murc_hap1_03 |
| chain0191 | 0.40 | left out by the new one | c8:g17 | leans small_set:. | 22.8 | 24.0 | C.murc_hap1_03 |
| chain0208 | 0.33 | placed only by the new one | . | c8:both | 72.5 | . | C.murc_hap1_03 |
| chain0215 | 0.31 | other haplotype | c4:g11 | c4:g10 | 111.5 | 24.9 | C.murc_hap1_01 |
| chain0220 | 0.30 | placed only by the new one | . | c2:g07 | 8.7 | 4.5 | . |
| chain0223 | 0.27 | left out by the new one | c8:both | leans small_set | 27.7 | . | C.murc_hap1_03 |
| chain0180 | 0.26 | left out by the new one | c5:g13 | leans c7:g12 | 115.8 | 2.5 | C.murc_hap1_06 |
| chain0224 | 0.26 | placed only by the new one | . | c2:g05 | 3.4 | 4.2 | . |
| chain0228 | 0.25 | placed only by the new one | . | c2:g07 | 9.0 | 5.0 | . |
| chain0229 | 0.25 | placed only by the new one | . | c8:both | 79.0 | . | C.murc_hap1_03 |
| chain0230 | 0.25 | left out by the new one | c8:g17 | leans c8:g16 | 5.7 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.25 | left out by the new one | c8:g18 | leans c8:g16 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0234 | 0.24 | left out by the new one | c0:g02 | leans c1:g04 | 2.4 | 3.3 | C.murc_hap1_05 |
| chain0236 | 0.23 | left out by the new one | c4:g11 | leans c4:g10 | 11.7 | 2.1 | C.murc_hap1_01 |
| chain0237 | 0.23 | placed only by the new one | . | c4:g10 | 141.8 | 26.5 | C.murc_hap1_01 |
| chain0238 | 0.23 | placed only by the new one | . | c8:both | 63.0 | . | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c8:g15 | 2.8 | 1.5 | C.murc_hap1_03 |
| chain0241 | 0.23 | other haplotype | c0:g01 | c1:g04 | 247.7 | 16.1 | C.murc_hap1_05 |
| chain0242 | 0.23 | left out by the new one | c8:g17 | leans c6:g18 | 6.7 | 0.0 | C.murc_hap1_03 |
| chain0247 | 0.22 | left out by the new one | c8:both | leans small_set | 10.2 | . | C.murc_hap1_03 |
| chain0250 | 0.22 | other haplotype | c8:g17 | c6:g17 | 8.6 | 7.0 | C.murc_hap1_03 |
| chain0251 | 0.21 | left out by the new one | c6:g10 | leans c0:g02 | 10.5 | 3.0 | C.murc_hap1_09 |
| chain0254 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 10.1 | 0.0 | C.murc_hap1_03 |
| chain0256 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 12.6 | 0.0 | C.murc_hap1_03 |
| chain0257 | 0.20 | left out by the new one | c8:g17 | leans c6:g18 | 3.5 | 0.0 | C.murc_hap1_03 |
| chain0266 | 0.19 | left out by the new one | c6:g10 | leans c5:g14 | 1.3 | 1.6 | C.murc_hap1_08 |
| chain0267 | 0.19 | placed only by the new one | . | c8:g16 | 5.5 | 3.9 | C.murc_hap1_03 |
| chain0273 | 0.18 | other haplotype | c8:g18 | c6:g18 | 23.4 | 41.4 | C.murc_hap1_03 |
| chain0274 | 0.18 | other haplotype | c8:g17 | c6:g17 | 13.2 | 9.8 | C.murc_hap1_03 |

## Ordering

order_count.py took 10 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 562 | 466 | 30 | -4,255 | 449 of 482 |
| after edits | 559 | 466 | 30 | -5,170 | 453 of 480 |
| order_count.py | 562 | 466 | 30 | 0 | 460 of 482 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): uncertain 14, homolog_against 14, telomere_against_hic 5, few_pairs 5, link_left_out 4, link_against_hic 4. Proposals from the homologs: 2.

### Junctions of order_count.py that are not in after edits

35 of 544.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0297+ | 0.3 | 4 of 2.7 | 127 | chain0009:C.murc_hap1_05:32.9 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0297- | 0.3 | 9 of 5.3 | 127 | chain0057:C.murc_hap1_05:25.0 chain0297:C.murc_hap1_05:26.7 |
| g02 | chain0050-\|chain0123+ | 9.4 | 107 of 127.9 | 24 | chain0050:C.murc_hap1_05:4.0 chain0123:C.murc_hap1_05:1.3 |
| g02 | chain0344+\|chain0570+ | link | . | 24 | chain0344:C.murc_hap1_05:11.7 chain0570:C.murc_hap1_05:11.8 |
| g02 | chain0379.g02+\|chain0570- | 9.4 | 1 of 6.4 | 24 | chain0379.g02:C.murc_hap1_05:11.8 chain0570:C.murc_hap1_05:11.8 |
| g04 | chain0055+\|chain0084- | 0.9 | 3 of 1.1 | 2,023 | chain0084:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0171.g04- | 0.9 | 8 of 37.2 | 2,023 | chain0171.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0083+ | 73.2 | 0 of 4.5 | 2,023 | chain0062:C.murc_hap1_04:0.2 chain0083:C.murc_hap1_04:0.3 |
| g04 | chain0084+\|chain0226- | 0.9 | 0 of 5.9 | 2,023 | chain0084:C.murc_hap1_05:8.7 chain0226:C.murc_hap1_09:13.4 |
| g04 | chain0099-\|chain0310b.g04- | 0.2 | 51 of 70.2 | 2,023 | chain0099:C.murc_hap1_09:3.3 chain0310b.g04:C.murc_hap1_09:4.3 |
| g04 | chain0310b.g04+\|chain0324.g04- | 0.2 | 24 of 26.5 | 2,023 | chain0310b.g04:C.murc_hap1_09:4.3 chain0324.g04:C.murc_hap1_09:4.5 |
| g05 | chain0018+\|chain0068+ | 82.8 | 31 of 106.2 | 236 | chain0018:C.murc_hap1_08:14.4 chain0068:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0309- | 9.9 | 1 of 12.0 | 56 | chain0309:C.murc_hap1_08:11.7 |
| g10 | chain0088+\|chain0171.g10- | 9.9 | 14 of 97.5 | 56 | chain0171.g10:C.murc_hap1_09:13.6 |
| g10 | chain0171.g10+\|chain0350+ | 9.9 | 196 of 125.0 | 56 | chain0171.g10:C.murc_hap1_09:13.6 chain0350:C.murc_hap1_02:33.9 |
| g10 | chain0217.g10+\|chain0350- | link | . | 56 | chain0217.g10:C.murc_hap1_09:13.6 chain0350:C.murc_hap1_02:33.9 |
| g12 | chain0008+\|chain0304- | 12.1 | 4 of 19.3 | 1,807 | chain0008:C.murc_hap1_01:10.9 chain0304:C.murc_hap1_01:15.8 |
| g12 | chain0008-\|chain0404+ | link | . | 1,807 | chain0008:C.murc_hap1_01:10.9 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0020b.g12-\|chain0404- | 3.6 | 109 of 36.3 | 1,807 | chain0020b.g12:C.murc_hap1_01:5.3 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0020c+\|chain0077+ | 3.6 | 270 of 98.5 | 1,807 | chain0020c:C.murc_hap1_01:5.3 chain0077:C.murc_hap1_01:3.9 |
| g12 | chain0172+\|chain0293- | 105.5 | 586 of 143.2 | 1,807 | chain0172:C.murc_hap1_01:28.4 chain0293:C.murc_hap1_01:28.1 |
| g12 | chain0268-\|chain0314+ | 12.1 | 25 of 87.8 | 1,807 | chain0268:C.murc_hap1_01:16.8 chain0314:C.murc_hap1_01:16.3 |
| g12 | chain0314-\|chain0359+ | 20.9 | 238 of 116.0 | 1,807 | chain0314:C.murc_hap1_01:16.3 chain0359:C.murc_hap1_01:16.6 |
| g13 | chain0010b.g13+\|chain0423- | 89.4 | 197 of 110.3 | 459 | chain0010b.g13:C.murc_hap1_06:12.4 chain0423:C.murc_hap1_06:12.2 |
| g13 | chain0180+\|chain0180c.g13- | 13.8 | 465 of 273.6 | 459 | chain0180:C.murc_hap1_06:11.9 chain0180c.g13:C.murc_hap1_06:11.7 |
| g13 | chain0180c.g13+\|chain0486+ | 13.8 | 160 of 91.6 | 459 | chain0180c.g13:C.murc_hap1_06:11.7 chain0486:C.murc_hap1_06:11.5 |
| g15 | chain0045-\|chain0111- | 557.2 | 21 of 21.1 | 364 | chain0045:C.murc_hap1_04:0.1 chain0111:C.murc_hap1_04:0.1 |
| g15 | chain0124.g15+\|chain0464- | 98.1 | 60 of 43.1 | 364 | chain0124.g15:C.murc_hap1_07:11.8 chain0464:C.murc_hap1_07:12.6 |
| g15 | chain0157.g15+\|chain0464+ | link | . | 364 | chain0157.g15:C.murc_hap1_07:12.9 chain0464:C.murc_hap1_07:12.6 |
| g17 | chain0182.g17+\|chain0463+ | link | . | 0 | chain0182.g17:C.murc_hap1_03:13.5 chain0463:C.murc_hap1_03:13.7 |
| g17 | chain0198.g17+\|chain0463- | 397.7 | 92 of 54.1 | 0 | chain0198.g17:C.murc_hap1_03:13.9 chain0463:C.murc_hap1_03:13.7 |
| g18 | chain0095+\|chain0523+ | 4.3 | 29 of 67.6 | 74 | chain0095:C.murc_hap1_03:1.2 chain0523:C.murc_hap1_03:6.5 |
| g18 | chain0095-\|chain0502+ | 4.3 | 1 of 10.2 | 74 | chain0095:C.murc_hap1_03:1.2 chain0502:C.murc_hap1_03:6.3 |
| g18 | chain0178.g18-\|chain0238.g18+ | 4.3 | 266 of 303.6 | 74 | chain0178.g18:C.murc_hap1_03:6.8 chain0238.g18:C.murc_hap1_03:6.4 |
| g18 | chain0231-\|chain0502- | link | . | 74 | chain0231:C.murc_hap1_03:6.1 chain0502:C.murc_hap1_03:6.3 |

### Junctions of order_count.py that are not in hic_order.py

35 of 544.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0297+ | 0.3 | 4 of 2.7 | 127 | chain0009:C.murc_hap1_05:32.9 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0297- | 0.3 | 9 of 5.3 | 127 | chain0057:C.murc_hap1_05:25.0 chain0297:C.murc_hap1_05:26.7 |
| g02 | chain0050-\|chain0123+ | 9.4 | 107 of 127.9 | 569 | chain0050:C.murc_hap1_05:4.0 chain0123:C.murc_hap1_05:1.3 |
| g02 | chain0206.g02-\|chain0384- | 7.5 | 112 of 126.1 | 569 | chain0206.g02:C.murc_hap1_05:20.7 chain0384:C.murc_hap1_08:29.9 |
| g02 | chain0261+\|chain0500- | 185.1 | 57 of 63.5 | 569 | chain0261:C.murc_hap1_06:18.7 chain0500:C.murc_hap1_05:21.7 |
| g02 | chain0280+\|chain0336+ | 7.5 | 107 of 123.8 | 569 | chain0280:C.murc_hap1_05:20.3 chain0336:C.murc_hap1_05:20.0 |
| g02 | chain0344+\|chain0570+ | link | . | 569 | chain0344:C.murc_hap1_05:11.7 chain0570:C.murc_hap1_05:11.8 |
| g02 | chain0379.g02+\|chain0570- | 9.4 | 1 of 6.4 | 569 | chain0379.g02:C.murc_hap1_05:11.8 chain0570:C.murc_hap1_05:11.8 |
| g04 | chain0055+\|chain0084- | 0.9 | 3 of 1.1 | 2,023 | chain0084:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0171.g04- | 0.9 | 8 of 37.2 | 2,023 | chain0171.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0083+ | 73.2 | 0 of 4.5 | 2,023 | chain0062:C.murc_hap1_04:0.2 chain0083:C.murc_hap1_04:0.3 |
| g04 | chain0084+\|chain0226- | 0.9 | 0 of 5.9 | 2,023 | chain0084:C.murc_hap1_05:8.7 chain0226:C.murc_hap1_09:13.4 |
| g04 | chain0099-\|chain0310b.g04- | 0.2 | 51 of 70.2 | 2,023 | chain0099:C.murc_hap1_09:3.3 chain0310b.g04:C.murc_hap1_09:4.3 |
| g04 | chain0310b.g04+\|chain0324.g04- | 0.2 | 24 of 26.5 | 2,023 | chain0310b.g04:C.murc_hap1_09:4.3 chain0324.g04:C.murc_hap1_09:4.5 |
| g05 | chain0018+\|chain0068+ | 82.8 | 31 of 106.2 | 236 | chain0018:C.murc_hap1_08:14.4 chain0068:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0309- | 9.9 | 1 of 12.0 | 56 | chain0309:C.murc_hap1_08:11.7 |
| g10 | chain0088+\|chain0171.g10- | 9.9 | 14 of 97.5 | 56 | chain0171.g10:C.murc_hap1_09:13.6 |
| g10 | chain0171.g10+\|chain0350+ | 9.9 | 196 of 125.0 | 56 | chain0171.g10:C.murc_hap1_09:13.6 chain0350:C.murc_hap1_02:33.9 |
| g10 | chain0217.g10+\|chain0350- | link | . | 56 | chain0217.g10:C.murc_hap1_09:13.6 chain0350:C.murc_hap1_02:33.9 |
| g12 | chain0008+\|chain0304- | 12.1 | 4 of 19.3 | 368 | chain0008:C.murc_hap1_01:10.9 chain0304:C.murc_hap1_01:15.8 |
| g12 | chain0008-\|chain0404+ | link | . | 368 | chain0008:C.murc_hap1_01:10.9 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0020b.g12-\|chain0404- | 3.6 | 109 of 36.3 | 368 | chain0020b.g12:C.murc_hap1_01:5.3 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0020c+\|chain0077+ | 3.6 | 270 of 98.5 | 368 | chain0020c:C.murc_hap1_01:5.3 chain0077:C.murc_hap1_01:3.9 |
| g12 | chain0172+\|chain0293- | 105.5 | 586 of 143.2 | 368 | chain0172:C.murc_hap1_01:28.4 chain0293:C.murc_hap1_01:28.1 |
| g12 | chain0268-\|chain0314+ | 12.1 | 25 of 87.8 | 368 | chain0268:C.murc_hap1_01:16.8 chain0314:C.murc_hap1_01:16.3 |
| g13 | chain0010b.g13+\|chain0423- | 89.4 | 197 of 110.3 | 459 | chain0010b.g13:C.murc_hap1_06:12.4 chain0423:C.murc_hap1_06:12.2 |
| g13 | chain0180+\|chain0180c.g13- | 13.8 | 465 of 273.6 | 459 | chain0180:C.murc_hap1_06:11.9 chain0180c.g13:C.murc_hap1_06:11.7 |
| g13 | chain0180c.g13+\|chain0486+ | 13.8 | 160 of 91.6 | 459 | chain0180c.g13:C.murc_hap1_06:11.7 chain0486:C.murc_hap1_06:11.5 |
| g15 | chain0045-\|chain0111- | 557.2 | 21 of 21.1 | 364 | chain0045:C.murc_hap1_04:0.1 chain0111:C.murc_hap1_04:0.1 |
| g15 | chain0124.g15+\|chain0464- | 98.1 | 60 of 43.1 | 364 | chain0124.g15:C.murc_hap1_07:11.8 chain0464:C.murc_hap1_07:12.6 |
| g15 | chain0157.g15+\|chain0464+ | link | . | 364 | chain0157.g15:C.murc_hap1_07:12.9 chain0464:C.murc_hap1_07:12.6 |
| g18 | chain0095+\|chain0523+ | 4.3 | 29 of 67.6 | 53 | chain0095:C.murc_hap1_03:1.2 chain0523:C.murc_hap1_03:6.5 |
| g18 | chain0095-\|chain0502+ | 4.3 | 1 of 10.2 | 53 | chain0095:C.murc_hap1_03:1.2 chain0502:C.murc_hap1_03:6.3 |
| g18 | chain0178.g18-\|chain0238.g18+ | 4.3 | 266 of 303.6 | 53 | chain0178.g18:C.murc_hap1_03:6.8 chain0238.g18:C.murc_hap1_03:6.4 |
| g18 | chain0231-\|chain0502- | link | . | 53 | chain0231:C.murc_hap1_03:6.1 chain0502:C.murc_hap1_03:6.3 |

