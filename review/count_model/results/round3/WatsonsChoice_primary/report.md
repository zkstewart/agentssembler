# Count-based grouping and ordering against the build, WatsonsChoice

agentssembler 0.3.33, commit 6bd447a5bae9; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 8 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 24.2 | 220.4 | 7.9 | 1.7 | 50.8 |
| after edits | 9 | 18 | 22.5 | 220.3 | 7.8 | 1.7 | 50.8 |
| group_joint.py | 9 | 18 | 33.9 | 214.6 | 8.3 | 1.4 | 105.9 |

Warnings of group_joint.py:

- WARNING (D05): 1 small sets joined nothing, 1.3 Mb, left unassigned: 1.3 Mb (chain0185, chain0189, chain0221)
- WARNING (D06): 26 chains, 2.3 Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in GENOMES/WatsonsChoice/diag/count_model/round3/WatsonsChoice_primary/groups.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: chain0281 0.2 Mb, chain0294 0.2 Mb, chain0298 0.2 Mb, chain0346 0.1 Mb, chain0380 0.1 Mb, chain0394 0.1 Mb, chain0414 0.1 Mb, chain0426 0.1 Mb
- WARNING (D05): 1 chains of 500 kb or more unassigned, 0.7 Mb; 1 of them have a set but no clear haplotype (GENOMES/WatsonsChoice/diag/count_model/round3/WatsonsChoice_primary/groups.margins.tsv, leans_to): chain0144 0.7 Mb

### Chains placed otherwise than in after edits

237 chains: left out by the new one 19.6 Mb, other chromosome 10.8 Mb, other haplotype 10.4 Mb, placed only by the new one 8.2 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0060 | 3.58 | other haplotype | c8:g18 | c6:g18 | 148.3 | 41.9 | C.murc_hap1_03 |
| chain0061 | 3.58 | other haplotype | c8:g17 | c6:g17 | 161.2 | 48.9 | C.murc_hap1_03 |
| chain0089 | 2.35 | other chromosome | c8:g17 | c8:g15 | 42.0 | 44.2 | C.murc_hap1_03 |
| chain0094 | 2.18 | other chromosome | c8:g18 | c8:g16 | 50.3 | 43.8 | C.murc_hap1_03 |
| chain0096 | 2.04 | other chromosome | c8:g18 | c8:g16 | 63.3 | 39.4 | C.murc_hap1_03 |
| chain0097 | 2.01 | other chromosome | c8:g17 | c8:g15 | 67.2 | 40.8 | C.murc_hap1_03 |
| chain0130 | 1.07 | other chromosome | c8:g17 | c8:g15 | 53.1 | 29.7 | C.murc_hap1_03 |
| chain0131 | 1.05 | other chromosome | c8:g18 | c8:g16 | 63.1 | 28.1 | C.murc_hap1_03 |
| chain0144 | 0.71 | left out by the new one | c0:both | leans c1:g03 | 315.1 | 2.6 | C.murc_hap1_05 |
| chain0167 | 0.53 | placed only by the new one | . | c0:g02 | 179.4 | 23.8 | C.murc_hap1_09 |
| chain0175 | 0.49 | placed only by the new one | . | c8:both | 14.7 | . | C.murc_hap1_03 |
| chain0176 | 0.48 | placed only by the new one | . | c8:both | 58.4 | . | C.murc_hap1_03 |
| chain0178 | 0.47 | left out by the new one | c5:g13 | leans c7:g12 | 115.8 | 2.5 | C.murc_hap1_06 |
| chain0185 | 0.43 | left out by the new one | c8:g18 | leans small_set:. | 25.6 | 24.0 | C.murc_hap1_03 |
| chain0189 | 0.40 | left out by the new one | c8:g17 | leans small_set:. | 23.0 | 24.0 | C.murc_hap1_03 |
| chain0197 | 0.38 | other haplotype | c4:g11 | c4:g10 | 149.5 | 20.0 | C.murc_hap1_01 |
| chain0207 | 0.33 | placed only by the new one | . | c8:both | 72.8 | . | C.murc_hap1_03 |
| chain0213 | 0.31 | other haplotype | c4:g12 | c4:g09 | 103.4 | 22.8 | C.murc_hap1_01 |
| chain0218 | 0.30 | placed only by the new one | . | c2:g07 | 8.7 | 3.9 | . |
| chain0221 | 0.27 | left out by the new one | c8:both | leans small_set | 27.7 | . | C.murc_hap1_03 |
| chain0222 | 0.26 | placed only by the new one | . | c2:g05 | 3.3 | 3.8 | . |
| chain0226 | 0.25 | placed only by the new one | . | c2:g07 | 9.0 | 4.4 | . |
| chain0227 | 0.25 | placed only by the new one | . | c8:both | 79.9 | . | C.murc_hap1_03 |
| chain0228 | 0.25 | left out by the new one | c8:g17 | leans c8:g16 | 5.7 | 0.0 | C.murc_hap1_03 |
| chain0229 | 0.25 | left out by the new one | c8:g18 | leans c8:g16 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.24 | placed only by the new one | . | c0:g01 | 214.9 | 3.5 | C.murc_hap1_09 |
| chain0232 | 0.24 | left out by the new one | c0:g02 | leans c1:g04 | 2.4 | 3.1 | C.murc_hap1_05 |
| chain0234 | 0.23 | other haplotype | c4:g12 | c4:g09 | 16.9 | 11.3 | C.murc_hap1_01 |
| chain0235 | 0.23 | placed only by the new one | . | c8:both | 63.7 | . | C.murc_hap1_03 |
| chain0236 | 0.23 | left out by the new one | c8:g18 | leans c8:g15 | 2.9 | 1.4 | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c6:g18 | 6.8 | 0.0 | C.murc_hap1_03 |
| chain0244 | 0.22 | left out by the new one | c8:both | leans small_set | 10.7 | . | C.murc_hap1_03 |
| chain0247 | 0.22 | other haplotype | c8:g17 | c6:g17 | 8.5 | 7.0 | C.murc_hap1_03 |
| chain0248 | 0.21 | left out by the new one | c6:g10 | leans c0:g02 | 10.3 | 2.8 | C.murc_hap1_09 |
| chain0250 | 0.21 | left out by the new one | c8:both | leans c6:g17 | 145.9 | 0.5 | C.murc_hap1_03 |
| chain0251 | 0.21 | left out by the new one | c8:g17 | leans c6:g17 | 10.2 | 0.0 | C.murc_hap1_03 |
| chain0253 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 12.3 | 0.0 | C.murc_hap1_03 |
| chain0254 | 0.20 | left out by the new one | c8:g17 | leans c6:g18 | 3.5 | 0.0 | C.murc_hap1_03 |
| chain0258 | 0.20 | placed only by the new one | . | c1:g03 | 4.7 | 5.9 | C.murc_hap1_06 |
| chain0263 | 0.19 | left out by the new one | c6:g10 | leans c5:g14 | 1.3 | 1.5 | C.murc_hap1_08 |

### Chains placed otherwise than in hic_group.py

239 chains: left out by the new one 18.7 Mb, other chromosome 10.8 Mb, other haplotype 10.5 Mb, placed only by the new one 9.0 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0060 | 3.58 | other haplotype | c8:g18 | c6:g18 | 148.3 | 41.9 | C.murc_hap1_03 |
| chain0061 | 3.58 | other haplotype | c8:g17 | c6:g17 | 161.2 | 48.9 | C.murc_hap1_03 |
| chain0089 | 2.35 | other chromosome | c8:g17 | c8:g15 | 42.0 | 44.2 | C.murc_hap1_03 |
| chain0094 | 2.18 | other chromosome | c8:g18 | c8:g16 | 50.3 | 43.8 | C.murc_hap1_03 |
| chain0096 | 2.04 | other chromosome | c8:g18 | c8:g16 | 63.3 | 39.4 | C.murc_hap1_03 |
| chain0097 | 2.01 | other chromosome | c8:g17 | c8:g15 | 67.2 | 40.8 | C.murc_hap1_03 |
| chain0130 | 1.07 | other chromosome | c8:g17 | c8:g15 | 53.1 | 29.7 | C.murc_hap1_03 |
| chain0131 | 1.05 | other chromosome | c8:g18 | c8:g16 | 63.1 | 28.1 | C.murc_hap1_03 |
| chain0144 | 0.71 | left out by the new one | c0:g01 | leans c1:g03 | 315.1 | 2.6 | C.murc_hap1_05 |
| chain0167 | 0.53 | placed only by the new one | . | c0:g02 | 179.4 | 23.8 | C.murc_hap1_09 |
| chain0175 | 0.49 | placed only by the new one | . | c8:both | 14.7 | . | C.murc_hap1_03 |
| chain0176 | 0.48 | placed only by the new one | . | c8:both | 58.4 | . | C.murc_hap1_03 |
| chain0178 | 0.47 | left out by the new one | c5:g13 | leans c7:g12 | 115.8 | 2.5 | C.murc_hap1_06 |
| chain0185 | 0.43 | left out by the new one | c8:g18 | leans small_set:. | 25.6 | 24.0 | C.murc_hap1_03 |
| chain0189 | 0.40 | left out by the new one | c8:g17 | leans small_set:. | 23.0 | 24.0 | C.murc_hap1_03 |
| chain0197 | 0.38 | other haplotype | c4:g11 | c4:g10 | 149.5 | 20.0 | C.murc_hap1_01 |
| chain0207 | 0.33 | placed only by the new one | . | c8:both | 72.8 | . | C.murc_hap1_03 |
| chain0213 | 0.31 | other haplotype | c4:g12 | c4:g09 | 103.4 | 22.8 | C.murc_hap1_01 |
| chain0218 | 0.30 | placed only by the new one | . | c2:g07 | 8.7 | 3.9 | . |
| chain0221 | 0.27 | left out by the new one | c8:both | leans small_set | 27.7 | . | C.murc_hap1_03 |
| chain0222 | 0.26 | placed only by the new one | . | c2:g05 | 3.3 | 3.8 | . |
| chain0226 | 0.25 | placed only by the new one | . | c2:g07 | 9.0 | 4.4 | . |
| chain0227 | 0.25 | placed only by the new one | . | c8:both | 79.9 | . | C.murc_hap1_03 |
| chain0228 | 0.25 | left out by the new one | c8:g17 | leans c8:g16 | 5.7 | 0.0 | C.murc_hap1_03 |
| chain0229 | 0.25 | left out by the new one | c8:g18 | leans c8:g16 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.24 | placed only by the new one | . | c0:g01 | 214.9 | 3.5 | C.murc_hap1_09 |
| chain0232 | 0.24 | left out by the new one | c0:g02 | leans c1:g04 | 2.4 | 3.1 | C.murc_hap1_05 |
| chain0234 | 0.23 | other haplotype | c4:g12 | c4:g09 | 16.9 | 11.3 | C.murc_hap1_01 |
| chain0235 | 0.23 | placed only by the new one | . | c8:both | 63.7 | . | C.murc_hap1_03 |
| chain0236 | 0.23 | left out by the new one | c8:g18 | leans c8:g15 | 2.9 | 1.4 | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c6:g18 | 6.8 | 0.0 | C.murc_hap1_03 |
| chain0244 | 0.22 | left out by the new one | c8:both | leans small_set | 10.7 | . | C.murc_hap1_03 |
| chain0247 | 0.22 | other haplotype | c8:g17 | c6:g17 | 8.5 | 7.0 | C.murc_hap1_03 |
| chain0248 | 0.21 | left out by the new one | c6:g10 | leans c0:g02 | 10.3 | 2.8 | C.murc_hap1_09 |
| chain0251 | 0.21 | left out by the new one | c8:g17 | leans c6:g17 | 10.2 | 0.0 | C.murc_hap1_03 |
| chain0253 | 0.21 | left out by the new one | c8:g18 | leans c6:g18 | 12.3 | 0.0 | C.murc_hap1_03 |
| chain0254 | 0.20 | left out by the new one | c8:g17 | leans c6:g18 | 3.5 | 0.0 | C.murc_hap1_03 |
| chain0258 | 0.20 | placed only by the new one | . | c1:g03 | 4.7 | 5.9 | C.murc_hap1_06 |
| chain0263 | 0.19 | left out by the new one | c6:g10 | leans c5:g14 | 1.3 | 1.5 | C.murc_hap1_08 |
| chain0264 | 0.19 | placed only by the new one | . | c8:g16 | 5.5 | 3.7 | C.murc_hap1_03 |

## Ordering

order_count.py took 10 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 549 | 466 | 29 | -10,562 | 445 of 476 |
| after edits | 545 | 467 | 30 | -2,994 | 450 of 473 |
| order_count.py | 549 | 467 | 30 | 0 | 452 of 476 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): homolog_against 12, uncertain 6, telomere_against_hic 5, few_pairs 3, link_against_hic 3, pile_up 2, link_left_out 1. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

18 of 531.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0295+ | 0.3 | 4 of 2.8 | 101 | chain0009:C.murc_hap1_05:32.9 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0295- | 0.3 | 9 of 5.3 | 101 | chain0057:C.murc_hap1_05:25.0 chain0295:C.murc_hap1_05:26.7 |
| g04 | chain0055+\|chain0083- | 1.2 | 3 of 1.1 | 2,278 | chain0083:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0170.g04- | 1.2 | 8 of 37.3 | 2,278 | chain0170.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0082+ | 72.8 | 0 of 4.5 | 2,278 | chain0062:C.murc_hap1_04:0.2 chain0082:C.murc_hap1_04:0.3 |
| g04 | chain0083+\|chain0224- | 1.3 | 0 of 7.3 | 2,278 | chain0083:C.murc_hap1_05:8.7 chain0224:C.murc_hap1_09:13.4 |
| g04 | chain0170.g04+\|chain0349+ | 19.1 | 196 of 125.4 | 2,278 | chain0170.g04:C.murc_hap1_09:13.6 chain0349:C.murc_hap1_02:33.9 |
| g04 | chain0215.g04+\|chain0349- | link | . | 2,278 | chain0215.g04:C.murc_hap1_09:13.6 chain0349:C.murc_hap1_02:33.9 |
| g05 | chain0019+\|chain0067+ | 78.8 | 31 of 106.9 | 232 | chain0019:C.murc_hap1_08:14.4 chain0067:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0459- | 149.2 | 0 of 5.3 | 62 | chain0459:C.murc_hap1_09:13.2 |
| g10 | chain0087+\|chain0170.g10- | 149.2 | 14 of 97.7 | 62 | chain0170.g10:C.murc_hap1_09:13.6 |
| g12 | chain0171+\|chain0291- | 101.9 | 586 of 143.5 | 300 | chain0171:C.murc_hap1_01:28.4 chain0291:C.murc_hap1_01:28.1 |
| g16 | chain0103.g16-\|chain0507+ | 382.9 | 524 of 194.1 | 0 | chain0103.g16:C.murc_hap1_07:28.2 chain0507:C.murc_hap1_07:29.1 |
| g16 | chain0284.g16+\|chain0507- | link | . | 0 | chain0284.g16:C.murc_hap1_07:29.2 chain0507:C.murc_hap1_07:29.1 |
| g17 | chain0180.g17+\|chain0457+ | link | . | 0 | chain0180.g17:C.murc_hap1_03:13.5 chain0457:C.murc_hap1_03:13.7 |
| g17 | chain0196.g17+\|chain0457- | 387.1 | 92 of 54.2 | 0 | chain0196.g17:C.murc_hap1_03:13.9 chain0457:C.murc_hap1_03:13.7 |
| g18 | chain0094+\|chain0131+ | 7.6 | 31 of 115.0 | 21 | chain0094:C.murc_hap1_03:1.2 chain0131:C.murc_hap1_03:2.9 |
| g18 | chain0094-\|chain0494- | 0.1 | 1 of 10.2 | 21 | chain0094:C.murc_hap1_03:1.2 chain0494:C.murc_hap1_03:6.3 |

### Junctions of order_count.py that are not in hic_order.py

18 of 531.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0295+ | 0.3 | 4 of 2.8 | 489 | chain0009:C.murc_hap1_05:32.9 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0295- | 0.3 | 9 of 5.3 | 489 | chain0057:C.murc_hap1_05:25.0 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0205.g01-\|chain0380- | 127.8 | 242 of 126.3 | 489 | chain0205.g01:C.murc_hap1_05:20.7 chain0380:C.murc_hap1_08:29.9 |
| g01 | chain0372-\|chain0520+ | 93.2 | 32 of 39.4 | 489 | chain0372:C.murc_hap1_05:21.2 chain0520:C.murc_hap1_05:21.6 |
| g04 | chain0055+\|chain0083- | 1.2 | 3 of 1.1 | 2,278 | chain0083:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0170.g04- | 1.2 | 8 of 37.3 | 2,278 | chain0170.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0082+ | 72.8 | 0 of 4.5 | 2,278 | chain0062:C.murc_hap1_04:0.2 chain0082:C.murc_hap1_04:0.3 |
| g04 | chain0083+\|chain0224- | 1.3 | 0 of 7.3 | 2,278 | chain0083:C.murc_hap1_05:8.7 chain0224:C.murc_hap1_09:13.4 |
| g04 | chain0170.g04+\|chain0349+ | 19.1 | 196 of 125.4 | 2,278 | chain0170.g04:C.murc_hap1_09:13.6 chain0349:C.murc_hap1_02:33.9 |
| g04 | chain0215.g04+\|chain0349- | link | . | 2,278 | chain0215.g04:C.murc_hap1_09:13.6 chain0349:C.murc_hap1_02:33.9 |
| g05 | chain0019+\|chain0067+ | 78.8 | 31 of 106.9 | 232 | chain0019:C.murc_hap1_08:14.4 chain0067:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0459- | 149.2 | 0 of 5.3 | 62 | chain0459:C.murc_hap1_09:13.2 |
| g10 | chain0087+\|chain0170.g10- | 149.2 | 14 of 97.7 | 62 | chain0170.g10:C.murc_hap1_09:13.6 |
| g12 | chain0171+\|chain0291- | 101.9 | 586 of 143.5 | 300 | chain0171:C.murc_hap1_01:28.4 chain0291:C.murc_hap1_01:28.1 |
| g16 | chain0103.g16-\|chain0507+ | 382.9 | 524 of 194.1 | 1,827 | chain0103.g16:C.murc_hap1_07:28.2 chain0507:C.murc_hap1_07:29.1 |
| g16 | chain0266.g16+\|chain0532+ | 382.9 | 45 of 68.2 | 1,827 | chain0266.g16:C.murc_hap1_07:26.4 chain0532:C.murc_hap1_07:26.3 |
| g17 | chain0099.g17-\|chain0337- | link | . | 5,373 | chain0099.g17:C.murc_hap1_03:29.5 chain0337:C.murc_hap1_03:30.8 |
| g17 | chain0519-\|chain0555- | 9182.3 | 5 of 3.8 | 5,373 | chain0519:C.murc_hap1_03:32.0 chain0555:C.murc_hap1_03:31.9 |

