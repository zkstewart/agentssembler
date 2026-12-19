# Count-based grouping and ordering against the build, WatsonsChoice

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Ordering

order_count.py took 13 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 549 | 466 | 29 | -10,177 | 445 of 476 |
| after edits | 545 | 467 | 30 | -2,610 | 450 of 473 |
| order_count.py | 549 | 467 | 30 | 0 | 443 of 476 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): link_left_out 30, homolog_against 16, uncertain 13, telomere_against_hic 6, few_pairs 6, link_against_hic 3. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

20 of 531.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0295+ | 0.3 | 4 of 2.8 | 101 | chain0009:C.murc_hap1_05:32.9 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0295- | 0.3 | 9 of 5.3 | 101 | chain0057:C.murc_hap1_05:25.0 chain0295:C.murc_hap1_05:26.7 |
| g04 | chain0026-\|chain0362- | 0.9 | 77 of 178.5 | 1,894 | chain0026:C.murc_hap1_09:21.1 chain0362:C.murc_hap1_09:24.6 |
| g04 | chain0046-\|chain0246.g04- | link | . | 1,894 | chain0046:C.murc_hap1_09:27.0 chain0246.g04:C.murc_hap1_09:24.5 |
| g04 | chain0055+\|chain0083- | 0.3 | 3 of 1.1 | 1,894 | chain0083:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0349+ | 0.3 | 1 of 4.6 | 1,894 | chain0349:C.murc_hap1_02:33.9 |
| g04 | chain0062-\|chain0082+ | 72.7 | 0 of 4.5 | 1,894 | chain0062:C.murc_hap1_04:0.2 chain0082:C.murc_hap1_04:0.3 |
| g04 | chain0083+\|chain0224- | 0.3 | 0 of 7.3 | 1,894 | chain0083:C.murc_hap1_05:8.7 chain0224:C.murc_hap1_09:13.4 |
| g04 | chain0170.g04-\|chain0349- | 3.6 | 201 of 184.4 | 1,894 | chain0170.g04:C.murc_hap1_09:13.6 chain0349:C.murc_hap1_02:33.9 |
| g04 | chain0191.g04-\|chain0362+ | 0.9 | 126 of 237.8 | 1,894 | chain0191.g04:C.murc_hap1_09:24.1 chain0362:C.murc_hap1_09:24.6 |
| g05 | chain0019+\|chain0067+ | 78.8 | 31 of 106.9 | 232 | chain0019:C.murc_hap1_08:14.4 chain0067:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0459- | 149.2 | 0 of 5.3 | 62 | chain0459:C.murc_hap1_09:13.2 |
| g10 | chain0087+\|chain0170.g10- | 149.2 | 14 of 97.7 | 62 | chain0170.g10:C.murc_hap1_09:13.6 |
| g12 | chain0171+\|chain0291- | 101.9 | 586 of 143.5 | 300 | chain0171:C.murc_hap1_01:28.4 chain0291:C.murc_hap1_01:28.1 |
| g16 | chain0266.g16+\|chain0507+ | 0.3 | 3 of 99.5 | 0 | chain0266.g16:C.murc_hap1_07:26.4 chain0507:C.murc_hap1_07:29.1 |
| g16 | chain0507-\|chain0532+ | 0.3 | 5 of 35.5 | 0 | chain0507:C.murc_hap1_07:29.1 chain0532:C.murc_hap1_07:26.3 |
| g17 | chain0189-\|chain0457- | 2.4 | 2 of 27.2 | 0 | chain0189:C.murc_hap1_03:8.6 chain0457:C.murc_hap1_03:13.7 |
| g17 | chain0411-\|chain0457+ | 2.4 | 1 of 20.1 | 0 | chain0411:C.murc_hap1_03:8.9 chain0457:C.murc_hap1_03:13.7 |
| g18 | chain0094+\|chain0131+ | 7.6 | 31 of 115.0 | 21 | chain0094:C.murc_hap1_03:1.2 chain0131:C.murc_hap1_03:2.9 |
| g18 | chain0094-\|chain0494- | 0.1 | 1 of 10.2 | 21 | chain0094:C.murc_hap1_03:1.2 chain0494:C.murc_hap1_03:6.3 |

### Junctions of order_count.py that are not in hic_order.py

22 of 531.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0295+ | 0.3 | 4 of 2.8 | 489 | chain0009:C.murc_hap1_05:32.9 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0295- | 0.3 | 9 of 5.3 | 489 | chain0057:C.murc_hap1_05:25.0 chain0295:C.murc_hap1_05:26.7 |
| g01 | chain0205.g01-\|chain0380- | 127.8 | 242 of 126.3 | 489 | chain0205.g01:C.murc_hap1_05:20.7 chain0380:C.murc_hap1_08:29.9 |
| g01 | chain0372-\|chain0520+ | 93.2 | 32 of 39.4 | 489 | chain0372:C.murc_hap1_05:21.2 chain0520:C.murc_hap1_05:21.6 |
| g04 | chain0026-\|chain0362- | 0.9 | 77 of 178.5 | 1,894 | chain0026:C.murc_hap1_09:21.1 chain0362:C.murc_hap1_09:24.6 |
| g04 | chain0046-\|chain0246.g04- | link | . | 1,894 | chain0046:C.murc_hap1_09:27.0 chain0246.g04:C.murc_hap1_09:24.5 |
| g04 | chain0055+\|chain0083- | 0.3 | 3 of 1.1 | 1,894 | chain0083:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0349+ | 0.3 | 1 of 4.6 | 1,894 | chain0349:C.murc_hap1_02:33.9 |
| g04 | chain0062-\|chain0082+ | 72.7 | 0 of 4.5 | 1,894 | chain0062:C.murc_hap1_04:0.2 chain0082:C.murc_hap1_04:0.3 |
| g04 | chain0083+\|chain0224- | 0.3 | 0 of 7.3 | 1,894 | chain0083:C.murc_hap1_05:8.7 chain0224:C.murc_hap1_09:13.4 |
| g04 | chain0191.g04-\|chain0362+ | 0.9 | 126 of 237.8 | 1,894 | chain0191.g04:C.murc_hap1_09:24.1 chain0362:C.murc_hap1_09:24.6 |
| g05 | chain0019+\|chain0067+ | 78.8 | 31 of 106.9 | 232 | chain0019:C.murc_hap1_08:14.4 chain0067:C.murc_hap1_04:0.2 |
| g10 | chain0059+\|chain0459- | 149.2 | 0 of 5.3 | 62 | chain0459:C.murc_hap1_09:13.2 |
| g10 | chain0087+\|chain0170.g10- | 149.2 | 14 of 97.7 | 62 | chain0170.g10:C.murc_hap1_09:13.6 |
| g12 | chain0171+\|chain0291- | 101.9 | 586 of 143.5 | 300 | chain0171:C.murc_hap1_01:28.4 chain0291:C.murc_hap1_01:28.1 |
| g16 | chain0103.g16-\|chain0284.g16+ | link | . | 1,827 | chain0103.g16:C.murc_hap1_07:28.2 chain0284.g16:C.murc_hap1_07:29.2 |
| g16 | chain0507-\|chain0532+ | 0.3 | 5 of 35.5 | 1,827 | chain0507:C.murc_hap1_07:29.1 chain0532:C.murc_hap1_07:26.3 |
| g17 | chain0099.g17-\|chain0337- | link | . | 5,373 | chain0099.g17:C.murc_hap1_03:29.5 chain0337:C.murc_hap1_03:30.8 |
| g17 | chain0180.g17+\|chain0196.g17+ | link | . | 5,373 | chain0180.g17:C.murc_hap1_03:13.5 chain0196.g17:C.murc_hap1_03:13.9 |
| g17 | chain0189-\|chain0457- | 2.4 | 2 of 27.2 | 5,373 | chain0189:C.murc_hap1_03:8.6 chain0457:C.murc_hap1_03:13.7 |
| g17 | chain0411-\|chain0457+ | 2.4 | 1 of 20.1 | 5,373 | chain0411:C.murc_hap1_03:8.9 chain0457:C.murc_hap1_03:13.7 |
| g17 | chain0519-\|chain0555- | 329.6 | 5 of 3.8 | 5,373 | chain0519:C.murc_hap1_03:32.0 chain0555:C.murc_hap1_03:31.9 |

