# Count-based grouping and ordering against the build, WatsonsChoice

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Ordering

order_count.py took 15 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 562 | 466 | 30 | -3,710 | 449 of 482 |
| after edits | 559 | 466 | 30 | -4,625 | 453 of 480 |
| order_count.py | 562 | 466 | 30 | -1,137 | 447 of 482 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): link_left_out 26, uncertain 22, homolog_against 16, few_pairs 8, telomere_against_hic 5, link_against_hic 3. Proposals from the homologs: 2.

### Junctions of order_count.py that are not in after edits

38 of 544.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over after edits in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0297+ | 0.3 | 4 of 2.7 | -860 | chain0009:C.murc_hap1_05:32.9 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0297- | 0.3 | 9 of 5.3 | -860 | chain0057:C.murc_hap1_05:25.0 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0122+\|chain0279+ | 1.9 | 201 of 185.2 | -860 | chain0122:C.murc_hap1_05:9.9 chain0279:C.murc_hap1_05:12.1 |
| g01 | chain0166+\|chain0493- | 1.9 | 31 of 79.0 | -860 | chain0166:C.murc_hap1_05:11.0 chain0493:C.murc_hap1_05:12.0 |
| g01 | chain0248-\|chain0422+ | link | . | -860 | chain0248:C.murc_hap1_05:12.4 chain0422:C.murc_hap1_05:11.9 |
| g02 | chain0050-\|chain0123+ | 1586.6 | 107 of 127.9 | 24 | chain0050:C.murc_hap1_05:4.0 chain0123:C.murc_hap1_05:1.3 |
| g02 | chain0344+\|chain0570+ | link | . | 24 | chain0344:C.murc_hap1_05:11.7 chain0570:C.murc_hap1_05:11.8 |
| g02 | chain0379.g02+\|chain0570- | 574.9 | 1 of 6.4 | 24 | chain0379.g02:C.murc_hap1_05:11.8 chain0570:C.murc_hap1_05:11.8 |
| g04 | chain0055+\|chain0084- | 0.9 | 3 of 1.1 | 2,023 | chain0084:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0171.g04- | 0.9 | 8 of 37.2 | 2,023 | chain0171.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0083+ | 73.2 | 0 of 4.5 | 2,023 | chain0062:C.murc_hap1_04:0.2 chain0083:C.murc_hap1_04:0.3 |
| g04 | chain0084+\|chain0226- | 0.9 | 0 of 5.9 | 2,023 | chain0084:C.murc_hap1_05:8.7 chain0226:C.murc_hap1_09:13.4 |
| g04 | chain0099-\|chain0310b.g04- | 0.2 | 51 of 70.2 | 2,023 | chain0099:C.murc_hap1_09:3.3 chain0310b.g04:C.murc_hap1_09:4.3 |
| g04 | chain0310b.g04+\|chain0324.g04- | 0.2 | 24 of 26.5 | 2,023 | chain0310b.g04:C.murc_hap1_09:4.3 chain0324.g04:C.murc_hap1_09:4.5 |
| g05 | chain0018+\|chain0068+ | 82.8 | 31 of 106.2 | 236 | chain0018:C.murc_hap1_08:14.4 chain0068:C.murc_hap1_04:0.2 |
| g10 | chain0023-\|chain0364+ | 2.1 | 88 of 131.0 | -258 | chain0023:C.murc_hap1_09:21.2 chain0364:C.murc_hap1_09:24.6 |
| g10 | chain0043-\|chain0249.g10- | link | . | -258 | chain0043:C.murc_hap1_09:27.0 chain0249.g10:C.murc_hap1_09:24.5 |
| g10 | chain0059+\|chain0309- | 18.8 | 1 of 12.0 | -258 | chain0309:C.murc_hap1_08:11.7 |
| g10 | chain0088+\|chain0350+ | 4.1 | 0 of 12.0 | -258 | chain0350:C.murc_hap1_02:33.9 |
| g10 | chain0171.g10-\|chain0350- | 4.1 | 201 of 184.1 | -258 | chain0171.g10:C.murc_hap1_09:13.6 chain0350:C.murc_hap1_02:33.9 |
| g10 | chain0193.g10-\|chain0364- | 2.1 | 113 of 245.0 | -258 | chain0193.g10:C.murc_hap1_09:24.1 chain0364:C.murc_hap1_09:24.6 |
| g12 | chain0008+\|chain0304- | 12.1 | 4 of 19.3 | 1,781 | chain0008:C.murc_hap1_01:10.9 chain0304:C.murc_hap1_01:15.8 |
| g12 | chain0020b.g12-\|chain0404+ | 9.0 | 109 of 48.3 | 1,781 | chain0020b.g12:C.murc_hap1_01:5.3 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0077+\|chain0404- | 9.0 | 79 of 46.6 | 1,781 | chain0077:C.murc_hap1_01:3.9 chain0404:C.murc_hap1_01:5.3 |
| g12 | chain0172+\|chain0293- | 105.5 | 586 of 143.2 | 1,781 | chain0172:C.murc_hap1_01:28.4 chain0293:C.murc_hap1_01:28.1 |
| g12 | chain0268-\|chain0314+ | 12.1 | 25 of 87.8 | 1,781 | chain0268:C.murc_hap1_01:16.8 chain0314:C.murc_hap1_01:16.3 |
| g12 | chain0314-\|chain0359+ | 20.9 | 238 of 116.0 | 1,781 | chain0314:C.murc_hap1_01:16.3 chain0359:C.murc_hap1_01:16.6 |
| g13 | chain0010b.g13+\|chain0423- | 89.4 | 197 of 110.3 | 459 | chain0010b.g13:C.murc_hap1_06:12.4 chain0423:C.murc_hap1_06:12.2 |
| g13 | chain0180+\|chain0180c.g13- | 13.8 | 465 of 273.6 | 459 | chain0180:C.murc_hap1_06:11.9 chain0180c.g13:C.murc_hap1_06:11.7 |
| g13 | chain0180c.g13+\|chain0486+ | 13.8 | 160 of 91.6 | 459 | chain0180c.g13:C.murc_hap1_06:11.7 chain0486:C.murc_hap1_06:11.5 |
| g15 | chain0045-\|chain0111- | 30.1 | 21 of 21.1 | 82 | chain0045:C.murc_hap1_04:0.1 chain0111:C.murc_hap1_04:0.1 |
| g15 | chain0112.g15-\|chain0464+ | 0.0 | 5 of 45.5 | 82 | chain0112.g15:C.murc_hap1_07:7.6 chain0464:C.murc_hap1_07:12.6 |
| g15 | chain0421+\|chain0464- | 0.0 | 0 of 1.4 | 82 | chain0421:C.murc_hap1_07:6.7 chain0464:C.murc_hap1_07:12.6 |
| g17 | chain0191-\|chain0463- | 2.4 | 2 of 27.2 | 0 | chain0191:C.murc_hap1_03:8.6 chain0463:C.murc_hap1_03:13.7 |
| g17 | chain0415-\|chain0463+ | 2.4 | 1 of 20.1 | 0 | chain0415:C.murc_hap1_03:8.9 chain0463:C.murc_hap1_03:13.7 |
| g18 | chain0095+\|chain0178.g18- | 1.0 | 59 of 301.8 | 1 | chain0095:C.murc_hap1_03:1.2 chain0178.g18:C.murc_hap1_03:6.8 |
| g18 | chain0095-\|chain0523+ | 2.7 | 40 of 82.3 | 1 | chain0095:C.murc_hap1_03:1.2 chain0523:C.murc_hap1_03:6.5 |
| g18 | chain0132+\|chain0502+ | 0.0 | 0 of 8.2 | 1 | chain0132:C.murc_hap1_03:2.9 chain0502:C.murc_hap1_03:6.3 |

### Junctions of order_count.py that are not in hic_order.py

38 of 544.

| group | junction | confidence | Hi-C pairs seen of expected | Hi-C score over hic_order.py in this group | reference positions (Mb) |
|---|---|---|---|---|---|
| g01 | chain0009-\|chain0297+ | 0.3 | 4 of 2.7 | -860 | chain0009:C.murc_hap1_05:32.9 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0057+\|chain0297- | 0.3 | 9 of 5.3 | -860 | chain0057:C.murc_hap1_05:25.0 chain0297:C.murc_hap1_05:26.7 |
| g01 | chain0122+\|chain0279+ | 1.9 | 201 of 185.2 | -860 | chain0122:C.murc_hap1_05:9.9 chain0279:C.murc_hap1_05:12.1 |
| g01 | chain0166+\|chain0493- | 1.9 | 31 of 79.0 | -860 | chain0166:C.murc_hap1_05:11.0 chain0493:C.murc_hap1_05:12.0 |
| g01 | chain0248-\|chain0422+ | link | . | -860 | chain0248:C.murc_hap1_05:12.4 chain0422:C.murc_hap1_05:11.9 |
| g02 | chain0050-\|chain0123+ | 1586.6 | 107 of 127.9 | 569 | chain0050:C.murc_hap1_05:4.0 chain0123:C.murc_hap1_05:1.3 |
| g02 | chain0206.g02-\|chain0384- | 7.5 | 112 of 126.1 | 569 | chain0206.g02:C.murc_hap1_05:20.7 chain0384:C.murc_hap1_08:29.9 |
| g02 | chain0261+\|chain0500- | 185.1 | 57 of 63.5 | 569 | chain0261:C.murc_hap1_06:18.7 chain0500:C.murc_hap1_05:21.7 |
| g02 | chain0280+\|chain0336+ | 7.5 | 107 of 123.8 | 569 | chain0280:C.murc_hap1_05:20.3 chain0336:C.murc_hap1_05:20.0 |
| g02 | chain0344+\|chain0570+ | link | . | 569 | chain0344:C.murc_hap1_05:11.7 chain0570:C.murc_hap1_05:11.8 |
| g02 | chain0379.g02+\|chain0570- | 574.9 | 1 of 6.4 | 569 | chain0379.g02:C.murc_hap1_05:11.8 chain0570:C.murc_hap1_05:11.8 |
| g04 | chain0055+\|chain0084- | 0.9 | 3 of 1.1 | 2,023 | chain0084:C.murc_hap1_05:8.7 |
| g04 | chain0055-\|chain0171.g04- | 0.9 | 8 of 37.2 | 2,023 | chain0171.g04:C.murc_hap1_09:13.6 |
| g04 | chain0062-\|chain0083+ | 73.2 | 0 of 4.5 | 2,023 | chain0062:C.murc_hap1_04:0.2 chain0083:C.murc_hap1_04:0.3 |
| g04 | chain0084+\|chain0226- | 0.9 | 0 of 5.9 | 2,023 | chain0084:C.murc_hap1_05:8.7 chain0226:C.murc_hap1_09:13.4 |
| g04 | chain0099-\|chain0310b.g04- | 0.2 | 51 of 70.2 | 2,023 | chain0099:C.murc_hap1_09:3.3 chain0310b.g04:C.murc_hap1_09:4.3 |
| g04 | chain0310b.g04+\|chain0324.g04- | 0.2 | 24 of 26.5 | 2,023 | chain0310b.g04:C.murc_hap1_09:4.3 chain0324.g04:C.murc_hap1_09:4.5 |
| g05 | chain0018+\|chain0068+ | 82.8 | 31 of 106.2 | 236 | chain0018:C.murc_hap1_08:14.4 chain0068:C.murc_hap1_04:0.2 |
| g10 | chain0023-\|chain0364+ | 2.1 | 88 of 131.0 | -258 | chain0023:C.murc_hap1_09:21.2 chain0364:C.murc_hap1_09:24.6 |
| g10 | chain0043-\|chain0249.g10- | link | . | -258 | chain0043:C.murc_hap1_09:27.0 chain0249.g10:C.murc_hap1_09:24.5 |
| g10 | chain0059+\|chain0309- | 18.8 | 1 of 12.0 | -258 | chain0309:C.murc_hap1_08:11.7 |
| g10 | chain0088+\|chain0350+ | 4.1 | 0 of 12.0 | -258 | chain0350:C.murc_hap1_02:33.9 |
| g10 | chain0193.g10-\|chain0364- | 2.1 | 113 of 245.0 | -258 | chain0193.g10:C.murc_hap1_09:24.1 chain0364:C.murc_hap1_09:24.6 |
| g12 | chain0008+\|chain0304- | 12.1 | 4 of 19.3 | 342 | chain0008:C.murc_hap1_01:10.9 chain0304:C.murc_hap1_01:15.8 |
| g12 | chain0172+\|chain0293- | 105.5 | 586 of 143.2 | 342 | chain0172:C.murc_hap1_01:28.4 chain0293:C.murc_hap1_01:28.1 |
| g12 | chain0268-\|chain0314+ | 12.1 | 25 of 87.8 | 342 | chain0268:C.murc_hap1_01:16.8 chain0314:C.murc_hap1_01:16.3 |
| g13 | chain0010b.g13+\|chain0423- | 89.4 | 197 of 110.3 | 459 | chain0010b.g13:C.murc_hap1_06:12.4 chain0423:C.murc_hap1_06:12.2 |
| g13 | chain0180+\|chain0180c.g13- | 13.8 | 465 of 273.6 | 459 | chain0180:C.murc_hap1_06:11.9 chain0180c.g13:C.murc_hap1_06:11.7 |
| g13 | chain0180c.g13+\|chain0486+ | 13.8 | 160 of 91.6 | 459 | chain0180c.g13:C.murc_hap1_06:11.7 chain0486:C.murc_hap1_06:11.5 |
| g15 | chain0045-\|chain0111- | 30.1 | 21 of 21.1 | 82 | chain0045:C.murc_hap1_04:0.1 chain0111:C.murc_hap1_04:0.1 |
| g15 | chain0112.g15-\|chain0464+ | 0.0 | 5 of 45.5 | 82 | chain0112.g15:C.murc_hap1_07:7.6 chain0464:C.murc_hap1_07:12.6 |
| g15 | chain0421+\|chain0464- | 0.0 | 0 of 1.4 | 82 | chain0421:C.murc_hap1_07:6.7 chain0464:C.murc_hap1_07:12.6 |
| g17 | chain0182.g17+\|chain0198.g17+ | link | . | 0 | chain0182.g17:C.murc_hap1_03:13.5 chain0198.g17:C.murc_hap1_03:13.9 |
| g17 | chain0191-\|chain0463- | 2.4 | 2 of 27.2 | 0 | chain0191:C.murc_hap1_03:8.6 chain0463:C.murc_hap1_03:13.7 |
| g17 | chain0415-\|chain0463+ | 2.4 | 1 of 20.1 | 0 | chain0415:C.murc_hap1_03:8.9 chain0463:C.murc_hap1_03:13.7 |
| g18 | chain0095+\|chain0178.g18- | 1.0 | 59 of 301.8 | -20 | chain0095:C.murc_hap1_03:1.2 chain0178.g18:C.murc_hap1_03:6.8 |
| g18 | chain0095-\|chain0523+ | 2.7 | 40 of 82.3 | -20 | chain0095:C.murc_hap1_03:1.2 chain0523:C.murc_hap1_03:6.5 |
| g18 | chain0132+\|chain0502+ | 0.0 | 0 of 8.2 | -20 | chain0132:C.murc_hap1_03:2.9 chain0502:C.murc_hap1_03:6.3 |

