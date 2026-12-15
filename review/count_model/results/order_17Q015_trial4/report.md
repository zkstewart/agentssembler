# Count-based grouping and ordering against the build, 17Q015

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Ordering

order_count.py took 3 s for 18 groups, on the build's own groups and links.

|  | chains ordered | links honoured | telomeres facing out | Hi-C score below the best, over all groups | neighbours that agree with the reference |
|---|---|---|---|---|---|
| hic_order.py | 195 | 130 | 27 | -3,116 | 147 of 157 |
| after edits | 195 | 130 | 27 | -325 | 151 of 157 |
| order_count.py | 195 | 130 | 27 | -617 | 147 of 157 |

The Hi-C score is order_count.py's own, so it favours order_count.py by construction. It leaves out links and telomeres: another order may score higher in a group because it breaks a link or turns a telomere in. If it does neither and still scores higher, order_count.py's search missed it, which is worth reporting. Where an edited order scores lower, the Hi-C and the edit disagree.

Flags (flags.tsv): uncertain 23, link_left_out 19, telomere_against_hic 2, link_against_hic 2, few_pairs 1, homolog_against 1. Proposals from the homologs: 0.

### Junctions of order_count.py that are not in after edits

18 of 177.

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
| g15 | chain0110+\|chain0116.g15- | link | . | -184 | chain0110:C.murc_hap1_06:0.4 chain0116.g15:C.murc_hap1_06:0.6 |
| g15 | chain0131+\|chain0226+ | 47.8 | 19 of 49.4 | -184 | chain0131:C.murc_hap1_06:0.4 chain0226:C.murc_hap1_06:0.2 |
| g18 | chain0096.g18+\|chain0157.g18- | link | . | -434 | chain0096.g18:C.murc_hap1_07:6.5 chain0157.g18:C.murc_hap1_07:6.8 |
| g18 | chain0157.g18+\|chain0246- | 33.3 | 14 of 9.9 | -434 | chain0157.g18:C.murc_hap1_07:6.8 chain0246:C.murc_hap1_07:6.8 |
| g18 | chain0246+\|chain0269+ | 33.3 | 0 of 9.0 | -434 | chain0246:C.murc_hap1_07:6.8 chain0269:C.murc_hap1_07:7.5 |

### Junctions of order_count.py that are not in hic_order.py

23 of 177.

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
| g15 | chain0110+\|chain0116.g15- | link | . | -184 | chain0110:C.murc_hap1_06:0.4 chain0116.g15:C.murc_hap1_06:0.6 |
| g15 | chain0131+\|chain0226+ | 47.8 | 19 of 49.4 | -184 | chain0131:C.murc_hap1_06:0.4 chain0226:C.murc_hap1_06:0.2 |
| g16 | chain0093-\|chain0171+ | 4.1 | 159 of 175.1 | 1,491 | chain0093:C.murc_hap1_02:7.9 chain0171:C.murc_hap1_02:8.3 |
| g16 | chain0122+\|chain0168+ | 17.8 | 28 of 21.3 | 1,491 | chain0122:C.murc_hap1_02:3.4 chain0168:C.murc_hap1_02:3.6 |
| g16 | chain0241+\|chain0250- | 0.2 | 2 of 2.5 | 1,491 | chain0241:C.murc_hap1_02:2.1 chain0250:C.murc_hap1_02:1.8 |
| g18 | chain0096.g18+\|chain0157.g18- | link | . | -434 | chain0096.g18:C.murc_hap1_07:6.5 chain0157.g18:C.murc_hap1_07:6.8 |
| g18 | chain0157.g18+\|chain0246- | 33.3 | 14 of 9.9 | -434 | chain0157.g18:C.murc_hap1_07:6.8 chain0246:C.murc_hap1_07:6.8 |
| g18 | chain0246+\|chain0269+ | 33.3 | 0 of 9.0 | -434 | chain0246:C.murc_hap1_07:6.8 chain0269:C.murc_hap1_07:7.5 |

