# Count-based grouping and ordering against the build, WatsonsChoice

agentssembler 0.3.33, commit ecb2ca040433; 9 chromosomes, ploidy 2

## Grouping

group_joint.py took 7 s. Expected: 9 sets, 18 groups.

|  | sets | groups | Mb not in a set | allelic Mb between homologs | within one group (bad) | between sets (bad) | Mb off its set's main reference chromosome |
|---|---|---|---|---|---|---|---|
| hic_group.py | 9 | 18 | 25.0 | 220.3 | 8.0 | 1.9 | 51.3 |
| after edits | 9 | 18 | 23.3 | 220.4 | 7.9 | 1.9 | 51.3 |
| group_joint.py | 9 | 18 | 28.0 | 215.9 | 10.6 | 1.8 | 50.8 |

Warnings of group_joint.py:


### Chains placed otherwise than in after edits

237 chains: left out by the new one 14.9 Mb, placed only by the new one 10.1 Mb, other haplotype 3.1 Mb.

| chain | Mb | difference | after edits | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0168 | 0.53 | placed only by the new one | . | c3:g09 | 156.6 | 36.5 | C.murc_hap1_09 |
| chain0177 | 0.49 | placed only by the new one | . | c2:both | 215.9 | . | C.murc_hap1_03 |
| chain0178 | 0.48 | placed only by the new one | . | c2:both | 224.3 | . | C.murc_hap1_03 |
| chain0208 | 0.33 | placed only by the new one | . | c2:both | 216.7 | . | C.murc_hap1_03 |
| chain0220 | 0.30 | placed only by the new one | . | c1:g08 | 8.6 | 4.5 | . |
| chain0180 | 0.26 | left out by the new one | c5:g13 | leans c8:g14 | 116.4 | 2.5 | C.murc_hap1_06 |
| chain0224 | 0.26 | placed only by the new one | . | c1:g04 | 3.7 | 4.6 | . |
| chain0226 | 0.26 | left out by the new one | c6:g04 | leans c3:g09 | 2.6 | 0.0 | C.murc_hap1_09 |
| chain0228 | 0.25 | placed only by the new one | . | c1:g08 | 9.5 | 5.2 | . |
| chain0229 | 0.25 | placed only by the new one | . | c2:both | 204.7 | . | C.murc_hap1_03 |
| chain0230 | 0.25 | left out by the new one | c8:g17 | leans c2:g18 | 5.3 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.25 | left out by the new one | c8:g18 | leans c2:g18 | 3.4 | 0.0 | C.murc_hap1_03 |
| chain0234 | 0.24 | left out by the new one | c0:g02 | leans c0:g02 | 2.4 | 3.4 | C.murc_hap1_05 |
| chain0237 | 0.23 | placed only by the new one | . | c6:g11 | 136.1 | 26.7 | C.murc_hap1_01 |
| chain0238 | 0.23 | placed only by the new one | . | c2:both | 170.3 | . | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c2:g17 | 5.9 | 1.6 | C.murc_hap1_03 |
| chain0241 | 0.23 | other haplotype | c0:g01 | c0:g02 | 247.6 | 17.3 | C.murc_hap1_05 |
| chain0242 | 0.23 | left out by the new one | c8:g17 | leans c2:g18 | 6.0 | 0.0 | C.murc_hap1_03 |
| chain0244 | 0.23 | placed only by the new one | . | c1:g04 | 3.6 | 3.0 | . |
| chain0251 | 0.21 | left out by the new one | c6:g10 | leans c3:g09 | 11.1 | 2.9 | C.murc_hap1_09 |
| chain0254 | 0.21 | left out by the new one | c8:g18 | leans c2:g18 | 9.9 | 0.0 | C.murc_hap1_03 |
| chain0256 | 0.21 | left out by the new one | c8:g18 | leans c2:g18 | 11.7 | 0.0 | C.murc_hap1_03 |
| chain0257 | 0.20 | left out by the new one | c8:g17 | leans c2:g18 | 3.7 | 0.0 | C.murc_hap1_03 |
| chain0266 | 0.19 | left out by the new one | c6:g10 | leans c7:g16 | 1.3 | 1.7 | C.murc_hap1_08 |
| chain0268 | 0.19 | left out by the new one | c4:g12 | leans c6:g12 | 11.9 | 2.3 | C.murc_hap1_01 |
| chain0275 | 0.18 | placed only by the new one | . | c2:both | 176.9 | . | C.murc_hap1_03 |
| chain0281 | 0.18 | left out by the new one | c8:g18 | leans c2:g17 | 8.9 | 1.5 | C.murc_hap1_03 |
| chain0282 | 0.18 | left out by the new one | c1:g03 | leans c1:g08 | 1.4 | 0.0 | C.murc_hap1_04 |
| chain0287 | 0.17 | placed only by the new one | . | c0:g01 | 9.9 | 9.3 | C.murc_hap1_05 |
| chain0288 | 0.17 | placed only by the new one | . | c1:g04 | 3.8 | 3.3 | . |
| chain0291 | 0.17 | left out by the new one | c7:g15 | leans c0:g01 | 1.8 | 1.7 | C.murc_hap1_07 |
| chain0294 | 0.17 | left out by the new one | c4:g11 | leans c6:g12 | 2.7 | 3.0 | C.murc_hap1_01 |
| chain0296 | 0.17 | other haplotype | c6:g10 | c3:g03 | 11.4 | 8.6 | C.murc_hap1_09 |
| chain0300 | 0.16 | other haplotype | c8:g18 | c2:g17 | 7.0 | 7.0 | C.murc_hap1_03 |
| chain0306 | 0.16 | left out by the new one | c5:g14 | leans c8:g13 | 3.9 | 1.6 | C.murc_hap1_06 |
| chain0307 | 0.16 | left out by the new one | c8:g17 | leans c2:g18 | 5.2 | 0.0 | C.murc_hap1_03 |
| chain0308 | 0.16 | left out by the new one | c8:g17 | leans c2:g18 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0309 | 0.16 | left out by the new one | c6:g10 | leans c4:g05 | 1.9 | 28.9 | C.murc_hap1_08 |
| chain0311 | 0.16 | left out by the new one | c6:g04 | leans c3:g09 | 1.5 | 8.1 | C.murc_hap1_08 |
| chain0312 | 0.16 | left out by the new one | c7:both | leans c7:g15 | 105.3 | 2.9 | C.murc_hap1_07 |

### Chains placed otherwise than in hic_group.py

237 chains: left out by the new one 14.2 Mb, placed only by the new one 11.1 Mb, other haplotype 3.2 Mb.

| chain | Mb | difference | hic_group.py | group_joint.py | set margin | haplotype margin | reference |
|---|---|---|---|---|---|---|---|
| chain0168 | 0.53 | placed only by the new one | . | c3:g09 | 156.6 | 36.5 | C.murc_hap1_09 |
| chain0177 | 0.49 | placed only by the new one | . | c2:both | 215.9 | . | C.murc_hap1_03 |
| chain0178 | 0.48 | placed only by the new one | . | c2:both | 224.3 | . | C.murc_hap1_03 |
| chain0208 | 0.33 | placed only by the new one | . | c2:both | 216.7 | . | C.murc_hap1_03 |
| chain0220 | 0.30 | placed only by the new one | . | c1:g08 | 8.6 | 4.5 | . |
| chain0180 | 0.26 | left out by the new one | c5:g13 | leans c8:g14 | 116.4 | 2.5 | C.murc_hap1_06 |
| chain0224 | 0.26 | placed only by the new one | . | c1:g04 | 3.7 | 4.6 | . |
| chain0226 | 0.26 | left out by the new one | c6:g04 | leans c3:g09 | 2.6 | 0.0 | C.murc_hap1_09 |
| chain0228 | 0.25 | placed only by the new one | . | c1:g08 | 9.5 | 5.2 | . |
| chain0229 | 0.25 | placed only by the new one | . | c2:both | 204.7 | . | C.murc_hap1_03 |
| chain0230 | 0.25 | left out by the new one | c8:g17 | leans c2:g18 | 5.3 | 0.0 | C.murc_hap1_03 |
| chain0231 | 0.25 | left out by the new one | c8:g18 | leans c2:g18 | 3.4 | 0.0 | C.murc_hap1_03 |
| chain0234 | 0.24 | left out by the new one | c0:g02 | leans c0:g02 | 2.4 | 3.4 | C.murc_hap1_05 |
| chain0237 | 0.23 | placed only by the new one | . | c6:g11 | 136.1 | 26.7 | C.murc_hap1_01 |
| chain0238 | 0.23 | placed only by the new one | . | c2:both | 170.3 | . | C.murc_hap1_03 |
| chain0239 | 0.23 | left out by the new one | c8:g18 | leans c2:g17 | 5.9 | 1.6 | C.murc_hap1_03 |
| chain0241 | 0.23 | other haplotype | c0:g01 | c0:g02 | 247.6 | 17.3 | C.murc_hap1_05 |
| chain0242 | 0.23 | left out by the new one | c8:g17 | leans c2:g18 | 6.0 | 0.0 | C.murc_hap1_03 |
| chain0244 | 0.23 | placed only by the new one | . | c1:g04 | 3.6 | 3.0 | . |
| chain0251 | 0.21 | left out by the new one | c6:g10 | leans c3:g09 | 11.1 | 2.9 | C.murc_hap1_09 |
| chain0253 | 0.21 | placed only by the new one | . | c2:g17 | 173.7 | 5.3 | C.murc_hap1_03 |
| chain0254 | 0.21 | left out by the new one | c8:g18 | leans c2:g18 | 9.9 | 0.0 | C.murc_hap1_03 |
| chain0256 | 0.21 | left out by the new one | c8:g18 | leans c2:g18 | 11.7 | 0.0 | C.murc_hap1_03 |
| chain0257 | 0.20 | left out by the new one | c8:g17 | leans c2:g18 | 3.7 | 0.0 | C.murc_hap1_03 |
| chain0266 | 0.19 | left out by the new one | c6:g10 | leans c7:g16 | 1.3 | 1.7 | C.murc_hap1_08 |
| chain0268 | 0.19 | left out by the new one | c4:g12 | leans c6:g12 | 11.9 | 2.3 | C.murc_hap1_01 |
| chain0275 | 0.18 | placed only by the new one | . | c2:both | 176.9 | . | C.murc_hap1_03 |
| chain0281 | 0.18 | left out by the new one | c8:g18 | leans c2:g17 | 8.9 | 1.5 | C.murc_hap1_03 |
| chain0282 | 0.18 | left out by the new one | c1:g03 | leans c1:g08 | 1.4 | 0.0 | C.murc_hap1_04 |
| chain0287 | 0.17 | placed only by the new one | . | c0:g01 | 9.9 | 9.3 | C.murc_hap1_05 |
| chain0288 | 0.17 | placed only by the new one | . | c1:g04 | 3.8 | 3.3 | . |
| chain0291 | 0.17 | left out by the new one | c7:g15 | leans c0:g01 | 1.8 | 1.7 | C.murc_hap1_07 |
| chain0294 | 0.17 | left out by the new one | c4:g11 | leans c6:g12 | 2.7 | 3.0 | C.murc_hap1_01 |
| chain0296 | 0.17 | other haplotype | c6:g10 | c3:g03 | 11.4 | 8.6 | C.murc_hap1_09 |
| chain0300 | 0.16 | other haplotype | c8:g18 | c2:g17 | 7.0 | 7.0 | C.murc_hap1_03 |
| chain0302 | 0.16 | placed only by the new one | . | c4:g05 | 68.1 | 6.0 | C.murc_hap1_08 |
| chain0306 | 0.16 | left out by the new one | c5:g14 | leans c8:g13 | 3.9 | 1.6 | C.murc_hap1_06 |
| chain0307 | 0.16 | left out by the new one | c8:g17 | leans c2:g18 | 5.2 | 0.0 | C.murc_hap1_03 |
| chain0308 | 0.16 | left out by the new one | c8:g17 | leans c2:g18 | 2.7 | 0.0 | C.murc_hap1_03 |
| chain0309 | 0.16 | left out by the new one | c6:g10 | leans c4:g05 | 1.9 | 28.9 | C.murc_hap1_08 |

