# 09_order: Ordering per chromosome

Order bonuses: link 57,972, telomere 57,972 (max(20000, 12 x H), H = 4,831 pairs/Mb). They must outweigh the Hi-C differences between orders, which grow with library depth (SETTINGS, `link_bonus`).

Reference alarm: collinear adjacent pairs: 143/146 = 0.979

The same sequence at two facing ends, with chains between and no graph link (12_shared/written_twice.tsv): g06 chain0062-|chain0035- 161 kb (1 between, 1473 kb). Often a repeat; a small chain between may belong elsewhere (D09).

Order edits, g03 (12_shared/order_edit_check.tsv): links honoured 4 -> 4; lost .; gained .; search objective -4, Hi-C alone -4.

Reference-free order tests (12_shared/unhonoured.txt):

```
== ends with same-group graph partners, none of them adjacent in the order

g15 1 chain0056+ next: chain0117+ partners: chain0027-@3(bridge)

g04 2 chain0100+ next: chain0135- partners: chain0075-@4(bridge)

g16 5 chain0137- next: chain0174- partners: chain0030+@3(bridge)

count 3



== shared chains: order/orientation between homologs



== telomeres

g01 chain0004@0/10< chain0084@10/10>

g02 chain0021c@0/9< chain0019@9/9>

g03 chain0010@0/9< chain0036@9/9>

g04 chain0123@0/16< chain0078@16/16>

g05 chain0081@0/9< chain0082@9/9>

g06 chain0062@0/4< chain0065@4/4>

g07 chain0020@0/3< chain0016@3/3>

g08 chain0040@0/7< chain0005@7/7>

g09 chain0012@0/10< chain0070@10/10>

g10 chain0006@0/12< chain0066@12/12>

g11 chain0003@0/7< chain0125@7/7>

g12 chain0041@0/10< chain0109@10/10>

g13 chain0002@0/4< chain0145@4/4>

g14 chain0007@0/4< chain0163@4/4>

g15 chain0111@0/9< chain0053@9/9>

g16 chain0128@0/8< chain0051@8/8>

```
Order by pair counts (order_method: count; 12_shared/order_count.log): 25 junctions between runs, 4 with confidence under 5, 4 from 5 to 10. 15 flags (12_shared/order_flags.tsv), 1 proposals from the homologs (12_shared/order_proposals.tsv).

- uncertain turn (2): g03: chain0060+ (3.10 Mb): turned round in place it loses only 7.1; g04: chain0067+ (2.72 Mb): turned round in place it loses only 7.0

- uncertain (4): g03: chain0161+|chain0195-: the best other arrangement loses only 2.7; 8 pairs of 11 expected across it; g03: chain0195-|chain0120+: the best other arrangement loses only 2.7; 70 pairs of 23 expected across it; g09: chain0087+|chain0118-: the best other arrangement loses only 0.2; 0 pairs of 1 expected across it; g09: chain0093+|chain0095-: the best other arrangement loses only 0.2; 0 pairs of 0 expected across it

- pile up (1): g04: chain0100 and chain0135: 667 pairs lie where no order of the two could put them, and were left out: they carry copies of one sequence (is one a duplicate?), or one is misjoined

- Proposal g03 (accepted in edits/order_edits.tsv): move runs 2; homolog-supported junctions 1 -> 2; created chain0161+|chain0195+:support=1,cross=8; chain0195+|chain0120+:support=0,cross=70; hic_loss=2.7.

## Alarms

- This order writes 1 graph overlap twice, 19 kb (12_shared/written_twice.tsv): two chains whose facing ends are the same sequence, not joined by a link. Genes there will count as duplicated, and the size and gap count are too high. g04 chain0100+|chain0075+ 19 kb (1 between, 390 kb). A chain between them is usually the other arm of a bubble, or belongs elsewhere: unplace it, or join the two in edits/order_links.tsv. Neighbours with nothing between have lost a bridge, often because a chain that should serve both haplotypes was put in one group (D09).
- A telomere is held at an end against the Hi-C (4): g03: Hi-C alone prefers another order by 20: the telomeric ends facing out hold this one; g04: Hi-C alone prefers another order by 68: the telomeric ends facing out hold this one; g09: Hi-C alone prefers another order by 140: the telomeric ends facing out hold this one; g16: Hi-C alone prefers another order by 11: the telomeric ends facing out hold this one (D09).
- A homolog's joined sequence contradicts a junction (3): g03: chain0161+|chain0195-: 1 homolog(s) against, 0 for; Hi-C 8 pairs of 11 expected (sees the junction: an SV candidate, D12); g04: chain0038b-|chain0039-: 1 homolog(s) against, 0 for; Hi-C 74 pairs of 62 expected (sees the junction: an SV candidate, D12); a linked junction; g11: chain0003+|chain0024+: 2 homolog(s) against, 1 for; Hi-C 235 pairs of 224 expected (sees the junction: an SV candidate, D12) (D09).
- Neighbours with far fewer Hi-C pairs across their junction than neighbours show: look at the sequence between them (1): g04: chain0067+|chain0077+: 2 Hi-C pairs where neighbours should show 14: the best place found, but these two may not be neighbours (sequence missing between them, or one misplaced) (D09).

## Decisions

- D09: docs/decisions/D09_order.md
- D10: docs/decisions/D10_curation.md
