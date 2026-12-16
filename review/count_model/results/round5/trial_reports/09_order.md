# 09_order: Ordering per chromosome

Order bonuses: link 57,972, telomere 57,972 (max(20000, 12 x H), H = 4,831 pairs/Mb). They must outweigh the Hi-C differences between orders, which grow with library depth (SETTINGS, `link_bonus`).

Reference alarm: collinear adjacent pairs: 186/190 = 0.979

Order edits, g04 (12_shared/order_edit_check.tsv): links honoured 4 -> 4; lost .; gained .; search objective -4, Hi-C alone -4.

Order edits, g10 (12_shared/order_edit_check.tsv): links honoured 13 -> 13; lost .; gained chain0143+/chain8042-; lost with unplaced chains chain0143+/chain8097+; search objective -99, Hi-C alone -99 (search order without the unplaced chains).

Reference-free order tests (12_shared/unhonoured.txt):

```
== ends with same-group graph partners, none of them adjacent in the order

g14 3 chain0052+ next: chain0203+ partners: chain0163-@5(direct)

g15 2 chain0056+ next: chain0117+ partners: chain0180-@4(direct)

g13 3 chain0092+ next: chain0204- partners: chain0031-@1(direct)

g03 17 chain0100+ next: chain0067- partners: chain0075-@12(bridge)

g15 8 chain0182+ next: chain8002+ partners: chain8031-@6(direct)

g15 7 chain8002+ next: chain0182+ partners: chain8058-@9(direct)

g12 7 chain8014- next: chain8096+ partners: chain0125-@9(direct)

g15 11 chain8037+ next: chain8047+ partners: chain0150-@13(direct)

g15 12 chain8047+ next: chain8037+ partners: chain8058+@9(bridge)

count 9



== shared chains: order/orientation between homologs



== telomeres

g01 chain0084@0/13< chain0004@13/13>

g02 chain0021c@0/13< chain0019@13/13>

g03 chain0078@0/19< chain0123@19/19>

g04 chain0010@0/9< chain0036@9/9>

g05 chain0081@0/12< chain0082@12/12>

g06 chain0062@0/5< chain0065@5/5>

g07 chain0040@0/8< chain0005@8/8>

g08 chain0020@0/3< chain0016@3/3>

g09 chain0012@0/12< chain0070@12/12>

g10 chain0006@0/15< chain0066@15/15>

```
Order by pair counts (order_method: count; 12_shared/order_count.log): 46 junctions between runs, 11 with confidence under 5, 2 from 5 to 10. 50 flags (12_shared/order_flags.tsv), 1 proposals from the homologs (12_shared/order_proposals.tsv).

- pile up (1): g03: chain0100 and chain0135: 667 pairs lie where no order of the two could put them, and were left out: they carry copies of one sequence (is one a duplicate?), or one is misjoined

- uncertain (11): g04: chain0161+|chain0195-: the best other arrangement loses only 2.7; 8 pairs of 11 expected across it; g04: chain0195-|chain0120+: the best other arrangement loses only 2.7; 70 pairs of 23 expected across it; g09: chain0087+|chain0118-: the best other arrangement loses only 1.0; 0 pairs of 1 expected across it; g09: chain0093+|chain0095-: the best other arrangement loses only 1.0; 0 pairs of 0 expected across it; g10: chain8097-|chain0099+: the best other arrangement loses only 0.3; 0 pairs of 0 expected across it; g10: chain0099+|chain8042+: the best other arrangement loses only 0.3; 0 pairs of 1 expected across it; g12: chain0074+|chain0073-: the best other arrangement loses only 1.9; 22 pairs of 23 expected across it; g12: chain8014-|chain8096-: the best other arrangement loses only 1.9; 0 pairs of 1 expected across it; g15: chain8002+|chain0182-: the best other arrangement loses only 0.3; 0 pairs of 1 expected across it; g15: chain8037+|chain8047-: the best other arrangement loses only 1.8; 0 pairs of 1 expected across it; g15: chain0150+|chain0037+: the best other arrangement loses only 0.3; 0 pairs of 6 expected across it

- link left out (10): g08: chain0016+ chain0215+: it competes with chain0008+ chain0016+, which the order uses; this one loses only 8.1; g11: chain0185+ chain8070-: it competes with chain0185+ chain8056+, which the order uses; this one loses only 0.7; g12: chain0125- chain8014-: it competes with chain0125- chain8096-, which the order uses; this one loses only 1.9; g13: chain0068- chain0092-: it competes with chain0068- chain8017- and chain0092- chain8017+, which the order uses; Hi-C prefers this one by 4.3, but fewer links would be honoured; g15: chain0150- chain8037+: it competes with chain0150- chain8047-, which the order uses; this one loses only 1.8; g15: chain0182+ chain8031-: it competes with chain8002- chain8031-, which the order uses; this one loses only 0.9; g15: chain8002+ chain8058-: it competes with chain0182- chain8058-, which the order uses; this one loses only 3.5; g15: chain8047+ chain8058+: it competes with chain0196- chain8058+, which the order uses; this one loses only 2.9; g17: chain0154+ chain0170+: it competes with chain0091+ chain0154+, which the order uses; this one loses only 9.5; g18: chain0022- chain0061+: it competes with chain0022- chain8020+ and chain0061+ chain8020-, which the order uses; Hi-C prefers this one by 23.6, but fewer links would be honoured

- Proposal g04 (accepted in edits/order_edits.tsv): move runs 2; homolog-supported junctions 1 -> 2; created chain0161+|chain0195+:support=1,cross=8; chain0195+|chain0120+:support=0,cross=70; hic_loss=2.7.

## Alarms

- Hi-C speaks against a link that was kept (19): g01: chain0148-|chain0147-: 0 Hi-C pairs across a linked junction that should show 12; g01: chain0147-|chain0011+: 1 Hi-C pairs across a linked junction that should show 14; g02: chain8007+|chain0046-: 0 Hi-C pairs across a linked junction that should show 10; g02: chain0029-|chain0189+: 0 Hi-C pairs across a linked junction that should show 17; g03: chain0078+|chain8069+: 0 Hi-C pairs across a linked junction that should show 10; g03: chain8069+|chain0089-: 0 Hi-C pairs across a linked junction that should show 13; g05: chain0086-|chain8005+: 0 Hi-C pairs across a linked junction that should show 10; g05: chain8005+|chain0082+: 0 Hi-C pairs across a linked junction that should show 10; 11 more in 12_shared/order_flags.tsv (D09).
- A telomere is held at an end against the Hi-C (5): g03: Hi-C alone prefers another order by 85: the telomeric ends facing out hold this one; g04: Hi-C alone prefers another order by 20: the telomeric ends facing out hold this one; g09: Hi-C alone prefers another order by 138: the telomeric ends facing out hold this one; g10: Hi-C alone prefers another order by 103: the telomeric ends facing out hold this one; g16: Hi-C alone prefers another order by 18: the telomeric ends facing out hold this one (D09).
- Neighbours with far fewer Hi-C pairs across their junction than neighbours show: look at the sequence between them (1): g03: chain0077-|chain0067-: 2 Hi-C pairs where neighbours should show 14: the best place found, but these two may not be neighbours (sequence missing between them, or one misplaced) (D09).
- A homolog's joined sequence contradicts a junction (3): g04: chain0161+|chain0195-: 1 homolog(s) against, 0 for; Hi-C 8 pairs of 11 expected (sees the junction: an SV candidate, D12); g12: chain0003+|chain0024+: 2 homolog(s) against, 1 for; Hi-C 235 pairs of 224 expected (sees the junction: an SV candidate, D12); g14: chain0007+|chain0033-: 1 homolog(s) against, 0 for; Hi-C 444 pairs of 339 expected (sees the junction: an SV candidate, D12); a linked junction (D09).

## Decisions

- D09: docs/decisions/D09_order.md
- D10: docs/decisions/D10_curation.md
