#!/usr/bin/env python3
"""Write the trial build's D12 tables (sv_calls.tsv, curation_targets.tsv) into this folder. Round 11: the round-9 rows re-tested on the rebuild
(1061beb, 0.3.35: the seven overlap:N links of 12_shared/overlap_joins.edits.tsv; the order is that of round 9). Coordinates after each join
moved by the overlap and gap removed there."""
H = """# D12. One row per candidate tested, including those not supported. Coordinates are on the final scaffolds, in Mb.
# call: inversion, translocation_candidate, dosage_run, or similar. homolog_span and matches_reference: `.` when not applicable.
# grade: high, medium, low, not_supported, undetermined (see docs/decisions/D12_sv_calls.md). evidence: every test run and its numbers.
#call\tscaffold\tstart_Mb\tend_Mb\thomolog_span\tmatches_reference\tgrade\tevidence
"""
rows = [
    ("inversion", "C.murc_hap1_05_h2", "21.77", "23.47", "C.murc_hap1_05_h1:21.55-23.40 colinear", "no (Murcott chr5 colinear with h1)", "high",
     "h2-specific ~1.7 Mb inversion, the same call as the adopted build and round 7, same coordinates. Breakpoints inside unitig utg000197l (53 and 39 reads at the points, minimum 27 and 20 within 25 kb) against colinear utg000086l on h1 (33 and 41). Hi-C orientation test supports the h2 block as built (near/far left 401/76, right 511/122). Opposite to both h1 and Murcott (sv_candidates 21.85-23.43 inverted)."),
    ("inversion", "C.murc_hap1_01_h2", "8.05", "8.52", "C.murc_hap1_01_h1:9.63-10.14 colinear", "no (Murcott chr1 colinear with h1)", "medium",
     "h2-specific ~0.5 Mb inversion, breakpoints inside unitig utg000027l (34 and 45 reads at the points); h1 inside utg000039l (39 and 57). Hi-C uninformative under ~1 Mb (near/far 21/16 and 104/31). Same call as round 7 and the adopted build (8.19-8.66 there)."),
    ("inversion_candidate", "C.murc_hap1_02_h1", "5.82", "5.88", "C.murc_hap1_02_h2:6.17-6.69", "no", "not_supported",
     "The round-7 2.20-2.26 block, moved with chain0067 (now 5.40-8.12 on h1, after the satellite block chain0135, chain0075, chain0107). Not a homolog block: overlapping h2 hits all land on the same ~60 kb of h1, a satellite array. inversion_test h1 0/0/0/0; bp_reads 4 and 0 reads at the h1 edges. chain0067 is built + here and - in the adopted build; order_flags uncertain_turn (loses only 6.9 turned round); no h2 allele block decides it."),
    ("reference_repeat", "C.murc_hap1_07_h1", "27.80", "29.30", ".", "Murcott chr4 0.08-0.19 (ref_repeat, fold 7.6)", "not_supported",
     "Satellite: 890 kb of chr7_h1 on 117 kb of Murcott chr4, a reference repeat window (ref_hotspot 2). Same as round 7 and the adopted build (27.85-29.34 there and in round 9; 41 kb earlier here after the chain0001|chain0035 join). Not an SV."),
    ("reference_repeat", "C.murc_hap1_09_h1", "27.62", "28.67", ".", "Murcott chr4 0.17-0.28 (ref_repeat, fold 4.4)", "not_supported",
     "Same Murcott chr4 repeat window as the chr7 row (ref_hotspot 2); 502 kb aligned, mostly short hits. Next to the chain0009-|chain0060+ Hi-C gap (28.50 Mb), as in round 7. Not an SV."),
    ("junction_vs_homolog", "C.murc_hap1_08_h2", "18.29", "18.29", ". (D09 homolog_against: g11 chain0003|chain0024)", "both chr8 haplotypes inverted vs Murcott ~12-16 Mb", "undetermined",
     "Hi-C gap chain0003+|chain0024+ that homologs contradict as an adjacency (2 against, 1 for; Hi-C 235 pairs of 224 expected). No inverted homolog block on chr8. Both haplotypes inverted vs Murcott in the region (h1 15.59-18.66, h2 16.93-19.56; fold 0.2, pericentromeric), so not haplotype-specific. Raw reads: 0 spanners at MAPQ 20 and identity 0.75 (flank depth 11). Same as round 7 and the adopted build. Left as built."),
    ("junction_vs_homolog", "C.murc_hap1_02_h1", "16.56", "16.56", ". (D09 homolog_against: g04 chain0038b|chain0039)", ".", "not_supported",
     "Raised in round 9 (16.65 then; 98 kb earlier here after the chain0077|chain0044 join): the graph-joined junction chain0038b-|chain0039- (a bridge; in round 7 connector chain8081 sat in the group between them), 1 homolog against, 0 for; Hi-C sees it (74 pairs of 62 expected). The adopted build has the same adjacency. No inverted homolog block or reference candidate there. Raw reads say nothing (no alignments near it in the gap-targeted read set). An adjacency the graph and Hi-C both support; not an SV call."),
    ("junction_vs_homolog", "C.murc_hap1_03_h2", "18.06", "18.06", ". (round 7 homolog_against g14 chain0007|chain0033; not raised this round)", ".", "not_supported",
     "chain0033+|chain0007-, a read join in round 7, is now a graph bridge through a connector; 82 raw spanners at MAPQ 20 and identity 0.75, flank depth 276. The homolog flag is gone. As in the adopted build (a bridge with 82 spanners)."),
    ("inversion_vs_reference", "C.murc_hap1_01_h1", "0.79", "4.28", "C.murc_hap1_01_h2:0.45-3.43 colinear", "yes", "not_supported",
     "The adopted build's low inversion_candidate (chain0056-,chain0181- between Hi-C-only gaps). Not called here: chain0056 (0.79-4.28) is built +, held by the graph (bridge chain0111+|chain0056+ through chain8012-), colinear with h2 and Murcott; no sv_candidates or inversion_test row on chr1_h1 0-5 Mb."),
    ("inversion_vs_reference", "C.murc_hap1_06_h1", "21.57", "24.43", "C.murc_hap1_06_h2 colinear", "yes", "not_supported",
     "The adopted build's low inversion_candidate at the chr6_h1 end. Not called here, as in round 7: the chr6 end is phased differently from the adopted build (curation target), the order of both haplotypes is that of round 7 less its connectors, and the end aligns + to Murcott chr6. No sv_candidates row on chr6."),
    ("dosage_run", "C.murc_hap1_08", "30.6", "33.5", ".", "reference coordinates", "not_supported",
     "Murcott windows with 0 copies; also chr9 29.6-32.5 and chr3 19.9-21.8. Same runs as round 7 and the adopted build, where both chr8 and chr9 ends carry telomere repeats: reference-specific or diverged sequence, not missing assembly."),
]
CH = """# D13, D17. Sites for the human review. Coordinates are on the final scaffolds, in bp, 1-based.
# note: what is open, the evidence with its numbers, and the option you would offer the user.
#scaffold\tstart\tend\tnote
"""
targets = [
    ("C.murc_hap1_01_h2", "11097380", "11497380", "Overlap join chain0174-|chain0137+ (103,204 bp, 4 differences; built from the row chain0137-|chain0174-) at 11297380: the round-9 copy written twice. 299899at71240 is now single. chain0174 and chain0196 stay on the other haplotypes from the adopted build (not regrouped, as asked); chain0196 is unassigned and its 103 kb is held once on each haplotype. No raw read is long enough to cross 103 kb; none at the join turns into other sequence. Option: keep."),
    ("C.murc_hap1_07_h1", "26284362", "26684362", "Overlap join chain0001+|chain0035+ (41,269 bp, 3 differences) at 26484362, closing round 9's only chr7_h1 gap. chain0035 is 60 percent repeat; the shared stretch is not elsewhere in the chains, the homolog ends chain0020|chain0094 hold it once, and 8 raw reads cross it (5 with 10 kb or more each side, longest 100 kb). Its first 207 bp are a high-copy ~150 bp repeat (5,727 raw alignments start and end there) that the reads do not hold; the build cut them with the overlap. Round 9's contradict call and gap tails here were that repeat. Option: keep."),
    ("C.murc_hap1_05_h1", "38943577", "39343577", "Overlap join chain0028b-|chain0021b+ (49,558 bp, 2 differences) at 39143577: the Hi-C gap that rescue_swaps.tsv said would close by swapping homologs now closes without a swap. Homolog chains chain0028|chain0021 meet in the same stretch (graph-linked). No raw read crosses 50 kb; none turns away. Option: keep."),
    ("C.murc_hap1_02_h1", "10280359", "10680359", "Overlap join chain0077+|chain0044- (98,087 bp, 6 differences) at 10480359. Homolog chain0014 runs through the joined sequence in one alignment. Option: keep."),
    ("C.murc_hap1_02_h2", "33036164", "33436164", "Overlap join chain0080-|chain0136- (28,149 bp, 0 differences) at 33236164. Homolog chain0140 runs through; 14 raw reads cross it. Option: keep."),
    ("C.murc_hap1_06_h1", "4254879", "4654879", "Overlap join chain0085+|chain0043- (53,446 bp, 4 differences) at 4454879. Homolog chain0083 runs through; 4 raw reads cross it. Option: keep."),
    ("C.murc_hap1_02_h1", "778449", "8119558", "chr2_h1 satellite stretch: chain0100+ | Hi-C gap | chain0135+ chain0075+ (direct) chain0107- (bridge) | Hi-C gap | chain0067+. The adopted build has chain0100+ chain0101+ chain0107+ chain0075- chain0135- chain0067-: the same graph-joined block, turned, with chain0101 (1.03 Mb satellite, unplaced here) before it and chain0067 turned. written_twice.tsv: chain0100+|chain0075+ 19 kb through connector chain8086, with chain0135 between; chain0135 is identical (de 0.0001) to 153 kb of chain0100 (pile_up 667 pairs). Raw reads: 0 spanners at either Hi-C gap. uncertain_turn on chain0067 (6.9). Option: keep, or take the adopted arrangement."),
    ("C.murc_hap1_04_h2", "2741318", "3778530", "chain0099 (1.04 Mb, 6 genes) placed by the link chain0055-|chain0099+, now an overlap join (111,462 bp, 3 differences, at 3778530) in place of round 9's curated link: 4 genes there (691573, 837924, 870810, 920301 at71240) are single now. Homolog chain0058 runs through the stretch. No raw read crosses 111 kb; none turns away. The adopted build has chain0099 at the same place with the 111 kb twice. Option: keep, or leave it unplaced."),
    ("C.murc_hap1_04_h1", "2668677", "3714551", "chain0095 (1.09 Mb satellite) placed by grouping in this build (graph link to chain0070); the user left it unplaced at the adopted D13. Option: keep, or unassign as in the adopted build."),
    ("C.murc_hap1_09_h1", "13956037", "14468299", "chain0120 (0.51 Mb) placed on Hi-C alone (confidence 132; stage 11 report). It completes 4 genes that the adopted build lacks on chr9_h1 (335416, 912862, 710676, 910284 at71240). Option: keep, or leave it unplaced as the adopted build does."),
    ("C.murc_hap1_09_h1", "28503116", "31603795", "chain0060 (3.10 Mb) built + here, - in the adopted build. order_flags uncertain_turn: turned round in place it loses only 7.1. No homolog block; raw reads have no spanners at either Hi-C gap. Option: keep, or turn it."),
    ("C.murc_hap1_06_h1", "21572142", "24428909", "Phase of the chr6 end differs from the adopted build, as in round 7 (coordinates 53,553 bp earlier than round 9 after the chain0085|chain0043 join): chain0168, 0157, 0152, 0171, 0151 on h1 here (h2 there); chain0190, chain0156 and the pieces chain0176+chain0172+chain0144+chain0175 (placed on confidence 41; chain0175 completes 2 genes that the adopted build lacks on h2) on h2. Raw reads say nothing at the bridges and Hi-C gaps that decide it. Option: keep, or take the adopted phasing."),
    ("C.murc_hap1_05_h2", "21769322", "23465706", "h2-specific inversion (high): confirm visually."),
    ("C.murc_hap1_08_h2", "18292963", "18293062", "Hi-C gap chain0003+|chain0024+ that homologs contradict (undetermined). Option: keep."),
    ("C.murc_hap1_06_h2", "23878681", "23878780", "Gap in a tandem array (read junction chain0103-|chain0130-): 571 raw q20 spanners, corrected 43; adjacency confirmed, length not; left unfilled."),
]
with open("sv_calls.tsv", "w") as o:
    o.write(H)
    for r in rows:
        o.write("\t".join(r) + "\n")
with open("curation_targets.tsv", "w") as o:
    o.write(CH)
    for r in targets:
        o.write("\t".join(r) + "\n")
