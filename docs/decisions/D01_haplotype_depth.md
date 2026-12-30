# D01. What is the haplotype depth, and is there collapsed sequence?

**Sets:** `hap_depth`, `repeat_depth`, `collapsed`. Every later depth threshold is derived from `hap_depth`, so this is the most consequential number in the run.

**Read:** the histogram in `reports/03_depth.md`, `04_copynumber/depth.windows.tsv`, `04_copynumber/class_depth.tsv`, and `00_inputs/unitigs.gfa` for graph degree.

**Decide:**

1. **Haplotype depth is the main peak of the histogram.** Do not derive it from genome size, and do not assume one peak.
2. **Check by adding depths of near-identical copies.** Copies summing to one haplotype's depth are one haplotype represented twice, not shared sequence. Class depth, not a unitig's own depth, gives copy number.
3. **`repeat_depth`** sits above any plausible copy number: about 4.4 x haplotype depth worked on the diploids and the triploid. Sequence at or above it is set aside as repeat and its Hi-C is dropped, so it must clear what every haplotype can share: at ploidy 4 use about 5.4 x (`ploidy` + 1.4), which is also the default when the value is not set.
4. **`collapsed: true`** when there is real sequence near twice haplotype depth **in long unitigs**, usually with graph degree 2,2. That sequence is homozygous and merged in the graph, so it belongs in more than one haplotype. It turns on restored arms, shared copies, masked mapping and joint arm choice. There need not be a visible peak: on Busk it is about 1% of the sequence and invisible in the histogram, but 300-850 kb unitigs at 2x with bubbles on both sides are unambiguous. The report lists them, in two parts: unitigs at 2x over their whole length, and those at 2x only outside their graph overlaps. Reads in an overlap are split with the neighbour, so a short 2x unitig can have a median near 1x: on three builds the second list held 13 to 19 more, and about half of them ended up shared.
   **How much is enough?** No minimum has been tested. Three builds set to true had 18 to 103 such unitigs, 4.8 to 49 Mb, both lists together; two set to false had one on the first list, of 0.2 Mb. With one or two unitigs either answer can be defended, so weigh what it costs. False puts each on one haplotype, and another lacks it: on a triploid one unitig of 199 kb cost a second haplotype about 160 kb and a telomere. True costs more mapping, and decisions at D14, D15 and D17, and above ploidy 2 it has not been tried on real data. Say in the reason which unitigs were at stake, and name them again at D13.
5. **Genes separate collapse from repeat.** With compleasm set, the report gives each 2x candidate's genes from stage 01. With distinct haplotypes a gene is `Duplicated` on the unitigs. A 2x unitig carrying `Single` genes is genic sequence held once for both haplotypes; one with no genes at the same depth may be a tandem repeat. On 14Q046 utg000215l (461 kb, 60x) carried 13 Single genes, while utg000245l (162 kb, 58x) carried none and was a 10.5 kb tandem array. A region missing from one haplotype also carries Single genes, but at 1x, so read genes with depth, never alone.

**A low shelf is not automatically low coverage.** On Busk a quarter of bases sat at 4-40x in the primary histogram, and the shelf vanished in class depth: two copies at 30x are one haplotype at 60x. Stage 04 removes them. Check the histogram for unitigs of 1 Mb or more too, since they show the peak with least of this noise.

**Traps:**

- GFA lists each link in both directions, so naive degree counts double.
- Arms overlap flanks by much of their length, so median arm depth is depressed. Do not read arm depth without excluding overlaps.
- Corrected reads cannot count copies in satellite: one copy reads anything from 0.1 to 0.9 x haplotype depth, and a collapsed satellite 0.2 to 1.4 x. Raw reads can, mostly. `settings.raw_depth_early` maps them to the unitigs at stage 03 (about 1.5 h on 292), and the report then lists the long unitigs that only they show at two copies. If those are all the collapse there is, they count for `collapsed: true` like any other. Without them, name the large satellites as open.
- A reference hit does not give copy number. On WatsonsChoice 20 unitigs of GC-rich satellite all hit one repeat window at 82% identity, and it looked like 4 copies of chr2. Check span against unitig length.

**Examples:**

| Sample | Reads | Peaks | `hap_depth` | `repeat_depth` | `collapsed` |
|---|---|---|---|---|---|
| a triploid | 26.1 Gb | 27x | 27 | 120 | false |
| WatsonsChoice (diploid) | 19.15 Gb | 27-28x and 56x (the 0.3.10 rebuild: 26-30x, and a 50-58x hump in about 2% of windows from unitigs of 1 Mb or more) | 28 | 123 | true |
| Busk (diploid) | 41.1 Gb | 62x, a shelf at 4-40x that is 1x as a class, no visible 2x peak | 62 | 273 | true |

On that triploid I first said 28x total and 9x per haplotype. That was wrong, and it came from reasoning about coverage instead of reading the histogram.

**Record:** `agentssembler decide WORK D01 --by NAME --reason "..." --set hap_depth=28 --set repeat_depth=123 --set collapsed=true`

**Changing it later:** `reset 04_chains`.

**An inbred sample** has its main peak at both copies together, with no 1x sequence in long unitigs, and should be entered as ploidy 1 ([SETTINGS](../SETTINGS.md), "What to enter for a polyploid or an inbred sample"). At ploidy 2 and up the driver warns when stage 04 starts if most long-unitig sequence sits at twice the `hap_depth` you set or more.

**Above ploidy 2,** expect a peak at each whole multiple up to the ploidy, and set `collapsed: true` if long unitigs sit at any of them. A collapsed chain is then given a dosage, the number of haplotypes that carry it ([D14](D14_shared_chains.md)). **If the main peak is everything,** with no 1x sequence in long unitigs, the sample's haplotypes are identical: the config's `ploidy` is too high ([SETTINGS](../SETTINGS.md), "What to enter for a polyploid or an inbred sample").

**Untested:** collapsed handling in a sample with more than two haplotypes. The code accepts any number, and unit tests on made-up data cover dosage, but only ploidy 2 has been run with `collapsed: true`.
