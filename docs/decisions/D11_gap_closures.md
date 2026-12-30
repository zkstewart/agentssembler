# D11. Which gaps need more than the automatic fill?

**Read:** the per-gap report (`14_readfill/*.report.tsv`) and `reports/12_fill.md`.

| Outcome | Meaning | Action |
|---|---|---|
| `reads` | Filled from reads | Accepted; audited in D18 if raw reads exist |
| `reads_overlap` | Flanks overlap; one trimmed | Accepted; audited in D18. **Can be wrong in tandem arrays** |
| `no_span` | No spanning read | Leave. On three builds most gaps were this |
| `too_few_reads` | One read | Leave |
| `inconsistent` | Under 75% of the reads across the gap agree on its length and sequence. A read that finds no place counts as disagreeing; reads of the other haplotype are left out first | Leave |
| `ambiguous_repeat` | The reads do not prove the length: see "What proves a length" below. The note says what is missing | Leave |
| `other_haplotype` | Under 2 of the reads have the bases written in either flank, at many places on both: they are reads of another haplotype | Leave. Look where this haplotype's own reads went |
| `array_depth` | A flank reads over `repeat_depth` beside the gap: an array, and no read shows how many copies are missing | Leave. No retry, no manual fill |
| `overlap_differs` | The reads overlap the flanks, but the two stretches are under 98% alike, so they are not one stretch written twice | Leave |
| `local_realign_failed` | Reads leave a flank more than `--maxTrim` from its end | Leave |
| `read_conflict` | Reads continue elsewhere | Report as a misjoin candidate. On one build they fitted repeat anchoring |
| `trim_too_long` | The overlap is longer than the unitig at the gap edge, and taking whole unitigs out is not safe: the note says how many copies' reads lie on the two sides (over 1.5: a repeat), or the trim would reach another gap or join | Leave. One copy's reads (up to 1.5) close by themselves as `reads_overlap`, and the note names the unitigs removed |

**Action available:** with a shared flank on a collapsed sample, a read can get MAPQ 0 in spite of masking. If a gap reports many low-MAPQ spanning reads, list its scaffold in `edits/fill_retry.tsv` (`chr6_h2<TAB>1<TAB>reason`; the second column is the MAPQ, optionally followed by `maxTrim=N`, below) and `reset 12_fill --keepDecision`. It closed one gap on WatsonsChoice with 28 of 28 reads.

**Reads by haplotype.** The note says how many crossing reads were left out as the other haplotype's, from differences in the flanks alone, never from the gap. With no difference in the flanks nothing is sorted, and a gap whose reads are all another haplotype's is then filled with that haplotype's sequence.

**`two_haplotypes` in the note:** each read fits one flank and differs from the other. The gap is closed if the reads agree, since the length holds. Two causes look the same here: a join of two haplotypes ([D17](D17_phase_switches.md)), or a flank that both haplotypes share and that is written with the bases of one, where the join is right. Look at the two unitigs: is one of them on both homologs? On one build the only such closure was of the second kind.

**What proves a length.** Reads that agree over a join do not prove that nothing is missing: in an array each read over the border of two units has the bases of the join. So before a gap is closed, all reads within 60 kb of it are laid on the closed sequence, crossing or not. It stays open where
- 2 reads or more hold other sequence at one base than is written there, and they are a quarter or more of the reads that could show it. A read that runs out of the last unit into one more does that. Reads whose further part has its own unique place on another chromosome, or far off on this one, do not count: that is a rearrangement, not a missing piece. Nor do reads that fit the homologous scaffold from end to end: where both haplotypes share a stretch, the other one's reads leave this scaffold together at its end. Nor does the last 5 kb before the next gap;
- the join lies in an array, and fewer than 3 corrected or 5 raw reads reach past it or have the very bases of the units written;
- the same 5 kb or more stand on both sides of the join, at most 120 kb apart and not in a satellite, and fewer than 3 reads cross one of the two copies whole.

`gap_consensus.py` refuses for the same reasons with the same numbers. The place can be tens of kb from the join: look there first, since a fault of the flank stops the closure as well. It costs some right closures: of 30 places cut out of finished scaffolds of five builds and closed before this rule, 27 still close. Not seen: units so long that no read near the gap reaches a border between two of them, and missing units whose reads correction has removed, or mapping has given to the homolog.

**Stage 12 often cannot see an array.** Correction loses most reads there: both arrays that raw reads showed at 370x and 990x read under one haplotype's depth with corrected reads. So `array_depth` acts mostly at stage 13. It refuses any gap there, also a short array that a few reads cross from unique sequence to unique sequence; on made-up arrays of 36 kb that cost 7 right closures, and on three real builds none. D18's audit still has to pass every closure of stage 12.

**A sequence put in by hand.** Where a gap matters (genes in it, or raw reads that agree although no closure was made), `scripts/gap_consensus.py` makes the sequence from the crossing reads, with its evidence and a row for `edits/manual_fills.tsv`. See [D18](D18_raw_read_joins.md#a-fill-made-by-hand); without raw reads it works the same from corrected ones.

**Do not loosen `--minIdentity` or `--maxTrim` globally.** Loosening gained 1 gap and lost 2 on WatsonsChoice.

**A flank the reads leave early.** `local_realign_failed` with many unique spanning reads means the reads cross the gap but stop matching a flank more than `--maxTrim` (2 kb) from its end. The note gives how far. Find out why before trimming more:
- Look at the flank's end unitig in the GFA. If it ends in a fork, a bubble or another unitig's overlap, its last stretch is shared with another path and need not be this haplotype's.
- The reads should agree on where they leave it, and should enter the other flank at its start.

On 17Q015 chr9_h1:15953174, utg000035l ends in a fork into utg000489l and utg000111l with 22 kb overlaps. 25 unique reads left it a median 19 kb before its end and entered utg000127l at base 0. A trial fill with `--maxTrim 25000` gave `reads_overlap` from all 25 reads, 17 agreeing, at identity 1.0, trimming 19.0 kb left and 11.1 kb right. Then add `maxTrim=N` after the MAPQ in `edits/fill_retry.tsv` (`chr9_h1<TAB>20 maxTrim=25000<TAB>reason`) and `reset 12_fill --keepDecision`. The trim applies to every gap of that scaffold, so check the others in its report. An overlap closure in a tandem array can be wrong, so D18's raw-read audit must pass it.

**Direction check:** if a scaffold came out reversed against its homolog as a whole, list it in `edits/flip.txt`. The D16 stop raises this from the pre-build (`12_shared/homolog_direction.tsv`), the `11_build` report again with the tails (`13_scaffold/homolog_direction.tsv`), and `15_validate` on the final files. It changes writing direction only, and `12_fill` applies it: listed before stage 12, it costs nothing; after, it costs `reset 12_fill`.

**Look behind the gap, above all where a homolog is much longer.** `14_readfill/gap_tails.tsv` lists where reads go past each gap edge (`17_raw_reads/gap_tails.tsv` with raw reads, after D11). `scripts/review/unplaced_components.py` lists connected unplaced tangles and the scaffolds they touch; `15_validate` writes the same table. The reports raise an alarm for a homolog at least 1 Mb and 5% shorter, and for tails that mostly enter one unplaced sequence. Tails entering a scaffold are only counted: on a triploid most led to homologs at divergent ends, or repeats (at one gap, 10 q20 tails spread over two homologs of another chromosome, the scaffold itself and an unplaced chain). So are tails into unplaced sequence that duplicates placed sequence: the `also_placed` column counts reads whose tail aligns nearly as well to a placed scaffold. On 292, chain0285 took 4 of 4 such tails at MAPQ 0, a copy of placed chain0124. A low MAPQ with `also_placed` 0 means something else: a near-identical unplaced allele pair, like chain0091 and chain0092. **Tails into sequence the edge already shares:** if the scaffold's terminal unitig overlaps the destination chain in the graph, or aligns to its end, tails land there whatever the true path. On 17Q015, 11 of 17 tails at chr2_h1's start entered chain0062 because the tip shared 37.5 kb with that chain's end at 99.98% ([RECORD](../RECORD.md), "Raw reads across a fork at a bare scaffold end"). Align the edge's last unitig to the destination's end before counting tails as support. A short homolog with no gap can be real: check its telomeres. On Busk chr7_h2, 14 of 14 q20 tails entered unplaced chain0099 at about 6.4 kb, along a graph path through dropped unitigs, in a 7.24 Mb tangle touching only chr7_h2.

**What to do with it:** report it. Nothing there closes a gap, since a tangle cannot be ordered by this process (a small one with a boundary on each side belongs to D16's tangle check, [TANGLES](../TANGLES.md); if one is found only now, the fix is a `reset` back through D16), and placing the first chain trades risk for completeness: put it to the user at [D13](D13_user_decisions.md). Exclude the largest Hi-C contributor before reading a component's Hi-C: one chain with a repeat fraction of 0.90 carried 77% of the links and pointed at the wrong chromosome.
