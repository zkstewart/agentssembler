# Round 27. Independent phase markers and changes within chains

**Inspect graph joins before changing whole-chain phase.** The joint count model now marks a chain for review when positional Hi-C strongly favors opposite haplotypes across a graph join. Marker evidence is a separate retrospective audit. No external sequence, prior group choice or sample-specific label enters automatic grouping.

## What the markers measure

The local `human` and `human_v2` builds are both HG002. The former's build notes describe Verkko trio phasing using parental markers. Its chain AGP preserves the original `haplotype1-` and `haplotype2-` component names. These supply A and B labels without using either build's final scaffolds. The original parental word sets were unavailable. The labels may contain errors, the assemblies may share sequence data, and a sequence unique in an assembly may have collapsed copies. This checks phase independently of the human_v2 grouping score. It cannot prove parental origin, correct copy number or a physical junction.

`unique_markers.cpp` joins exact canonical words that occur once in each entire stage 06 chain FASTA, including unplaced and unlabelled records. It skips ambiguous bases. A deterministic hash retains about one word in 32 for the broad scans. It never determines equality. There were 8,289,372 matches at length 31 and 5,915,975 at length 21 before filtering panel labels. `marker_phase.py` reads the label of the component containing the whole word. It ignores gaps, unknown labels and words crossing a panel join. A panel chain can contain both labels.

Each nonempty 10 kb query window votes by marker majority. Tied windows stay in the denominator. A phase requires at least five windows and at least 80% of all votes. Orient two single-copy groups within each chromosome set using other accepted core chains. Each group needs three or more informative chains and 80% agreement, with opposite labels between groups. Withholding all 104 follow-up chains and all 40 chains with candidate switches together left the expected labels unchanged on those chains. The two word lengths test sensitivity on the same sequence. Neither overlapping words nor adjacent windows are independent observations.

## The disputed placements

The [sampled comparison](results/round27/human_v2.tsv) freezes the 59 accepted phase disagreements from [round 26](RESULTS26.md). The edited labels enter only after scoring. Both word lengths supported the proposed group for 14 chains and the opposite group for two, leaving 43 unclear. [Other subsets](results/round27/summary.tsv) include 2,339 accepted single-copy placements. A whole-chain call can conceal a phase change near an end.

The [full-density follow-up](results/round27/dense.tsv) uses every candidate word in the 59 disagreements, 42 previously flagged `branched_phase` cases and three additional accepted chains with opposite sampled 31-mer calls. Uniqueness is still checked against both complete assemblies. Focused windows replace sampled ones. This selection enriches for ambiguity, so it does not measure a genome-wide error rate.

| Both marker lengths | All 59 disagreements | bp | Still accepted | bp |
|---|---:|---:|---:|---:|
| Favor proposal | 22 | 12,506,563 | 22 | 12,506,563 |
| Favor opposite | 5 | 1,082,140 | 4 | 875,715 |
| Insufficient or mixed | 32 | 9,207,267 | 30 | 4,795,274 |

**The c12 repeat block.** Ten of eleven disputed period-five repeats (8,995,289 bp) support g24, including `chain007005` with 12 B windows at length 31 and eight at 21. `chain000098` has 333 and 295 B windows, all informative windows on that side. The eleventh, `chain002401`, changes phase. In the broad scan the nine corresponding period-five repeats in g20 all support A at length 31, eight also at 21, one sparse. This favors separating the repeat blocks. It gives no basis for a blanket repeat demotion or reassignment.

**Whole-chain conflicts to inspect.** Compare the [component counts](results/round27/components.tsv) with the [round 26 contacts](results/round26/human_v2.tsv). Counts below are raw matches, which can overlap.

- `chain004876` in c18 is the clearest remaining conflict. All 20 occupied windows at each length favor A across two components, against proposed B. Filtered core contacts favor the rival 84 to 19. Of the 84, 64 go to `chain003676`. Check that partner, the unplaced allele `chain004952` and both graph ends.
- `chain004673` and `chain006259` in c3 align as alleles over about 168 kb. Both calls oppose the proposal. The former's first component has 310 B matches at length 31. Its short second component has 37 A matches in just one bin. The latter has nine A windows. Check both placements together and inspect the earlier break near `chain004673b`, which has 320 contacts to `chain004673`. A simple swap could hide a local switch.
- `chain006715` in c4 has six A windows at length 31 and five at 21. All are in the first component. The final 48,677 bp have no discriminating hits. Inspect the allele `chain008072` before inferring the phase of that end.
- `chain005958` in c4 now requires review because its placement depends on `chain001737`, a flagged core join. Both components of `chain005958` support B, against proposed A.

Both `chain005085` and `chain005273` have weak opposite signals in their second components with just two and one occupied bins respectively. Among the 42 prior fork cases five favor the proposal and five oppose it, including `chain005695` and `chain006025` on the opposing side. The other 32 are unclear. Two additional selected controls, `chain005004` and `chain006873`, favor the opposite phase. These are follow-up leads only. None of the five conflicts in the table has a repeated 31-mer fraction above 0.033. A general repeat threshold would miss them.

## What changed in the count model

Stage 07 joint grouping and `compare_models.py` pass the chain AGP and positional pairs when available. The check adds a streaming pass over the compressed pairs. It freezes the accepted nonshared chains outside hemizygous sets, excludes self, other-set and allele-pair contacts, then evaluates direct W/W boundaries. Each side extends to the end of the chain. For each rival separately the two sides must favor opposite groups. Delete the largest supporting partner on each side, leaving all opposing contacts in place. For remaining counts a in favor and b against, require a > b and

`a log(2a/(a+b)) + b log(2b/(a+b)) >= --minMargin`

on **both** sides, with zero terms omitted. This uses the existing default of 3 in natural log units. The equal-share baseline is a diagnostic. Exposure may differ and the scan tests multiple joins. The score is not a calibrated error probability. Keep the join and rival maximizing the weaker margin. The `phase_switch` row reports the last 1-based left coordinate, original counts and reduced margins. Recheck late placements without newly disputed core anchors, preserving all earlier concerns. There is no automatic split, move or refit. Existing builds need a fresh grouping run for these checks.

### Validation against positional sequence evidence

Among 535 previously accepted human_v2 single-copy chains with 700 direct joins, the [marker audit](results/round27/joins.tsv) found opposite phases at both word lengths across 52 candidate cuts in 40 chains. The side tests use only bins guaranteed to lie entirely to one side even allowing for marker length. Multiple nearby cuts can separate the same observations. These are candidate regions, not precise breakpoints.

All 25 Hi-C warnings (43,783,591 bp of chain sequence) had the same marker direction on both sides at both lengths. Of these, 22 agreed with the edited whole-chain placement, two disagreed and one lacked a match. Eight even had marker support for the proposed phase when scored as whole chains. Another 15 chains (16,672,850 bp) had marker changes without a warning and remain accepted. This is a development comparison on the sample that motivated the test. It cannot estimate precision on other genomes.

| Disputed chain | Join after bp | Left proposed/rival Hi-C | Right proposed/rival Hi-C | Left A/B windows at 31 | Right A/B windows at 31 | Result |
|---|---:|---:|---:|---:|---:|---|
| chain000136 | 1,228,424 | 79/9 | 8/86 | 1/83 | 132/0 | review |
| chain001567 | 574,531 | 9/162 | 143/16 | 0/45 | 44/0 | review |
| chain002401 | 680,949 | 52/1 | 1/14 | 0/36 | 10/0 | inspect separately |

One additional right window ties on `chain000136`. For `chain002401` a single peer supplies 12 of 14 opposing contacts on the right. The remaining 1 vs 2 gives a margin of 0.17. Check the join between `utg004111l` and `utg001368l` with graph paths and uniquely anchored reads. Lowering the limit to catch it would let one peer determine most of the evidence.

## Workload and regression checks

The [14-build replay](results/round27/panel.tsv) preserved all proposal tables and margins byte for byte, retained every prior warning and checked queue coverage. In human_v2 the 25 warnings also put 26 late placements back into review, 51 chains and 50,353,522 bp in total. Fourteen dependent placements had support at both sampled marker lengths. Review can therefore include plausible phases whose evidence now depends on a questionable anchor. Cases rose from 823 to 830 and queue entries from 124 to 126. Shared dependencies can merge cases. The number of queue entries understates the individual checks required. Among previously accepted phase disagreements, 56 (18,177,552 bp) remain accepted. Elsewhere only `irma` gained a warning, at `chain0040` after 3,356,987 bp. Its phase has no independent validation here. No adopted files or downstream assemblies were changed.

The 432 exchange and 16 repeat stress rows matched the previous runs exactly. Those runs lack positional inputs. The [join simulation](results/round27/simulate.tsv) uses eight peers per group, independent contacts, a 90% intended-group probability for informative sides and one tested join. It flagged all 2,000 switches with 50 contacts on each side. With ten per side it flagged 110 of 1,000 diploid and 334 of 1,000 triploid switches. No warnings occurred in 12,000 controls with constant preference, uniform contacts or a single dominant rival peer. Real mapping bias, many joins, shared copies and correlated errors are outside this test. Real polyploid dosage remains unvalidated.

## Reproduction

Use the saved round 26 joint output directory PRIOR, a fresh replay directory NOW and a fresh scratch directory DIR. WORK and PANEL are the adopted work directories for human_v2 and human respectively. Run from the source root. The FASTAs must be complete and indexed. The broad sorts and the focused scans each take several minutes here. Keep the compressed hit tables local.

~~~bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
M=review/count_model
V=$M/results/round27
P=$PRIOR/human_v2/now/groups
N=$NOW/human_v2/now/groups
Q=$WORK/12_broken/chains
T=$PANEL/12_broken/chains
OUT=$DIR/results
mkdir "$DIR"
python3 -Wignore tests/test_units.py
python3 "$M/real_builds.py" "$BUILDS" "$NOW"
python3 "$M/block_audit.py" "$BUILDS" "$PRIOR" "$NOW" > "$DIR/panel.tsv"
python3 "$V/simulate.py" > "$DIR/simulate.tsv"
python3 "$M/results/round22/accepted.py" 6 --workload > "$DIR/workload.tsv"
python3 "$M/results/round25/repeats.py" > "$DIR/repeats.tsv"
cmp "$DIR/repeats.tsv" "$M/results/round25/repeats.tsv"
c++ -O3 -pthread -std=c++17 "$M/unique_markers.cpp" -o "$DIR/markers"
scan() {
    local k=$1 stride=$2 out=$3
    shift 3
    "$DIR/markers" "$Q.fasta" "$T.fasta" "$k" "$stride" "$@" | gzip -1 > "$out.tsv.gz"
    python3 "$M/marker_phase.py" "$T.agp" "$out.tsv.gz" "$P" --bins "$out.windows" > "$out.calls"
}
for k in 31 21; do scan "$k" 32 "$DIR/$k"; done
python3 "$V/compare.py" "$WORK" "$P" "$DIR/31.calls" "$DIR/21.calls" "$OUT"
python3 "$V/validate.py" "$WORK" "$P" "$N" "$DIR" "$OUT" > "$DIR/targets.txt"
samtools faidx -r "$DIR/targets.txt" "$Q.fasta" > "$DIR/focus.fa"
for k in 31 21; do scan "$k" 1 "$DIR/target$k" "$DIR/focus.fa"; done
python3 "$V/validate.py" "$WORK" "$P" "$N" "$DIR" "$OUT" --dense
python3 "$V/components.py" "$Q.agp" "$T.agp" "$OUT/human_v2.tsv" \
  "$DIR/target31.tsv.gz" "$DIR/target21.tsv.gz" > "$OUT/components.tsv"
for f in panel simulate; do cmp "$DIR/$f.tsv" "$V/$f.tsv"; done
for f in human_v2 summary dense joins components; do cmp "$OUT/$f.tsv" "$V/$f.tsv"; done
~~~

Compare `workload.tsv` to the saved round 26 result. The `target*.calls` files alone lack the calibration chains. Use the combined `dense.tsv` for interpretation. `joins.tsv` shows all sampled marker candidates and all new Hi-C warnings, including alternatives on the same chain. For a different sample verify the panel component naming and phase provenance first.
