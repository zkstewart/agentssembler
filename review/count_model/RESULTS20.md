# Count model, twentieth round: the check for translocated segments, rebuilt and then run on the real builds

> **Later review.** See [round 22](RESULTS22.md) for a fresh comparison with an explicit baseline. The wrong-copy figures in this historical record are proxies without a guaranteed upper bound. Breakpoint reads and reads across a particular inter-chain join answer different questions. The single-pair and coverage tests alone do not explain the 292 placement.

Written 2026-12-20 by Claude (Fable 5.2) in two sittings.
- **The first,** by the author of the scripts, after the implementor's third report on `joint-polyploid` (at b4c8d4e). It had no build data: it rebuilt the check on made-up genomes (f19f37f, never pushed).
- **The second,** by a session on the machine that holds the saved builds. It ran f19f37f on 13Q010 and the 12 diploid builds, found three faults from what the check saw there, and fixed them. Its outputs are in the user's `diag/joint_polyploid/round4/`, not in this repository; [`results/round20/real_builds.txt`](results/round20/real_builds.txt) has the lines and tables quoted here.

No version number is taken.

**Which folders.** The runs below, and the first addendum, used the folders the implementor's checks named. For 292 and minneola those are not the adopted build, and seven were copies without the connector table. The [second addendum](#addendum-2026-12-21-the-folders-tested-and-every-adopted-build) has the same runs on every genome's adopted build. Nothing said of the check here changes with them; the figures for 292 do, a little.

**In short.**
- **On 13Q010 (ploidy 3) the rebuilt check does what round 19's did not.** All 9 adopted sets are recovered (6 of 9 at b4c8d4e), with 0.0 Mb in a minority set (31.9 Mb). The 8 chains that had gone with their alleles, and chain0028 and chain0026, are each in their adopted group. 7 blocks are named; 5 of them lie at 5 of the build's 7 translocation calls, and the other 2 calls lie inside one chain each.
- **As first written it was not safe.** The whole unit suite had not been run on it: 2 of 148 failed, one a made-up diploid with no exchange on which nine whole haplotypes were named displaced. On WatsonsChoice it named 6 blocks, each in the adopted chromosome its alleles are in, and on human_v2 9, 4 of them so. It changed 7 and 22 chains there.
- **Three faults, each found in the data and fixed** (below). After that 11 of the 12 diploid builds give `main`'s groups byte for byte, and 13Q010's groups are the same as before the fixes.
- **292 differs from `main` and is not solved.** Its two 10 Mb blocks are each other's alleles, on chr5 and chr8, and `hic_group.py` puts each with its Hi-C. `group_joint.py` still keeps them in one set: on chr8 before, against the Hi-C of one; on chr5 now, against the Hi-C of the other. Each touches its long neighbour in one pair of chains, and no pair of chains decides alone.
- **One triploid cannot validate a rule.** Every test value of every named block is given below, with what was left over. The dosage calls have still never run on real data.
- **Above ploidy 2, build with `group_method: cluster`.** The guides say so and that is not changed: see "Not shown, and not solved".

## What the implementor found at b4c8d4e

**13Q010:**
- `groups.tsv` and `groups.chroms.tsv` byte-identical to 8ff4bfc's; 0 `# displaced:` lines.
- 17 of 17 core chains at a translocation call were never a candidate in the last round.

**The causes, each confirmed in the code:**

| What happened on real builds | In the code of round 19 |
|---|---|
| One short chain with graph links to chains of two other chromosomes joined three haplotypes | a graph link made two chains touch whatever their Hi-C |
| Pairs of chains of 0.2-0.8 Mb touched on 2 to 8 Hi-C pairs | no least number of pairs |
| Stretches held haplotypes of 3 to 6 chromosomes, and the largest part of a stretch was never tested | chains that touch in turn were one stretch: one wrong pair joins two |
| 0.02 Mb of alleles in a common stretch made two parts one | any allele bp joined parts |
| A 24 Mb chain runs 3 Mb past a breakpoint, with six small chains beyond it | known, and not solved |
| A chain was named in one round and not in the next; only the last round reaches the log | found anew each round, on a background that was refitted |

**The 12 diploid builds:**
- 10 byte-identical to `main`, none with a `# displaced:` line.
- 292: 5 chains (22.9 Mb) placed otherwise. Left out went from 69.0 to 53.4 Mb: chain0009 (18.6 Mb) joined its adopted set, chain0055 (3.0 Mb) left its. The named block itself did not move.
- human: 1 chain (0.13 Mb) joined its adopted group.
- 292's second block of [RESULTS4](RESULTS4.md) (chain0043, chain0044, chain0087, 9.3 Mb) still went with its alleles against the adopted build, and no line named it.

**Cost.** None measurable on human_v2: 47 s on `main`, 49 s at 8ff4bfc and at b4c8d4e, run back to back, with 1.6 GB each. Round 19 said to expect a minute or two more: that was a guess from made-up input, and wrong.

## The failure, made here (first sitting)

[`real_like_cases.py`](results/round20/real_like_cases.py) makes round 19's genomes with what the report shows real builds have:
- chains of 0.2-0.8 Mb;
- pairs of chains on different chromosomes with about 150 Hi-C pairs, and pairs of small chains with 3 to 8;
- a short chain with graph links to chains of two other chromosomes, and links between homologs;
- alignments of 20-500 kb between chromosomes;
- and, in half the cases, a chain that runs 3 Mb past the breakpoint with chains of 0.3-4 Mb beyond it.

On the 60 with an exchange, b4c8d4e names a displaced chain in none. That is what 13Q010 showed.

## What changed in the first sitting (f19f37f)

All in `group_joint.py`: `touching()`, `displaced()` and where they are used in `fit()`.

- **A chain's home** is the set that holds most of its alleles. It is where the alleles are, not where the chain is.
- **Blocks** are chains of one home that touch in turn. A block cannot cross chromosomes, so a wrong pair between two chromosomes joins nothing.
- **A chain across a breakpoint** has the home of its larger side, and the small chains beyond it are a block of their own.
- **Touching** needs the score, 20 Hi-C pairs, and half as much Hi-C again as with an allele's neighbours. A graph link is part of the score and decides nothing alone.
- **A block is displaced** where it touches a larger block of another home and passes three tests:
  - two pairs of chains or more touch across the two blocks and agree: the chains are the same or touch, on both sides;
  - half its bp are in the chains of those pairs;
  - it shows that block a tenth of the Hi-C it shows itself (how that is counted is the first fault below).
- **Touches are taken once, on the first background.** The refitted background is fitted to pairs of chains in different sets. A displaced chain put with its alleles is in another set than its neighbours, so its contact with them was fitted away: 790 Hi-C pairs read as 2.5 times background on one made-up genome.
- **Once found, a chain stays found** through the rounds of a fit (the second fault below).

## The first run on real builds (f19f37f)

**The unit suite:** 148 run, 2 failed, 1 skipped. The first sitting had run one test of it.
- `test_no_hard_coding`: the script's docstrings named a sample. They no longer do.
- `test_group_joint_split_chromosome`: a made-up diploid with no exchange, 7 chromosomes in chains of 10 Mb, with Hi-C between chromosomes that is uneven by half. Nine whole haplotypes of 40 to 80 Mb were named displaced on 59 to 256 Hi-C pairs, and the sets came out mixed. b4c8d4e gets it right.

**13Q010:** 9 of 9 adopted sets, 7 `# displaced:` lines, the 10 chains in their adopted groups. That did not change with the fixes (`groups.tsv` and `groups.chroms.tsv` are the same byte for byte), so it is given once, under "What the check does now".

**The 12 diploid builds,** `groups.tsv` against `main`:

| Build | f19f37f | `# displaced:` lines | What it was |
|---|---|---|---|
| WatsonsChoice | 7 chains differ, 1.61 Mb | 6 | each of the 6 blocks is in the adopted chromosome its alleles are in |
| human_v2 | 22 chains differ, 9.29 Mb; other haplotype 78.7 to 84.5 Mb | 9 | 4 of the 9 likewise; the other 5 below |
| 292 | 23 chains differ, 52.33 Mb | 3 | 1 of the 3 likewise (chain0041); the other 2 below |
| IrPhSD_3284, human | same as `main` | 1 each | below |
| the other 7 | same as `main` | 0 | |

## Three faults, and what was changed for each

Each was found by saving what `displaced()` saw on the 13 builds, round by round (the scripts are in the user's `round4/scripts/`), not from the code.

**1. The third test counted background.**
- **What it did:** all Hi-C pairs between the two blocks, against all between the block's own chains, with a bar of a tenth. Two large blocks have that many pairs by their size alone.
- **On real builds it never turned a block down.** On the 13 builds a block of several chains was held against a larger one and turned down 55 times. In 53 of them it stood over that bar, at up to 19.9 times its own. Each was turned down by one of the first two tests, most because one pair is not two.
- **On the made-up control it let whole haplotypes through** at 0.11 to 0.35.
- **Now:** the Hi-C pairs in the pairs of chains that touch and agree, against those in the pairs of the block's own chains that touch. Both are contact beyond doubt. The haplotypes of the control stand at 0.01 to 0.04.
- **What the real builds say of the new count:** every block of several chains that passed the first two tests passes this one too, at 1.0 to 15. So on real data it has decided nothing yet, and the bar of a tenth rests on the made-up control. A block of one chain has no pairs of its own and passes: for those the first test is the only guard.

**2. A naming from an early grouping was never withdrawn.**
- **What happened:** the first grouping of a fit is rough. On WatsonsChoice it had put pairs of small allelic chains (chr2 at 32-41 Mb, chr3 at 9-13 Mb) in another set than the haplotypes they lie on. Each then lay beside its own haplotype, whose alleles were in another set, and was named. Grouped by its Hi-C it went to its haplotype's set, where its allele is too. Nothing was displaced, and the log still said so in six D05 warnings.
- **Now:** a block is named only while the grouping made with it puts it in another set than its alleles. Where half its allele bp or more are in the set its Hi-C put it in, it is let go, and not found again in that fit. A fit that ends with nothing named, having named something, is made again without looking for any.
- **The result:** WatsonsChoice and human_v2 give `main`'s groups byte for byte. On human_v2, 4 of the 9 namings are let go and 5 stay (below).
- **A first form of this lost ground and was replaced.** It began the fit again after every withdrawal. On 2 of 6 made-up triploids that left 13 and 15 Mb in a wrong set: the two copies in place of an exchanged segment are named first, are rightly let go (half their alleles are with them), and the copy that moved must then be named in their stead. Begun again, the fit could not get there.

**3. Hi-C and alleles were both switched off between a named block's alleles and its neighbours.**
- **What happened:** 13Q010's chain0128 and chain0138 (chr02_h1 at 11.2-13.3 Mb) are the copy in place of a chr2 segment that chr03_h1 also carries. Their alleles are in chain0009 (chr02_h2) and in chain0048, a chain of chr03_h1 that runs across the breakpoint; chain0048 holds more of them (1.81 Mb to 1.15), so the two were named. Their true homolog chain0009 then lost its allele scores with chain0028 and chain0026 (4.0 and 7.3 Mb of alleles), the block's neighbours.
- **Now:** only the Hi-C is ignored there. Alleles between a block's alleles and its neighbours stay, unless one of the two chains is itself named. The log names the alleles that are in the block's home, not all of them.
- **A first form restored alleles a second naming had switched off,** and one made-up diploid went wrong by 8 Mb. The made-up cases caught both first forms; neither is in the code.

## What the check does now

### 13Q010

Run as in the third check: `compare_models.py WORK OUT --threads 8`, then `evaladopt.py` on the result and on `10_groups/groups` (the `hic_group.py` control).

| | b4c8d4e | now | `hic_group.py` control |
|---|---|---|---|
| Adopted sets recovered | 6 of 9 | 9 of 9 | 9 of 9 |
| In a minority set | 31.9 Mb of 911 | 0.0 Mb of 933 | 0.0 Mb of 938 |
| Left out | 28.7 Mb | 6.6 Mb | 1.3 Mb |
| Other haplotype | 2.1 Mb | 0.2 Mb | 0.0 Mb |
| Rounds | 5 | 6 | |

`group_joint.py` took 2 s.

**The log lines asked for.** 7 `# displaced:`, 7 `# WARNING (D05): ... lies beside` (one per block, the same chains) and 1 `# not displaced:`:

```
# 6 rounds; contact over background, background spread 0.058, pattern between chromosomes 0.168; median within a haplotype 7.09, between homologs 1.13, of shared chains 1.97; score 5509
# displaced: chain0014 (1 chains, 15.97 Mb) lies beside chain0026, chain0028 (2 pairs of chains that touch, with 11787 Hi-C pairs) and has its alleles with chain0037, chain0053, chain0062, chain0067, which are another chromosome's: its alleles do not count for its set
# displaced: chain0050 (1 chains, 6.76 Mb) lies beside chain0018, chain0035, chain0112 (3 pairs of chains that touch, with 10018 Hi-C pairs) and has its alleles with chain0021, chain0041, chain0101, which are another chromosome's: its alleles do not count for its set
# displaced: chain0058 (1 chains, 5.67 Mb) lies beside chain0036, chain0043, chain0045, chain0048 (5 pairs of chains that touch, with 8297 Hi-C pairs) and has its alleles with chain0009, chain0028, which are another chromosome's: its alleles do not count for its set
# displaced: chain0061, chain0075 (2 chains, 9.23 Mb) lies beside chain0015, chain0037, chain0059, chain0067 (12 pairs of chains that touch, with 17005 Hi-C pairs) and has its alleles with chain0002, chain0056, chain0066, chain0070, which are another chromosome's: its alleles do not count for its set
# displaced: chain0074, chain0089, chain0140, chain0142, chain0153, chain0165 (6 chains, 9.14 Mb) lies beside chain0003, chain0041 (12 pairs of chains that touch, with 9522 Hi-C pairs) and has its alleles with chain0016, chain0087, chain0091, chain0097, which are another chromosome's: its alleles do not count for its set
# displaced: chain0128, chain0138 (2 chains, 2.13 Mb) lies beside chain0026, chain0028 (4 pairs of chains that touch, with 5592 Hi-C pairs) and has its alleles with chain0048, which are another chromosome's: its alleles do not count for its set
# displaced: chain0175 (1 chains, 0.22 Mb) lies beside chain0016, chain0064, chain0091 (3 pairs of chains that touch, with 293 Hi-C pairs) and has its alleles with chain0006, chain0042, which are another chromosome's: its alleles do not count for its set
# not displaced: chain0010, chain0060, chain0134 (5 chains, 26.64 Mb) lies beside chain0005, chain0080, chain0100 and has its alleles elsewhere than they do, but it touches them in 1 pair
```

The block turned down is 26.6 Mb of chr01_h2 beside chains of chr08_h3, on one pair of chains with 70 Hi-C pairs at 2.4 times background: a stray pair.

**The 10 chains.** Each is in the group that is mostly its adopted haplotype:

| Chain | Mb | Adopted | b4c8d4e | Now | Set margin | Haplotype margin |
|---|---|---|---|---|---|---|
| chain0014 | 15.97 | chr02_h1 | other chromosome: chr05's set | chr02_h1 | 27.6 | 343.9 |
| chain0050 | 6.76 | chr04_h3 | other chromosome: chr05's set | chr04_h3 | 27.8 | 171.0 |
| chain0074 | 3.84 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 55.3 | 377.0 |
| chain0089 | 3.05 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 52.7 | 342.4 |
| chain0140 | 0.77 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 52.8 | 166.5 |
| chain0142 | 0.74 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 35.3 | 166.1 |
| chain0153 | 0.47 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 47.8 | 86.7 |
| chain0165 | 0.27 | chr05_h3 | other chromosome: chr02's set | chr05_h3 | 45.7 | 73.2 |
| chain0028 | 11.11 | chr02_h1 | left out | chr02_h1 | 44.5 | 256.2 |
| chain0026 | 11.57 | chr02_h1 | other haplotype | chr02_h1 | 102.5 | 166.6 |

**Which tests each block passed, and by how much.** The first needs 2 pairs; the second half the block's bp, and every block here has all of it in those pairs; the third a tenth.

| Block | Mb | Larger block beside it | Pairs that touch and agree | Hi-C pairs in them | Against its own | Strongest pair, x background |
|---|---|---|---|---|---|---|
| chain0014 | 15.97 | 22.68 Mb | 2 | 11,787 | one chain | 6.3 |
| chain0050 | 6.76 | 25.65 Mb | 3 | 10,018 | one chain | 11.0 |
| chain0058 | 5.67 | 34.23 Mb | 5 | 8,297 | one chain | 9.1 |
| chain0061, chain0075 | 9.23 | 40.22 Mb | 12 | 17,005 | 8.2 | 19.2 |
| the six chains | 9.14 | 32.28 Mb | 12 | 9,522 | 4.4 | 11.6 |
| chain0128, chain0138 | 2.13 | 22.68 Mb | 4 | 5,592 | 12.3 | 21.2 |
| chain0175 | 0.22 | 23.25 Mb | 3 | 293 | one chain | 22.8 |

- **chain0014 passes the first test with nothing to spare:** it touches chain0026 (6,818 Hi-C pairs) and chain0028 (4,969), the only two chains of that block. It is also the smaller of the two blocks by 6.7 Mb only, and the larger keeps its home. Its adopted join is Hi-C only, with 0 spanning reads, and its call is "medium".
- **The six chains** were the hard case of round 19. Their home is chr2's set and their neighbours chain0003 and chain0041 have chr5's: chain0003 runs 3 Mb past the breakpoint and takes the home of its larger side.
- **The first grouping had chr2 and chr5 in one set.** 5 of the 7 blocks were named from it, and chain0014 and the six chains from the next, in which the two are apart. All 7 are found again in every later round.

**Against the build's 7 translocation calls.** A naming is not a call: that needs reads or graph links across the junction (D12).

| Call | Grade | Named |
|---|---|---|
| chr02_h1 24.86-40.69 | medium | chain0014 |
| chr03_h1 4.66-12.70 | medium | chain0058; chain0048 runs across its end |
| chr04_h3 26.86-33.50 | high | chain0050 |
| chr05_h1 0-7.81 | high | chain0061 and chain0075, which runs 1.4 Mb past it |
| chr05_h3 29.23-40.47 | high | the six chains |
| chr05_h3 0.17-1.94 | high | none: it lies inside chain0041 (0-8.28 Mb) |
| chr07_h1 0-2.11 | high | none: it lies inside chain0023 (0-12.68 Mb) |

- **Two blocks are named that are at no call.** chain0128 and chain0138 are the copy in place opposite the chr03_h1 call (the third fault above): the line is true as written, and the segment that moved is in chain0048. chain0175 is 0.22 Mb at the start of chr02_h3 with its alleles on two haplotypes of chr03. Both are adopted where the grouping now puts them.
- **A call inside one chain is no matter for grouping:** there is no chain to put elsewhere.

**What is left out, 6.6 Mb** (5.8 Mb is placed that the adopted build leaves out, all chains under 0.3 Mb):
- chain0095 (2.92 Mb) and chain0107 (2.25 Mb) are satellite chains. They lean to their adopted group with set margins of 1.7 and -2.0, under the 3 a placing needs. b4c8d4e placed chain0095.
- chain0135 (0.96 Mb) and chain0182 (0.20 Mb) are a set of their own that joined nothing. They are alleles of chain0050, and b4c8d4e had them in chr05's set, where it had put chain0050 too. chain0135 has 465 Hi-C pairs in all, at 1.6 times expectation with its adopted group and 2.0 with another. `hic_group.py` leaves both out too; the adopted build places them by a graph path, at the user's word (D13).

### The 12 diploid builds

Run as in the third check: `compare_models.py WORK OUT --only group`, at `main` (47e43bc), b4c8d4e and now, back to back.

| Build | Against `main` | Against b4c8d4e | `# displaced:` | `# not displaced:` | Rounds, `main` / b4c8d4e / now |
|---|---|---|---|---|---|
| 14Q044 | same | same | 0 | 1 | 3 / 3 / 3 |
| 17Q015 | same | same | 0 | 2 | 3 / 3 / 3 |
| 292 | differs | differs | 2 | 3 | 4 / 6 / 7 |
| WatsonsChoice | same | same | 0 | 8 | 5 / 5 / 5 |
| irma | same | same | 0 | 0 | 3 / 3 / 3 |
| IP21 | same | same | 0 | 1 | 3 / 3 / 3 |
| minneola | same | same | 0 | 1 | 3 / 3 / 3 |
| IrPhSD_3284 | same | same | 1 | 3 | 3 / 3 / 3 |
| IrPhSD_4153 | same | same | 0 | 2 | 3 / 3 / 3 |
| IrPhSD_4346 | same | same | 0 | 2 | 3 / 3 / 3 |
| human | same | differs | 1 | 0 | 4 / 4 / 4 |
| human_v2 | same | same | 5 | 5 | 5 / 5 / 5 |

"Same" is `groups.tsv`, `groups.chroms.tsv` and `groups.shared.tsv` byte for byte (14Q044 has no shared file on any).

- **11 of 12 give `main`'s groups.** 3 of those 11 have `# displaced:` lines, 7 in all, and the groups did not move: each named chain was already with its Hi-C on `main`.
- **Each of the 9 blocks named on diploid builds is adopted with the chains it lies beside,** and in another adopted set than its alleles:
  - 292: chain0031 and chain0035 (11.62 Mb, 9,097 Hi-C pairs in 4 pairs); chain0059 (2.41 Mb, 667 in 2).
  - IrPhSD_3284: chain0046 (2.26 Mb, 675 in 2).
  - human: chain0068 (2.26 Mb, 351 in 2).
  - human_v2: chain000035 (5.86 Mb, 142 in 5), chain000050 (4.93 Mb, 152 in 2), chain000583 (1.91 Mb, 383 in 2), chain000226 (2.73 Mb, 74 in 2), chain000606 (1.88 Mb, 180 in 3).
- **These are weak beside 13Q010's.** The five of human_v2 rest on 74 to 383 Hi-C pairs, and each is one chain, so only the first test stood between them and a naming. HG002 is not known for translocations: read them as chains whose longest alignment is to a copy on another chromosome. The warning says a naming may be that.
- **human** is `main`'s again. b4c8d4e had placed one more chain (chain0132, 0.13 Mb, in its adopted group).
- **Cost:** none measurable in time. human_v2 took 54 s on `main`, 53 s at b4c8d4e and 54 s now, back to back on an idle machine, with 1.62, 1.61 and 1.72 GB.

### 292

| | `main` | b4c8d4e | now |
|---|---|---|---|
| Adopted sets recovered | 7 of 9 | 7 of 9 | 7 of 9 |
| In a minority set | 10.3 Mb of 546 | 10.3 Mb of 562 | 10.8 Mb of 567 |
| Left out | 69.0 Mb | 53.4 Mb | 48.3 Mb |
| Other haplotype | 0.5 Mb | 0.5 Mb | 0.5 Mb |

**Against `main`, 23 chains (52.33 Mb) are placed otherwise** ([the list](results/round20/real_builds.txt)):
- 8 chains (33.98 Mb) are now in their adopted set: chain0009 (18.62 Mb) and chain0034 (5.06 Mb), which `main` leaves out, and the second block of [RESULTS4](RESULTS4.md) with chain0094 (10.0 Mb).
- 7 chains (13.86 Mb) left theirs: the first block of RESULTS4 (chain0036, chain0046, chain0076 and chain0097, 10.5 Mb) and chain0055 (3.03 Mb, now left out).
- 8 chains (4.51 Mb) that the adopted build leaves out.

Against b4c8d4e it is 17 chains, 28.63 Mb: the two blocks, chain0034 and chains under 2 Mb.

**The second block is with chr5 now, as the adopted build has it, and not because it was named.** (`hic_group.py` put each block with its Hi-C there; the edits added the small chains.)
- **The two blocks are each other's alleles:** chain0036 with chain0043 (2.63 Mb), chain0046 with chain0044 (2.34 Mb), chain0076 with chain0087, chain0097 with chain0094. One copy lies at the end of chr05_h1 after chain0001 (37.5 Mb), the other on chr8 beside chain0005 (26.0 Mb).
- **The grouping keeps both in one set.** On `main` that is chr8, against the Hi-C of the second block. Now it is chr5, against the Hi-C of the first. The block that is against its Hi-C has the lower set margin either way: 8.6 for chain0043 on `main`, 17.1 for chain0036 now.
- **Hi-C says each lies beside its long neighbour,** and the first block more clearly than the second. What each shows the other copy's neighbour (1,006 and 839 Hi-C pairs) is what the background gives for chains of this size, 0.99 and 1.06 times, and flat along the chain. This record first read those counts as reads on the wrong copy. That was wrong: see the addendum.
- **The reads say so too, and this record first missed it.** The build's own D12 calls grade a reciprocal t(5;8) "high", with 27 and 29 reads across the two breakpoints: the first block is chr5's end carried on chr08_h2, and the second is the copy in place on chr05_h1. So the first block's adopted place does not rest on `hic_group.py` alone, and the grouping now puts it against reads as well as Hi-C. The two blocks named on 292 lie at its other call, t(4;8), also "high": chain0031 and chain0035 are the chr8 sequence on chr04_h1, and chain0059 is the copy in place of the chr4 segment that chain0034 carries on chr08_h1.

| Pair of chains | Hi-C pairs | x background | Needed by the alleles' shadow | Touches |
|---|---|---|---|---|
| chain0036 - chain0005 | 4,029 | 3.26 | 1.68 | yes |
| chain0046 - chain0005 | 1,034 | 1.70 | 1.70 | no |
| chain0076 - chain0005 | 253 | 1.54 | 1.70 | no |
| chain0036 - chain0001 (the other copy's neighbour) | 1,006 | 0.99 | | |
| chain0043 - chain0001 | 1,847 | 2.83 | 1.90 | yes |
| chain0044 - chain0001 | 808 | 1.61 | 2.45 | no |
| chain0087 - chain0001 | 122 | 1.45 | 1.85 | no |
| chain0043 - chain0005 (the other copy's neighbour) | 839 | 1.06 | | |

- **Each block touches its neighbour in one pair,** and the log says so of the first: `# not displaced: chain0036, chain0046, chain0076 ... it touches them in 1 pair`. The neighbour is one long chain, and the second chain of each block fails the shadow test (chain0046 by a hair, chain0044 clearly).
- **Not changed to fit.** Two pairs are asked for because one pair of chains can be a misjoined chain, and the score caps every pair for the same reason. Lowering the shadow factor until chain0046 passes would be tuning to one build.

### How much lands on the wrong copy

The `# N rounds` line of each log gives the median contact over background within a haplotype and between homologs. (Between homologs less 1) over (within less 1) is the share of a haplotype's contact that its homologs show. It is an upper bound on reads placed on the wrong copy, since homologs also touch.

| | Share |
|---|---|
| Made-up genomes, no read end on the wrong copy | 0.00 |
| Made-up, 10% on the wrong copy: ploidy 3; ploidy 2 | 0.09-0.10; 0.17-0.19 |
| Made-up, 20%: ploidy 3; ploidy 2 | 0.22-0.23; 0.49-0.53 |
| 13Q010 (7.09 within, 1.13 between) | 0.02 |
| WatsonsChoice, IrPhSD_3284, IrPhSD_4153, 292, IrPhSD_4346 | 0.03 to 0.07 |
| 14Q044, IP21, minneola, human_v2 | 0.07 to 0.09 |
| 17Q015, irma, human | 0.13, 0.16, 0.21 |

- **13Q010 is far from the made-up genomes that fail.** 9 of the 12 diploid builds stand at half or less of what the made-up diploids with 10% show. 17Q015, irma and human are near it or over.
- **It is a figure for the whole genome.** The made-up genomes spread reads on the wrong copy evenly; a real build may have them where alleles are alike. No build here has been shown to: the example first given, 292's two blocks, was wrong (addendum).

## What was run on made-up genomes

All on this machine and on the code as committed. The first sitting's figures were made on another machine: there b4c8d4e's own script gives 12 of 36 on the first set, and here 14 of 36. So figures are compared within a machine.

**Genomes with what real builds showed** ([results](results/round20/real_like_cases.txt)), "before" is b4c8d4e:

| Genomes | b4c8d4e | f19f37f | now |
|---|---|---|---|
| Exchange, reads on the right copy | 14 of 36 | 35 of 36 | 36 of 36 |
| Exchange, 10% of read ends on the wrong copy | 0 of 24 | 5 of 24 | 5 of 24 |
| No exchange (controls) | 30 of 30 | 30 of 30 | 30 of 30 |

- A displaced chain is named in 36 of the 36 and in 5 of the 24.
- In the controls a chain is named in 2 of 30: each a chain under 1 Mb whose stray alignment is longer than its allele. Its Hi-C placed it, rightly.

**Round 19's genomes** ([results](results/round20/round19_cases.txt)), which have none of that; "before" is 8ff4bfc:

| Share of read ends on the wrong copy | 8ff4bfc | f19f37f | now | b4c8d4e, as recorded on the other machine |
|---|---|---|---|---|
| None | 8 of 36 | 34 of 36 | 35 of 36 | 31 of 36 |
| 10% | 6 of 60 | 17 of 60 | 17 of 60 | 59 of 60 |
| 20% | 0 of 24 | 0 of 24 | 0 of 24 | 16 of 24 |
| Chains across the breakpoint, 10% | 0 of 6 | 1 of 6 | 1 of 6 | 0 of 6 |
| No exchange (controls) | 39 of 42 | 39 of 42 | 39 of 42 | 39 of 42 |

**Earlier cases:**

| Check | Result |
|---|---|
| [Round 16's 477 runs](results/round20/earlier_cases.txt), against 8ff4bfc ([`earlier_cases.py`](results/round20/earlier_cases.py)) | group files byte-identical in 477 of 477; no chain named; a `# not displaced` line in 4 logs |
| Round 17's further cases and its control, against `main` | the same files as round 18 recorded, both |
| The 32 polyploid genomes of round 15 | 32 of 32 right, the same line for line as recorded |
| Unit tests | 148 run, OK, 1 skipped (it needs minimap2 and seqkit); `test_joint_translocation` now also tests `displaced()` and `with_alleles()` directly, and `test_group_joint_split_chromosome` that nothing is named |

## Not shown, and not solved

- **One triploid.** 13Q010 came out with its adopted sets, and those were built with `hic_group.py` and the agent's edits: they are not an independent truth. chain0014 passes its first test with nothing to spare. No second build above ploidy 2 has been run, and none is saved.
- **So `group_method: cluster` stays the method to build with above ploidy 2.** The real runs give no reason to change that, and one reason to keep it: on 13Q010 `hic_group.py` leaves out 1.3 Mb and `group_joint.py` 6.6 Mb.
- **A block that touches one long chain** in one pair of chains is not named. 292's two blocks are this, and stay wrong by 10 Mb one way or the other.
- **Two chromosomes as one set.** With 10% or more of read ends on the wrong copy, a displaced chain's alleles show its neighbours contact, and the two chromosomes join. Homes are then the same and nothing is found: 5 of 24 and 17 of 60 right on made-up genomes. `main` does this too at ploidy 2. Round 19's check undid it on made-up genomes (75 of 84 right on its own genomes with reads on the wrong copy, where this one has 17) and did nothing on the real one. Of the 13 builds 17Q015, irma and human show contact between homologs near that level. All three give `main`'s groups; whether a displaced block was missed there is not known.
- **A block of one chain** is held back by the first test alone. The five of human_v2 are such blocks, on 74 to 383 Hi-C pairs.
- **A translocation inside one chain** (2 of 13Q010's 7 calls) is for the chain breaks of D04, not for grouping.
- **The third test has decided nothing on real data.** Its bar rests on one made-up control.
- **The dosage calls** have still never run on real data: no saved build above ploidy 2 has shared chains.
- **Not run:** a build made with these groups. Everything here is `compare_models.py` on saved builds; nothing was adopted.

## Addendum, 2026-12-20: Hi-C along the long chain, a trial that is not in the code

Asked what test would do most for the program, the second sitting took 292's blocks: a block beside one long chain cannot touch it in two pairs of chains. Had that chain been assembled in two pieces, the same Hi-C would count as two. So the Hi-C pairs were counted by window along each chain (`12_broken/pairs.tsv.gz`; for 292 lifted again from the rebuild's `09_hic_map`, and equal to the tested folder's `links.tsv` in 8,742 of 8,742 pairs of chains). Six builds have that file: 13Q010, 14Q044, 17Q015, 292, WatsonsChoice and IrPhSD_4153. The scripts and outputs are in the user's `diag/joint_polyploid/round5/`.

**What the profiles show.**
- **A junction is plain to see.** Along chain0005, chain0036's Hi-C rises from 1.4 times background at the far end to 9.9 in the last Mb, and along chain0036 from 1.5 to 9.1. chain0043 on chain0001, and chain0034 on chain0009, fall away from one end in the same way.
- **There is no shadow at 292's blocks.** chain0036 shows chain0001, the other copy's neighbour, 0.6 to 1.6 times background in every Mb, and chain0043 shows chain0005 0.6 to 1.4. The record's "reads on the wrong copy" there was a count read without its expectation: two chains of 5 and 37 Mb have 1,000 Hi-C pairs by chance.
- **The second chain of each block is too far to tell.** chain0046 begins 4.8 Mb from the junction and shows chain0005 1.2 to 2.4 times background all along it, with no rise.

**Places, by the adopted groups.** A place is a 1 Mb window of the longer chain in which the other chain touches it by `touching()`'s own tests on that window's count.

| The two chains, in the adopted build | Touching pairs with a chain of 2 windows | Touch in 2 places or more |
|---|---|---|
| Same group | 1,147 | 985 |
| Same set, another group | 8 | 2 (both in 17Q015) |
| Different sets | 19 | 0 |
| One of them not placed | 23 | 5 |

**The trial:** in `displaced()`, a pair of chains counts once for each place along the larger block's chain. Nothing else changed, and without the windows the copy gives the committed groups.

| Build | Groups against f96fa42 | Named |
|---|---|---|
| 13Q010, 14Q044, 17Q015, WatsonsChoice | same | the same lines |
| IrPhSD_4153 | same | 2 new: chain0037 (4.49 Mb, 1,311 Hi-C pairs in 7 places) and chain0065 (1.69 Mb, 811 in 10), each other's alleles, each adopted with the chains it lies beside |
| 292 | same | chain0034 (5.06 Mb, 4,357 in 16 places) in place of chain0059: the copy that moved, by the build's t(4;8) call, and no longer the one in place |

- **It does not solve 292.** chain0036 touches chain0005 in 22 places, and the block then fails the second test: 4.76 of its 9.90 Mb are in chains that touch, where half is asked. The other two chains are too far from the junction to touch.
- **So 292's first block fails two tests by a hair,** the shadow of chain0046 (1.70 against 1.70) and now the half (0.48). Moving either bar to fit would be tuning to one block. More blocks of several chains beside one long chain are needed to say what the second test should ask. Five of the seven builds without a pairs file here have 12 blocks of 1 Mb or more turned down for one pair, 4 of them of several chains: IrPhSD_3284 (3), IrPhSD_4346 (2), human_v2 (5), IP21 (1) and minneola (1). irma and human have none.
- **Not done:** the made-up genomes have no positions, so none of the regression sets can run with windows; and the stage that would write the windows.

## Addendum, 2026-12-21: the folders tested, and every adopted build

The user tidied the genome folders: each genome now has an `adopted_build`, and the builds that were only on the HPC are local. So the folders used above were held to them, by the files `group_joint.py`, `compare_models.py` and `evaladopt.py` read ([`adopted_builds.txt`](results/round20/adopted_builds.txt) has the tables; the outputs are in the user's `diag/joint_polyploid/round6/`).

**What the earlier runs were on.**

| Build | Folder tested | Against `adopted_build` |
|---|---|---|
| 13Q010, WatsonsChoice | the adopted build itself | the same folder |
| 14Q044, 17Q015, IrPhSD_4153 | a copy, or an earlier trial | every file the same |
| IrPhSD_3284, IrPhSD_4346, human, human_v2 | a trimmed copy | the same, but with no `connector_chains.tsv` |
| irma, IP21 | a trimmed copy | the same chains, no connector table, and other adopted groups (134 and 18 rows of `final.tsv`) |
| 292 | the first work directory | not the adopted build: 476 chains for 490, and every file differs |
| minneola | a trimmed copy | not the adopted build: 717 chains for 722, and every file differs |

**The committed script on the adopted builds,** with IrPhSD_3252 added, which no check had run: `compare_models.py ADOPTED_BUILD OUT --only group` at `main`, b4c8d4e and f96fa42.

- **12 of the 13 diploid builds give `main`'s groups byte for byte.** 292 is the one that differs, as before.
- **Every `# displaced:` and `# not displaced:` line is as recorded,** but for minneola, whose chains are other chains: nothing named there, and one block of 17.3 Mb turned down for one pair. 9 blocks are named on 4 of the 13 (292, IrPhSD_3284, human, human_v2), and 7 on 13Q010.
- **13Q010 is the same folder:** nothing changes.
- **292, on its adopted build:** 24 chains (51.13 Mb) placed otherwise than on `main`. Left out 77.0 to 56.4 Mb; in a minority set 10.5 to 11.0 Mb; 7 of 9 adopted sets on both. The two blocks, their chains and the build's two translocation calls are the same as on the first work directory, and the blocks are again both on chr5. b4c8d4e gives `main`'s groups here; on the first work directory it had moved 5 chains.
- **The scores against the adopted groups change for four builds, on `main` and now alike,** since the copies were scored against other groups, held other chains, or lacked the connector table: irma (left out 12.5 Mb, was 6.7), IP21 (12.7, was 9.6), minneola (8 of 9 sets and 22.4 Mb left out, was 9 of 9 and 3.7) and human_v2 (189.5, was 189.6).

**The "two places" trial on all 14.** Hi-C by window was counted from each adopted build's `12_broken/pairs.tsv.gz`.

| The two chains, in the adopted build (13 builds; human_v2's table was not kept) | Touching pairs with a chain of 2 windows | Touch in 2 places or more |
|---|---|---|
| Same group | 1,456 | 1,236 |
| Same set, another group | 12 | 3 |
| Different sets | 24 | 0 |
| One of them not placed | 38 | 6 |

| Build | Groups against f96fa42 | What the trial did |
|---|---|---|
| 13Q010, 14Q044, 17Q015, WatsonsChoice, irma, minneola, IrPhSD_3252, IrPhSD_3284, human | same | the same lines |
| 292 | same | names chain0034 too, the copy that moved at the build's t(4;8) |
| IrPhSD_4153 | same | names chain0037 and chain0065, each adopted with the chains it lies beside |
| IP21 | 5 chains, 4.95 Mb | names chain0048 (3.49 Mb) and chain0073 (0.97 Mb). chain0048 joins its adopted group, and left out falls from 12.7 to 9.2 Mb; it is named on 111 Hi-C pairs in 3 places, with its allele in the same adopted chromosome |
| human_v2 | 20 chains, 14.47 Mb | 7 named for 5; other haplotype 78.7 to 85.4 Mb |
| IrPhSD_4346 | 14 chains, 17.70 Mb | **worse:** adopted sets recovered 9 to 7 of 9; in a minority set 0.1 to 7.5 Mb |

- **The trial is not safe, and is not in the code.** It was right to run it on the other builds before anything was made of it.
- **What went wrong on IrPhSD_4346.** chain0020 (10.67 Mb) is the start of chr09_h2 and is in place. Its alleles are chain0033 (4.06 Mb of them) and chain0016 (3.07 Mb), which are the start of chr09_h1 in one contig. The first grouping had put chain0033 in chr5's set: it holds part of a 2.2 Mb chr5 segment that the build calls there, and it touches no chain. So most of chain0020's alleles were in chr5's set, its home was taken to be chr5, and it lay beside chain0017 of chr9 in 9 places (4,511 Hi-C pairs at 1.9 times background, in a library where a haplotype stands at 1.6). Named, its alleles count for nothing, and they were what would have brought chain0033 back: the trial leaves chain0033 on chr5, where the committed script leaves it unassigned.
- **So the test of two pairs was holding back more than stray pairs.** A chain's home is the set its alleles are in, and a grouping can have put an allele in the wrong set. With one pair the committed script turns chain0020 down, for a reason that has nothing to do with that. The fault is in the code as committed too, wherever two pairs are found; no build here shows it.
- **What would have to hold before "two places" could go in:** an allele that is not itself at home (chain0033: most of its own alleles are in chr9's set, and it is in chr5's) should not decide another chain's home. That is untried.
