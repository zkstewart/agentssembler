# IP21: how the blind verdicts are counted (written 2026-12-30, before a verdict was given)

1. The measure is the column `verdict`, by place, joined with `key/key.tsv`. For each pair of runs and level: won, lost, neither, cannot. A question compared at two levels or for two pairs counts at each, as on the earlier genomes. `near_exact` is reported beside it.
2. The number of separate questions behind the verdicts (column `question`) is given in words beside the counts.
3. The verdicts are not changed after the key is opened. If a verdict turns out to rest on an error, the count stands and the error is described.
4. **Layers.** IP21 is a mixture of two cell populations (about 78 to 22; `IP21/layer_chimera/`, evidence made before this sheet). After the verdicts are locked, each place is compared by its chains and joins with the 12 events there. Where one version is the changed and the other the unchanged state, the place gets the note "both true, by layer" and which version the majority carries. The note does not change the count; the counts are also given without those places.
5. The orchestrator saw one row of the key by mistake while making the sheet (P01: runs raw_A as X, raw_B as Y). The judge did not.
6. The question for the pass marks is unchanged (SCORING.md): C against B, and B against A, summed over the diploids.

# What came out (added after the key was put together with the verdicts)

| Comparison | Places | Won | Lost | Neither | Cannot | Won/lost without the layer places |
|---|---|---|---|---|---|---|
| raw, B against A | 2 | 0 | 0 | 1 | 1 | 0 / 0 |
| guided, B against A | 5 | 0 | 0 | 0 | 5 | 0 / 0 |
| raw, C against B | 10 | 3 | 4 | 0 | 3 | 2 / 4 |
| guided, C against B | 7 | 2 | 0 | 0 | 5 | 2 / 0 |

`near_exact` gives the same counts. 23 places rest on 22 separate questions. No verdict rests on reads: the haplotypes are identical there for longer than the reads.

- **C against B, raw.** Lost: P06, P11, P12 (small shared pieces joined to the wrong neighbour) and P16 (chain0009 on the wrong haplotype, 14.3 Mb; the answer key says the same). Won: P07, P08 and P19, chains that `joint` places by graph links and `cluster` leaves out.
- **C against B, guided.** Won: P14 and P22, the two haplotypes' paths through the tangle that A and B left out, 23.5 Mb of moved chains. Of the 204 joins only C has at these two places, 202 are direct links of the graph; the other two are one join, chain0043 to chain0076, seen at both places.
- **B against A:** nothing could be told, so these say nothing about `count` against `search`.
- **Over the four diploids, C against B: 21 won, 21 lost** (raw 11 and 12, guided 10 and 9). Without P19 it is 20 and 21.

**Checked by the coordinator** with a script of its own on the L lines of the graph: at the eight places with a winner that are not P16, every join of the losing version that the judge calls unsupported has no link, and every join of the winning version has one, but for one at P08, P14 and P22 each.

**Layers** (point 4). Two places set the changed state against the unchanged:
- **P09** (guided, A against B; `cannot`): both true, by layer (K4, the inversion on chr07). B holds the majority's version, A the minority's.
- **P19** (raw, C against B; won by C): both true, by layer (N8, the end of chr09). raw C joins chain0116, which about a fifth of the cells have; raw B ends at the telomere that the majority has there. The link that wins it is real, and is not what most cells carry.
- P16 and P22 lie beside the exchanges N4 and N5; their versions do not differ in a changed joint.

Every locked number above stands as counted.

**P07 rests on an error of the graph (found after the lock, 2026-12-30).** The link that wins it for raw C, chain0002 to chain0068, is given as an overlap of 92,304 bases that the sequence does not have: the two ends share 31% of their 31-mers, and no raw read crosses. The judge had noted that the overlap is not exact. By point 3 the count stands. Without P07 C has won 20 and lost 21 over the four diploids; without P07 and P19, 19 and 21. A, B and C all hold the same join after editing.
