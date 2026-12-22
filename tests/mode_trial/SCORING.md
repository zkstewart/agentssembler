# Trial of grouping and ordering modes: scoring

Goes with [PROTOCOL.md](PROTOCOL.md), which names the arms and levels. **Status: approved by the user, 2026-12-22.** The measures and pass marks are fixed before the first build and do not move after.

## The sheet

`scores.tsv`, one row for each figure: genome, level, arm, agent, measure, value, source. `score.py` writes the rows from the builds' own files:

```bash
python3 tests/mode_trial/score.py build WORK --genome 14Q044 --level raw --arm B
python3 tests/mode_trial/score.py key CLONE_KEY_OUT
```

Rows it cannot make (disputes, effort) are added by the orchestrator, with the file they come from. `NA` means that the file was not there: find out why before going on.

## Is it right?

| Measure | From | Levels | Genomes |
|---|---|---|---|
| Mb on a wrong chromosome, on a wrong haplotype, translocated pieces in the wrong set, left out | `clone_key.py` | raw; IP21 guided too | The keyed ones: six Murcott builds, human_v2, potato, artichoke |
| **Silent:** wrong, and nothing pointed at it. `joint` points by marking a chain `review` or `unplaced`, `cluster` by naming it in a `# WARNING` | the same | raw | The same |
| Pieces put back | `cut_recover.py` on the finished builds | raw | Any with groups. Tests ordering only |
| Disputes won | below | raw, guided | All diploids |
| Overlaps written twice, kb | stage 09 | raw, guided | All |

`cut_recover.py` runs `search` and `count` on the same groups. On arm C's groups it says whether `count` does as well there.

### Disputes

Where there is no key, look where the arms differ. For each pair of arms:

1. List the places, of 200 kb or more, where they differ in a chain's chromosome, haplotype or neighbour. If there are over 40, take 40 at random, each as likely as its length.
2. A new agent settles each one. It sees the two versions as X and Y, in random order for each place, and not which arm either is. It may use **graph overlaps and reads across a junction only**, not Hi-C, which both methods read, and not the reference.
3. Answers: X, Y, neither, or cannot be told. The last is expected often, and is counted.

## Is it a better assembly?

| Measure | From |
|---|---|
| Gaps, contig N50, placed and unplaced Mb | AGP and FASTA |
| Gene copies short; genes with more copies than the ploidy. Neither depends on haplotype numbers | Stage 15 (guided and best) |
| Telomere to telomere | Stage 15 (guided and best) |
| Homolog crosstalk | `hic_crosstalk.py`, level 3 only. It rests on the Hi-C that made the build, so it decides nothing here |

## What did it cost?

| Measure | From |
|---|---|
| Edits by file, alarms from stage 07, resets | `score.py` |
| Items raised, looked at and left at each stop | The agent's `NOTES.md` |
| Agent tokens, job core-hours | The orchestrator |

## Noise

14Q044's arm B is run by two agents. **The noise of a guided measure is the difference between those two.** A smaller difference between arms is written as "no difference". One pair is a rough guide and not a test.

## Pass marks

Diploids only. Above ploidy 2 nothing passes or fails: see `issues.tsv`.

**`joint` becomes the default for diploids if C, against B, meets all four:**

1. **Not more wrong.** Wrong Mb of the three kinds, summed over the genotypes (the mean of the six Murcott builds counts as one), no more than B's, and on no single build more than B's by over 1% of the labelled Mb.
2. **Not more silent.** Silent wrong Mb no more than B's, summed the same way.
3. **Disputes.** At least as many won as lost, over all diploids.
4. **As good an assembly.** On every diploid at the guided level, gaps and gene copies short no more than B's plus the noise.

**On present code it does not meet the first.** That is known before the trial: on IP21 `joint` has 27.7 Mb wrong to `cluster`'s 15.6, and on 292 10.0 to 0.6, both over 1%.

**The exception, set by the user before the trial:** condition 1 can be passed after the fact on IP21, if a change to `group_joint.py` is found that would have met it there had it been made before the trial. For that to be shown and not argued:

- the changed `joint` meets condition 1 when the raw level is run again on **every** keyed build, IP21 among them, with nothing about IP21 or any one build written into the code;
- at least one keyed genotype was not looked at while the change was written (human_v2, or the potato's key), and it is no worse there;
- conditions 2 to 4 then hold with the changed code too: the raw runs again on every diploid, and the guided run again wherever its raw groups differ.

The exception names IP21 only. **292 fails the same condition for another reason,** a translocated piece, so a change has to mend that as well, or the user has to extend the exception.

**`count` stays the default unless B, against A, does any of these:**

- loses more disputes over order than it wins, over all diploids;
- on two diploids or more, has gaps or gene copies short above A's by more than the noise.

Either one puts the choice before the user again.

## What the result cannot say

- Four or five diploids, most of them citrus: a result for citrus, with human_v2 as the only check outside.
- One agent for each arm: a good or bad run by an agent looks like a good or bad method, but for what the noise shows.
- The shared start is the same for all arms, so nothing is learnt about stages 01 to 06 except from `issues.tsv`.
