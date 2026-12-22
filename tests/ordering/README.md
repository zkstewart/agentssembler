# Checking a change to the ordering stage

Not needed to run an assembly. For a change to `order_count.py`, `hic_order.py` or stage 09. What it showed so far is in [RECORD](../../docs/RECORD.md#cut-and-recover-an-order-test-with-a-made-answer).

`cut_recover.py` **T** cuts pieces of known length out of long unitigs of finished builds, hides where they came from, runs the real stage 09 on the result with each method, and counts the pieces that come back to their place. The answer rests on no Hi-C, no reference and no earlier order, and any build that was ordered will do.

```bash
python3 tests/ordering/cut_recover.py builds.tsv OUT --only NAME,NAME            # both methods, 3 sets of cuts: about 1 min a build
python3 tests/ordering/cut_recover.py builds.tsv OUT2 --code OTHER_CHECKOUT      # the same cuts with other code
python3 tests/ordering/cut_recover.py builds.tsv OUT3 --scramble --methods count # the control
```

`builds.tsv` is the list [`tests/grouping`](../grouping/README.md) uses: name and work directory, kept out of the repository.

- **Read `report.md`:** the share right by length, how often a confident placement is wrong, the methods on the same pieces, and the pass mark. `cassettes.tsv` has a row for each piece. With each set's `12_shared/order.raw.tsv` it shows what went wrong.
- **It is easier than a real order.** The pieces are clean sequence from inside unitigs, so use it to compare, not as an assembly's accuracy.
- **The control:** with Hi-C positions scrambled, `right` and `turned` must come out about even. If `right` leads, something gives the answer away. Judge that on several hundred pieces: on 174 chance alone gave 12 to 32.
- **Do not move the pass mark after a run,** and tune on some builds and test on others. Builds of one clone are one genotype.
- **About one piece per 10 Mb** of long unitigs. Many more would break the genome more than any real one is.
