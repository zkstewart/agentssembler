# D06. Is a chain in the wrong group?

**Read:** the sizes and alarms in `reports/07_group.md`, `10_groups/eval_groups.txt` (an alarm, never a reason), `scripts/review/group_profile.py` (give it `09_hic_map/pairs.tsv.gz`: with the rescue's `pairs.rescued.tsv.gz` it reports false `OTHER_CHROM` rows, 18 on 13Q010), `scripts/review/weak_placed.py`. In `group_profile.py`, `alone` (the chain is its group's only chain with pairs) and `own_low` (no group stands above the background) are not flags; only `homolog` and `OTHER_CHROM` are.

**Signals:**

- A large chain whose group disagrees with its allele conflicts or with Hi-C.
- A group far larger than its siblings. On 13Q010, satellite chains such as chain0055 and chain0090 (repeat fraction 0.85 and 0.69) stack on one chr8 group (48.2 Mb against 39.1 and 34.1). There the stack is held by graph bridges, and the build keeps it; check it in Juicebox.
- A high-copy chain passing because its density to one group is still highest. On the first WatsonsChoice build, chain0184 (262x) had 26,032 pairs inside g03 and 97,601 outside it. The 0.3.10 rebuild grouped no class `high` chain. **Read pairs outside the group as well as the best group, and check class `high` chains before ordering.**

**Subtelomeric satellite blocks.** Busk has several such chains, 0.75-3.7 Mb with repeat fraction 0.57-0.70 at the telomeric ends on the 2026 rebuild (0.8-8 Mb and up to 0.77 in the first), most of them with a telomere at one end; they align to several chromosomes at 3-7% divergence, so their allele conflicts are ignored and their reference hits mean little. Hi-C reaches them only thinly, and a group can look right by density while holding a false member. Work through the ends:

1. List telomeric ends per group, and unassigned chains with a telomere (the report does this).
2. For each such chain compare Hi-C per Mb of group, not raw counts, across all groups. Busk ratios ran from 2.1 (clear: chain0082, chain0086) to 1.3 (thin: chain0050, placed on low confidence).
3. A group has only two ends. Use a free end to choose between candidates and the graph where it exists: chain0082 had a 24 kb link to chain0013's satellite end. This is the only group decision where counting ends is the deciding evidence, so say so in the reason, and call it low confidence if Hi-C alone would not decide.

**Read the `HUB` rows of `10_groups/chain_forks.txt`** (from `scripts/review/chain_forks.py`; collapsed samples only). Each is a 2x unitig inside a chain, whose other exit reaches a chain on the homolog. `break_at` is the break that separates hub from arm. Rows to chains in no group are not flagged here, since most are ordinary bubbles until placement is known; D16 checks them. See D04: a break needs `reset 06_evidence --remap`, which costs a read mapping, so do this before spending time on order. The `hub_total` and `hub_unique` columns are the chain's own depth over the hub. A row reading under 2x there is an allele bubble, whose unitig class reads 2x only because its two alleles are near-identical. The script flags such rows `BUBBLE` rather than `HUB`; leave them alone (292: most of 30 rows with the rescue on).

**Read `10_groups/hub_cores.tsv`** (stage 06, `scripts/review/hub_cores.py`). It lists chains classed single-copy that hold a run of 50 kb or more at 2x unique-read depth. The arms around such a core read 1x on MAPQ 0 reads, which keeps the chain's median under the shared class. This test needs no groups. HUB rows need a homolog's chain at the other exit, so with the Hi-C allele rescue on, they surface one round of breaks at a time: 292 took two remaps and still missed seven. A core is `breakable` when each inner edge lies at a unitig boundary, since `break_chain.py` splits only between unitigs, and the piece the breaks free reads 2x unique in at least 75% of its windows (`core_2x_frac`; otherwise the break would carry 1x arm onto both haplotypes). Break each breakable chain at `break_left` and `break_right`, unless it is already shared, and check the edges against the windows file first. Then mark the core shared (D14), and run `reset 06_evidence --remap` once for all of them. The rescue leaves breakable chains unassigned with the call `collapsed`. `inside` means hifiasm collapsed the hub within one unitig, so no D04 break can free it. On 292, the seven cores left at stage 06 of the rebuild were all of this kind. Such a chain stays whole, and D14 chooses between two costs: on one haplotype, its core is missing from the other; shared, its 1x arms are duplicated. Weigh the genes on each part.

**Decide from** Hi-C, allele conflicts and graph links. The reference may only prompt the look.

**When evidence is thin, unassign.** Unplaced is a legitimate outcome. Reasons used:

- `Depth 262x; Hi-C spread over all groups` (high copy)
- `No graph link; 102 pairs to g01, none to its order neighbours` (no evidence for a position)

**Edit:** `edits/group_edits.tsv`, columns `chain, action, value, reason`. Actions are `group`, `unassigned .`, `shared`, `shared_in` (above ploidy 2, or across a translocation, [D14](D14_shared_chains.md)), `pair`. For `group` and `shared`, write the value as `with:chain0013`, meaning that chain's group or chromosome. That is its group before any edits are applied: if that chain is itself moved by an edit, name another chain already in the target group (Busk chain0099 `with:chain0050` went to chain0050's old group). A bare `g06` or `c4` also works, but labels are numbered by size and shift when anything upstream changes: on Busk a chain break swapped g06 with g07 and c4 with c5, and old labels would have put a chr2 hub on chr3.

**When edits move a whole haplotype between groups** (D05: two chromosomes merged and another split), add a `pair` row as well: `chainX  pair  with:chainY  reason` makes the group holding chainX, after the other edits, a haplotype of chainY's chromosome. Without it the group-to-chromosome pairing is copied unchanged from clustering, and ordering, shared copies and names would follow the old pairing. Here `with:` reads the grouping after the edits. GammaCitrus needed it: chr1 and chr7 haplotypes merged in one group, and one chr9 haplotype split in two.

**Moving a chain that is another chain's allele:** check first that the group it joins holds no allele of it (`10_groups/alleles.pairs.tsv`). Grouping never puts the two together, so needing to is a sign that another chain is misphased. Read [D05](D05_group_count.md#a-chromosome-in-three-clusters), "A chromosome in three clusters". `08_bridges` lists such edits in `10_groups/final.edit_conflicts.tsv` and raises an alarm.

**After:** `run` continues, as `08_bridges` applies the edits. If you find this later, edit and `reset 08_bridges`.

**A low-confidence chain: walk the graph from its gap end first.** In the first Busk build, chain0042 (4.6 Mb, repeat fraction 0.77) had 1,144 links to its scaffold against 874 to another, and Hi-C was flat at its end, as at a control gap. The graph settled it: its end unitig and the next chain's arm converge on one unitig. Do not leave such a note open until validation, as I did.
