#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Group chains into chromosome sets and haplotypes with one score: the replacement for hic_group.py (settings.group_method: joint). Any ploidy;
above 2 it has been run on made-up genomes and one real build, a triploid without shared chains (see "More than two haplotypes" below);
it says so in a D05 warning.

Every chain has a state: a set, and within it haplotype 0, haplotype 1, or both (a shared, collapsed chain: --shared). The score of a
grouping is the sum over all pairs of chains in one set of the log-odds of what is seen between them against their being on different
chromosomes:

  Hi-C       the pair count, negative binomial, against the count expected of chains on different chromosomes: each chain's total contact with
             chains now in other sets, and the pattern that is left between chromosomes (gene-rich ones lie together). How far above that
             chains of one haplotype, of two homologs, and of a shared chain lie is learned from the grouping and refitted, so a flat library
             gives weak log-odds and a sharp one strong ones. Nothing is switched at a flatness cut. No pair of chains counts for more than a
             fixed amount, so one misjoined or repetitive chain cannot decide alone.
  alleles    two chains that align as alleles are on different haplotypes of one set. Where that is worth --minMargin, Hi-C between them is ignored: much of it is
             mis-mapped. A shorter match does not silence it.
  graph      a graph or read link joins chains of one haplotype (or a shared chain and either). So do the two sides of a unitig cut
             (--cutLinks, cut_links.py: an arm and the 2x core cut out of its unitig at D04), which have no overlap and few reads across
             them, and count for more (--cutOdds): they were one unitig. A cut core is a shared chain, so its link says which set an
             arm is in, not which haplotype; an arm with no Hi-C of its own then has a set and no haplotype (leans_to), for the rescue or D06.

Shared chains take part from the start: where a chromosome is mostly collapsed they are what holds it together. Groups merge while a merge
raises the score, and no further, so the number of sets is a result. Then single chains move, sets are cut in two where that raises the
score, sets merge again, and haplotypes are phased from many starts. Only while there are more sets than --chroms, two sets also join when
all the Hi-C between them, taken together, is clearly above the background (--poolZ); a join on less than that is a warning. Nothing is
joined or cut to get up to --chroms. With fewer sets than that, the rates are fitted again from higher starting floors: where chains are whole
chromosomes, few pairs share one, and the first fit can mistake the strongest pairs of different chromosomes for contact within one.

The background is refitted from the chains now in different sets: its level and spread, each chain's own level, and what chromosomes show
each other beyond that. A chain that is a whole chromosome has nearly all its contact inside itself, so against the first guess (a balance
of each chain's total) it stands several times over every other chain and joins the largest set. Where a chain of a chromosome's size turns
out at over twice its level, the grouping made on the old level is not kept. Where the pairs of chains with Hi-C enough are under 200, spread and
pattern stay as first guessed, and the chains' levels are still fitted if the pairs are few because the chains are: an assembly of whole
chromosomes and arms.

Where whole-chromosome chains are most of the genome they join each other in the first grouping, and the chains outside that set are too few
to show it. So with fewer sets than --chroms still, the fit is begun once more from a level for each chain that needs no grouping: what it
shows the chains it shows least, leaving out as many of the others as one chromosome could be. That fit is used if it gives more sets, no
more than --chroms, and sets no more alleles apart. It is not tried on sparse Hi-C, or where those levels are the first guess for most chains.

A translocated segment lies on one chromosome and has its alleles on another. Its alleles are worth several times what the few pairs of
long chains it touches are, so they would take it back to the chromosome it came from. Hi-C comes before alignment to homologs. So after
each grouping but the first, chains whose alleles are in one set and that touch beyond doubt are taken as blocks, and a block that touches
a larger block of another set at one place is displaced (displaced(), which lists the tests): in the groupings after, its alleles count
for no set, though they still keep it off their own haplotype, and Hi-C between it and its alleles' chromosome is ignored as Hi-C between
alleles is. Each is a "# displaced" line and a D05 warning, and a block that failed one test is a "# not displaced" line.
A mask is withdrawn if the resulting fit places a block with its alleles or splits it from its contact endpoints.
If all masks are withdrawn the fit is replayed without detection. Applied masks, withdrawals and rejected candidates
are recorded for review. A changed or unsupported hypothesis cannot certify its own placement.
Which of two copies moved is not known: the block named may be the one in place, with its allele inside a longer chain of the other
chromosome, and in a diploid with one exchange all four ends are named. Not solved: with many reads placed on the wrong copy the two
chromosomes are one set, and nothing is found; and a block that touches one long chain, in one pair of chains, is not named (two pairs
are asked for: no pair of chains decides alone).

A set with almost no alleles (under --hemiAllelic of its bp) is given one haplotype if Hi-C holds its halves together: without alleles nothing
contrasts the two, and Hi-C would split it by distance. That is X or Z in a heterogametic sample, a chromosome with no homolog, or a wrong set.
If Hi-C does not hold them, they stay two haplotypes: X with Y, which share only their ends. A D05 warning either way.

Each chain's margin is the score it loses in its best other set, and on the other haplotype. Under --minMargin it is unassigned, with the
set or haplotype it leans to in OUT.margins.tsv. A chain alone in a set of a chromosome's size is kept whatever its margin: it is a whole
chromosome in one chain and joins nothing, so there is nothing to refuse. A small margin there is a D05 warning. So is a chain that is an allele of a longer
chain on its own haplotype (--ownAllele). turn_margin there is what a chain loses by changing haplotype together with a block of others: two arms
can each be phased well and not to each other, and no chain's own margin shows it. Those rows, and the warnings, are what the agent has to decide.
At ploidy 1 that is all that keeps a heterozygous stretch from being written twice, so there it holds for satellite chains (--repeat) too, whose
alleles count for nothing elsewhere, where the two chains' depths add up to one copy (--classDepth, --hap): two arrays that merely look alike have two.

More than two haplotypes (--ploidy 3 and up). The score is the same; three things differ.
  how many haplotypes a set has is decided by its alleles, never by Hi-C: chains far apart on one haplotype touch about as much as homologs
             do, and with a haplotype to spare Hi-C would put them on two. A set has as many as chains that are all alleles of each other
             are found together, over --hemiAllelic of its bp; a chain starts a new one only with an allele on every one there is.
  dosage     a shared chain need not be in every haplotype: its depth says in how many (--classDepth, --hap), from 2 up; without them, all.
             Which ones: Hi-C and graph links to each haplotype's chains, and against a haplotype, its alleles of the shared chain. Chains
             in fewer haplotypes than their set has are in OUT.dosage.tsv, as hic_group.py writes it (the hic_ratio column holds the margin,
             a score; call is what decided, or arbitrary). Two shared chains that are alleles of each other get no haplotype in common.
             A shared chain and a chain that together stand for no more haplotypes than there are can be alleles, and that holds them in
             one set, where at ploidy 2 an allele of a shared chain speaks against it.
  opposite a shared chain  a chain has no allele among single-haplotype chains, which is what names a haplotype elsewhere. It is on none of
             the haplotypes that carry the shared chain, so the two are settled together (placed: by_shared in OUT.margins.tsv).
A chain's haplotype margin is against the haplotypes that other chains are on: one that only copies of shared chains are on is no rival.
Not done above ploidy 2: a call of which arrangement of whole arms is right where haplotypes recombine in the collapsed stretches (the
turn_margin rows say where that is open), and anything for a chromosome present in more copies than --ploidy.

Chains under --coreLen, satellite chains (--repeat) and the ones with least Hi-C when there are over --maxCore are placed at the end against the
finished sets: they follow the grouping and cannot change it.

Usage: group_joint.py links.tsv alleles.pairs.tsv chains.fai OUT --chroms N --ploidy P [--shared shared.txt] [--endLinks end_links.tsv] [--cutLinks cut_links.tsv] [--repeat chain_repeat.tsv] [--alleleBlocks BLOCKS] [--copyDepth depth.windows.tsv BLOCKS --hap DEPTH] [--classDepth chain_class.tsv --hap DEPTH]
Review includes reciprocal phase exchanges without disputed core anchors and placements that rely on one allele partner alone.
For late placements, recheck phase without graph or read links supported only at branched ends.
With repeat information and ploidy above one, OUT.repeat_phase.tsv shows the effect of ignoring absent contacts for accepted late repeats.
Output: OUT.decisions.tsv, OUT.review.tsv, OUT.queue.tsv, OUT.tsv (chain, length, group), OUT.chroms.tsv, OUT.shared.tsv, OUT.margins.tsv, above ploidy 2 OUT.dosage.tsv; a log with one "# WARNING (D05)" or "(D06)" line per alarm.
'''
import argparse, collections, itertools, math, sys, time
import numpy as np


def balanced(T, rounds=2000):
    """b with b[i] x (sum(b) - b[i]) = T[i]: the count expected between chains i and j, if partners were random, is b[i] b[j]"""
    T = np.maximum(T, 1e-9); b = T / math.sqrt(T.sum())
    for _ in range(rounds):
        r = T / np.maximum(b * (b.sum() - b), 1e-12); b *= np.sqrt(r)
        if abs(np.log(r)).max() < 1e-6: break
    return b


class NB:
    """log-odds of counts n over means m x rate (a mixture of rates) against mean m, negative binomial with dispersion phi"""
    def __init__(self, phi): self.a = 1.0 / phi
    def logodds(self, n, m, rates):
        """1-d arrays, in pieces that fit the processor's cache: this is most of the work of a run"""
        a = np.float32(self.a); out = np.empty(len(n), np.float32); q = np.asarray(rates, np.float32)[:, None]; lq = np.log(q)
        for k in range(0, len(n), 16384):
            x = n[k:k + 16384].astype(np.float32)[None]; y = m[k:k + 16384].astype(np.float32)[None]; w = x * lq - (x + a) * np.log((a + y * q) / (a + y)); top = w.max(0); out[k:k + 16384] = top + np.log(np.exp(w - top).mean(0))
        return out


def empty_level(e, empty, far):
    """The background where most pairs of chains have so few Hi-C pairs that the middle one says nothing: the level at which as many pairs of
    chains would have none as do. e: expected counts at level 1; empty: which have none; far: the share of them on different chromosomes."""
    lo, hi = 1e-4, 10.0
    for _ in range(50):
        m = math.sqrt(lo * hi); lo, hi = (m, hi) if far * np.exp(-e * m).sum() > empty.sum() else (lo, m)
    return math.sqrt(lo * hi)


def robust(hc, hh, hs, one, stray=1e-3, missed=0.03, far=0.1):
    """No pair of chains may decide alone. Any pair on different chromosomes may show strong contact with probability `stray` (a misjoined chain, a
    repeat), and any two homologous chains with probability `missed` (mis-mapped reads between alleles the alignment did not find). So one
    pair is worth at most -log(stray) = 6.9 for a set, and -log(missed) = 3.5 for a haplotype. Two chains of one chromosome may also touch no
    more than strangers do, with probability `far`: they lie at its two ends. So a pair is worth at least log(far) = -2.3 against a set, where it says
    nothing of haplotypes: a pair with a shared chain, and any pair at ploidy 1 (one). On soy123, 25 times as deep as the citrus libraries, such
    pairs counted up to -36 each and 12 Mb at one end of a chromosome was left out. Between two chains of a haplotype there is no such limit: that they
    should touch is what tells the haplotypes apart, and with one 136 Mb of a citrus build went to the other haplotype (2 without)."""
    near = lambda v: np.logaddexp(math.log(1 - far) + v, math.log(far)); hs = near(hs); hc = near(hc) if one else hc
    hh = np.logaddexp(math.log(1 - missed) + hh, math.log(missed) + np.maximum(hc, hh)); cap = lambda v: v - np.logaddexp(math.log(1 - stray), math.log(stray) + v)
    return cap(hc), cap(hh), cap(hs)


def own_level(n, E, use, w, drop):
    """Each chain's level against the chains of other chromosomes, with no grouping to say which those are: of the chains it has pairs with
    (use), those it shows most are left out, up to `drop` of them by size (w; the chain at the limit counts in part), and the rest say what
    it shows by chance. Its own chromosome is among those left out so long as it is no more than `drop` of the genome. The levels of all chains are fitted together,
    as in balancing. A chain with under 50 pairs expected among the rest stays at 1."""
    C = len(n); f = np.ones(C)
    for _ in range(max(40, min(400, int(3e8 / C ** 2)))):                                        # slow where little says how the level divides between two kinds of chain; a round sorts every chain's pairs
        G = E * np.outer(f, f); r = np.where(use, n / np.maximum(G, 1e-12), -np.inf); o = np.argsort(-r, 1, kind="stable"); u = np.take_along_axis(use, o, 1); m = np.where(u, w[o], 0.0)
        keep = np.clip((np.cumsum(m, 1) - drop * m.sum(1, keepdims=True)) / np.maximum(m, 1e-9), 0, 1) * u; den = (np.take_along_axis(G, o, 1) * keep).sum(1); v = np.where(den >= 50, ((np.take_along_axis(n, o, 1) * keep).sum(1) + 5) / (den + 5), 1.0); f *= np.sqrt(v)
        if abs(np.log(v)).max() < 0.0005: break
    return f


def two_sides(far):
    """[(chains of one side, chains of the other)] for each connected part of the pairs `far` that joins chains of two sides only: two sets,
    or three with the pairs between two of them left out. Any other part is left out of the list."""
    N = len(far); side = np.full(N, -1); out = []
    for s in np.flatnonzero(far.any(1)).tolist():
        if side[s] >= 0: continue
        side[s] = 0; front = np.array([s]); c = 0; part = [[s], []]; two = True
        while len(front):
            nb = far[front].any(0); two &= not (nb & (side == c)).any(); front = np.flatnonzero(nb & (side < 0)); c = 1 - c; side[front] = c; part[c].extend(front.tolist())
        if two: out.append((np.array(part[0]), np.array(part[1], int)))
    return out


def background(n, E, far, rng, rank=3):
    """(factor per chain, log-factor per pair): what chains on different chromosomes (far) show above a flat background. Chromosomes are not
    mixed at random in a nucleus: gene-rich, small ones lie together, and in human IMR90 show each other several times the mean contact.
    Read against a flat background, they are one chromosome. First each chain's total is balanced again on far pairs alone, as it was
    balanced on all; then the leading patterns of what is left are fitted on the far pairs, and stand for the near ones too. A pattern counts
    by what it has over noise, so that a library without one gets none."""
    N = len(n); f = np.ones(N); o = (n * far).sum(1); e0 = E * far
    for _ in range(30): f *= np.sqrt((o + 5) / (f * (e0 @ f) + 5))
    # Between two sides only, any factor on one side with its inverse on the other fits the far pairs as well, and where the fit lands is an
    # accident; but it sets what is expected within each side. The factors are then taken as near 1 as they can be (least sum of |log|),
    # which a few chains with a level of their own do not move
    for s, t in two_sides(far):
        if len(t): k = math.exp(float(np.median(np.concatenate([-np.log(f[s]), np.log(f[t])])))); f[s] *= k; f[t] /= k
    G = E * np.outer(f, f); Z = np.where(far, np.clip((n - G) / (G + 10), -1, 3), 0.0)
    def top(M, V):
        for _ in range(12): V = np.linalg.qr(M @ V)[0]
        w, U = np.linalg.eigh(V.T @ M @ V); return w, V @ U
    V = np.linalg.qr(rng.normal(size=(N, rank + 5)))[0] if N > 40 else None; fit = np.zeros((N, N))
    if V is None: return f, fit
    sg = np.triu(rng.choice([-1.0, 1.0], (N, N)), 1); noise = 1.2 * abs(top(Z * (sg + sg.T), V)[0]).max()
    for _ in range(8):
        w, U = top(np.where(far, Z, fit), V); V = U; k = np.argsort(-abs(w))[:rank]; w, U = w[k], U[:, k]; t = np.sign(w) * np.sqrt(np.maximum(w * w - noise * noise, 0)); fit = (U * t) @ U.T
    return f, np.log(np.clip(1 + fit * (1 + 10 / np.maximum(G, 10)), 0.4, 5))


def components(E):
    """a number for each node of a graph given as a square table of which pairs are joined, the same for all that are joined in turn"""
    lab = np.full(len(E), -1); n = 0
    for x in range(len(E)):
        if lab[x] >= 0: continue
        lab[x] = n; fr = np.array([x])
        while len(fr): fr = np.flatnonzero(E[fr].any(0) & (lab < 0)); lab[fr] = n
        n += 1
    return lab, n


def touching(H, P, R, n, own, tau, least=20):
    """Which pairs of chains lie on one haplotype beyond doubt: a pair worth tau on 20 Hi-C pairs or more, with half as much Hi-C
    again as either has with an allele of the other (reads placed on the wrong copy give the alleles of a chain's neighbours a shadow
    of its contact). A graph link is part of the score and decides nothing alone: on a real build one short chain had links to chains
    of two other chromosomes. H: the score of a pair on one haplotype by Hi-C and links; P: which pairs are alleles; R: Hi-C over
    background; n: Hi-C pairs; own: chains that are not shared"""
    C = len(H); P = P & own[:, None] & own[None]; Rm = np.where(P, 0, R).astype(np.float32); Q = np.zeros((C, C), np.float32)
    for i, j in zip(*(v.tolist() for v in np.nonzero(np.triu(P, 1)))): Q[i] = np.maximum(Q[i], Rm[j]); Q[j] = np.maximum(Q[j], Rm[i])
    Q = np.maximum(Q, Q.T); Q *= 1.5; touch = (H >= tau) & (Rm >= Q) & (n >= least) & own[:, None] & own[None] & ~P; np.fill_diagonal(touch, False); return touch


Seam = collections.namedtuple("Seam", "part target count pairs alleles relatives left right home")
Fit = collections.namedtuple("Fit", "group S D E nb phi rates fc spread pooled round seams rejected history settled low start touch pending recent")


STABILITY_ROUNDS = 3


def partition(model):
    """A label-independent snapshot of complete core sets and their haplotype partitions."""
    groups = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, (k, h) in enumerate(zip(model.c, model.h)):
        groups[k][h].append(i)
    return frozenset(frozenset(map(tuple, phases.values())) for phases in groups.values())


def stable_core(fitted, base):
    """Core indices exempt from the iteration-limit alarm only.

    Compare actual memberships, including splits and merges, through the last
    rounds and final pooling. A moving primary partition, a large background
    correction, or no unmasked comparison leaves the global alarm in place.
    Neither later placements nor any set touched by a displacement is exempt.
    """
    if base is None:
        return set()
    final = partition(fitted.group)
    common = set(final)
    for fit in (fitted, base):
        if len(fit.recent) < STABILITY_ROUNDS:
            return set()
        for snapshot, moved in fit.recent:
            if moved:
                return set()
            if fit is fitted and not fit.settled and snapshot != final:
                return set()
            common.intersection_update(snapshot)
        common.intersection_update(partition(fit.group))

    touched = set()
    for seam in fitted.seams + fitted.pending:
        for indices in (seam.part, seam.target, seam.alleles, seam.relatives):
            touched.update(indices)
    for part, target, _ in fitted.history:
        touched.update(part)
        touched.update(target)
    stable = set()
    for phases in common:
        members = set(itertools.chain.from_iterable(phases))
        if members.isdisjoint(touched):
            stable.update(members)
    return stable


def fit_with_replay(fit1, low, start):
    """the grouping and its parameters, refitted in turn. low: contact within a chromosome is never taken to be under this, x background.
    start: a level for each chain, x the first background, for the first grouping.
    Where chains were found displaced and none of it held to the end (fit1), the fit is made again without looking for any: the
    groups are then those of a fit that never named one"""
    proposal = fit1(low, start, True)
    if proposal.history and not proposal.pending:
        clean = fit1(low, start, False)
        return clean._replace(history=proposal.history + [
            (v.part, v.target, "unstable fit discarded") for v in proposal.seams],
            rejected=proposal.rejected, touch=proposal.touch)
    return proposal


def junction_support(touch, n, lengths, part, target):
    """Rank local collections of contacts only after checking all three requirements.

    Each collection must lie within one hop of a single observed contact on BOTH
    sides. A chain of successively more distant contacts cannot extend it.
    Return (reason, rank, part endpoints, target endpoints).
    """
    x, y = np.nonzero(touch[np.ix_(part, target)])
    left, right = part[x], target[y]
    if len(left) > 3000:
        return "too many contacts to verify locality", (), left, right
    local = ((left[:, None] == left) | touch[np.ix_(left, left)]) & (
             (right[:, None] == right) | touch[np.ix_(right, right)])
    internal = np.triu(touch[np.ix_(part, part)], 1)
    within = n[np.ix_(part, part)][internal].sum()
    bp = lengths[part].sum()
    best = None
    for mask in np.unique(local, axis=0):
        a, b = left[mask], right[mask]
        covered = lengths[np.unique(a)].sum()
        count = n[a, b].sum()
        why = ""
        if len(a) < 2:
            why = "it touches them in 1 pair" + (" at each separate location" if len(left) > 1 else "")
        elif 2 * covered < bp:
            why = f"only {covered / 1e6:.2f} Mb of it is in chains that touch them"
        elif 10 * count < within:
            why = f"the pairs of chains that touch them hold {count:.0f} Hi-C pairs, and those between its own chains {within:.0f}"
        rank = (not why, len(a), covered, count)
        if best is None or rank > best[1]:
            best = (why, rank, a, b)
        elif rank == best[1] and not why:
            best = ("equally supported locations", rank, a, b)
    return best


def displaced(touch, P, AB, n, own, ln, sets, was, never):
    """Chains that lie on one chromosome and have their alleles on another: a translocated segment. Alleles alone would put it with the
    chromosome it came from, against its Hi-C, and Hi-C comes before alignment to homologs. So such chains are found here, from a
    grouping, and in the next their alleles draw them to no set.
    touch: touching(), on the first background; P: which pairs are alleles, AB: over how many bp; n: Hi-C pairs; own: chains that
    are not shared; sets: the set of each chain in the grouping; was: chains found displaced before; never: chains not to be found.
    A chain's home is the set that holds most of its alleles (over half their bp, and a fifth of its length): where its alleles are,
    not where it is, so the same whether the chain was put with its alleles or with its neighbours. An allele that is itself
    displaced is left out: it is not at home, and at ploidy 2 it would take its only allele's home with it. So is an allele that
    the grouping put in another set than most of its own alleles while no chain of that set touches it: nothing holds it there, it
    may be the one in the wrong place, and it must not make a chain that is in place look displaced (a real build: a 5.7 Mb chain
    that touches no chain, put in the set of a 1 Mb segment it carries; its homolog's 10.7 Mb chain then had most of its alleles
    "elsewhere"). An allele in another set than its own alleles that does touch a chain there still counts: left out, made-up
    diploids with one exchange came out with a chromosome in two sets. Chains of one home that touch in turn are a block. A block is displaced where it touches a larger block of another home (the larger keeps its home: a haplotype
    belongs to the chromosome most of it came from) and all of this holds:
      two or more pairs touch near a common contact, within one hop on each side. No pair of chains decides alone.
      half its bp or more are in the chains of those pairs: one chain of a haplotype that touches another chromosome twice is a chain
          to look at, not a haplotype in the wrong place;
      those pairs hold a tenth as many Hi-C pairs as the pairs of its own chains that touch. Counted in the pairs that touch, on both
          sides, and not over all pairs of chains: two large blocks have Hi-C pairs enough by their size alone. Counted over all
          pairs, whole haplotypes of a made-up genome with a few stray pairs to another chromosome's stood at 0.11 to 0.35 and were
          named; as counted here they stand at 0.01 to 0.04. On 13 real builds no block that passed the two tests above failed this
          one: the blocks of several chains named there stood at 1.0 to 15. A block of one chain has none of its own: it passes.
    The touches are those of the first background and not of the one fitted to the grouping: that one is fitted to pairs of chains in
    different sets, a displaced chain put with its alleles is in another set than its neighbours, and its contact with them was then
    fitted away as background (790 Hi-C pairs at 2.5 x background, on a made-up genome).
    An earlier version joined chains that touch in turn whatever their alleles, and split the result by where the alleles were. On real
    builds one graph link through a short chain, or one pair of small chains with 2 to 8 Hi-C pairs, joined haplotypes of 3 to 6
    chromosomes into one, and no translocated chain came out as a part. Here a block never crosses homes, a chain that runs across the
    breakpoint has the home of its larger side, and a stray pair joins nothing.
    -> (which chains, [(the block, the block it touches, Hi-C pairs in the pairs of chains that agree, how many of those, chains
    its alleles are in, all chains of the blocks of its home those are in, the pairs: its chains, the other's, its alleles' chains
    that are in its home)], [(a block that was not taken, what it touches, why not)])"""
    C = len(ln); mark = np.zeros(C, bool); out = []; no = []; P = P & own[:, None] & own[None]                 # an allele of a shared chain says nothing here
    if not P.any(): return mark, out, no
    ns = int(sets.max()) + 1; PA = np.where(P, AB, 0).astype(np.float32)
    def homes(use):
        by = np.zeros((C, ns))
        for s in range(ns): by[:, s] = PA[:, (sets == s) & use].sum(1)
        top = by.argmax(1); most = by[np.arange(C), top]; return np.where((most > 0.5 * by.sum(1)) & (most >= 0.2 * ln) & own, top, -1), by
    # then without the alleles that are in another set than their own alleles and that no chain of that set touches: nothing holds them there
    home, by = homes(~was); held = (touch & (sets[:, None] == sets[None])).any(1); home, by = homes(~was & ((home < 0) | (home == sets) | held)); known = home >= 0
    eq = (home[:, None] == home[None]) & known[:, None] & known[None]; lab, nb = components(touch & eq); cross = touch & ~eq & known[:, None] & known[None]; del eq
    for b in np.unique(lab[cross.any(1)]).tolist():
        m = np.flatnonzero(lab == b)
        bp = ln[m].sum()
        if never[m].any():
            continue
        eligible = []
        for k in np.unique(lab[cross[m].any(0)]).tolist():
            K = np.flatnonzero(lab == k)
            if bp >= ln[K].sum():
                continue
            why, rank, ai, bi = junction_support(touch, n, ln, m, K)
            if why:
                no.append((m, K, why))
            else:
                eligible.append((rank, K, ai, bi))
        if not eligible:
            continue
        if len(eligible) > 1:
            no.extend((m, K, "multiple qualifying targets") for _, K, _, _ in eligible)
            continue
        _, K, ai, bi = eligible[0]
        mark[m] = True
        dm = np.flatnonzero(PA[m].sum(0) > 0)
        origin = home[m[0]]
        relatives = np.unique(lab[dm[home[dm] == origin]])
        vm = np.flatnonzero(np.isin(lab, relatives) & (home == origin))
        out.append(Seam(m, K, int(n[ai, bi].sum()), len(ai), dm, vm, ai, bi, dm[sets[dm] == origin]))
    return mark, out, no


def majority(part, c, ln):
    """Only a strict physical majority identifies a destination, independent of label numbering."""
    bp = np.bincount(c[part], ln[part])
    return int(bp.argmax()) if 2 * bp.max() > bp.sum() else None


def with_alleles(part, c, PA, ln):
    """Use all informative, non-shared allele bp as a conservative check on a proposed move."""
    dest = majority(part, c, ln)
    al = PA[part].sum(0)
    return bool(dest is not None and al.sum() > 0 and 2 * al[c == dest].sum() >= al.sum())


def apply_seams(S, D, A, G, away, seams, tk, tv):
    """Suppress contact shadows as a union, then restore all supporting contacts.

    G is independent graph/read evidence. Every mask has the same effect on a
    given pair, even when two different parts have a common neighbor.
    """
    for v in seams:
        for left, right in ((v.part, v.relatives), (v.alleles, v.part), (v.alleles, v.target)):
            ij, ji = np.ix_(left, right), np.ix_(right, left)
            S[ij] = G[ij] - A[ij]
            D[ij] = np.where(away[left, None] | away[right], 0, A[ij]) - G[ij]
            S[ji], D[ji] = S[ij].T, D[ij].T
    for v in seams:
        i, j = v.left, v.right
        key = np.minimum(i, j) * len(S) + np.maximum(i, j)
        S[i, j] = S[j, i] = np.maximum(S[i, j], tv[np.searchsorted(tk, key)])


def seam_key(v):
    return tuple(map(tuple, (v.part, v.target, v.relatives, v.left, v.right)))


def supported(v, sets, lengths):
    """A large target can split while a small fragment still touches the part."""
    dest = sets[v.part[0]]
    return bool(np.all(sets[v.part] == dest) and np.all(sets[v.right] == dest)
                and majority(v.target, sets, lengths) == dest)


def update_seams(used, found, never, history):
    """Refresh complete blocks together. Never leave a stale overlapping mask active."""
    marked, fresh, _ = found
    new = list(fresh)
    for old in used:
        if never[old.part].any():
            continue
        if marked[old.part].any():
            if not any(np.array_equal(old.part, v.part) for v in fresh):
                history.append((old.part, old.target, "block changed"))
            continue
        # Reciprocal copies can lose their only allele votes when both are
        # masked. Keep a provisional mask only while the fitted placement
        # still joins the entire part to all its original contact endpoints.
        new.append(old)
    return sorted(new, key=seam_key)


def blocks(W, z):
    """[(the score lost by turning these chains together, them)]. A phase switch holds a run of chains that agree with each other and not with the
    rest, and no one of them gains by turning alone. The blocks tried are the branches of the tree of strongest agreements, joined strongest first"""
    n = len(z); Q = W * z[:, None] * z[None]; np.fill_diagonal(Q, 0); far = np.full(n, -np.inf); frm = np.zeros(n, int); out = np.ones(n, bool); x = 0; T = []
    for _ in range(n - 1):
        out[x] = False; up = out & (Q[x] > far); far[up] = Q[x][up]; frm[up] = x; x = int(np.where(out, far, -np.inf).argmax()); T.append((far[x], int(frm[x]), x))
    cut = Q.sum(1); R = Q.copy(); mem = {k: [k] for k in range(n)}; of = list(range(n)); res = []
    for _, a, b in sorted(T, key=lambda t: -t[0])[:-1]:
        a, b = of[a], of[b]
        if len(mem[a]) < len(mem[b]): a, b = b, a
        cut[a] += cut[b] - 2 * R[a, b]; R[a] += R[b]; R[:, a] += R[:, b]; mem[a] += mem.pop(b)
        for y in mem[a]: of[y] = a
        res.append((float(cut[a]), list(mem[a])))
    return res


def phase_exchanges(weights, haplotypes, lengths, retained, minimum):
    """Test reciprocal phase switches against only the undisputed anchors.

    Return indices in this chromosome, including both groups in each swap.
    Group labels are arbitrary. The complement is the same hypothesis, so
    describe the smaller side and retain enough anchors for both phases.
    """
    for first, second in itertools.combinations(sorted(set(haplotypes)), 2):
        pair = (haplotypes == first) | (haplotypes == second)
        m = np.flatnonzero(pair & retained)
        if min(np.sum(haplotypes[m] == h) for h in (first, second)) < 2:
            continue
        z = np.where(haplotypes == first, 1., -1.)
        seen = set()
        for loss, part in blocks(weights[np.ix_(m, m)], z[m]):
            if loss >= minimum:
                continue
            picked = np.zeros(len(m), bool)
            picked[part] = True
            left, right = m[picked], m[~picked]
            if len(set(z[left])) < 2 or len(set(z[right])) < 2:
                continue
            left_bp, right_bp = lengths[left].sum(), lengths[right].sum()
            if left_bp > right_bp or (left_bp == right_bp and left[0] > right[0]):
                left, right = right, left
            if tuple(left) in seen:
                continue
            seen.add(tuple(left))
            # The internal edges keep their phase relation. Add back only
            # edges from the selected block to the withheld core anchors.
            held = np.flatnonzero(pair & ~retained)
            contribution = z[held] * (z[left] @ weights[np.ix_(left, held)])
            support = np.argsort(-contribution, kind="stable")
            witnesses = held[support[contribution[support] > 0][:5]]
            yield left, loss, float(loss + contribution.sum()), witnesses


def phase(W, z0, rng, starts):
    """signs z (+1/-1) that make z W z large: single flips from z0, from the leading eigenvector and from random starts, then flips of whole blocks"""
    def climb(z):
        g = W @ z
        while True:
            d = -z * g; i = int(d.argmax())
            if d[i] <= 1e-6: return z, float(z @ g)
            z[i] *= -1; g += 2 * z[i] * W[:, i]
    S = [z0.astype(float), np.where(np.linalg.eigh(W)[1][:, -1] >= 0, 1.0, -1.0)] + [rng.choice([-1.0, 1.0], len(z0)) for _ in range(starts)]
    r = [climb(z.copy()) for z in S]; o = sorted(range(len(r)), key=lambda k: (-round(r[k][1], 3), k)); done = []
    for k in o[:6]:
        z, v = r[k]
        while len(z) > 3:
            v, b = min(blocks(W, z), key=lambda t: t[0])
            if v >= -1e-6: break
            z = z.copy(); z[b] *= -1; z, v = climb(z)
        done.append((round(v, 3), -len(done), z))
    return max(done, key=lambda t: t[:2])[2]


_PERMS = {}
def best_perm(B):
    """B[a, b]: what is gained when haplotype b of one side is haplotype a of the other. -> (the most that can be gained, p with p[b] = a).
    Every arrangement is tried up to 6 haplotypes; above that the largest entries are taken first, then two exchanged while that gains"""
    P = len(B); x = np.arange(P)
    if P <= 6:
        if P not in _PERMS: _PERMS[P] = np.array(list(itertools.permutations(range(P))))
        Q = _PERMS[P]; v = B[Q, x].sum(1); k = int(v.argmax()); return float(v[k]), Q[k].copy()
    p = np.full(P, -1); M = np.array(B, float)
    for _ in range(P): i, j = (int(t) for t in np.unravel_index(int(M.argmax()), M.shape)); p[j] = i; M[i] = -np.inf; M[:, j] = -np.inf
    while True:
        g, s, t = max((B[p[t], s] + B[p[s], t] - B[p[s], s] - B[p[t], t], s, t) for s in range(P) for t in range(s + 1, P))
        if g <= 1e-9: break
        p[s], p[t] = p[t], p[s]
    return float(B[p, x].sum()), p


def phase_many(W, h0, P, rng, starts):
    """haplotypes 0..P-1 that make the sum of W over the pairs on one haplotype large: the phasing of more than two. Single chains move to
    their best haplotype; then every two haplotypes are phased against each other as a problem of two (phase), which moves whole blocks and
    leaves the others as they are. From h0, and from one haplotype cut in two again and again"""
    n = len(h0); x = np.arange(n); h0 = np.unique(h0, return_inverse=True)[1].reshape(-1)
    if h0.max() >= P:                                                                          # more haplotypes than there may be: the smallest are given up
        keep = np.argsort(-np.bincount(h0), kind="stable")[:P]; new = np.full(h0.max() + 1, -1); new[keep] = np.arange(P); h0 = new[h0]; H = np.zeros((n, P)); H[x[h0 >= 0], h0[h0 >= 0]] = 1; h0 = np.where(h0 >= 0, h0, (W @ H).argmax(1))
    def total(h): return float(W[h[:, None] == h[None]].sum())
    def climb(h):
        H = np.zeros((n, P)); H[x, h] = 1; G = W @ H
        while True:
            gain = G - G[x, h][:, None]; i, y = (int(t) for t in np.unravel_index(int(gain.argmax()), gain.shape))
            if gain[i, y] <= 1e-6: return h
            G[:, h[i]] -= W[:, i]; G[:, y] += W[:, i]; h[i] = y
    def pairs(h):
        for _ in range(4 * P):
            moved = False
            for s in range(P):
                for t in range(s + 1, P):
                    m = np.where((h == s) | (h == t))[0]
                    if len(m) < 2: continue
                    z0 = np.where(h[m] == s, 1.0, -1.0); Q = W[np.ix_(m, m)]; z = phase(Q, z0, rng, starts)
                    if z @ Q @ z > z0 @ Q @ z0 + 1e-6: h[m] = np.where(z > 0, s, t); moved = True
            if not moved: break
        return h
    done = [climb(pairs(climb(h0.astype(int).copy()))), climb(pairs(np.zeros(n, int)))]
    return max(done, key=total)


class Grouping:
    """chains 0..N-1; c: set, h: haplotype. S, D: the score of a pair in one set on the same and on different haplotypes (equal when one is shared)"""
    def __init__(self, S, D, shared, ln, ploidy, rng):
        self.S, self.D, self.shared, self.ln, self.rng = S, D, shared, ln, rng; self.N = len(ln); self.two = ploidy > 1; self.P = ploidy
    def agglomerate(self):
        N = self.N; S, D = self.S.copy(), self.D.copy(); np.fill_diagonal(S, -np.inf); np.fill_diagonal(D, -np.inf)
        if not self.two: D[:] = -np.inf
        mem = {i: [(i, 0)] for i in range(N)}; M = np.maximum(S, D); bj = M.argmax(1); bv = M[np.arange(N), bj]
        while True:                                                                            # bv: each cluster's best merge, refreshed only where it may have changed
            i = int(bv.argmax()); j = int(bj[i])
            if bv[i] <= 0: break
            f = D[i, j] > S[i, j]; mem[i] += [(x, y ^ int(f)) for x, y in mem.pop(j)]
            s, d = (D[j], S[j]) if f else (S[j], D[j]); S[i] += s; D[i] += d
            if not self.two: D[i] = -np.inf
            S[i, i] = D[i, i] = -np.inf; S[:, i] = S[i]; D[:, i] = D[i]; S[j] = D[j] = -np.inf; S[:, j] = D[:, j] = -np.inf; M[i] = np.maximum(S[i], D[i]); M[:, i] = M[i]; M[j] = -np.inf; M[:, j] = -np.inf
            bv[j] = -np.inf; redo = np.where((bj == i) | (bj == j))[0]
            up = M[i] > bv; up[j] = False; bj[up] = i; bv[up] = M[i][up]
            for x in set(redo.tolist()) | {i}:
                if x != j and x in mem: bj[x] = int(M[x].argmax()); bv[x] = M[x, bj[x]]
        self.c = np.zeros(N, int); self.h = np.zeros(N, int)
        for k, v in enumerate(mem.values()):
            for x, y in v: self.c[x] = k; self.h[x] = y
        self.tidy()
    def tidy(self):
        sz = np.bincount(self.c, weights=self.ln); u = np.unique(self.c); o = sorted(u.tolist(), key=lambda k: (-sz[k], k)); m = np.zeros(len(sz), int); m[o] = np.arange(len(o)); self.c = m[self.c]
    def table(self, rows=None):
        """(chain, set, haplotype) -> score of that state with all others as they are; one empty set at the end"""
        S, D = (self.S, self.D) if rows is None else (self.S[rows], self.D[rows]); K = int(self.c.max()) + 2; H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1
        s, d = S @ H, D @ H; Z = np.empty((len(S), K, 2)); Z[:, :, 0] = s[:, 0::2] + d[:, 1::2]; Z[:, :, 1] = s[:, 1::2] + d[:, 0::2]
        if not self.two: Z[:, :, 1] = -np.inf
        return Z
    def total(self):
        e = self.c[:, None] == self.c[None]; return float(np.where(self.h[:, None] == self.h[None], self.S, self.D)[e].sum() / 2)
    def moves(self, rounds=100):
        """single chains to their best state, the largest gain first, until none gains"""
        for _ in range(rounds):
            Z = self.table(); x = np.arange(self.N); cur = Z[x, self.c, self.h]; F = Z.reshape(self.N, -1); best = F.argmax(1); gain = F[x, best] - cur; o = [i for i in np.argsort(-gain, kind="stable").tolist() if gain[i] > 1e-6]
            if not o: break
            n = 0
            for i in o:                                                                        # each is checked again, as the ones before it may have changed it
                z = self.table([i])[0]; k, y = np.unravel_index(int(z.argmax()), z.shape)
                if z[k, y] > z[self.c[i], self.h[i]] + 1e-6: self.c[i], self.h[i] = k, y; n += 1
            self.tidy()
            if not n: break
    def rephase(self, starts=40):
        if not self.two: return
        for k in range(int(self.c.max()) + 1):
            m = np.where((self.c == k) & ~self.shared)[0]
            if len(m) > 2: W = (self.S - self.D)[np.ix_(m, m)].astype(float); self.h[m] = (phase(W, np.where(self.h[m] == 0, 1, -1), self.rng, starts if len(m) < 400 else 8) < 0).astype(int)
    def split(self):
        """cuts a set in two where its parts hold each other back"""
        n = 0
        for k in range(int(self.c.max()) + 1):
            m = np.where(self.c == k)[0]
            if len(m) < 4: continue
            h = self.h[m]; Q = np.where(h[:, None] == h[None], self.S[np.ix_(m, m)], self.D[np.ix_(m, m)]).astype(float); z = phase(Q, np.ones(len(m)), self.rng, 6); cross = Q[np.ix_(z > 0, z < 0)].sum()
            if (z > 0).any() and (z < 0).any() and cross < -1e-6: self.c[m[z < 0]] = int(self.c.max()) + 1; n += 1
        self.tidy(); return n
    def join(self):
        """merges whole sets, either way round, while that raises the score"""
        n = 0
        while True:
            K = int(self.c.max()) + 1; H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1; s, d = H.T @ self.S @ H, H.T @ self.D @ H
            same = s[0::2, 0::2] + s[1::2, 1::2] + d[0::2, 1::2] + d[1::2, 0::2]; turn = s[0::2, 1::2] + s[1::2, 0::2] + d[0::2, 0::2] + d[1::2, 1::2]
            for q in (same, turn): np.fill_diagonal(q, -np.inf)
            b = np.maximum(same, turn) if self.two else same; i, j = np.unravel_index(int(b.argmax()), b.shape)
            if K < 2 or b[i, j] <= 1e-6: return n
            m = self.c == j
            if self.two and turn[i, j] > same[i, j]: self.h[m] ^= 1
            self.c[m] = i; self.tidy(); n += 1
    def join_pooled(self, n, E, phi, zmin, most=None):
        """joins sets by all their Hi-C together. Pair by pair, distant chains of one chromosome look much like chains of two, and the sum of
        weak log-odds can fall either side of 0; but the pooled ratio of seen to expected is precise. n, E: counts and background with allele
        pairs left out. A pair of sets joins when each is the other's best and the ratio is over 1 by zmin standard errors, the error being the
        spread of chain pairs or of the sets' own ratios, whichever is larger. Of those
        that pass, the best is the one with the highest ratio less two errors: two whole chromosomes have four times the contacts of two arms, so by
        significance a slight excess between them would come before a clear one between the arms. With most, sets stop joining once no more than
        that many hold 0.2 of a typical one. Returns [(Mb, Mb, ratio, z, a chain of them)]"""
        out = []
        while True:
            K = int(self.c.max()) + 1; size = np.bincount(self.c, self.ln)
            if K < 3 or (most and (size >= 0.2 * np.median(np.sort(size)[::-1][:most])).sum() <= most): return out
            H = np.zeros((self.N, K)); H[np.arange(self.N), self.c] = 1; o, e, v = H.T @ n @ H, H.T @ E @ H, H.T @ (E * E) @ H; e = np.maximum(e, 1e-9); r = o / e; z = (r - 1) / np.sqrt(1 / e + phi * v / e ** 2)
            iu = np.triu_indices(K, 1); u = z[iu][e[iu] >= 50]
            if len(u) >= 10: z = z / max(1.0, (np.quantile(u, 0.5) - np.quantile(u, 0.1)) / 1.28)
            np.fill_diagonal(z, -np.inf); z[e < 20] = -np.inf; low = np.where(z >= zmin, 1 + (r - 1) * (1 - 2 / np.maximum(z, 1e-9)), -np.inf); b = low.argmax(1); P = max(self.P, 2); K2 = np.zeros((self.N, P * K)); K2[np.arange(self.N), P * self.c + self.h] = 1; d = K2.T @ (self.S - self.D) @ K2
            for i in np.argsort(-low.max(1), kind="stable").tolist():
                j = int(b[i])
                if z[i, j] < zmin: return out
                if b[j] != i: continue
                dd = d[2 * i, 2 * j] + d[2 * i + 1, 2 * j + 1] - d[2 * i, 2 * j + 1] - d[2 * i + 1, 2 * j]
                m = self.c == j; out.append((self.ln[self.c == i].sum() / 1e6, self.ln[m].sum() / 1e6, r[i, j], z[i, j], int(np.where(m)[0][0])))
                if self.P > 2: self.h[m] = best_perm(d[P * i:P * i + P, P * j:P * j + P])[1][self.h[m]]
                elif self.two and dd < 0: self.h[m] ^= 1
                self.c[m] = i; self.tidy(); break
            else: return out
    def settle(self):
        for _ in range(8):
            self.moves(); self.rephase(); self.moves()
            if not self.split() + self.join() and not self.join_rephased(): break
    def join_rephased(self, near=3):
        """joins two sets where that raises the score only once the chains of both are phased anew: one chain on the wrong haplotype of its set can
        hold off the alleles of the other. Each set is tried with the few it comes nearest to joining"""
        if not self.two: return 0
        K = int(self.c.max()) + 1
        if K < 2: return 0
        H = np.zeros((self.N, 2 * K)); H[np.arange(self.N), 2 * self.c + self.h] = 1; s, d = H.T @ self.S @ H, H.T @ self.D @ H; J = H[:, 0::2] + H[:, 1::2]; most = J.T @ np.maximum(self.S, self.D) @ J
        b = np.maximum(s[0::2, 0::2] + s[1::2, 1::2] + d[0::2, 1::2] + d[1::2, 0::2], s[0::2, 1::2] + s[1::2, 0::2] + d[0::2, 0::2] + d[1::2, 1::2]); np.fill_diagonal(b, -np.inf); b[most <= 0] = -np.inf
        for i, j in sorted({(min(i, j), max(i, j)) for i in range(K) for j in np.argsort(-b[i], kind="stable")[:near].tolist() if b[i, j] > -np.inf}, key=lambda t: (-b[t], t)):
            m = np.where((self.c == i) | (self.c == j))[0]; f = m[~self.shared[m]]
            if len(f) < 3 or len(m) > 1500: continue
            part = lambda h, e: float(np.where(h[:, None] == h[None], self.S[np.ix_(m, m)], self.D[np.ix_(m, m)])[e].sum() / 2); was = part(self.h[m], self.c[m][:, None] == self.c[m][None]); h = self.h.copy()
            h[f] = (phase((self.S - self.D)[np.ix_(f, f)].astype(float), np.where(h[f] == 0, 1, -1), self.rng, 12) < 0).astype(int)
            if part(h[m], np.ones((len(m), len(m)), bool)) > was + 1e-6: self.h = h; self.c[m] = i; self.tidy(); return 1
        return 0


class Many(Grouping):
    """Grouping for more than two haplotypes. Two sets, or two parts of one, can be put together in as many ways as their haplotypes can be
    matched (best_perm), where two haplotypes have only two.

    How many haplotypes a set has is decided by its alleles, never by Hi-C. Chains far apart on one haplotype touch about as much as
    homologs do, so by Hi-C alone they would be two haplotypes; with two haplotypes, each named by the other's alleles, there is no room
    for that, but with more there is (and with one: the hemizygous rule below). So a set has as many haplotypes as chains that are
    alleles of each other are found together (need), and a chain starts a new haplotype only if it has an allele on each one there is.
    AL: which chains are alleles (not shared ones); frac: the share of a set's bp that must be in such company"""
    def __init__(self, S, D, shared, ln, ploidy, rng, AL, frac):
        super().__init__(S, D, shared, ln, ploidy, rng); self.AL, self.frac = AL, frac
    def need(self, m):
        """the number of haplotypes the alleles among chains m ask for: the most chains that are all alleles of each other, counted where
        at least frac of the bp is in a company that large"""
        if len(m) < 2: return 1
        X = self.AL[np.ix_(m, m)]; w = self.ln[m]; deg = X.sum(1); cl = np.ones(len(m), int)
        for u in np.flatnonzero(deg).tolist():
            nb = np.flatnonzero(X[u])
            for o in (nb[np.argsort(-w[nb], kind="stable")], nb[np.argsort(-deg[nb], kind="stable")]):
                q = [u]
                for v in o.tolist():
                    if len(q) < self.P and X[v, q].all(): q.append(v)
                cl[u] = max(cl[u], len(q))
        return max([1] + [v for v in range(2, self.P + 1) if w[cl >= v].sum() >= self.frac * w.sum()])
    def settle(self):
        self.rephase(); super().settle()
    def blocks(self, K):
        """(set, haplotype) x (set, haplotype) sums of S - D, as [set, set, haplotype, haplotype], and the sums of D between sets"""
        P = self.P; H = np.zeros((self.N, P * K)); H[np.arange(self.N), P * self.c + self.h] = 1; s, d = H.T @ self.S @ H, H.T @ self.D @ H
        return (s - d).reshape(K, P, K, P).transpose(0, 2, 1, 3), d.reshape(K, P, K, P).sum((1, 3))
    def agglomerate(self):
        """as for two, the best merge first. What a merge of two clusters is worth depends on how their haplotypes are matched, which is too much
        to keep for every pair of clusters. So M holds, for each pair, a value never under the true one (the sum, over its chains, of the
        better of S and D, or the sum of the true values of the parts it was merged from), and the true one is worked out only for the pair
        at the top: if it is still the top, the two merge"""
        N, P = self.N, self.P; W = (self.S - self.D).astype(float); M = np.maximum(self.S, self.D).astype(float); np.fill_diagonal(M, -np.inf); true = np.ones((N, N), bool)
        mem = {i: [i] for i in range(N)}; lab = np.zeros(N, int); bj = M.argmax(1); bv = M[np.arange(N), bj]
        def worth(i, j):
            mi, mj = np.array(mem[i]), np.array(mem[j]); Hi = np.zeros((len(mi), P)); Hi[np.arange(len(mi)), lab[mi]] = 1; Hj = np.zeros((len(mj), P)); Hj[np.arange(len(mj)), lab[mj]] = 1
            v, p = best_perm(Hi.T @ W[np.ix_(mi, mj)] @ Hj); return float(self.D[np.ix_(mi, mj)].sum(dtype=float)) + v, p
        while True:
            i = int(bv.argmax()); j = int(bj[i])
            if bv[i] <= 0: break
            v, p = worth(i, j)
            if not true[i, j]:
                M[i, j] = M[j, i] = v; true[i, j] = true[j, i] = True
                for x in (i, j): bj[x] = int(M[x].argmax()); bv[x] = M[x, bj[x]]
                continue
            lab[mem[j]] = p[lab[mem[j]]]; mem[i] += mem.pop(j); M[i] += M[j]; M[i, i] = -np.inf; M[:, i] = M[i]; M[j] = -np.inf; M[:, j] = -np.inf; true[i] = False; true[:, i] = False
            bv[j] = -np.inf; redo = np.where((bj == i) | (bj == j))[0]
            up = M[i] > bv; up[j] = False; bj[up] = i; bv[up] = M[i][up]
            for x in set(redo.tolist()) | {i}:
                if x != j and x in mem: bj[x] = int(M[x].argmax()); bv[x] = M[x, bj[x]]
        self.c = np.zeros(N, int); self.h = lab
        for k, v in enumerate(mem.values()): self.c[v] = k
        self.tidy()
    def table(self, rows=None):
        S, D = (self.S, self.D) if rows is None else (self.S[rows], self.D[rows]); P = self.P; K = int(self.c.max()) + 2; H = np.zeros((self.N, P * K)); H[np.arange(self.N), P * self.c + self.h] = 1
        s, d = (S @ H).reshape(len(S), K, P), (D @ H).reshape(len(S), K, P); Z = s.copy()
        for y in range(P):
            for t in range(P):
                if t != y: Z[:, :, y] += d[:, :, t]
        # a haplotype no other chain is on is open only to a chain with an allele on every haplotype of the set that has chains
        i = np.arange(self.N) if rows is None else np.asarray(rows); n = np.arange(len(i)); Hs = H * ~self.shared[:, None]; on = np.broadcast_to(Hs.sum(0).reshape(K, P), (len(i), K, P)).copy(); on[n, self.c[i], self.h[i]] -= ~self.shared[i]
        al = (self.AL[i].astype(float) @ Hs).reshape(len(i), K, P) > 0; shut = (on <= 0) & ~(al | (on <= 0)).all(2)[:, :, None]; shut[n, self.c[i], self.h[i]] = False; shut[self.shared[i]] = False; Z[shut] = -np.inf
        return Z
    def rephase(self, starts=8):
        for k in range(int(self.c.max()) + 1):
            m = np.where((self.c == k) & ~self.shared)[0]; L = self.need(m)
            if L < 2 or len(m) < 2: self.h[m] = 0
            else: self.h[m] = phase_many((self.S - self.D)[np.ix_(m, m)].astype(float), self.h[m], L, self.rng, starts if len(m) < 400 else 3)
    def nearest(self, K):
        """pairs of sets by the most a merge could be worth (never under what it is worth), the highest first, with the (set, haplotype) sums"""
        w, dt = self.blocks(K); ub = dt + w.max(3).sum(2); np.fill_diagonal(ub, -np.inf)
        return w, dt, ub, sorted(((float(ub[i, j]), i, j) for i in range(K) for j in range(i + 1, K) if ub[i, j] > 1e-6), key=lambda t: (-t[0], t[1:]))
    def join(self):
        n = 0
        while True:
            K = int(self.c.max()) + 1
            if K < 2: return n
            w, dt, ub, o = self.nearest(K); best = (1e-6, None)
            for u, i, j in o:
                if u <= best[0]: break
                v, p = best_perm(w[i, j]); v += float(dt[i, j])
                if v > best[0]: best = (v, (i, j, p))
            if best[1] is None: return n
            i, j, p = best[1]; m = self.c == j; self.h[m] = p[self.h[m]]; self.c[m] = i; self.tidy(); n += 1
    def join_rephased(self, near=3):
        K = int(self.c.max()) + 1
        if K < 2: return 0
        J = np.zeros((self.N, K)); J[np.arange(self.N), self.c] = 1; most = J.T @ np.maximum(self.S, self.D) @ J; w, dt, ub, o = self.nearest(K); ub[most <= 0] = -np.inf
        for i, j in sorted({(min(i, j), max(i, j)) for i in range(K) for j in np.argsort(-ub[i], kind="stable")[:near].tolist() if ub[i, j] > -np.inf}, key=lambda t: (-ub[t], t)):
            m = np.where((self.c == i) | (self.c == j))[0]; f = m[~self.shared[m]]
            if len(f) < 3 or len(m) > 1500: continue
            part = lambda h, e: float(np.where(h[:, None] == h[None], self.S[np.ix_(m, m)], self.D[np.ix_(m, m)])[e].sum() / 2); was = part(self.h[m], self.c[m][:, None] == self.c[m][None]); h = self.h.copy()
            h[f] = phase_many((self.S - self.D)[np.ix_(f, f)].astype(float), h[f], self.need(f), self.rng, 6)
            if part(h[m], np.ones((len(m), len(m)), bool)) > was + 1e-6: self.h = h; self.c[m] = i; self.tidy(); return 1
        return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "links alleles fai out".split(): p.add_argument(x)
    p.add_argument("--chroms", type=int, required=True); p.add_argument("--ploidy", type=int, required=True); p.add_argument("--shared"); p.add_argument("--endLinks"); p.add_argument("--repeat"); p.add_argument("--connectors", help="connector_chains.tsv: chains restored as bridge paths, which are never put in a group: one can serve both haplotypes")
    p.add_argument("--maxRepeat", type=float, default=0.5); p.add_argument("--maxUnique", type=float, default=5e6, help="a chain over --maxRepeat is still no satellite if it has this much that is not repeated, as a whole human Y has"); p.add_argument("--minOverlap", type=int, default=5000, help="graph links with a shorter overlap and under 3 reads are ignored, as in make_order_links.py")
    p.add_argument("--minAllele", type=int, default=20000, help="bp under which an alignment between two chains says nothing")
    p.add_argument("--alleleOdds", type=float, default=12.0, help="log-odds that two chains aligned over 40%% or more of the shorter are alleles; in proportion below that, and half as much again for each doubling of the aligned length over 1 Mb")
    p.add_argument("--linkOdds", type=float, default=3.5, help="log-odds that a graph or read link joins chains of one haplotype (3.5: 3%% of links are false)")
    p.add_argument("--cutLinks", help="cut_links.tsv (cut_links.py): chain ends that meet at a unitig cut are linked, whatever their overlap and reads")
    p.add_argument("--cutOdds", type=float, default=7.0, help="log-odds for a link across a unitig cut (7: 1 in 1,000 is false; the two sides were one unitig)")
    p.add_argument("--poolZ", type=float, default=5.0, help="standard errors over background at which two sets join by their pooled Hi-C"); p.add_argument("--minMargin", type=float, default=3.0); p.add_argument("--coreLen", type=int, default=100000); p.add_argument("--maxCore", type=int, default=3000); p.add_argument("--hemiAllelic", type=float, default=0.1); p.add_argument("--ownAllele", type=float, default=0.4, help="share of a chain aligned as an allele to longer chains of its own haplotype at which it is left out")
    p.add_argument("--phaseBreaks", metavar="WORK", help="audit candidate cuts using the matching stage 06 work directory")
    p.add_argument("--phaseJoins", nargs=2, metavar=("CHAIN_AGP", "PAIRS_GZ"),
                   help="check for opposing haplotype contacts across graph joins")
    p.add_argument("--alleleBlocks", help="aligned intervals for a physical crossing check")
    p.add_argument("--copyDepth", nargs="+", metavar="FILE", help="depth.windows.tsv alleles.blocks.tsv [alleles.clipped.tsv], with --hap and --endLinks: a chain identical to a longer one of its haplotype goes to the haplotype that lacks the sequence only where the reads make two copies, or one more than the haplotypes that hold it")
    p.add_argument("--classDepth", help="chain_class.tsv: median depth per chain, for the dosage of shared chains above ploidy 2, and at ploidy 1 to know a satellite chain's allele"); p.add_argument("--hap", type=float, help="haplotype depth, with --classDepth or --copyDepth")
    a = p.parse_args(); t0 = time.time(); P = a.ploidy
    if a.phaseBreaks and not a.phaseJoins: p.error("--phaseBreaks needs --phaseJoins")
    if P < 1: p.error("--ploidy must be 1 or more")
    if P > 2: print(f"# WARNING (D05): group_method joint at ploidy {P} has been run on made-up genomes and one real build only (a triploid without shared chains). Check these groups as a first trial (compare group_method cluster), and the dosage calls at D14, which no real build has tested")
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.fai) if l.strip()}; names = sorted(L, key=lambda c: (-L[c], c)); ix = {c: i for i, c in enumerate(names)}; N = len(names); ln = np.array([L[c] for c in names], dtype=float)
    li, lj, lv = [], [], []
    for l in open(a.links):
        x, y, k = l.rstrip("\n").split("\t")
        if y != "." and x in ix and y in ix and x != y: li.append(ix[x]); lj.append(ix[y]); lv.append(int(k))
    li, lj, lv = np.array(li, int), np.array(lj, int), np.array(lv, float)
    if not len(lv): sys.exit("group_joint: no Hi-C pairs between chains")
    T = np.bincount(li, lv, N) + np.bincount(lj, lv, N); sat = np.zeros(N, bool); shared = np.zeros(N, bool)
    if a.repeat:
        for l in open(a.repeat):
            s = l.split("\t")
            if l[0] != "#" and s[0] in ix and float(s[2]) > a.maxRepeat and ln[ix[s[0]]] * (1 - float(s[2])) < a.maxUnique: sat[ix[s[0]]] = True
    if a.shared:
        for l in open(a.shared):
            if l.strip() and l[0] != "#" and l.split()[0] in ix: shared[ix[l.split()[0]]] = True
    if a.ploidy == 1: shared[:] = False
    # dosage: how many haplotypes a chain stands for. A shared chain stands for all of them unless its depth says fewer (above ploidy 2)
    dosN = np.where(shared, float(P), 1.0); med = {}
    if P != 2 and a.classDepth and a.hap:
        med = {l.split("\t")[0]: float(l.split("\t")[2]) for l in open(a.classDepth) if l[0] != "#" and l.strip()}
        for c, v in med.items():
            if P > 2 and c in ix and shared[ix[c]]: dosN[ix[c]] = min(max(int(round(v / a.hap)), 2), P)
    conn = np.zeros(N, bool)
    if a.connectors:
        for l in open(a.connectors):
            if l.strip() and l[0] != "#" and l.split()[0] in ix: conn[ix[l.split()[0]]] = True
    from chainlib import read_cut_links
    from count_decisions import phase_links
    # The two sides of a unitig cut (--cutLinks) are a link whatever their overlap and reads, and are never a doubtful one: they were one unitig.
    # They take up their ends, so another link there is one of two (branched).
    cut_ends = read_cut_links(a.cutLinks); links, branched = phase_links(a.endLinks, ix, conn, a.minOverlap, cut_ends)
    cuts = {tuple(sorted(ix[e[:-1]] for e in p)) for p in cut_ends if len({e[:-1] for e in p}) == 2 and all(e[:-1] in ix and not conn[ix[e[:-1]]] for e in p)}
    odds = lambda e: a.cutOdds if e in cuts else a.linkOdds; iscut = {i for e in cuts for i in e}
    al = []; onecopy = []
    for l in open(a.alleles):
        if l[0] == "#" or not l.strip(): continue
        s = l.rstrip("\n").split("\t")
        if P == 1 and s[0] in ix and s[1] in ix and sat[[ix[s[0]], ix[s[1]]]].any() and s[0] in med and s[1] in med and med[s[0]] + med[s[1]] <= 1.5 * a.hap and float(s[4]) <= 0.01:
            # a satellite chain's alignments are no evidence for grouping, but two of them with one copy's reads between them are one locus (below)
            i, j = sorted((ix[s[0]], ix[s[1]])); onecopy.append((i, j, int(s[3] if ix[s[1]] == j else s[2])))
        if s[0] in ix and s[1] in ix and not (sat | conn)[[ix[s[0]], ix[s[1]]]].any():
            i, j = ix[s[0]], ix[s[1]]; bp = min(int(s[2]), int(s[3])); de = float(s[4]) if len(s) > 4 and s[4] != "nan" else 0.0
            if bp >= a.minAllele: al.append((i, j, bp, bp / min(ln[i], ln[j]), de))
    # alleles far more divergent than this genome's own are paralogs or homeologs: their weight falls with the excess
    good = [(x[4], x[2]) for x in al if x[3] >= 0.4 and x[2] >= 100000]; md = float("nan")
    if good:
        v = sorted(good); w = np.cumsum([b for _, b in v]); md = v[int(np.searchsorted(w, w[-1] / 2))][0]
    lo = max(3 * md, 0.02) if good else math.inf
    # ---- the core, and the Hi-C background
    ok = np.where((ln >= a.coreLen) & ~sat & ~conn & (T >= 20))[0]; core = np.sort(ok[np.argsort(-T[ok], kind="stable")][:a.maxCore]); C = len(core); rest = np.setdiff1d(np.flatnonzero(~conn), core)
    if C < 2: sys.exit("group_joint: fewer than two chains with enough Hi-C")
    pos = np.full(N, -1); pos[core] = np.arange(C); b = balanced(T); n = np.zeros((C, C)); k = (pos[li] >= 0) & (pos[lj] >= 0); n[pos[li[k]], pos[lj[k]]] = lv[k]; n += n.T
    E = np.outer(b[core], b[core]); iu = np.triu_indices(C, 1); e, r = E[iu], n[iu] / np.maximum(E[iu], 1e-12); least = min(20.0, np.quantile(e, 0.9)); k = e >= least; e, r = e[k], r[k]
    q = max(0.05, 0.5 * (1 - 1.0 / a.chroms)); th = float(np.quantile(r, q)); sparse = th * float(np.median(e)) < 3
    if sparse: th = empty_level(e, r == 0, 1 - 1.0 / a.chroms)
    k = r <= th; phi = 0.01 if sparse else float(np.clip(np.mean((r[k] / th - 1) ** 2 - 1 / (e[k] * th)), 1e-3, 1.0)); b *= math.sqrt(th); E *= th; nb = NB(phi); top = r / th
    print(f"# {N} chains, {ln.sum() / 1e6:.1f} Mb; {C} in the core, {ln[core].sum() / 1e6:.1f} Mb ({int(shared[core].sum())} shared, {ln[core][shared[core]].sum() / 1e6:.1f} Mb); {len(al)} allele pairs (median divergence {md:.4f}), {len(links)} links" + (f" ({len(cuts)} across unitig cuts)" if cuts else "") + (f"; {int(conn.sum())} connectors left for the bridges" if conn.any() else ""))
    print(f"# Hi-C background: {th:.3f} of balanced expectation{' (from the pairs of chains with no Hi-C: few have enough to show it)' if sparse else ''}, spread beyond counting {math.sqrt(phi):.3f} (as a fraction); the top 5% of chain pairs at {np.quantile(top, 0.95):.2f} x background")
    sh = shared[core]; mix = sh[:, None] | sh[None]; A = np.zeros((C, C)); AB = np.zeros((C, C)); G = np.zeros((C, C))
    can = mix & (dosN[core][:, None] + dosN[core][None] <= P)   # a shared chain and its allele: together they stand for no more haplotypes than there are (never at ploidy 2)
    def allele(f, de, bp): return a.alleleOdds * min(1.0, f / 0.4) * (1.0 if de <= lo else lo / de) * (1 + 0.5 * math.log2(max(1.0, bp / 1e6)))   # a long one is hardly ever a stray copy
    for i, j, bp, f, de in al:
        if pos[i] >= 0 and pos[j] >= 0: AB[pos[i], pos[j]] = AB[pos[j], pos[i]] = max(AB[pos[i], pos[j]], bp); A[pos[i], pos[j]] = A[pos[j], pos[i]] = max(A[pos[i], pos[j]], allele(f, de, bp))
    for i, j in links:
        if pos[i] >= 0 and pos[j] >= 0: G[pos[i], pos[j]] = G[pos[j], pos[i]] = odds((i, j))
    hide = A >= a.minMargin;                                                          # Hi-C between alleles is ignored, but a short shared stretch must not silence it
    np.fill_diagonal(E, 0); t98 = float(np.quantile(top, 0.98)); E0 = E.copy(); up = np.triu(~hide, 1); half = np.flatnonzero(up)
    def full(v): Q = np.zeros(C * C, np.float32); Q[half] = v; Q = Q.reshape(C, C); return Q + Q.T
    PAo = np.where(hide & ~sh[:, None] & ~sh[None], AB, 0)   # allele bp between chains that are not shared, as displaced() counts them
    first = (E, nb, phi); wd = ln[core] * (np.where(sh, 2.0, 1.0) if P <= 2 else dosN[core]); whole_size = wd >= 0.2 * wd.sum() / a.chroms   # a chain of a fifth of a mean chromosome and over, all its haplotypes counted
    def substantial(g): z = np.bincount(g.c, ln[core]); return int((z >= 0.2 * np.median(np.sort(z)[::-1][:a.chroms])).sum())
    def without(g, E, rng, most=12):
        """(E, [(ratio, set, set)]): the background of the likeliest pairs of sets, each fitted again with that pair left out. The background is learned
        from chains in different sets, so where a chromosome is in two sets its own contact is learned as background, and the two look like strangers"""
        K = int(g.c.max()) + 1; size = np.bincount(g.c, ln[core]); big = np.where(size >= 0.1 * np.median(np.sort(size)[::-1][:a.chroms]))[0]; H = np.zeros((C, K)); H[np.arange(C), g.c] = 1
        o, e0 = (H.T @ np.where(hide, 0, v) @ H for v in (n, E0)); apart = (g.c[:, None] != g.c[None]) & ~hide; np.fill_diagonal(apart, False); E = E.copy(); out = []
        for _, i, j in sorted(((-o[i, j] / e0[i, j], i, j) for x, i in enumerate(big.tolist()) for j in big[:x].tolist() if e0[i, j] >= 20))[:most]:
            m = (g.c == i)[:, None] & (g.c == j)[None]; m |= m.T; f, pat = background(n, E0, apart & ~m, rng); v = E0[m] * np.outer(f, f)[m] * np.exp(pat[m]); w = ~hide[m]; E[m] = v; out.append((float((n[m] * w).sum() / max((v * w).sum(), 1e-9)), i, j))
        return E, sorted(out, reverse=True)
    def fit(low, start=None):
        return fit_with_replay(fit1, low, start)

    def fit1(low, start, look):
        """Keep the exact applied state separate from the next round's proposal."""
        E, nb, phi = first; fc = np.ones(C); spread = 0.0; rng = np.random.default_rng(1); fl = max(low, 1.0); lows = (fl, fl, (fl + 1) / 2); grid = lambda t, f: np.geomspace(max(1.05, f), max(t, 1.3 * f), 8); tt = t98
        if start is not None: fc = start.copy(); E = E0 * np.outer(fc, fc); k = E0[iu] >= least * th; tt = float(np.quantile(n[iu][k] / E[iu][k], 0.98)) if k.any() else t98
        rates = [grid(t, f) for t, f in zip((tt, max(1.1, tt ** 0.5), tt ** 0.8), lows)]
        away = np.zeros(C, bool); never = np.zeros(C, bool); seams = []; unsure = []; touch = None
        history = []
        settled = False
        recent = collections.deque(maxlen=STABILITY_ROUNDS)
        for rnd in range(8):
            x, y = n[up], np.maximum(E[up], 1e-9); hc, hh, hs = (full(v) for v in robust(*(nb.logodds(x, y, q) for q in rates), a.ploidy == 1))
            if low: hh = np.logaddexp(hh, 0) - math.log(2)                                     # homologs may touch, but well phased ones hardly do: its absence counts for nothing
            # a chain that lies on one chromosome and has its alleles on another (displaced, found in the grouping before this one) is not
            # drawn to them: its alleles still keep it off their own haplotype, but being in their set counts for nothing, and neither
            # does showing the other haplotypes of its set less than homologs show each other, since they are not its homologs
            ap = away[:, None] | away[None]; used = seams
            if touch is None and a.ploidy > 1: Hf = np.where(mix, hs, hc) + G; touch = touching(Hf, hide, n / np.maximum(E, 1e-9), n, ~sh, a.minMargin); tk = np.flatnonzero(np.triu(touch)); tv = Hf.ravel()[tk].astype(np.float32); del Hf
            S = np.where(mix, hs + G - A, hc - A + G).astype(np.float32); D = np.where(mix, hs + G - A, np.where(ap, np.maximum(hh, 0), hh + A) - G).astype(np.float32)
            # and what it shows the haplotypes its alleles are on, and what its alleles show the chains it lies with, is ignored as Hi-C between
            # alleles is: reads placed on the wrong copy carry each one's contact over to the other, and would hold the two chromosomes together
            # Only the Hi-C is ignored between its alleles and the chains it lies with: where those are alleles of each other they stay so
            # (a segment on two homologs and, moved, on a third chromosome: the copy in place is named where its allele is inside a longer
            # chain of that chromosome, and its true homolog is an allele of its neighbours).
            # And the pairs it was found by keep the score they had on the first background, where the one fitted since gives less: it is
            # fitted to pairs of chains in different sets, which these were
            if used:
                apply_seams(S, D, A, G, away, used, tk, tv)
            if can.any(): S[can] = D[can] = (hs + G + A)[can]
            np.fill_diagonal(S, 0); np.fill_diagonal(D, 0)
            g = Many(S, D, sh, ln[core], P, rng, hide & ~mix, a.hemiAllelic) if P > 2 else Grouping(S, D, sh, ln[core], a.ploidy, rng); g.agglomerate(); g.settle(); pooled = g.join_pooled(np.where(hide, 0, n), np.where(hide, 0, without(g, E, rng)[0] if rnd and substantial(g) > a.chroms else E), phi, a.poolZ, a.chroms); g.rephase()
            for v in used:
                aligned = with_alleles(v.part, g.c, PAo, ln[core])
                if aligned or not supported(v, g.c, ln[core]):
                    never[v.part] = True
                    history.append((v.part, v.target, "withdrawn with alleles" if aligned else "split or different destination"))
                    away[v.part] = False
            if a.ploidy > 1 and rnd and look:
                found = displaced(touch, hide, AB, n, ~sh, ln[core], g.c, away, never)
                unsure = found[2]
                seams = update_seams(used, found, never, history)
                away.fill(False)
                for v in seams:
                    away[v.part] = True
            changed = list(map(seam_key, used)) != list(map(seam_key, seams))
            one = np.triu(g.c[:, None] == g.c[None], 1) & (E >= min(10.0, least)) & ~hide; y = g.h[:, None] == g.h[None]; old = rates; rates = []
            for o, m in zip(old, (one & y & ~mix, one & ~y & ~mix, one & mix)): rates.append(np.maximum(np.quantile(n[m] / E[m], np.linspace(0.05, 0.95, 10)), 1.0) if m.sum() >= 20 else o)
            # the background again, level and spread, from chains now in different sets: the first guess took the lower half of all pairs, and what
            # lies above it (noise has two sides) must not read as contact within a chromosome
            apart = (g.c[:, None] != g.c[None]) & ~hide; np.fill_diagonal(apart, False); shift = 1.0; far = np.triu(apart, 1) & (E >= min(10.0, least)); moved = False
            # moved: a chain of a chromosome's size, with enough Hi-C to chains of other sets, stands at over twice the level it was grouped
            # at. A chain that is a whole chromosome does: nearly all its contact is inside itself, so what it has with other chains is all
            # background, and against a balance that takes most of every chain's contact to be within a chromosome it stands several times
            # over every one of them. It was grouped on contact it does not have, so that grouping is not kept, though the mean over all
            # chains may not have moved at all. Not any chain, and not under half: on real builds ordinary chains stand at 0.1 to 2.5 of the
            # first guess (fc starts at 1), which is no fault, and as first written this changed 3 of 12 diploid builds and never settled on one
            def off(f): w = whole_size & (f * ((E0 * apart) @ f) >= 50); return bool(w.any()) and float(np.log(f[w] / fc[w]).max()) > math.log(2)
            def relearn(E1):
                """the rates on a background where a chain has moved. One shift for all three, taken over the pairs with Hi-C enough, is then
                that chain's own (its pairs are the largest): among small chains it divided contact within a haplotype by 5.7, and 100 Mb
                of a made-up genome of 360 went to the wrong haplotype. So each kind of pair is read again, or shifted by its own pairs"""
                out = []; base = np.triu(g.c[:, None] == g.c[None], 1) & ~hide
                for o, k in zip(old, (y & ~mix, ~y & ~mix, mix)):
                    m = one & k; w = base & k
                    out.append(np.maximum(np.quantile(n[m] / E1[m], np.linspace(0.05, 0.95, 10)), 1.0) if m.sum() >= 20 else o / float(np.exp(np.log(E1[w] / E[w]).mean())) if w.any() else o)
                return out
            if far.sum() >= 200:
                f, pat = background(n, E0, apart, rng); moved = off(f); E1 = E0 * np.outer(f, f) * np.exp(pat); v = n[far] / E1[far]; v = np.minimum(v, np.quantile(v, 0.99)); w = E1[far]; phi = float(np.clip(np.mean((v - 1) ** 2 - 1 / w), 1e-3, 1.0))
                shift = float(np.exp(np.log(E1[one] / E[one]).mean())) if one.any() else 1.0; rates = [np.maximum(q, f) for q, f in zip(relearn(E1), lows)] if moved or start is not None else [np.maximum(q / shift, f) for q, f in zip(rates, lows)]; E = E1; fc = f; nb = NB(phi); spread = float(np.std(pat[far]))
            elif apart.any():
                # too few pairs of chains to fit the spread and the pattern. The level of each chain against the chains of other sets takes fewer,
                # and is taken where a chain is off as above, or where the pairs are few because the chains are (half the pairs there are have
                # Hi-C enough): an assembly of few, long chains never has 200, and was left with the first guess. Where the pairs are many and
                # few of them have enough Hi-C, the first guess is kept, as it was
                f = background(n, E0, apart, rng)[0]; moved = off(f)
                if moved or 2 * far.sum() >= np.triu(apart, 1).sum(): E1 = E0 * np.outer(f, f); shift = float(np.exp(np.log(E1[one] / E[one]).mean())) if one.any() else 1.0; rates = [np.maximum(q, f) for q, f in zip(relearn(E1), lows)] if moved or start is not None else [np.maximum(q / shift, f) for q, f in zip(rates, lows)]; E = E1; fc = f
            recent.append((partition(g), moved))
            if not changed and not moved and abs(shift - 1) < 0.005 and max(abs(np.log(x).mean() - np.log(z).mean()) for x, z in zip(old, rates)) < 0.01:
                settled = True
                break
        if changed:
            history.extend((v.part, v.target, "pending at iteration limit") for v in seams)
        return Fit(g, S, D, E, nb, phi, rates, fc, spread, pooled, rnd, used, unsure, history, settled, low, start, touch, seams, tuple(recent))
    # Where chains are whole chromosomes or arms, few pairs of them lie on one chromosome, and the first guess of contact within one is diluted by
    # the strongest pairs of different ones. Merging those then confirms it. So with too few sets the fit is repeated with a floor under that
    # contact, well clear of the spread between chromosomes, and taken where two floors in turn agree on more sets
    best = fit(0.0); was = substantial(best[0])
    if was < a.chroms:
        steps = []; sets = []
        for k in (2, 3, 4, 5, 6, 8, 10):
            v = 1 + k * math.sqrt(first[2]); steps.append((v, fit(v))); sets.append(substantial(steps[-1][1][0]))
            if sets[-2:] == [a.chroms] * 2: break
        ok = [x for x in range(len(sets) - 1) if sets[x] == sets[x + 1] and was < sets[x] <= a.chroms]
        print(f"# {was} sets for {a.chroms} chromosomes, so fitted again with contact within a chromosome held over " + ", ".join(f"{v:.2f} ({m} sets)" for (v, _), m in zip(steps, sets)) + " x background")
        if ok: x = max(ok, key=lambda x: (sets[x], -x)); best = steps[x][1]; print(f"# the fit over {steps[x][0]:.2f} x background is used")
    # Still too few: the first background itself may be wrong chain by chain. It is a balance of each chain's total, most of which is contact
    # within its chromosome, except for a chain that is a whole chromosome, whose total is all background. Where a few such chains stand among
    # many others, the first grouping puts them in the wrong sets and the refit corrects them. Where they are most of the genome they join each
    # other, and the chains left outside are too few to show it: the fit is consistent, and wrong. So it is begun once more from levels that
    # need no grouping (own_level), if those differ from the first guess for a fifth of the genome. It is used if it gives more sets, no more
    # than --chroms, and puts no more alleles in different sets than there were: a count of sets alone would take homologs set apart for a gain
    if substantial(best[0]) < a.chroms and not sparse:
        np.fill_diagonal(hide, True); f0 = own_level(n, E0, ~hide, wd, min(0.5, 1.25 / a.chroms)); np.fill_diagonal(hide, False)
        f0[abs(np.log(f0)) < math.log(1.5)] = 1.0; part = ln[core][f0 != 1].sum() / ln[core].sum()
        if part >= 0.2:
            r = fit(0.0, f0); m = substantial(r[0]); across = lambda g: float(AB[g.c[:, None] != g.c[None]].sum()); use = substantial(best[0]) < m <= a.chroms and across(r[0]) <= across(best[0]) + 0.02 * AB.sum()
            print(f"# {substantial(best[0])} sets for {a.chroms} chromosomes, so fitted again from each chain's own level ({int((f0 != 1).sum())} chains, {part:.0%} of the core, at {f0.min():.2f} to {f0.max():.2f} x the first background): {m} sets" + (", which is used" if use else ", not used"))
            if use: best = r
    g, S, D, E, nb, phi, rates, fc, spread, pooled, rnd, seams, unsure, history, settled, low, start, touch, _, _ = best
    print(f"# {rnd + 1} rounds; contact over background, background spread {math.sqrt(phi):.3f}, pattern between chromosomes {spread:.3f}; median within a haplotype {np.median(rates[0]):.2f}, between homologs {np.median(rates[1]):.2f}, of shared chains {np.median(rates[2]):.2f}; score {g.total():.0f}")
    def say(v, k=4): return ", ".join(names[core[x]] for x in v[np.argsort(-ln[core][v], kind="stable")][:k])
    for part_, rest_, sc_, t_, *_, dm_ in seams: print(f"# displaced: {say(part_, 6)} ({len(part_)} chains, {ln[core][part_].sum() / 1e6:.2f} Mb) lies beside {say(rest_)} ({t_} pairs of chains that touch, with {sc_} Hi-C pairs) and has its alleles with {say(dm_)}, which are another chromosome's: its alleles do not count for its set")
    for part_, rest_, why_ in sorted((v for v in unsure if ln[core][v[0]].sum() >= 1e6), key=lambda v: -ln[core][v[0]].sum())[:12]: print(f"# not displaced: {say(part_, 3)} ({len(part_)} chains, {ln[core][part_].sum() / 1e6:.2f} Mb) lies beside {say(rest_, 3)} and has its alleles elsewhere than they do, but {why_}")
    def final_pool(fitted):
        model = fitted.group
        expected = fitted.E
        if substantial(model) > a.chroms:
            expected = without(model, expected, np.random.default_rng(1))[0]
        joins = model.join_pooled(np.where(hide, 0, n), np.where(hide, 0, expected),
                                  fitted.phi, 0.8 * a.poolZ, a.chroms)
        if joins:
            model.rephase()
        return joins

    forced = final_pool(best)
    # A final pooled merge may have invalidated the applied hypothesis.
    # Retain the exact masks for margins and check them against the final groups.
    if seams:
        mask = np.zeros(C, bool)
        for v in seams:
            mask[v.part] = True
        current = displaced(touch, hide, AB, n, ~sh, ln[core], g.c, mask, np.zeros(C, bool))
        valid = {seam_key(v) for v in current[1]}
        for v in seams:
            if (seam_key(v) not in valid or with_alleles(v.part, g.c, PAo, ln[core])
                    or not supported(v, g.c, ln[core])):
                history.append((v.part, v.target, "unconfirmed after fit"))

    # two sets whose contact, on a background fitted without them, stands out from that of the other sets or comes near that within a haplotype are one
    # chromosome in two sets: the count can still be right, where two others were merged. (Small human chromosomes touch each other at 1.4-1.6 x)
    inside = float(np.median(rates[0])); near = [(math.log(max(q, 1.0)), q, i, j) for q, i, j in without(g, E, np.random.default_rng(1), 8)[1]]
    split = [(q, i, j) for v, q, i, j in near if q >= 1.35 and v > 0.4 * math.log(max(inside, 1.01)) or q >= 1.75 and v > 2 * max((w for w, _, x, y in near if not {x, y} & {i, j}), default=0.0)]
    if pooled: print(f"# joined by pooled Hi-C: " + "; ".join(f"{x:.1f} + {y:.1f} Mb at {q:.2f} x background (z {z:.1f})" for x, y, q, z, _ in pooled))
    # ---- one haplotype where nothing contrasts two
    warn = lambda d, t: print(f"# WARNING ({d}): {t}"); lc = ln[core]; big = []; hemi = {}; pair = {}; K = int(g.c.max()) + 1; nm = lambda m, k=6: ", ".join(names[core[x]] for x in m[np.argsort(-lc[m], kind="stable")][:k])
    dose = np.where(sh, 2.0, 1.0) if P <= 2 else dosN[core]; size = np.bincount(g.c, lc * dose, K); ref = np.median(np.sort(size)[::-1][:a.chroms])
    for part_, rest_, sc_, t_, *_, dm_ in seams: warn("D05", f"{say(part_, 6)} ({len(part_)} chains, {ln[core][part_].sum() / 1e6:.1f} Mb) lies beside {say(rest_, 3)} by Hi-C and has its alleles with {say(dm_, 3)}, on another chromosome: displacement hypothesis applied during fitting. Check its final placement. A translocation, to be confirmed by reads or graph links across the junction (D12), of this block or of its allele (which may lie inside a longer chain); or a chain that is two chains joined; or, for a short chain, an alignment to a repeat copy that is longer than its allele")
    for k in range(K):
        m = np.where(g.c == k)[0]
        if size[k] < 0.2 * ref: continue
        big.append(k); u = m[~sh[m]]
        if a.ploidy < 2 or not len(u): continue
        share = np.minimum(AB[np.ix_(u, m)].sum(1), lc[u]).sum() / lc[u].sum()               # by aligned bp: one small allele on X does not give it two haplotypes
        if lc[u].sum() < 0.5 * lc[m].sum() or share >= a.hemiAllelic: continue
        # the halves of one chromosome hold together by Hi-C; X and Y, which share only their ends, do not
        W = np.where(A[np.ix_(u, u)] > 0, 0, g.S[np.ix_(u, u)]).astype(float); z = phase(W, np.where(g.h[u] == 0, 1.0, -1.0), np.random.default_rng(1), 6); one = z > 0; part = min(lc[u][one].sum(), lc[u][~one].sum())
        if part >= 0.1 * ref and W[np.ix_(one, ~one)].sum() < 3 * a.minMargin: g.h[u] = np.where(one, 0, 1); pair[k] = share; k2 = np.ix_(u, u); g.D[k2] = np.where(A[k2] > 0, g.D[k2], 0); continue   # outside their alleles the two are unrelated, not homologs
        g.h[m] = 0; hemi[k] = share; k2 = np.ix_(m, m); g.S[k2] = np.where(A[k2] > 0, 0, g.S[k2]); g.D[k2] = np.where(A[k2] > 0, 0, g.D[k2])   # and its few alleles hold nobody apart
    Z = g.table(); x = np.arange(C); cur = Z[x, g.c, g.h]; alt = Z.max(2); alt[x, g.c] = -np.inf
    alt[np.bincount(g.c, minlength=K)[g.c] == 1, K] = -np.inf                                    # a chain alone in its set (a whole chromosome in one chain) has no other set of its own to go to: its margin is against the sets there are
    cm = cur - alt.max(1); oth = Z[x, g.c].copy(); oth[x, g.h] = -np.inf   # oth: the best other haplotype of its set
    # Above ploidy 2 a set may have haplotypes with no chain of their own (collapsed into shared chains, or absent). Which of those a chain
    # is on is no question: haplotypes are told apart by the chains on them. So a chain's haplotype margin is against the haplotypes that
    # other chains are on, and with none there is nothing to tell (as for a set with one haplotype)
    occ = np.zeros((K + 1, max(P, 2))); np.add.at(occ, (g.c[~sh], g.h[~sh]), 1)
    if P > 2: full_ = occ[g.c] > 0; full_[x, g.h] = False; oth[~full_] = -np.inf
    hm = cur - oth.max(1) if a.ploidy > 1 else np.full(C, np.inf); hm[sh] = np.inf; hm[np.isin(g.c, list(hemi))] = np.inf
    # what each chain would lose by turning over with a block of others: where the halves of a chromosome are phased apart, no chain shows it alone
    sw = np.full(C, np.inf); seam = {}
    for k in big if a.ploidy > 1 else ():
        mk = np.where((g.c == k) & ~sh)[0]
        if k in hemi: continue
        for s_, t_ in itertools.combinations(range(max(P, 2)), 2):                             # every two haplotypes of the set: a block changes from one to the other
            m = mk[(g.h[mk] == s_) | (g.h[mk] == t_)]
            if len(m) < 3 or P > 2 and not (occ[k, s_] and occ[k, t_]): continue
            W = (g.S - g.D)[np.ix_(m, m)].astype(float); z = np.where(g.h[m] == s_, 1.0, -1.0); tot = lc[m].sum()
            for v, part in blocks(W, z) + [(float(t), [i]) for i, t in enumerate((W * z[:, None] * z[None]).sum(1) - np.diag(W))]:
                q = np.zeros(len(m), bool); q[part] = True
                if 2 * lc[m][q].sum() > tot: q = ~q
                sw[m[q]] = np.minimum(sw[m[q]], v)
                if lc[m][q].sum() >= 1e6 and v < seam.get(k, (np.inf,))[0]: seam[k] = (v, m[q])
    # ---- the other chains, against the finished sets
    isbig = np.isin(g.c, big); setof = {}; row = {}
    labsc = {}                                                                                   # chain -> its score on each haplotype of its set (above ploidy 2)
    if P > 2:
        t = Z[x, g.c].copy(); shut = occ[g.c] <= 0; shut[x, g.h] = False; t[shut] = -np.inf
        for i in range(C): labsc[int(core[i])] = t[i]
    for i in range(C): setof[int(core[i])] = (int(g.c[i]), int(g.h[i])) if isbig[i] else None; row[int(core[i])] = (int(g.c[i]), int(g.h[i]), float(cm[i]), float(hm[i]))
    # A chain alone in a set of a chromosome's size is that set: a whole chromosome in one chain. It joins nothing, so it claims nothing and
    # needs no margin to stand; its margin (what it would lose in the nearest other set) is kept, and warned of where it is small
    alone = {int(core[i]): int(alt[i].argmax()) for i in np.flatnonzero(isbig & (np.bincount(g.c, minlength=K)[g.c] == 1)).tolist()}
    by_links = 0; PP = max(P, 2)
    if len(rest):
        by = np.full(N, -1); by[rest] = np.arange(len(rest)); ni = collections.defaultdict(list); ax = collections.defaultdict(dict); gx = collections.defaultdict(dict)
        for s, t, v in zip(li.tolist(), lj.tolist(), lv.tolist()):
            for u, w in ((s, t), (t, s)):
                if by[u] >= 0 and pos[w] >= 0: ni[u].append((pos[w], v))
        for i, j, bp, f, de in al:
            for u, w in ((i, j), (j, i)):
                if by[u] >= 0 and pos[w] >= 0: ax[u][pos[w]] = allele(f, de, bp)
        for i, j in links:
            for u, w in ((i, j), (j, i)):
                if by[u] >= 0 and pos[w] >= 0: gx[u][pos[w]] = odds((i, j))
        Hs = np.zeros((C, PP * K)); Hs[x, PP * g.c + g.h] = 1
        def late_scores(u, anchors, omit=()):
            """Use the same likelihood and allowed haplotypes on two different sets of anchors."""
            v = np.zeros(C)
            for w, t in ni[u]: v[w] = t
            m = np.maximum(b[u] * np.median(fc) * b[core] * fc, 1e-9); AA = np.zeros(C); GG = np.zeros(C)
            for w, t in ax[u].items(): AA[w] = 0 if int(g.c[w]) in hemi else t
            for w, t in gx[u].items():
                if w not in omit:
                    GG[w] = t
            hc, hh, hs = (np.where(AA > 0, 0, t) for t in robust(*(nb.logodds(v, m, q) for q in rates), a.ploidy == 1)); mx = sh | shared[u]; ok = mx & (dosN[core] + dosN[u] <= P)
            s = np.where(ok, hs + GG + AA, np.where(mx, hs + GG - AA, hc - AA + GG)) @ anchors; d = np.where(ok, hs + GG + AA, np.where(mx, hs + GG - AA, hh + AA - GG)) @ anchors
            z = np.stack([s[y::PP] + sum(d[t::PP] for t in range(PP) if t != y) for y in range(PP)], 1)
            if a.ploidy < 2: z[:, 1] = -np.inf
            for k in hemi: z[k, 1:] = -np.inf
            if P > 2 and not shared[u]:                                                         # as in the grouping: a haplotype with no chains is open only to a chain with an allele on every one that has
                mine = {(int(g.c[w]), int(g.h[w])) for w in ax[u] if not sh[w] and anchors[w].any()}
                for k in big:
                    if not all((k, t) in mine for t in range(P) if occ[k, t]): z[k, occ[k] <= 0] = -np.inf
            z[[k for k in range(K) if k not in big]] = -np.inf
            return z

        def margins(z, k, y, shared_chain):
            best = float(z[k, y])
            other = np.delete(z.max(1), k)
            margin = best - max(other.max(initial=0.0), 0.0)
            hmar = np.inf if shared_chain or k in hemi or a.ploidy < 2 else best - max(
                (float(z[k, t]) for t in range(PP) if t != y and (P <= 2 or occ[k, t])), default=-np.inf)
            return margin, hmar

        for u in rest.tolist():
            if not T[u] and not ax[u] and gx[u] and u not in iscut:      # links alone: left for the bridges, as a connector is (a piece of a cut unitig is none)
                by_links += 1
                continue
            if not len(big):
                break
            z = late_scores(u, Hs)
            k, y = map(int, np.unravel_index(int(z.argmax()), z.shape))
            setof[u] = (k, y)
            row[u] = (k, y, *margins(z, k, y, shared[u]))
            if P > 2: labsc[u] = np.where((occ[k] > 0) | (np.arange(P) == y), z[k], -np.inf)
    # ---- above ploidy 2: shared chains and the chains opposite them
    # A shared chain need not be in every haplotype of its set: its dosage (from depth) says in how many, and the evidence says which.
    # For each haplotype: Hi-C to its chains, as contact within a haplotype against contact between homologs; graph links to them; and
    # against it, their alleles of the chain (a haplotype with its own copy of the sequence does not carry the shared one), and the
    # haplotypes already given to a shared chain that is this one's allele. A haplotype with no chains of its own scores 0: where two of
    # three are collapsed all along a chromosome, they are the two that the third's alleles leave.
    # The same alleles, read the other way, place the chains opposite a shared one. Such a chain has no allele among the chains of single
    # haplotypes, which is what names a haplotype everywhere else, so its own margin is small. But it is on none of the haplotypes that
    # carry the shared chain it is an allele of. Each is scored on every haplotype together with the best choice of carriers that leaves,
    # and takes the best where that is clear (the clearest first: once placed, its allele tells the shared chain's carriers, and they
    # tell the next chain). placed is by_shared in OUT.margins.tsv
    by_shared = set()
    if P > 2:
        cn = collections.defaultdict(dict); aw = collections.defaultdict(dict); gw = collections.defaultdict(dict); fcN = np.full(N, float(np.median(fc))); fcN[core] = fc; inset = collections.defaultdict(list); ev = {}
        for s, t, v in zip(li.tolist(), lj.tolist(), lv.tolist()):
            for u, w in ((s, t), (t, s)):
                if shared[u]: cn[u][w] = v
        for i, j, bp, f, de in al:
            for u, w in ((i, j), (j, i)):
                if shared[u]: aw[u][w] = max(aw[u].get(w, 0.0), allele(f, de, bp))
        for i, j in links:
            for u, w in ((i, j), (j, i)):
                if shared[u]: gw[u][w] = odds((i, j))
        for u, st in setof.items():
            if st is not None and not shared[u]: inset[st[0]].append(u)
        def evidence(u, k, lab):
            """shared chain u in set k -> [haplotype, (Hi-C, graph, alleles)] from the chains of lab (chain -> haplotype)"""
            if (u, k) not in ev:
                ws = np.array(inset[k], int); v = np.array([cn[u].get(w, 0.0) for w in ws.tolist()]); m = np.maximum(b[u] * fcN[u] * b[ws] * fcN[ws], 1e-9); A_ = np.array([aw[u].get(w, 0.0) for w in ws.tolist()])
                hc, hh, _ = robust(nb.logodds(v, m, rates[0]), nb.logodds(v, m, rates[1]), np.zeros(len(ws)), False) if len(ws) else (np.zeros(0),) * 3
                ev[(u, k)] = (ws, np.stack([np.where(A_ > 0, 0, hc - hh), np.array([gw[u].get(w, 0.0) for w in ws.tolist()]), -A_], 1) if len(ws) else np.zeros((0, 3)))
            ws, e = ev[(u, k)]; sc = np.zeros((P, 3))
            for w, r in zip(ws.tolist(), e):
                if w in lab: sc[lab[w]] += r
            return sc
        top = lambda t, d: float(np.sort(t)[::-1][:d].sum())
        sure = lambda u: row[u][2] >= a.minMargin and row[u][3] >= a.minMargin
        for k in big:
            if k in hemi: continue
            shv = [v for v, st in setof.items() if st is not None and st[0] == k and shared[v] and row[v][2] >= a.minMargin and dosN[v] < P]
            free = [u for u in inset[k] if u in labsc and row[u][2] >= a.minMargin > row[u][3] and any(u in aw[v] for v in shv)]
            while free:
                lab = {w: setof[w][1] for w in inset[k] if sure(w)}; sv = {v: evidence(v, k, lab).sum(1) for v in shv}; best = None
                for u in free:
                    J = labsc[u].copy()
                    for v in shv:
                        t = aw[v].get(u, 0.0)
                        if not t: continue
                        d = int(dosN[v]); base = top(sv[v], d)
                        for y in range(P):
                            if np.isfinite(J[y]): q = sv[v].copy(); q[y] -= t; J[y] += top(q, d) - base
                    o = np.argsort(-J, kind="stable"); m = float(J[o[0]] - J[o[1]])
                    if best is None or m > best[0]: best = (m, u, int(o[0]))
                if best[0] < a.minMargin: break
                m, u, y = best; setof[u] = (k, y); row[u] = (k, y, row[u][2], m); by_shared.add(u); free.remove(u)
    # ---- write
    assigned = {u: s for u, s in setof.items() if s is not None and (row[u][2] >= a.minMargin or u in alone) and row[u][3] >= a.minMargin}
    # a chain that aligns as an allele to longer chains of its own haplotype would put the same sequence there twice: it is left out, and named
    # (or, where the copies are identical and the other haplotype lacks the sequence, put there: reads of identical copies fall on either, so Hi-C
    # cannot tell them apart, and one copy for each haplotype is what a homozygous stretch looks like. At ploidy 1
    # there is no other haplotype, so the copy is left out like any other allele. Nor does it go there where the reads make one copy (--copyDepth): then
    # one stretch was assembled twice, and the haplotype that lacks it does lack it. Above ploidy 2 several haplotypes can hold it already, each with
    # a copy of its own: there has to be one more than those)
    own = collections.Counter(); twice = {}; diff = collections.Counter(); near = collections.defaultdict(list); swapped = {}; same = collections.defaultdict(list)
    for i, j, bp, f, de in al:
        if i in assigned and j in assigned and assigned[i] == assigned[j] and not shared[i] and not shared[j] and assigned[i][0] not in hemi and de <= lo: own[max(i, j)] += bp; diff[max(i, j)] += bp * de   # chains are numbered by length
        near[i].append((j, bp)); near[j].append((i, bp))
        if de <= 0.002: same[i].append((j, bp)); same[j].append((i, bp))
    twin = {}                                                                                  # chain -> the longest near-identical chain that holds most of it
    for i, j, bp, f, de in al:
        if de <= 0.002 and bp >= 0.8 * ln[max(i, j)] and max(i, j) not in twin and not shared[i] and not shared[j]: twin[max(i, j)] = min(i, j)
    held = {}; single = {}
    if a.copyDepth and a.hap and a.endLinks and a.ploidy > 1:
        from identical_copies import copies
        mates = {u: {twin[u]} for u in twin if u in assigned and not sat[u] and not (own[u] and twin[u] in assigned and assigned[twin[u]] == assigned[u])}
        for u in own: mates[u] = {w for w, _ in near[u] if w in assigned and assigned[w] == assigned[u] and not shared[w]}
        held = copies({names[u]: {names[w] for w in v} for u, v in mates.items()}, L, a.copyDepth[0], a.endLinks, a.hap, a.copyDepth[1:])
    def holders(u):
        """the haplotypes that would hold u's sequence with u where it is"""
        n = collections.Counter()
        for x, b in same[u]:
            if x in assigned: n.update({(assigned[x][0], t): b for t in (range(P) if shared[x] else (assigned[x][1],))})
        return {s for s, b in n.items() if b >= a.ownAllele * ln[u]} | ({assigned[u]} if u in assigned else set())
    for u, bp in sorted(own.items()):
        if bp < a.ownAllele * ln[u]: continue
        k, y = assigned[u]; there, y2 = min((sum(b for x, b in near[u] if x in assigned and assigned[x][0] == k and (shared[x] or assigned[x][1] == t)), t) for t in range(max(P, 2)) if t != y)   # the haplotype with least of it
        if a.ploidy > 1 and diff[u] < 0.001 * bp and there < a.ownAllele * ln[u] and held.get(names[u], math.inf) < len(holders(u)) + 0.5: single[u] = len(holders(u)) + 1; del assigned[u]
        elif a.ploidy > 1 and diff[u] < 0.001 * bp and there < a.ownAllele * ln[u]: assigned[u] = (k, y2); row[u] = (k, y2, row[u][2], -row[u][3]); swapped[u] = bp
        else: twice[u] = bp; del assigned[u]
    # At ploidy 1 the same for satellite chains, whose alleles count for nothing above: two arrays that merely look alike have their own reads each,
    # so where the two chains' depths add up to one copy (--classDepth, --hap) the shorter is the other haplotype's
    own = collections.Counter()
    for i, j, bp in onecopy:                                                                       # j is the shorter
        if i in assigned and j in assigned and assigned[i] == assigned[j]: own[j] += bp
    for u, bp in sorted(own.items()):
        if bp >= a.ownAllele * ln[u]: twice[u] = bp; del assigned[u]
    gb = collections.Counter(); has = collections.defaultdict(set)
    for u, (k, y) in assigned.items():
        if not shared[u]: gb[(k, y)] += ln[u]; has[k].add(y)
    # which haplotypes carry each shared chain (above ploidy 2), from the chains now assigned
    carry = {}; dosage = []
    if P > 2:
        lab = {u: y for u, (k, y) in assigned.items() if not shared[u]}; used = collections.defaultdict(set); mine = {}; loose = set()
        for w, y in lab.items(): used[assigned[w][0]].add(y)
        def pick(sc, k, d):
            tot = sc.sum(1); o = sorted(range(P), key=lambda y: (-tot[y], y not in used[k], y)); return o, (sc[o[d - 1]] - sc[o[d]] if d < P else np.full(3, np.inf))
        for u in assigned:
            if shared[u]: sc = evidence(u, assigned[u][0], lab); mine[u] = (float(pick(sc, assigned[u][0], int(dosN[u]))[1].sum()), sc)
        # the clearest first. Two shared chains that are alleles of each other share no haplotype, so the second takes what the first
        # leaves; where the first was a guess, so is the second, though the two agree
        for u in sorted(mine, key=lambda u: (-mine[u][0], -ln[u], u)):
            k = assigned[u][0]; d = int(dosN[u]); sc = mine[u][1].copy(); guess = np.zeros(P)
            for w, t in aw[u].items():
                if w in carry and assigned[w][0] == k and dosN[u] + dosN[w] <= P:
                    sc[carry[w], 2] -= t
                    if w in loose: guess[carry[w]] += t
            o, gap = pick(sc, k, d); carry[u] = sorted(o[:d])
            if d < P:
                firm = float(gap.sum() - (guess[o[d]] - guess[o[d - 1]]))                      # what is left without the guesses it rests on
                how = ("hic", "graph", "alleles")[int(gap.argmax())] if gap.sum() >= a.minMargin and firm >= a.minMargin else "arbitrary"
                if how == "arbitrary": loose.add(u)
                dosage.append((u, k, d, o[d:], float(gap.sum()), how))
            has[k] |= set(carry[u])
            for y in carry[u]: gb[(k, y)] += 0
    for k in {s[0] for u, s in assigned.items() if shared[u]} if P <= 2 else ():                # shared chains are on both haplotypes, so both exist, if only as copies
        has[k] |= {0, 1}; gb[(k, 0)] += 0; gb[(k, 1)] += 0
    order = sorted(gb, key=lambda t: (-gb[t], t)); gid = {t: f"g{i + 1:02d}" for i, t in enumerate(order)}; ck = sorted({k for k, _ in gid}, key=lambda k: -size[k]); cid = {k: f"c{i}" for i, k in enumerate(ck)}
    with open(a.out + ".tsv", "w") as o:
        o.write("#chain\tlength\tgroup\n")
        for t in order:
            for u in sorted((u for u, s in assigned.items() if s == t and not shared[u]), key=lambda u: (-ln[u], names[u])): o.write(f"{names[u]}\t{int(ln[u])}\t{gid[t]}\n")
        for u in range(N):
            if not shared[u] and u not in assigned: o.write(f"{names[u]}\t{int(ln[u])}\tunassigned\n")
        for u in range(N):
            if shared[u]: o.write(f"{names[u]}\t{int(ln[u])}\tshared\n")
    with open(a.out + ".chroms.tsv", "w") as o:
        for t in order: o.write(f"{gid[t]}\t{cid[t[0]]}\n")
    if a.shared and a.ploidy > 1:
        with open(a.out + ".shared.tsv", "w") as o:
            o.write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n"); mem = collections.defaultdict(set)
            for u, s in assigned.items(): mem[s[0]].add(u)
            cnt = collections.defaultdict(collections.Counter)
            for s, t, v in zip(li.tolist(), lj.tolist(), lv.tolist()):
                for u, w in ((s, t), (t, s)):
                    if shared[u] and w in assigned: cnt[u][assigned[w][0]] += v
            for u in range(N):
                if not shared[u]: continue
                k = assigned[u][0] if u in assigned and assigned[u][0] in cid else None
                o.write(f"{names[u]}\t{int(ln[u])}\t{cid[k] if k is not None else 'unassigned'}\t{int(cnt[u][k]) if k is not None else 0}\t{','.join(gid[(k, y)] for y in sorted(carry.get(u, has[k]))) if k is not None else '.'}\t{row[u][2] if u in row else 0:.1f}\n")
    part = [r for r in dosage if r[1] in cid and len(carry[r[0]]) < len(has[r[1]])]
    if part:                                                                                   # as hic_group.py's: read by make_shared_copies.py and apply_group_edits.py. hic_ratio here is the margin, a score
        with open(a.out + ".dosage.tsv", "w") as o:
            o.write("#chain\tlength\tchrom\tmedian_depth\tdosage\tgroups\tleft_out\thic_ratio\tcall\n")
            for u, k, d, out, gap, how in part: o.write(f"{names[u]}\t{int(ln[u])}\t{cid[k]}\t{med.get(names[u], 0):.1f}\t{d}\t{','.join(gid[(k, y)] for y in carry[u])}\t{','.join(gid[(k, y)] for y in sorted(out) if y in has[k])}\t{gap:.1f}\t{how}\n")
        print(f"# dosage: {len(part)} shared chains in fewer haplotypes than their chromosome has, {sum(ln[r[0]] for r in part) / 1e6:.1f} Mb; calls {dict(collections.Counter(r[-1] for r in part))}")
    with open(a.out + ".margins.tsv", "w") as o:
        o.write("#chain\tlength\tgroup\tleans_to\tset_margin\thaplotype_margin\tplaced\tturn_margin\n"); f1 = lambda v: "." if not math.isfinite(v) else f"{v:.1f}"
        for u in range(N):
            if u not in row: o.write(f"{names[u]}\t{int(ln[u])}\tunassigned\t.\t.\t.\t{'connector' if conn[u] else 'no Hi-C'}\t.\n"); continue
            k, y, s, t = row[u]; lean = cid.get(k, "small_set") + ("" if shared[u] else f":{gid.get((k, y), '.')}"); o.write(f"{names[u]}\t{int(ln[u])}\t{('shared' if shared[u] else gid[(k, y)]) if u in assigned else 'unassigned'}\t{lean}\t{f1(s)}\t{f1(t)}\t{'own_allele' if u in twice else 'one_copy' if u in single else 'identical' if u in swapped else 'by_shared' if u in by_shared else 'core' if pos[u] >= 0 else 'after'}\t{f1(sw[pos[u]]) if pos[u] >= 0 else '.'}\n")
    if held:                                                                                   # one copy by the reads, held by two chains: left out here, or on two haplotypes by other evidence (D06)
        with open(a.out + ".one_copy.tsv", "w") as o:                                          # close: placed as identical, by less than 0.2 of a copy
            o.write("#chain\tlength\tcopies\tgroup\tsame_as\tits_group\tstate\thaplotypes\n")
            for u in range(N):
                w = twin.get(u); v = held.get(names[u], math.inf); need = single.get(u) or len(holders(u)); close = u in swapped and need - 0.5 <= v < need - 0.3
                if not close and (v >= need - 0.5 or u not in single and not (u in assigned and w in assigned and assigned[u][0] == assigned[w][0] and assigned[u] != assigned[w])): continue
                o.write(f"{names[u]}\t{int(ln[u])}\t{v:.2f}\t{gid[assigned[u]] if u in assigned else 'unassigned'}\t{names[w] if w is not None else '.'}\t{gid.get(assigned[w], '.') if w in assigned else '.'}\t{'left_out' if u in single else 'close' if close else 'placed'}\t{need}\n")
    # The placement tables are proposals. Only the decisions table marks a
    # proposal accepted. This audit cannot change the fit or remove evidence.
    from count_decisions import GroupReview, sole_allele
    placements = {names[u]: (cid[k], ",".join(gid[k, h] for h in sorted(carry.get(u, has[k])))
                             if shared[u] else gid[k, y]) for u, (k, y) in assigned.items()}
    audit = GroupReview(names, ln, placements)

    def core_names(m):
        return [names[core[i]] for i in m]

    if a.endLinks or cut_ends:
        audit.links(a.endLinks, {names[u] for u in np.flatnonzero(conn)}, a.minOverlap, cut_ends)
    if a.alleleBlocks:
        from review.crossing_chains import crossings
        labels = {names[u]: cid[k] for u, (k, _) in assigned.items() if not shared[u]}
        for c, _, _, cut, x, nx, y, ny, left, right, lo_, hi_ in crossings(a.alleleBlocks, labels, L):
            audit.add("crossing", [c], f"cut {lo_}..{hi_} bp, {x} {nx} bp ({left}) then {y} {ny} bp ({right})")
    base = None
    if seams:
        base = fit1(low, start, False)
        final_pool(base)
        def membership(model):
            return {names[u]: (int(model.c[i]), int(model.h[i])) for i, u in enumerate(core) if not sh[i]}
        audit.compare(membership(base.group), membership(g))
    if not settled or (base is not None and not base.settled):
        stable = set(core_names(stable_core(best, base))) if len(ck) == a.chroms else set()
        affected = placements.keys() - stable
        for fit, reason, label in ((best, "fit_limit", "joint"), (base, "base_limit", "comparison")):
            if fit is None or fit.settled:
                continue
            detail = f"{label} fit reached the round limit"
            if stable:
                detail += f". Review {len(affected)} of {len(placements)} placements outside stable core sets"
            else:
                detail += ". All placements need review"
            warn("D05", detail)
            audit.add(reason, affected, detail)
    del base
    if len(ck) != a.chroms:
        audit.add("set_count", placements, f"{len(ck)} sets for {a.chroms} chromosomes")
    for v in seams:
        audit.add("displaced", core_names(v.part), f"{v.count} Hi-C pairs in {v.pairs} contacts, allele partners " +
                  ",".join(core_names(v.alleles)), core_names(v.target))
    for m, target, why in history:
        audit.add("history", core_names(m), why, core_names(target))
    for m, target, why in unsure:
        i, j = np.nonzero(touch[np.ix_(m, target)])
        count = int(n[m[i], target[j]].sum())
        audit.add("rejected", core_names(m), f"{why}, {count} total touching Hi-C pairs", core_names(target))
    for k in sorted(set(hemi) | set(pair) | {g.c[w] for _, _, _, _, w in forced} | {t for _, i, j in split for t in (i, j)}):
        audit.add("set_structure", [names[u] for u, t in assigned.items() if t[0] == k],
                  "check chromosome split, merge or missing homolog")
    for u in assigned:
        if shared[u] and a.ploidy > 2:
            audit.add("dosage", [names[u]], f"depth {med.get(names[u], 'unknown')}, proposed copies {int(dosN[u])}")
        if u in swapped or u in by_shared or row[u][2] < a.minMargin:
            why = "identical copy" if u in swapped else "dosage-dependent phase" if u in by_shared else "weak set margin"
            audit.add("conditional", [names[u]], why)
        if pos[u] >= 0 and sw[pos[u]] < a.minMargin:
            audit.add("weak_phase", [names[u]], f"turn margin {sw[pos[u]]:.2f}")
    # ---- what the agent has to look at
    for q, i, j in split: warn("D05", f"{cid.get(i, 'a small set')} and {cid.get(j, 'a small set')} look like one chromosome in two sets: their Hi-C is {q:.2f} x a background fitted without them (within a haplotype {inside:.2f}); where the number of sets is right, two other chromosomes are in one set")
    for x_, y_, q, z, w in forced: warn("D05", f"two sets of {x_:.1f} and {y_:.1f} Mb were joined ({cid.get(int(g.c[w]), 'a small set')}) because there were more sets than chromosomes: their Hi-C is {q:.2f} x background, only {z:.1f} standard errors above it")
    for t in order: print(f"# {gid[t]} {cid[t[0]]}: {gb[t] / 1e6:.1f} Mb, {sum(1 for u, s in assigned.items() if s == t and not shared[u])} chains")
    for k in ck:
        sb = sum(ln[u] for u, s in assigned.items() if s[0] == k and shared[u]); print(f"# set {cid[k]}: {' + '.join(f'{gb[(k, y)] / 1e6:.1f}' for y in sorted(has[k]))} Mb, shared {sb / 1e6:.1f} Mb")
        sizes = [max(gb[(k, y)], 1) + sum(ln[u] for u, s in assigned.items()
                 if s[0] == k and shared[u] and y in carry.get(u, has[k])) for y in has[k]]
        if len(sizes) != a.ploidy or max(sizes) > 1.5 * min(sizes) or not sum(gb[k, y] for y in has[k]):
            audit.add("set_structure", [names[u] for u, t in assigned.items() if t[0] == k],
                      f"check haplotype sizes in {cid[k]} and shared copies")
        if P > 2:                                                                               # the same alarms, for any number of haplotypes
            w = {y: max(gb[(k, y)], 1) + sum(ln[u] for u, s in assigned.items() if s[0] == k and shared[u] and y in carry.get(u, ())) for y in has[k]}; spec = sum(gb[(k, y)] for y in has[k])
            if k in hemi: warn("D05", f"{cid[k]} has alleles for only {hemi[k]:.0%} of its own sequence, so it is one haplotype with no homolog: right for a chromosome present once; otherwise its homologs are missing or in another set")
            elif k in pair: warn("D05", f"{cid[k]} has two haplotypes with alleles for only {pair[k]:.0%} of their sequence, and Hi-C does not hold them together as one: two chromosomes joined by a paralog, or sex chromosomes")
            elif not spec: warn("D05", f"{cid[k]} is shared chains only, {sb / 1e6:.1f} Mb: its haplotypes are collapsed. Its groups hold nothing but copies of them (D14)")
            else:
                if len(has[k]) != P: warn("D05", f"{cid[k]} has {len(has[k])} haplotypes for ploidy {P}: " + ("the others are collapsed into these with no shared chain to show it, missing, or in another set" if len(has[k]) < P else "a set cannot hold more"))
                if max(w.values()) > 1.5 * min(w.values()): warn("D05", f"{cid[k]}'s haplotypes differ in size, " + ", ".join(f"{w[y] / 1e6:.1f}" for y in sorted(w)) + " Mb with shared chains: chains on the wrong one, a shared chain given to too few (10_groups dosage, D14), or a large haplotype-specific region")
            continue
        if k in hemi: warn("D05", f"{cid[k]} has alleles for only {hemi[k]:.0%} of its own sequence, so it is one haplotype with no homolog: right for X, Y, Z or W; otherwise its homolog is missing or in another set")
        elif k in pair: warn("D05", f"{cid[k]} has two haplotypes with alleles for only {pair[k]:.0%} of their sequence, and Hi-C does not hold them together as one: right for X with Y, or Z with W; otherwise two chromosomes joined by a paralog")
        elif a.ploidy > 1 and not gb[(k, 0)] + gb[(k, 1)]: warn("D05", f"{cid[k]} is shared chains only, {sb / 1e6:.1f} Mb: both haplotypes are collapsed. Its two groups hold nothing but copies of them (D14)")
        elif a.ploidy > 1 and len(has[k]) < 2: warn("D05", f"{cid[k]} has one haplotype's chains only, {gb[(k, min(has[k]))] / 1e6:.1f} Mb, though they have alleles")
        elif a.ploidy > 1:
            w = [max(gb[(k, 0)], 1) + sb, max(gb[(k, 1)], 1) + sb]
            if max(w) > 1.5 * min(w): warn("D05", f"{cid[k]}'s haplotypes differ in size, {w[0] / 1e6:.1f} and {w[1] / 1e6:.1f} Mb with shared chains: a chain on the wrong one, or a large haplotype-specific region")
    if len(ck) != a.chroms: warn("D05", f"{len(ck)} chromosome sets for {a.chroms} chromosomes: " + ("a set holds two chromosomes, or a chromosome has too little Hi-C to form one" if len(ck) < a.chroms else "a chromosome is in two sets, or a set is contamination"))
    for u, k in sorted(alone.items()):
        if u in assigned and row[u][2] < a.minMargin and k < K and k in cid: warn("D05", f"{cid[assigned[u][0]]} is one chain, {names[u]} ({ln[u] / 1e6:.1f} Mb), and would lose only {row[u][2]:.1f} in {cid[k]}: one pair of chains says little, so check that the two are not one chromosome")
    sm = [k for k in range(K) if k not in big and size[k] >= 1e6]
    if sm: warn("D05", f"{len(sm)} small sets joined nothing, {sum(lc[g.c == k].sum() for k in sm) / 1e6:.1f} Mb, left unassigned: " + "; ".join(f"{lc[g.c == k].sum() / 1e6:.1f} Mb ({nm(np.where(g.c == k)[0], 3)})" for k in sm[:6]))
    # the weakest seam of each set: the cut that loses least, with 1 Mb or more on each side. A wrong merge of two chromosomes shows here first
    for k in ck:
        m = np.where(g.c == k)[0]
        if len(m) < 4: continue
        h = g.h[m]; Q = np.where(h[:, None] == h[None], S[np.ix_(m, m)], D[np.ix_(m, m)]).astype(float); lap = np.diag(np.maximum(Q, 0).sum(1)) - np.maximum(Q, 0); f = np.linalg.eigh(lap)[1][:, 1]; o = np.argsort(f, kind="stable"); cs = np.cumsum(lc[m][o]); best = None
        ordered = Q[np.ix_(o, o)]
        for x_ in range(1, len(m)):
            if cs[x_ - 1] >= 1e6 and cs[-1] - cs[x_ - 1] >= 1e6: v = ordered[:x_, x_:].sum(); best = (v, x_) if best is None or v < best[0] else best
        if best:
            part = o[:best[1]] if cs[best[1] - 1] <= cs[-1] / 2 else o[best[1]:]; per = best[0]; mb = lc[m][part].sum() / 1e6; print(f"# weakest seam of {cid[k]}: {mb:.1f} Mb held by {per:.0f}")
            if per < (4 if len(ck) >= a.chroms else 10) * a.minMargin:
                audit.add("weak_seam", core_names(m[part]), f"cut score {per:.2f}")
                warn("D05", f"{cid[k]}: a part of {mb:.1f} Mb is held to the rest by a score of only {per:.0f}: it may be another chromosome's ({nm(m[part])})")
    for k in ck:
        if k in seam:
            v, m = seam[k]; mb = lc[m].sum() / 1e6; print(f"# weakest phase of {cid[k]}: {mb:.1f} Mb would lose {v:.1f} by changing haplotype together")
            if v < a.minMargin: warn("D06", f"{cid[k]}: which haplotype {mb:.1f} Mb belongs to is not known: turning it over together would lose only {v:.1f} ({nm(m)})")
    if by_links: print(f"# {by_links} chains have graph links but no Hi-C and no allele: unassigned, for the bridges")
    if swapped: print(f"# {len(swapped)} chains, {sum(ln[u] for u in swapped) / 1e6:.1f} Mb, are identical to a longer chain of the haplotype Hi-C gave them, and the other haplotype lacks their sequence: put there ('identical' in {a.out}.margins.tsv)")
    if single: print(f"# {len(single)} chains, {sum(ln[u] for u in single) / 1e6:.1f} Mb, are identical to a longer chain of the haplotype Hi-C gave them, and the reads make no copy of it for another haplotype: left unassigned ('one_copy' in {a.out}.margins.tsv, and {a.out}.one_copy.tsv)")
    if twice: warn("D06", f"{len(twice)} chains, {sum(ln[u] for u in twice) / 1e6:.1f} Mb, align as alleles to longer chains of the haplotype they were placed on and are left unassigned (own_allele in {a.out}.margins.tsv): a duplication, alleles on both haplotypes, or a longer chain on the wrong one: " + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in sorted(twice)[:8]))
    # alleles in another set
    hit = collections.Counter()
    for i, j, bp, f, de in al:
        if i in assigned and j in assigned and assigned[i][0] != assigned[j][0] and f >= 0.4 and bp >= 100000 and de <= lo: s, t = (i, j) if ln[i] <= ln[j] else (j, i); hit[(s, assigned[t][0])] += bp
    for (u, k), bp in hit.items():
        audit.add("allele_conflict", [names[u]], f"{int(bp)} allele bp in {cid[k]}")
    for (u, k), bp in sorted(hit.items(), key=lambda t: -t[1])[:12]: warn("D06", f"{names[u]} ({ln[u] / 1e6:.1f} Mb) is in {cid[assigned[u][0]]} but aligns as an allele to {cid[k]} over {bp / 1e6:.2f} Mb: a translocated or duplicated segment, or it is in the wrong set (margin {row[u][2]:.0f})")
    un = [u for u in range(N) if u not in assigned and not sat[u]]; big_un = [u for u in un if ln[u] >= 500000]; leans = [u for u in big_un if u in row and row[u][2] >= a.minMargin > row[u][3]]
    sa = [u for u in range(N) if u not in assigned and sat[u] and u not in twice and ln[u] >= 500000]   # an allele left out (ploidy 1) is named above
    if sa: warn("D05", f"{len(sa)} satellite chains of 500 kb or more unassigned, {sum(ln[u] for u in sa) / 1e6:.1f} Mb (over --maxRepeat): place them by graph links or alleles: " + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in sa[:8]))
    if big_un: warn("D05", f"{len(big_un)} chains of 500 kb or more unassigned, {sum(ln[u] for u in big_un) / 1e6:.1f} Mb; {len(leans)} of them have a set but no clear haplotype (OUT.margins.tsv, leans_to): ".replace("OUT", a.out) + ", ".join(f"{names[u]} {ln[u] / 1e6:.1f} Mb" for u in big_un[:8]))
    def audit_late(excluded):
        """Keep existing concerns even when removing more anchors improves a margin."""
        anchors = Hs.copy()
        anchors[excluded] = 0
        for u in rest.tolist():
            if u not in assigned or names[u] in audit.reasons:
                continue
            k, y = assigned[u]
            if excluded.any():
                z = late_scores(u, anchors)
                smar, hmar = margins(z, k, y, shared[u])
                if not np.isfinite(z[k, y]) or min(smar, hmar) < a.minMargin:
                    near = sorted({w for w, _ in ni[u]} | set(ax[u]) | set(gx[u]))
                    lost = [names[core[w]] for w in near if excluded[w] and g.c[w] == k]
                    audit.add("depends_on_core", [names[u], *lost],
                              f"{names[u]} without disputed anchors, set margin {smar:.2f}, phase margin {hmar:.2f}")
                    continue
            if k in hemi or not ax[u]:
                continue
            w = sole_allele(ni[u], ax[u], gx[u], lambda i: not excluded[i] and g.c[i] == k)
            if w is None:
                continue
            # Keep the fitted background and the original alternatives. Do
            # not turn the withheld allele partner into a new Hi-C anchor.
            without = anchors.copy()
            without[w] = 0
            z = late_scores(u, without)
            smar, _ = margins(z, k, y, shared[u])
            if not np.isfinite(z[k, y]) or smar < a.minMargin:
                peer = names[core[w]]
                audit.add("sole_allele", [names[u]],
                          f"without allele partner {peer}, set margin {smar:.2f} after excluding disputed anchors",
                          [peer])

    def disputed_core():
        return np.array([names[u] in audit.reasons or u not in assigned for u in core])

    excluded = disputed_core()
    if len(rest):
        audit_late(excluded)
    # Hold the review mask fixed across all chromosomes and pairs of
    # haplotypes. Late chains cannot certify their own core anchors.
    if a.ploidy > 1:
        retained = ~excluded
        for k in big:
            if k in hemi:
                continue
            m = np.flatnonzero((g.c == k) & ~sh)
            if len(m) < 4 or retained[m].all():
                continue
            ix = np.ix_(m, m)
            weights = g.S[ix].astype(float) - g.D[ix]
            for part, loss, full_loss, peers in phase_exchanges(weights, g.h[m], lc[m], retained[m], a.minMargin):
                audit.add("phase_block", core_names(m[part]),
                          f"swap phases together, margin {loss:.2f} without disputed or unplaced core chains, "
                          f"{full_loss:.2f} with all core chains", core_names(m[peers]))
        # Withholding negative evidence can *increase* a late margin.
        # Preserve the first audit, then test only the remaining placements.
        after = disputed_core()
        if len(rest) and np.any(after != excluded):
            audit_late(after)
        # Reuse the retained core. Remove only the direct link terms for
        # ambiguous pairs, preserving their Hi-C and allele contributions.
        if branched and len(rest):
            anchors = Hs.copy()
            anchors[after] = 0
            for u in rest.tolist():
                if not gx[u] or shared[u] or u not in assigned or names[u] in audit.reasons:
                    continue
                k, y = assigned[u]
                if k in hemi:
                    continue
                omit = {}
                for w in gx[u]:
                    pair = tuple(sorted((u, core[w])))
                    if not after[w] and not sh[w] and g.c[w] == k and pair in branched:
                        omit[w] = branched[pair]
                if not omit:
                    continue
                alternatives = [h for h in range(P) if h != y and (k, h) in gid and occ[k, h]]
                if not alternatives:
                    continue
                z = late_scores(u, anchors, omit)
                rival = max(alternatives, key=lambda h: z[k, h])
                loss = z[k, y] - z[k, rival]
                if loss < a.minMargin:
                    full = late_scores(u, anchors)
                    end, peer, other = min(omit.values())
                    audit.add("branched_phase", [names[u]],
                              f"phase margin against {gid[k, rival]} falls from {full[k, y]-full[k, rival]:.2f} "
                              f"to {loss:.2f} without branched links to retained core chains. "
                              f"Check {end} to {peer} or {other}", core_names(sorted(omit)))
        if a.phaseJoins:
            from phase_switch import switches
            retained = {names[u]: placements[names[u]] for u, (k, _) in assigned.items()
                        if not shared[u] and k not in hemi and names[u] not in audit.reasons}
            changes = list(switches(*a.phaseJoins, a.alleles, L, retained, a.minMargin))
            for change in changes:
                audit.add("phase_switch", [change.chain], change.detail)
            if a.phaseBreaks:
                from phase_breaks import write_breaks
                from phase_routes import save_routes
                write_breaks(a.phaseBreaks, a.phaseJoins, changes, a.out + ".phase_breaks.tsv")
                save_routes(a.phaseBreaks, a.out)
            # A suspect join cannot be the deciding anchor of a late placement.
            updated = disputed_core()
            if len(rest) and np.any(updated != after):
                audit_late(updated)
                after = updated
    # Missing contacts carry information under the fitted count model.
    # Report how much the phase of a late repeat depends on them. Removing
    # all zeros biases this comparison, so it cannot reject a placement.
    if a.repeat and a.ploidy > 1:
        with open(a.out + ".repeat_phase.tsv", "w") as out:
            print("#chain", "bp", "set", "group", "rival", "retained_margin", "observed_margin",
                  "observed_peers", "sensitive", sep="\t", file=out)
            if len(rest):
                anchors = Hs.copy()
                anchors[after] = 0
                for u in rest.tolist():
                    if not sat[u] or shared[u] or u not in assigned or names[u] in audit.reasons:
                        continue
                    k, y = assigned[u]
                    if k in hemi:
                        continue
                    observed = {w for w, count in ni[u] if count > 0} | set(gx[u])
                    kept = sorted(w for w in observed if not after[w] and g.c[w] == k)
                    observed_only = np.zeros_like(anchors)
                    observed_only[kept] = anchors[kept]
                    z = late_scores(u, observed_only)
                    alternatives = [h for h in range(P) if h != y and (k, h) in gid and occ[k, h]]
                    if not alternatives:
                        continue
                    rival = max(alternatives, key=lambda h: z[k, h])
                    loss = z[k, y]-z[k, rival]
                    full = late_scores(u, anchors)
                    retained = full[k, y]-max(full[k, h] for h in alternatives)
                    print(names[u], int(ln[u]), cid[k], gid[k, y], gid[k, rival], f"{retained:.2f}",
                          f"{loss:.2f}", len(kept), int(loss < a.minMargin), sep="\t", file=out)
    cases = audit.write(a.out)
    print(f"# {cases} review cases in {a.out}.review.tsv, index in {a.out}.queue.tsv, per-chain status in {a.out}.decisions.tsv")
    print(f"# assigned {sum(ln[u] for u in assigned) / 1e6:.1f} Mb of {ln.sum() / 1e6:.1f}; {time.time() - t0:.0f} s")


if __name__ == "__main__": main()
