# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""One short report per stage: the numbers to look at, alarms, and what to decide. Reports describe; they never decide."""
import math, collections, glob, gzip, json, os, re, statistics as st
from .stages import BY_ID, GUIDES

def rows(p, comment="#"):
    if not os.path.exists(p): return
    for l in open(p):
        if l.strip() and not l.startswith(comment): yield l.rstrip("\n").split("\t")
def Mb(x): return f"{x / 1e6:.1f} Mb"
def fai(p): return {r[0]: int(r[1]) for r in rows(p)}
def n50(v):
    v = sorted(v, reverse=True); t = sum(v) / 2; c = 0
    for x in v:
        c += x
        if c >= t: return x
    return 0

def r_inputs(w, c, s):
    L = fai(f"{w}/00_inputs/unitigs.fasta.fai"); out = [f"Unitigs: {len(L)}, {Mb(sum(L.values()))}, N50 {Mb(n50(L.values()))}", f"Chromosomes {c['chromosomes']}, ploidy {c['ploidy']}."]
    g = f"{w}/01_genes/summary.txt"
    if not os.path.exists(g): out.append("No compleasm on the unitigs (compleasm not set): later stages cannot count the genes each decision gains or loses.")
    else:
        z = [l.strip() for l in open(g) if re.match(r"^[SDFM]:", l)]
        P = int(c["ploidy"]); norm = "at ploidy 1, most genes are S here" if P < 2 else f"at ploidy {P} with distinct haplotypes, most genes are D here"
        out.append(f"compleasm on the unitigs (01_genes): {' '.join(z)}. This is what the assembly could hold: {norm}. "
                   "Stages 05, 07 and 10 lift these hits onto chains.")
    o, al = link_check_lines(w); return out + o, al
def unchecked_links(w):
    """a line for a work directory whose stage 01 ran before the graph links were compared with the sequence"""
    if os.path.exists(f"{w}/00_inputs/links.check.tsv") or not os.path.exists(f"{w}/00_inputs/unitigs.gfa"): return []
    return ["The overlaps of the graph links were never compared with the sequence here: stage 01 ran before that check (00_inputs/links.check.tsv is missing). A join on a false link deletes the end of a unitig. To check, without a reset: "
            "`python3 scripts/link_check.py 00_inputs/unitigs.gfa 00_inputs/unitigs.fasta links.by_hand.tsv`, paths from the repository and the work directory, some seconds. If a link fails and a chain joins on it, `reset 01_inputs` takes it out for good, and every later stage runs again."]
def link_check_lines(w):
    """Stage 01: (lines, alarms) on the overlaps of the graph links, compared with the sequence (00_inputs/links.check.tsv, link_check.py)"""
    f = "00_inputs/links.check.tsv"; R = list(rows(f"{w}/{f}")); C = collections.Counter(r[8] for r in R)
    if not R: return [], []
    bad = sorted((r for r in R if r[8] == "failed"), key=lambda r: -int(r[4])); n = len(bad); judged = C["exact"] + C["same"] + n
    out = [f"Graph links {len(R)} ({f}): the overlap is in the sequence for {C['exact'] + C['same']} ({C['exact']} letter for letter), too short or too repetitive to judge for {C['unjudged']}, not given for {C['none']}, not in the sequence for {n}."]
    if not n: return out, []
    if n > 0.02 * judged: return out, [f"{n} of {judged} graph links that could be judged name an overlap that the sequence does not have ({f}). One false link in thousands is usual, so the graph and the FASTA may not belong together, or the overlaps are not in bases: check the inputs. The stages read the graph without these links."]
    return out, [f"{n} graph link{'s name' if n > 1 else ' names'} an overlap that the sequence does not have, and {'are' if n > 1 else 'is'} left out of 00_inputs/unitigs.gfa ({f}): "
                 + "; ".join(f"{r[0]}{r[1]} to {r[2]}{r[3]}, {int(r[4]):,} bp, {100 * float(r[7]):.0f}% of the single-copy 31-mers in place" + (f", {100 * float(r[9]):.0f}% of it aligns, {100 * float(r[10]):.1f}% different" if len(r) > 10 and r[10] != "." else "") for r in bad[:10]) + ("; ..." if n > 10 else "") + ". A join there would have cut that much off one of the two as a copy of the other. Look at these ends again at D09 and D16: another link may be the true way on."]
def unitig_genes(w):
    """unitig -> Counter of compleasm statuses (Single, Duplicated, ...) from stage 01, or None without compleasm"""
    t = sorted(glob.glob(f"{w}/01_genes/*/full_table.tsv"))
    if not t: return None
    G = collections.defaultdict(collections.Counter)
    for r in rows(t[0]):
        if len(r) > 2 and r[1] != "Status": G[r[2]][r[1]] += 1
    return G
# An inbred diploid entered as ploidy 2 (soy123, 2026-12): the main depth peak is both copies together, so with hap_depth at half of it
# nearly every chain is shared and grouping cannot form two haplotypes per chromosome. Shares of long-unitig bp at 1.54 x hap_depth or
# above: 0-3.9% on four citrus builds (13Q010, 17Q015, 292, WatsonsChoice), 87% on soy123 at ploidy 2.
COLLAPSE_ALARM, COLLAPSE_CAUTION = 0.5, 0.2
SHARED_UNASSIGNED_MB, SHARED_UNASSIGNED_SHARE = 5, 0.2   # shared chains left with no chromosome at stage 07 (D14)
INB = 'SETTINGS, "What to enter for a polyploid or an inbred sample"'
def collapse_share(w, c, s):
    """(share, long cut-off): the share of long-unitig bp (10 kb windows of unitigs of at least min(1 Mb, N50)) whose primary depth is at
    least 1.54 x hap_depth. None at ploidy 1, without hap_depth, or before stage 03."""
    s = s if isinstance(s, dict) else {}
    if int(c.get("ploidy", 1)) < 2 or not s.get("hap_depth"): return None
    L = fai(f"{w}/00_inputs/unitigs.fasta.fai")
    if not L: return None
    long = min(1000000, n50(L.values())); h = float(s["hap_depth"])
    p = [float(r[2]) for r in rows(f"{w}/04_copynumber/class_depth.tsv") if L.get(r[0], 0) >= long]
    return (sum(x >= 1.54 * h for x in p) / len(p), long) if p else None
def homozygosity_alarms(w, c, s):
    """(lines, alarms) on how much of the genome is collapsed at the chosen hap_depth, at ploidy 2 and up (D01)"""
    r = collapse_share(w, c, s)
    if r is None: return [], []
    sh, long = r; P = int(c["ploidy"])
    t = f"{100 * sh:.0f}% of long-unitig sequence (unitigs of {Mb(long)} or more) is at 1.54 x hap_depth ({float(s['hap_depth']):g}x) or above"
    if sh > COLLAPSE_ALARM:
        what = ("group_method joint can still find the chromosomes, but not which heterozygous stretches lie on one haplotype (an inbred sample entered at ploidy 2: two halves of the "
                "Hi-C disagree on 20%)" if s.get("group_method") == "joint" else f"grouping cannot form {P} haplotype groups per chromosome (an inbred sample entered at ploidy 2: 87% "
                "here, 96% of seed bp shared, 4 groups instead of 40)")
        return [], [f"{t}: most of the genome is collapsed, so the haplotypes are largely identical, as in an inbred sample. At ploidy {P} nearly every chain "
                    f"will be shared, and {what}. Unless the main peak is truly {P} haplotypes collapsed by design, enter ploidy 1 with hap_depth at the main peak and "
                    f"collapsed false ({INB}; D01), and reset to 04_chains."]
    if sh > COLLAPSE_CAUTION:
        return [], [f"{t}: long runs of homozygosity, as in a partly inbred sample. Chains there will be shared, and ordering and arm phase lose the "
                    f"haplotype-specific evidence they need ({INB}). After stage 06, check how many grouping seeds are shared (the 06 report) before going on."]
    return [f"Collapsed at this hap_depth: {t} (an alarm above {100 * COLLAPSE_CAUTION:.0f}%)."], []
def raw_unitig_lines(w, h, hi, L, M, minLen=200000):
    """stage 03, settings.raw_depth_early: unitigs that hold two copies by raw reads, though corrected reads give less than 1.54 x the peak h"""
    D = {r[0]: float(r[2]) for r in rows(f"{w}/02_ont_map/raw.unitigs.tsv")}; one = [D[u] for u in D if L.get(u, 0) >= 1000000 and u in M and .85 * h < M[u][0] < 1.15 * h]
    if not one: return []
    b = st.median(one); two = sorted(((L[u], u) for u, d in D.items() if L.get(u, 0) >= minLen and u in M and M[u][0] < 1.54 * h and 1.54 * b <= d <= hi / h * b), reverse=True)
    return [f"Raw reads (02_ont_map/raw.unitigs.tsv): {b:.0f}x where long unitigs read one copy in corrected reads. At two copies by them, though under 1.54x in corrected reads, as satellite can be: {len(two)} unitigs of {minLen // 1000} kb or more, {Mb(sum(n for n, _ in two))}"
            + (": " + ", ".join(f"{u} ({Mb(n)}, raw {D[u]:.0f}x, corrected {M[u][0]:.0f}x)" for n, u in two[:8]) + (", ..." if len(two) > 8 else "") if two else "") + ". One copy of satellite reads 0.6 to 1.2 of this, so look at how the satellite unitigs lie before counting (D01)."]
def r_depth(w, c, s):
    L = fai(f"{w}/00_inputs/unitigs.fasta.fai")
    X = [(r[0], int(r[1]), float(r[2]), float(r[6])) for r in rows(f"{w}/04_copynumber/class_depth.tsv")]; C = [(u, p, k) for u, _, p, k in X]
    # one scale for all three histograms, from the data: the top bin (cap, and everything above) sits past 1.5 x the 99th percentile of
    # primary depth, at least 200x, in about 60 bins at most. A fixed 200x cap held 2x of a sample at 84x per haplotype in one bin.
    q = sorted(p for _, p, _c in C)[int(0.99 * (len(C) - 1))] if C else 0
    cap = max(200, 4 * math.ceil(1.5 * q / 4)); bw = 4 * max(1, math.ceil(cap / 240)); cap = bw * math.ceil(cap / bw)
    def hist(title, pairs):
        H = collections.Counter()
        for d, n in pairs: H[min(int(d // bw) * bw, cap)] += n
        t = sum(H.values()) or 1; o = [f"{title} ({Mb(t)}), percentage per {bw}x bin (the last bin holds {cap}x and above):", "```"]
        o += [f"{k:4d}x {100 * H[k] / t:5.1f}% {'#' * int(100 * H[k] / t)}" for k in sorted(H) if H[k] / t >= 0.002]
        return o + ["```"], max(H, key=H.get) if H else 0
    out = []
    o, _ = hist("Primary depth, all unitigs", [(p, 10000) for _, p, _c in C]); out += o
    long = min(1000000, n50(L.values())) if L else 1000000      # a genome whose unitigs never reach 1 Mb still needs a histogram of its long ones
    o, peak = hist(f"Primary depth, unitigs of {'1 Mb' if long == 1000000 else f'{long / 1e3:.0f} kb (their N50)'} or more", [(p, 10000) for u, p, _c in C if L.get(u, 0) >= long]); out += o
    o, _ = hist("Class depth, adding near-identical copies, all unitigs", [(k, 10000) for _, _p, k in C]); out += o
    # Everything below uses the main peak in long unitigs, and only describes. The peak is a candidate for hap_depth, not a decision.
    h = peak + bw // 2 if peak else 0
    by = collections.defaultdict(list)
    for u, p, k in C: by[u].append((p, k))
    M = {u: (st.median(x[0] for x in v), st.median(x[1] for x in v)) for u, v in by.items()}
    deg = collections.Counter(); ov = collections.Counter()   # ov: the longest graph overlap at each unitig end
    if os.path.exists(f"{w}/00_inputs/unitigs.gfa"):
        for l in open(f"{w}/00_inputs/unitigs.gfa"):
            if l[0] == "L":
                x = l.rstrip("\n").split("\t"); deg[(x[1], x[2])] += 1; m = re.match(r"\d+", x[5]) if len(x) > 5 else None
                for e in ((x[1], x[2]), (x[3], "-" if x[4] == "+" else "+")): ov[e] = max(ov[e], int(m.group()) if m else 0)
    core = collections.defaultdict(list)                       # windows clear of the overlaps, where a neighbour takes a share of the reads
    for u, x, p, k in X:
        if x >= ov[(u, "-")] and x + 10000 <= L.get(u, 0) - ov[(u, "+")]: core[u].append((p, k))
    if h:
        twin = sum(L[u] for u, (p, k) in M.items() if p < 0.64 * h and 0.64 * h <= k < 1.54 * h)
        low = sum(L[u] for u, (p, k) in M.items() if k < 0.64 * h)
        P = max(int(c["ploidy"]), 2); hi = (P + 0.68) * h; span = "About 2x" if P == 2 else f"From 2x to {P}x"
        two = sorted(((L[u], u, p) for u, (p, k) in M.items() if 1.54 * h <= p <= hi and k <= hi), reverse=True)
        out += [f"Taking {h}x as a candidate haplotype depth (main bin in long unitigs; check it):",
                f"- Below 0.64x alone but 1x as a class, one haplotype represented more than once: {Mb(twin)}.",
                f"- Below 0.64x even as a class, truly low depth: {Mb(low)}.",
                f"- {span} in both primary and class depth, candidates for collapse: {len(two)} unitigs, {Mb(sum(x[0] for x in two))}, of which graph degree at least 2 at both ends: {Mb(sum(x[0] for x in two if deg[(x[1], '+')] >= 2 and deg[(x[1], '-')] >= 2))}."]
        # Genes tell collapse from repeat. With distinct haplotypes a gene is Duplicated on the unitigs, so Single genes on a 2x unitig mean
        # one copy stands for both haplotypes; a tandem repeat at the same depth carries none (14Q046: 13 Single on utg000215l, 0 on utg000245l).
        G = unitig_genes(w)
        if G is not None and two:
            sg = [x for x in two if G[x[1]]["Single"]]
            out.append(f"  compleasm genes on these unitigs (01_genes): Single {sum(G[u]['Single'] for _, u, _p in two)}, Duplicated {sum(G[u]['Duplicated'] for _, u, _p in two)}; "
                       f"unitigs with a Single gene {len(sg)}, {Mb(sum(x[0] for x in sg))}. Single genes at 2x are collapsed genic sequence; 2x with no genes may be a repeat. "
                       "Read them with depth and degree: sequence missing from one haplotype also carries Single genes, at 1x.")
        gn = (lambda u: f", genes Single {G[u]['Single']}, Duplicated {G[u]['Duplicated']}") if G is not None else (lambda u: "")
        out += [f"  - {u} {Mb(n)} at {p:.0f}x, degree {deg[(u, '+')]},{deg[(u, '-')]}{gn(u)}" for n, u, p in two[:8]]
        # reads in a long overlap are split over the unitigs that share it, so a short 2x unitig can have a median near 1x
        known = {u for _, u, _p in two}; CM = {u: (st.median(x[0] for x in v), st.median(x[1] for x in v), len(v)) for u, v in core.items() if len(v) >= 2 and u not in known and max(ov[(u, "-")], ov[(u, "+")])}
        hid = sorted(((L[u], u, *CM[u]) for u in CM if 1.54 * h <= CM[u][0] <= hi and CM[u][1] <= hi), reverse=True)
        if hid:
            out.append(f"- {span} only outside the graph overlaps, where the reads are not split with a neighbour; the median of the whole unitig hides it: {len(hid)} more unitigs, {Mb(sum(x[0] for x in hid))}. Candidates as well:")
            out += [f"  - {u} {Mb(n)} at {M[u][0]:.0f}x, {p:.0f}x in the {10 * nw} kb outside the overlaps, degree {deg[(u, '+')]},{deg[(u, '-')]}{gn(u)}" for n, u, p, _k, nw in hid[:8]]
        out += raw_unitig_lines(w, h, hi, L, M)
    if h and int(c["ploidy"]) >= 2:
        out.append(f"If the sample is inbred, the main peak may be all {c['ploidy']} copies together, with no 1x sequence in long unitigs: enter ploidy 1 then ({INB}). "
                   "Once hap_depth is set, the 04 report says how much of the genome sits at twice it or more.")
    o2, a2 = homozygosity_alarms(w, c, s); out += o2
    out.append(f"Set hap_depth, repeat_depth (about {max(4.4, max(int(c['ploidy']), 2) + 1.4):.1f} x hap_depth: above anything {c['ploidy']} haplotypes can share) and collapsed. See D01.")
    return out, a2
def kept_joins(w):
    """`keep` rows of edits/join_breaks.txt (D03), as {both ends}: joins that stage 04's rule would break"""
    f = f"{w}/edits/join_breaks.txt"
    return [frozenset(l.split()[1:3]) for l in open(f) if l.split()[:1] and l.split()[0].lower() == "keep"] if os.path.exists(f) else []
def ruled_join(r): return frozenset((r[2], r[3][:-1] + ("-" if r[3][-1] == "+" else "+")))   # a row of joins.verify.tsv or joins.phase.tsv, as breaks.txt names it
def join_phase_lines(w):
    """Stage 04: does each join keep to one haplotype (07_chains2/joins.phase.tsv, from ploidy 2)?"""
    R = list(rows(f"{w}/07_chains2/joins.phase.tsv"))
    if not R: return []
    K = collections.Counter(r[5] for r in R); op = K["unphased"] + K["weak"] + K["no_allele"]
    out = [f"Haplotype across joins (07_chains2/joins.phase.tsv): {K['phased']} phased by their overlap, {K['reads_keep']} by reads; {op} open "
           f"({K['unphased']} unphased, {K['weak']} weak, {K['no_allele']} with no allele to compare), which stage 05 tests by a trial grouping for D04."]
    if K["reads_switch"]:
        keep = kept_joins(w); held = [r for r in R if r[5] == "reads_switch" and ruled_join(r) in keep]
        out.append(f"Joins where reads change haplotype, broken by rule (D03): {K['reads_switch'] - len(held)}." + (f" Kept by edits/join_breaks.txt: {', '.join(f'{r[0]} at {int(r[1]):,}' for r in held)}." if held else "") + " A `keep` row there holds one that the evidence does not bear out.")
        out += [f"- {r[0]} at {int(r[1]):,}: {r[2]} to {r[3]}, reads keep {r[13]}, switch {r[14]}, overlap {int(r[4]):,}" + (f"; mostly the same reads as at {r[15].replace(',', ' and ')}, so one finding, not two" if len(r) > 15 and r[15] != "." else "") for r in R if r[5] == "reads_switch"]
    return out

def dropped_allele_line(w):
    """Stage 04: joins with no kept allele, compared with the dropped unitigs instead (the dropped_ columns of joins.phase.tsv)"""
    R = [r for r in rows(f"{w}/07_chains2/joins.phase.tsv") if len(r) > 20 and r[5] == "no_allele"]; K = collections.Counter(r[16] for r in R if r[16] != ".")
    if not K: return []
    bad = [r for r in R if r[16] == "reads_switch"]
    return [f"Of the {len(R)} with no allele, a unitig dropped as redundant covers {sum(K.values())}: " + ", ".join(f"{n} {k}" for k, n in K.most_common()) + " against it (dropped_ columns; no verdict rests on them). It can be the other haplotype, or a copy of this one."
            ] + [f"- {r[0]} at {int(r[1]):,}: {r[2]} to {r[3]}, reads change haplotype against dropped {r[18]}: keep {r[19]}, switch {r[20]}. Not broken: look at it (D03)" for r in bad]
def join_rdna_lines(w):
    """Stage 04: joins inside ribosomal DNA that the graph does not have (07_chains2/joins.rdna.tsv). Returns lines and alarms."""
    f = "07_chains2/joins.rdna.tsv"; R = list(rows(f"{w}/{f}")); own = [r for r in R if r[4] == "own"]; bad = [r for r in own if int(r[9]) < 3]; ok = [r for r in own if r not in bad]
    say = lambda v: ", ".join(f"{r[0]} at {int(r[1]):,} ({r[2]} to {r[3]}, gene copies {r[5]} and {r[6]}, reads {r[8]}, at MAPQ>=20 {r[9]})" for r in v)
    if not R: return [], []
    out = [f"Joins inside ribosomal DNA ({f}): {len(R)}, {len(own)} of them not in the graph." + (f" With unique reads across: {say(ok)}." if ok else "")]
    return out, [f"{len(bad)} join{'s' if len(bad) > 1 else ''} inside ribosomal DNA that the graph does not have and no unique read supports ({f}): {say(bad)}. Stage 04 made it from an alignment, which fits any copy of the array on any "
                 f"chromosome with one, so the two sides may be two chromosomes. Unless something else joins them, break it at D03 (edits/join_breaks.txt). {RDNA_SEES}."] if bad else []
def own_joins(w, V, J):
    """D04: joins of 08_final_chains that the graph does not have and under 3 unique reads cross, against Hi-C. V: rows of chain_breaks.tsv; J: joins.verify.tsv by its two unitigs.
    A tenth of under 10 pairs is less than one pair, so there no crossing says nothing. Returns lines and alarms."""
    F = list(rows(f"{w}/08_final_chains/chains.joins.tsv")) or list({id(r): r for r in J.values()}.values()); T = {(r[3], r[4]): r for r in V}
    if any(len(J.get((r[2], r[3]), ())) == 9 for r in F):
        return ["Joins that only stage 04 made: NOT TESTED. 07_chains2/joins.verify.tsv has no graph_link column: older code wrote it. Run scripts/verify_joins.py again as stages/04_chains.sh does (with --links and --inferred), then `agentssembler reset WORK 05_hic_chains` and run it; the Hi-C mapping is kept."], []
    O = [(r, J[r[2], r[3]]) for r in F if (r[2], r[3]) in J and J[r[2], r[3]][9] == "no" and int(J[r[2], r[3]][6]) < 3]; low, cross, un = [], [], []
    for r, j in O:
        h = T.get((r[2], r[3])); line = f"- {r[0]} at {int(r[1]):,}: {r[2]} to {r[3]}, reads {j[5]}, at MAPQ>=20 {j[6]}, overlap {int(j[4]):,}"
        if not h: un.append(line + "; a side is too short"); continue
        line += f"; partner_cos {h[7]}, partner_excess {h[10] if len(h) > 10 else '.'}, trans {h[8]}/{h[9]}, pairs across {h[5]} for {h[6]} usual"
        if min(int(h[8]), int(h[9])) < 200: un.append(line + f"; too little Hi-C on a side ({h[8]} and {h[9]} trans pairs, 200 needed)")
        elif float(h[6]) < 10: un.append(line + f"; too little Hi-C along the chain ({h[6]} pairs usual, 10 needed)")
        elif int(h[5]) < 0.1 * float(h[6]): low.append((h, line))
        else: cross.append(line)
    cut = lambda v: v[:20] + ([f"- ... and {len(v) - 20} more"] if len(v) > 20 else [])
    out = [f"Joins that only stage 04 made, not the graph, with under 3 reads at MAPQ>=20: {len(O)} of {len(F)} joins. By Hi-C: not crossed {len(low)} (under a tenth of the chain's usual pairs), crossed {len(cross)}, not tested {len(un)}."] + cut([x for _, x in low])
    if cross: out += ["Crossed:"] + cut(cross)
    if un: out += ["Not tested, so nothing here speaks for them but stage 04's alignment (D04):"] + cut(un)
    if not low: return out, []
    return out, [f"{len(low)} join{'s' if len(low) > 1 else ''} that only stage 04 made, and that neither unique reads nor Hi-C cross: " + ", ".join(f"{h[1]} at {int(h[2]):,} (partner_excess {h[10] if len(h) > 10 else '.'})" for h, _ in low[:12]) + (" ..." if len(low) > 12 else "")
                 + ". Suspects, not proven: where nothing maps uniquely, true joins lack both too. partner_cos can stay high at two chromosomes. partner_excess is near 0 there, but also at some good joins with weak Hi-C; well above 0 means one chromosome: a change of haplotype, or a true join. Look at each (D04)."]
def route_lines(w):
    """Stage 05: joins that passed a longer overlap by (10_groups/join_routes.d04.tsv). Returns lines and alarms."""
    f = "10_groups/join_routes.d04.tsv"; R = list(rows(f"{w}/{f}"))
    if not R: return [], []
    J = {}
    for r in R: J.setdefault((r[0], int(r[1])), []).append(r)
    K = collections.Counter(r[-1] for r in R); order = ["leaves", "even", "few", "stays"]
    one = lambda r: f"{r[9]}{r[10]} by dropped {r[8]} (overlap {int(r[7]):,}; Hi-C there {r[13]}, along the chain {r[12]}: {r[14]})"
    show = sorted((v for v in J.values() if any(r[-1] != "stays" for r in v)), key=lambda v: (min(order.index(r[-1]) for r in v), -max(int(r[7]) / max(int(r[4]), 1) for r in v)))
    out = [f"Joins whose unitig overlaps a dropped unitig further, one that leads to another chain ({f}): {len(J)}; Hi-C " + ", ".join(f"{K[k]} {k}" for k in order if K[k]) + ". Many are ordinary: at the edge of shared sequence one of two real ways was dropped. Longest against the join's own overlap first:"]
    for v in show[:10]: out.append(f"- {v[0][0]} at {int(v[0][1]):,}: {v[0][2]} to {v[0][3]} by {int(v[0][4]):,} bp, but {v[0][5]} unitig to " + "; ".join(one(r) for r in v[:3]))
    if len(show) > 10: out.append(f"- ... and {len(show) - 10} more in the table")
    bad = [v for v in show if any(r[-1] == "leaves" for r in v)]
    return out, [f"{len(bad)} join{'s' if len(bad) > 1 else ''} where Hi-C follows the dropped way, not the chain ({f}, call leaves): " + ", ".join(f"{v[0][0]} at {int(v[0][1]):,}" for v in bad[:12]) + (" ..." if len(bad) > 12 else "")
                 + ". The chain most likely changes haplotype there. Check them (D04, \"a way passed by\") and break them in edits/chain_breaks.txt."] if bad else []

def skip_lines(w):
    """Stage 05: joins on a short overlap that skip sequence a dropped unitig holds (10_groups/join_skips.d04.tsv). Returns lines and alarms."""
    f = "10_groups/join_skips.d04"; R = list(rows(f"{w}/{f}.tsv"))
    if not R: return [], []
    K = collections.Counter(r[-1] for r in R); one = lambda r: f"{r[0]} at {int(r[1]):,}: {r[2]} to {r[3]} on {int(r[4]):,} bp, but dropped {r[5]} links them by {int(r[6]):,} and has {int(r[7]):+,} bp; reads with the chain's length {r[8]}, with the other {r[9]}"
    bad = sorted((r for r in R if r[-1] == "dropped"), key=lambda r: (int(r[8]) / int(r[9]), -int(r[9]))); rest = [r for r in R if r[-1] == "both"]
    out = [f"Joins whose two unitigs a dropped unitig also links, with longer overlaps and another length ({f}.tsv): {len(R)}; the reads have the dropped length at {K['dropped']}, the chain's at {K['built']}, both at {K['both']}, too few at {K['few']}."]
    out += [f"- {one(r)}" for r in (bad + rest)[:10]] + ([f"- ... and {len(bad + rest) - 10} more in the table"] if len(bad + rest) > 10 else [])
    return out, [f"{len(bad)} join{'s' if len(bad) > 1 else ''} on an overlap that the reads speak against: " + "; ".join(one(r) for r in bad[:5]) + (" ..." if len(bad) > 5 else "")
                 + f". Such an overlap can be two copies of a repeat, and what lies between them is then missing. Breaks for all of them: {f}.txt; add those you accept to edits/chain_breaks.txt, and check after stage 06 that the unitig is back (D04, \"a join that skips sequence\")."] if bad else []

def phase_trial_lines(w):
    """Stage 05: joins that change haplotype by the trial grouping (10_groups/phase_breaks.d04.tsv). Returns lines and alarms."""
    f = "10_groups/phase_breaks.d04"; P = list(rows(f"{w}/{f}.tsv"))
    if not P: return [], []
    K = collections.Counter(r[-1] for r in P)
    out = [f"Joins tested for a change of haplotype by a trial grouping ({f}.tsv): {len(P)}. " + ", ".join(f"{n} {k}" for k, n in K.most_common()) + ". Only `break` is a proposal; `lean` is worth a look."]
    for r in sorted((r for r in P if r[-1] in ("break", "lean")), key=lambda r: (r[-1], -min(int(r[8]), int(r[9])))):
        out.append(f"- {r[-1]}: {r[0]} at {int(r[1]):,}: overlap {r[5]}, reads keep/switch {r[6]}/{r[7]}; sides {int(r[8]):,} and {int(r[9]):,} bp in trial groups {r[10]} and {r[11]}, Hi-C to them {r[14]} and {r[15]}")
    n = K["break"]
    if not n: return out, []
    return out, [f"{n} join{'s look' if n > 1 else ' looks'} like a change of haplotype inside a chain ({f}.txt, listed above). Grouping puts a whole chain on one haplotype, so one side of each would be on the wrong one. "
                 "Check them (D04, \"joins that change haplotype\"), then add the lines you accept to edits/chain_breaks.txt. Now they cost nothing; at D06 they cost a `reset 06_evidence --remap`."]

def r_chains(w, c, s):
    out = unchecked_links(w); al = []
    o2, a2 = homozygosity_alarms(w, c, s); out += o2; al += a2
    for d in ("06_chains", "07_chains2", "08_final_chains"):
        L = fai(f"{w}/{d}/chains.fasta.fai")
        if L: out.append(f"{d}: {len(L)} chains, {Mb(sum(L.values()))}, N50 {Mb(n50(L.values()))}")
    a, b = (sum(fai(f"{w}/{d}/chains.fasta.fai").values()) for d in ("07_chains2", "08_final_chains"))
    if a and b and abs(a - b) > 0.05 * max(a, b): al.append(f"07_chains2 ({Mb(a)}) and 08_final_chains ({Mb(b)}) should hold nearly the same sequence: join verification may have run on incomplete chains.")
    V = list(rows(f"{w}/07_chains2/joins.verify.tsv")); low = [r for r in V if int(r[5]) < 10]; br = [r for r in V if int(r[5]) < 3]; keep = kept_joins(w); nk = sum(ruled_join(r) in keep for r in br)
    out.append(f"Joins {len(V)}; under 3 reads {len(br)} (broken by rule{f', but for {nk} kept by edits/join_breaks.txt' if nk else ''}); under 10 reads {len(low)} (review in joins.verify.tsv).")
    idle = [k for k in keep if k not in {ruled_join(r) for r in br} | {ruled_join(r) for r in rows(f"{w}/07_chains2/joins.phase.tsv") if r[5] == "reads_switch"}]
    if idle: al.append(f"{len(idle)} `keep` row{'s' if len(idle) != 1 else ''} in edits/join_breaks.txt name{'' if len(idle) != 1 else 's'} no join that the rule breaks, and {'do' if len(idle) != 1 else 'does'} nothing: " + "; ".join(" ".join(sorted(k)) for k in idle) + ". Write the two ends as in a break: the second name's sign is turned from the `right` column (D03).")
    out += join_phase_lines(w) + dropped_allele_line(w); o2, a2 = join_rdna_lines(w); out += o2; al += a2
    if os.path.exists(f"{w}/07_chains2/restored_arms.tsv"): out.append(f"Restored arms: {sum(1 for _ in rows(f'{w}/07_chains2/restored_arms.tsv'))}.")
    pin = s.get("length_scale") if isinstance(s, dict) else None; f = f"{w}/state/length_scale.json"
    if pin not in (None, "auto"): out.append(f"Length scale {float(pin):g}, set in config.yaml. Seeds for grouping are chains of {Mb(1e6 * float(pin))} or more.")
    elif os.path.exists(f):
        d = json.load(open(f)); k = d["scale"]
        out.append(f"Length scale {k:g}: mean chromosome {Mb(d['mean_chromosome'])} ({Mb(d['chain_bp'])} of chains over {c['chromosomes']} x {c['ploidy']}) against 36 Mb for citrus, chain N50 {Mb(d['chain_n50'])}; set by {d['limited_by']}. "
                   f"It multiplies the chromosome-scale windows: seeds for grouping are chains of {1000 * k:.0f} kb or more, chimera tests look {500 * k:.0f} kb each side of a junction, contact maps use {250 * k:.0f} kb bins (SETTINGS, `length_scale`).")
        if d["limited_by"] == "chain N50": al.append(f"The length scale is held down by a chain N50 of {Mb(d['chain_n50'])}: chains are short for chromosomes of {Mb(d['mean_chromosome'])}, so expect many chains per group and a slow ordering.")
        if k > 1.5 or k < 0.67: al.append(f"Length scale {k:g} is outside anything run so far (citrus, 0.97 to 1.03). The scaled windows are untested: read the chimera table and the seed count with that in mind.")
    return out, al
def hub_share_check(share, chk, name, part=""):
    """alarm lines for hub_cores rows that need no break (share) or whose arm is unclear (check)"""
    f = f"10_groups/hub_cores{part}.tsv"; al = []
    lst = lambda v: ", ".join(dict.fromkeys(map(name, v[:15]))) + (" ..." if len(v) > 15 else "")
    if share: al.append(f"{len(share)} hubs need no break ({f}, breakable share): {lst(share)}. The 2x core's low-MAPQ arms are the ends that the neighbouring unitigs of both "
                        "haplotypes overlap in the graph, so the whole chain is the hub: mark it shared at D14.")
    if chk: al.append(f"{len(chk)} hubs have an unclear arm ({f}, breakable check): {lst(chk)}. Low-MAPQ reads, without two graph overlaps that reach the core: the arm is one haplotype's "
                      "duplicate, or the hub's own end. Look at the graph links at that end before breaking or sharing.")
    return al
def r_hic(w, c, s):
    p = f"{w}/10_groups/chain_breaks.tsv"; V = list(rows(p)); inv = lambda x: x[:-1] + ("-" if x[-1] == "+" else "+")
    J = {}
    for r in rows(f"{w}/07_chains2/joins.verify.tsv"): J[(r[2], r[3])] = r; J[(inv(r[3]), inv(r[2]))] = r
    def cand(r):
        j = J.get((r[3], r[4]));
        if not j: return None
        return f"- {r[1]} at {int(r[2]):,}: partner_cos {r[7]}" + (f", partner_excess {r[10]}" if len(r) > 10 else "") + f", trans {r[8]}/{r[9]}, cross_ratio {r[0]}; reads {j[5]}, at MAPQ>=20 {j[6]}, overlap {int(j[4]):,}"
    both = [x for r in V if min(int(r[8]), int(r[9])) >= 200 and float(r[7]) < 0.8 and J.get((r[3], r[4])) and int(J[(r[3], r[4])][6]) < 10 for x in [cand(r)]]
    hic = [x for r in V if min(int(r[8]), int(r[9])) >= 200 and float(r[7]) < 0.6 for x in [cand(r)] if x]
    out = [f"Candidate positions in {p}: {len(V)}. A break needs two signals: different Hi-C partners each side and weak reads across the join."]
    out += [f"Both signals (trans >= 200 on both sides, partner_cos < 0.8, under 10 reads at MAPQ>=20): {len(both)}."] + both
    out += [f"Different partners alone (partner_cos < 0.6, enough trans), usually overruled by reads: {len(hic)}."] + hic
    o, al = own_joins(w, V, J); out += o
    out.append("This table only lists. Weak reads with little Hi-C on one side are mostly near-identical sequence, not chimeras.")
    H = list(rows(f"{w}/10_groups/hub_cores.d04.tsv")); yes = [r for r in H if r[-1] == "yes"]
    if yes: al.append(f"{len(yes)} breakable collapsed hubs (10_groups/hub_cores.d04.tsv): " + ", ".join(f"{r[0]} at {r[10]}/{r[11]}" + (f" ({r[12]})" if "inside" in r[12] else "") for r in yes[:12]) + (" ..." if len(yes) > 12 else "")
                      + ". A 2x core of unique reads inside a chain whose arms read 1x. Breaking now, with the chimera breaks, saves a `reset 06_evidence --remap` at D06. "
                      "Positions are on 08_final_chains, the chains D04 breaks; 07_chains2/depth.windows.tsv holds the depth on stage 04's chains, before D03's breaks, so "
                      "check each edge there by the unitig at the break (08_final_chains/chains.agp), then mark the core shared at D14. "
                      "An edge of kind inside falls inside a unitig: write it with the word inside as the third field (`chain position inside`), "
                      "and stage 06 cuts that unitig into pieces there (12_broken/unitig_cuts.tsv) and joins each arm back to its core across the cut.")
    out += break_hole_lines(w, ".d04"); al += hub_edge_alarms(w, ".d04") + hub_share_check([r for r in H if r[-1] == "share"], [r for r in H if r[-1] == "check"], lambda r: r[0], ".d04")
    no = sum(r[-1] == "no" for r in H)
    if no: out.append(f"Hub cores not breakable here: {no} (the freed piece would read 2x in under 75% of its windows, even cut inside unitigs); stage 06 lists them again for D06 and D14.")
    out += one_base_line(w)
    rs = f"{w}/09_hic_map/rescue_signal.txt"
    if os.path.exists(rs):
        L_ = open(rs).read().splitlines(); out += ["Hi-C allele rescue signal (09_hic_map/rescue_signal.txt, D04):"] + [x for x in L_ if not x.startswith("ALARM")]
        on = isinstance(s, dict) and s.get("hic_allele_rescue")
        if c and int(c["ploidy"]) > 2:
            out.append(f"The rescue is for diploids only, so it stays off at ploidy {c['ploidy']} (D04); these chains are for D16 and D13.")
        else: al += [x[len("ALARM: "):] + f" The setting is now {'on' if on else 'off'}." for x in L_ if x.startswith("ALARM")]
    o, l = phase_trial_lines(w); out += o; al += l
    o, l = route_lines(w); out += o; al += l
    o, l = skip_lines(w); out += o; al += l
    return out, al
def shared_seed_alarms(w, c, mw, s=None):
    """(lines, alarms) on grouping's seeds before stage 07: chains of at least the seed length above min_within, and how many are shared
    candidates (10_groups/shared.candidates.txt, or edits/shared.txt). Haplotype-first grouping seeds only on the others, so fewer of them than
    chromosomes x ploidy cannot make the groups (soy123 at ploidy 2: 12 of 295 seeds of 1 Mb or more not shared, 96% of seed bp shared,
    4 groups formed of 40; four citrus builds: 0-4% shared, 3.5 to 6.7 times the groups)."""
    f = f"{w}/state/length_scale.json"; seed = 1e6 * (json.load(open(f))["scale"] if os.path.exists(f) else 1)
    S = [(r[0], int(r[1])) for r in rows(f"{w}/10_groups/chain_stats.tsv") if int(r[1]) >= seed and (mw is None or float(r[2]) >= mw)]
    sf = f"{w}/edits/shared.txt" if any(True for _ in rows(f"{w}/edits/shared.txt")) else f"{w}/10_groups/shared.candidates.txt"
    if not S or not os.path.exists(sf): return [], []
    sh = {r[0] for r in rows(sf)}; P = int(c["ploidy"]); target = int(c["chromosomes"]) * P
    ns = [n for x, n in S if x not in sh]; frac = 1 - sum(ns) / sum(n for _, n in S)
    t = (f"Grouping seeds (chains of {Mb(seed)} or more above min_within): {len(S)}, {Mb(sum(n for _, n in S))}; shared candidates {len(S) - len(ns)} "
         f"({100 * frac:.0f}% of seed bp); haplotype-specific {len(ns)}, for {target} haplotype groups ({c['chromosomes']} x {P})")
    if frac > 0.5 or len(ns) < target:
        what = ("With group_method joint the chromosomes can still be found, but the phase between heterozygous stretches is not to be trusted" if s and s.get("group_method") == "joint"
                else "Haplotype-first grouping seeds on haplotype-specific chains only, so it cannot form the groups")
        return [], [f"{t}. {what}: the haplotypes are largely "
                    f"identical, as in an inbred sample. Unless that is wrong, enter ploidy 1 with hap_depth at the main depth peak and collapsed false "
                    f"({INB}; D01) and reset to 04_chains, before grouping."]
    return [t + "."], []
def r_evidence(w, c, s):
    L = fai(f"{w}/12_broken/chains.fasta.fai"); K = collections.Counter(r[6] for r in rows(f"{w}/11_ont_chains/chain_class.tsv")); B = collections.Counter()
    for r in rows(f"{w}/11_ont_chains/chain_class.tsv"): B[r[6]] += int(r[1])
    T = sum(1 for r in rows(f"{w}/16_validate/telomeres.chains.tsv") if "T" in r[4])
    out = [f"Chains: {len(L)}, {Mb(sum(L.values()))}, N50 {Mb(n50(L.values()))}", "Depth class: " + ", ".join(f"{k} {K[k]} ({Mb(B[k])})" for k in K)] + core_class_lines(w, s, ploidy=c["ploidy"]) + [f"Chains with a telomere call: {T}."]; al = []
    pin = s.get("min_within") if isinstance(s, dict) else None; f = f"{w}/state/hic_density.json"; mw = None
    if pin not in (None, "auto"): mw = float(pin); out.append(f"min_within {mw:g} pairs/Mb, set in config.yaml or by a decision.")
    elif os.path.exists(f):
        d = json.load(open(f)); mw = d["min_within"]
        if "hic_density" in d:
            out.append(f"Hi-C density H = {d['hic_density']:.0f} pairs/Mb within a chain (length-weighted median of the {d['chains_used']} chains of {d['seed_len'] / 1e3:.0f} kb or more). min_within = {d['share']} x H = {mw:g}: a chain below it carries no placement information (SETTINGS, `min_within`).")
            if d["hic_density"] < 2350: al.append(f"Hi-C density {d['hic_density']:.0f} pairs/Mb is under half the lowest run so far (4,700). Few pairs place anything: expect weak grouping and much left unplaced, and read merge scores with that in mind (D05).")
        else: out.append(f"min_within {mw:g} pairs/Mb: {d['source']}.")
    if mw is not None:
        lo = [(int(r[1]), r[0]) for r in rows(f"{w}/10_groups/chain_stats.tsv") if float(r[2]) < mw]
        out.append(f"Chains below min_within: {len(lo)}, {Mb(sum(n for n, _ in lo))}; of 1 Mb or more: {sum(n >= 1e6 for n, _ in lo)}. Mostly satellite arrays: they do not seed grouping, and are ordered after the rest.")
    if int(c.get("ploidy", 1)) >= 2:
        o2, a2 = shared_seed_alarms(w, c, mw, s); out += o2; al += a2
    U = list(rows(f"{w}/10_groups/unlinked_overlaps.tsv")); one = [r for r in U if r[9] == "one_haplotype"]
    if U: out.append(f"Chain ends that are the same sequence with no graph link between them (10_groups/unlinked_overlaps.tsv): {len(U)} pairs. For {sum(r[9] == 'both' for r in U)} both haplotypes hold the stretch, so the overlap does not say which chain follows which. "
                     + (f"Only one haplotype holds it for {len(one)}, so those two are neighbours or one is spare: " + ", ".join(f"{r[0]} {r[1]} {int(r[2]) / 1e3:.0f} kb" for r in one[:8]) + (", ..." if len(one) > 8 else "") + ". " if one else "") + "Look a pair up before joining or parting it (D06, D10); stage 09 lists those the order makes neighbours.")
    CL = [r for r in rows(f"{w}/10_groups/alleles.clipped.tsv")]
    if CL: out.append(f"Alignments between chains that the allele table leaves out because they end in a trimmed overlap: {len(CL)} (10_groups/alleles.clipped.tsv). Grouping does not see them; the check for a chain held twice in one group does (group_copies.tsv).")
    out += unitig_cut_lines(w); al += new_hub_alarms(w) + hub_edge_alarms(w) + break_hole_lines(w)
    return out, al
FORK_MISS = dict(no_fork="no end overlaps chains of both haplotypes", other_chrom="an overlap, reads or a unitig cut lead to another chromosome", repeat="mostly repeat, so its copies are to be counted with raw reads", lean="in no group, and Hi-C does not lean to the same chromosome", open_end="in no group, and one end has no link",
                 groups="the chromosome has not two groups", edit="named in your edits, or its chromosome has a group whose whole order they set")   # place_cores.py, column fork
def core_class_lines(w, s, grouped=False, ploidy=2):
    """chains that read two copies between their graph overlaps, though the median of all their windows says one (chain_class.py --coreOut): stage 06
    lists them, stage 07 says where grouping put them. The class does not follow the core: it helped most builds and harmed three (D14)"""
    C = list(rows(f"{w}/10_groups/shared.core.tsv")); H = collections.defaultdict(set)
    if not C: return []
    for r in rows(f"{w}/10_groups/hub_cores.tsv"): H[r[0]].add(r[-1])
    def say(v, n=12):
        return ", ".join(f"{r[0]} ({int(r[1]) / 1e3:.0f} kb, core {r[3]} kb at {float(r[4]):.0f}x" + (f" in {r[5]} window{'s' if r[5] != '1' else ''}" if int(r[5]) < 3 else "")
                         + (f", {r[6]} kb of it under 2x" if int(r[6]) >= 50 else "") + (", hub table: " + "/".join(sorted(H[r[0]])) if H[r[0]] - {"share"} else "") + ")" for r in v[:n]) + (", ..." if len(v) > n else "")
    t = f"{len(C)} chains, {Mb(sum(int(r[1]) for r in C))}"
    if not grouped:
        from .cli import PLACE_CORES, DEFAULTS
        pc = PLACE_CORES.get(str(s.get("place_cores", DEFAULTS["place_cores"])).lower(), "off")
        return [f"Two copies by the core alone (10_groups/shared.core.tsv): {t}. Their ends read near 1x because neighbours overlap them; between the overlaps they read 2x: {say(C)}. "
                + ("Classed specific, and no shared candidates: grouping puts each on one haplotype or none. " + ({"all": "Stage 07 then makes those in no group shared, where graph links or Hi-C name the chromosome, and those where the graph forks to both haplotypes (place_cores); D14 decides the rest.", "forks": "Stage 07 then shares those where the graph forks to both haplotypes (place_cores), and D14 decides the rest, with ready rows."}[pc] if pc != "off" and int(ploidy) == 2 else "D14 decides" + (", with ready rows from stage 07." if int(ploidy) == 2 else ".")) if str(s.get("collapsed", "false")).lower() == "true" else "Not used, since collapsed is false: each goes on one haplotype at most (D01).")]
    of = {r[0]: r[2] for r in rows(f"{w}/10_groups/groups.tsv")}; S = {r[0] for r in rows(f"{w}/10_groups/groups.shared.tsv")}
    un = [r for r in C if of.get(r[0], "unassigned") == "unassigned"]; one = [r for r in C if r not in un and r[0] not in S and of[r[0]] != "shared"]
    P = {r[0]: r for r in rows(f"{w}/10_groups/groups.cores.tsv") if r[6] == "placed"}; pl = [r for r in C if r[0] in P]; out = []; wh = lambda v: ", ".join(f"{r[0]} to {P[r[0]][7]}" for r in v)
    ed = {r[0] for r in rows(f"{w}/10_groups/groups.cores.edits.tsv")}
    rdy = lambda v: (lambda k: f" ({k} of them have a ready row in 10_groups/groups.cores.edits.tsv, to copy into edits/group_edits.tsv)" if k else "")(sum(r[0] in ed for r in v))
    if pl:   # place_cores.py; `leans` is empty for a chain with few Hi-C links
        K = collections.Counter(r[1] for r in rows(f"{w}/10_groups/groups.chroms.tsv")); lone = [r for r in pl if K[P[r[0]][7]] == 1]
        fk = [P[r[0]] for r in pl if P[r[0]][8] == "fork"]; side = [r for r in pl if P[r[0]][8] in ("graph", "fork") and P[r[0]][11] not in (".", P[r[0]][7])]; arm = [r for r in pl if int(r[6]) >= 50 or H[r[0]] & {"yes", "check"}]
        out = [f"Two copies by the core alone (10_groups/shared.core.tsv, D14): {t}. Made shared after grouping, " + ("on both haplotypes now" if not lone else "a copy for each group of their chromosome") + f" (10_groups/groups.cores.tsv): {len(pl)}, {Mb(sum(int(r[1]) for r in pl))}: {say(pl)}."
               + (f" At a fork of the graph, where one end overlaps chains of both haplotypes: " + "; ".join(f"{r[0]} to {r[7]} ({r[13]}" + (f"; was in {r[14]} alone" if r[14] != "." else "") + ")" for r in fk[:12]) + (" ..." if len(fk) > 12 else "") + ". To undo one, give it an `unassigned` or a `group` row (D14)." if fk else "")
               + (f" Still one copy, since the chromosome has a single group (D05): {wh(lone)}." if lone else "")
               + (f" Placed by graph links while their Hi-C leans to another chromosome: {wh(side)}. Each is right if its neighbours are: check them together (D06)." if side else "")
               + (f" With a stretch of one copy, which is on both haplotypes too now: {', '.join(r[0] for r in arm)}. To keep it on one, break it off (D04, D14)." if arm else "")]
    why = collections.defaultdict(list)
    for r in rows(f"{w}/10_groups/groups.cores.tsv"):
        if r[0] in ed and len(r) > 13 and r[6] != "placed": why[r[13] if r[13] in FORK_MISS else "yes"].append(r[0])
    tail = ["Ready rows of 10_groups/groups.cores.edits.tsv that are yours to judge, by what the fork rule found (D14): " + "; ".join(f"{FORK_MISS.get(k, 'the graph forks to both haplotypes, and place_cores is off')}: {', '.join(v[:12])}" + (" ..." if len(v) > 12 else "") for k, v in why.items()) + "."] if why else []
    return out + [f"Two copies by the core alone (10_groups/shared.core.tsv, D14): {t}. {n}: {len(v)}, {Mb(sum(int(r[1]) for r in v))}: {say(v)}." for n, v in (("In no group, so missing from both haplotypes" + rdy(un), un), ("On one haplotype, so missing from the other" + rdy(one), one)) if v] + tail
def hub_edge_alarms(w, part=""):
    """stages 05 and 06: proposed hub breaks with satellite beyond the edge, where corrected reads cannot show that two copies end (hub_edges.py)"""
    E = [r for r in rows(f"{w}/10_groups/hub_edges{part}.tsv") if r[4] == "yes" and r[8] != "ends"]; raw = [r for r in E if r[7] != "."]; f = f"10_groups/hub_edges{part}.tsv"
    if not E: return []
    def say(r):
        sat = f"satellite {'back' if r[1] == 'left' else 'on'} to {int(r[6]):,}" if r[6] != "." else "no satellite beyond"
        return f"{r[0]} at {r[2]} ({sat}" + (f"; raw reads beyond the edge at {r[7]} of the depth inside it: {'the two copies go on' if r[8] == 'goes_on' else 'unsure'})" if r[7] != "." else ")")
    return [f"{len(E)} edge{'s' if len(E) != 1 else ''} of the breakable hubs may be no end of the two copies ({f}): " + "; ".join(map(say, E[:12])) + (" ..." if len(E) > 12 else "") + ". "
            + ("" if len(raw) == len(E) else "Correction loses reads in satellite, so two copies can fall there to the depth of one, or wave: beyond 20 of 24 such edges on ten builds raw reads still showed two. ")
            + "The choices are no break on that side (share the satellite with the core), a break where the satellite ends, or the edge as given. Do not take the edge from corrected depth alone (D04, \"Edges in satellite\")."]
def break_hole_lines(w, part=""):
    """stage 05, for the breaks proposed at hubs, and stage 06, for those made: what lies between a break and the other haplotype's own unitig (break_holes.py)"""
    H = [r for r in rows(f"{w}/10_groups/break_holes{part}.tsv") if r[3] == "hole"]
    if not H: return []
    return [f"{len(H)} break{'s' if len(H) != 1 else ''} at hubs {'would leave' if part else 'leave'} a stretch on one haplotype only (10_groups/break_holes{part}.tsv): "
            + "; ".join(f"{r[0]} at {r[1]}, {int(r[5]) / 1e3:.1f} kb to the {r[2]}, where {r[4]} begins" + (f", genes {r[6]}" if r[6] != "." else "") for r in H[:12]) + ("; ..." if len(H) > 12 else "")
            + ". No kept unitig was found to run there. Where the reads there still show two copies, the break is too near the core or the edge is none; where they show one, that haplotype lacks the stretch (D04)."]
def raw_copy_lines(w, f, c, s, minLen=300000):
    """raw_depth.py's table: chains whose copies by raw reads differ from those in the build (stage 13), or that hold two (stage 07, settings.raw_depth_early)"""
    T = list(rows(f"{w}/{f}")); say = lambda v: ", ".join(f"{r[0]} ({int(r[1]) / 1e6:.2f} Mb, repeat {r[2]}, raw {r[5]}, corrected {r[3]})" for r in v[:12]) + (", ..." if len(v) > 12 else "")
    if not T: return [], []
    if T[0][6] == ".":
        cls = {r[0]: r[6] for r in rows(f"{w}/11_ont_chains/chain_class.tsv")}
        two = [r for r in T if r[7] == "two" and int(r[1]) >= minLen and cls.get(r[0]) == "specific"]; one = [r for r in T if r[7] == "one" and int(r[1]) >= minLen and cls.get(r[0]) == "shared"]
        return ([f"Classed shared, but one copy by raw reads ({f}): {say(one)}."] if one else []), ([f"{len(two)} chains of {minLen // 1000} kb or more hold two copies by raw reads, though corrected reads class them single-copy ({f}, copies): {say(two)}. In satellite the raw reads are the ones to go by: mark them shared if Hi-C is tied between the homologs (D14)."] if two else [])
    P = int(c["ploidy"]); shares = P > 1 and isinstance(s, dict) and str(s.get("collapsed", "false")).lower() == "true"
    few = [r for r in T if r[7] == "few" and int(r[1]) >= minLen]; one = [r for r in few if r[6] != "0"]; none = [r for r in few if r[6] == "0"]; many = [r for r in T if r[7] == "many"]
    out = []; more = f"{len(one)} chains of {minLen // 1000} kb or more, {Mb(sum(int(r[1]) for r in one))}, "
    if none: out.append(f"Two copies by raw reads, and in no scaffold ({f}): {len(none)} chains of {minLen // 1000} kb or more, {Mb(sum(int(r[1]) for r in none))}: {say(none)}.")
    if many: out.append(f"Fewer copies by raw reads than haplotypes that hold them ({f}): {len(many)}, {Mb(sum(int(r[1]) for r in many))}: {say(many)}." + (" Mostly arms used for both haplotypes for want of another (D15)." if shares else ""))
    if one and not shares:
        out.append(more + f"read two copies or more by raw reads, and the build has fewer ({f}, copies): {say(one)}. " + ("At ploidy 1 that is a repeat or two loci in one sequence, and there is no haplotype to share it with: name it in the report." if P == 1 else
                   "With collapsed false no chain can be shared (D14). Each is a repeat, or sequence that hifiasm collapsed: compare its Hi-C to both homologs, and if such chains come to much, see D01."))
        one = []
    return out, ([more + (f"hold two copies by raw reads, and one haplotype has them ({f}, copies): {say(one)}. The other haplotype lacks that sequence. " if P == 2 else f"hold more copies by raw reads than haplotypes have them ({f}, copies and placed): {say(one)}. A haplotype lacks that sequence. ")
                  + f"Where Hi-C is tied between the homologs, mark the chain shared{'' if P == 2 else ', or shared_in the haplotypes that carry it'} (D14) and `reset 08_bridges`."] if one else [])
def new_hub_alarms(w):
    """stage 06: hub cores a D04 break can free, on the chains as broken, told apart from those the D04 table already offered. Stage 06 has no
    stop and stage 07 repeats them, when D05 and D06 are being answered; a break then goes back here"""
    Y = [r for r in rows(f"{w}/10_groups/hub_cores.tsv") if r[-1] == "yes"]
    if not Y: return []
    root = lambda c: re.sub(r"(?<=\d)[a-z]$", "", c); old = {root(r[0]) for r in rows(f"{w}/10_groups/hub_cores.d04.tsv") if r[-1] == "yes"}
    say = lambda v: ", ".join(f"{r[0]} at {r[10]}/{r[11]} ({r[6]} kb, {r[12]})" for r in v[:12]) + (" ..." if len(v) > 12 else "")
    new = [r for r in Y if root(r[0]) not in old]; left = [r for r in Y if root(r[0]) in old]
    return [f"{len(Y)} breakable collapsed hub{'s' if len(Y) != 1 else ''} on the chains as they stand now (10_groups/hub_cores.tsv, positions on 12_broken): "
            + "; ".join(([f"not offered at D04: {say(new)}"] if new else []) + ([f"on chains D04 was already asked about: {say(left)}"] if left else []))
            + ". The run goes on to stage 07 without a stop. If one should be broken, do it before grouping is judged: add it to edits/chain_breaks.txt, with the position on the chain before any break, "
              "and `reset 06_evidence --remap` (D04, D14)."]
def unitig_cut_lines(w):
    """stage 06: the unitigs D04's inside breaks cut (split_unitigs.py), their pieces, and the arm-core links across the cuts"""
    P = collections.defaultdict(list)
    for r in rows(f"{w}/12_broken/unitig_cuts.tsv"): P[r[0]].append((r[1], int(r[3]) - int(r[2])))
    if not P: return []
    n = sum(1 for _ in rows(f"{w}/12_broken/cut_links.tsv"))
    return [f"Unitig cuts (D04 inside breaks; 12_broken/unitig_cuts.tsv): {len(P)} unitigs cut into {sum(map(len, P.values()))} pieces: "
            + "; ".join(f"{u} into " + ", ".join(f"{pn} {Mb(b)}" if b >= 1e6 else f"{pn} {b / 1e3:.0f} kb" for pn, b in ps) for u, ps in sorted(P.items()))
            + f". From here on the stages read the pieces (12_broken/unitigs/). Arm-core links across the cuts: {n} (12_broken/cut_links.tsv); each should be a direct join in the build (stage 11 report)."]
def cut_link_alarms(w, junctions):
    """stage 11: arm-core links across unitig cuts that no scaffold joins directly (the arm is not next to its core)"""
    C = [frozenset(r[:2]) for r in rows(f"{w}/12_broken/cut_links.tsv")]
    if not C: return [], []
    fl = {"+": "-", "-": "+"}; b = lambda e: e[:-1].split(".g")[0] + e[-1]; J = set()
    for r in rows(junctions):
        if len(r) > 4 and r[2] not in (".", "") and r[3] not in (".", ""):
            J.add(frozenset((b(r[2]), b(r[3][:-1] + fl[r[3][-1]]))))
    miss = [" ".join(sorted(k)) for k in C if k not in J]
    out = [f"Arm-core links across unitig cuts joined in the scaffolds: {len(C) - len(miss)} of {len(C)} (12_broken/cut_links.tsv)."]
    al = [f"{len(miss)} arm-core links across unitig cuts are not joined in any scaffold: {', '.join(miss)}. The arm is not next to its core: "
          "check its group (D06) and the order (D09), or whether the cut was right (D04)."] if miss else []
    return out, al
def copies_alarm(w, rel, when):
    """review/group_copies.py: a chain held twice in one group, and the rescue's ready rows for those that balance alone put there (rescue_groups.py)"""
    C = list(rows(f"{w}/{rel}")); N = [r for r in rows(f"{w}/10_groups/groups.near_copies.edits.tsv") if r[0] in {x for c in C for x in (c[0], c[3])}]
    if not C: return []
    return [f"{len(C)} chains are near-identical copies (interior blocks at de <= 0.002 over >= 80%, or over half and 300 kb) of another chain in the same group ({rel}): "
            + ", ".join(f"{r[0]} ({int(r[1]) // 1000} kb, {r[2]}) in {r[3]}, {r[5]}" for r in C[:10]) + (" ..." if len(C) > 10 else "")
            + f". That is one haplotype's sequence twice. Unassign the shorter copy, or move it to the homolog where it is that haplotype's allele ({when})."
            + (f" Ready rows that move {', '.join(r[0] for r in N)} to the other haplotype, whose depth has room for two copies: 10_groups/groups.near_copies.edits.tsv. Look at the order of both haplotypes afterwards (D09)." if N else "")]
def placed_copies_report(w, c, rel, final=False, trim=50000):
    """review/placed_copies.py (ploidy 1): sequence written twice in one scaffold with one copy's reads. An overlap of up to trim bp (readfill.py
    --maxOverlap) across a gap is left to read filling, so it is an alarm only on the final scaffolds."""
    if int(c.get("ploidy", 1)) != 1: return [], []
    R = [r for r in rows(f"{w}/{rel}") if r[13] == "one_copy"]; bp = lambda X: Mb(sum(int(r[6]) for r in X))
    gap = [] if final else [r for r in R if r[12] == "gap" and int(r[6]) <= trim]; R = [r for r in R if r not in gap]
    out = [f"Overlaps of up to {trim // 1000} kb written on both sides of a gap ({rel}): {len(gap)}, {bp(gap)}. Read filling may trim them (stages 12-13); stage 15 lists any that stay."] if gap else []
    if not R: return out, []
    return out, [f"{len(R)} stretch{'es are' if len(R) != 1 else ' is'} written twice in one scaffold with the reads of one copy, {bp(R)} ({rel}, call one_copy): "
                 + ", ".join(f"{r[0]}:{int(r[1]) / 1e6:.2f}-{int(r[2]) / 1e6:.2f} and {int(r[3]) / 1e6:.2f}-{int(r[4]) / 1e6:.2f} Mb ({int(r[6]) // 1000} kb, {r[8]}x + {r[9]}x)" for r in R[:8]) + (" ..." if len(R) > 8 else "")
                 + ". At ploidy 1 these are usually the two arms of a bubble. Check the graph and the reads, then unplace one arm in edits/order_edits.tsv and `reset 09_order --keepDecision` (D09)" + (", or tell the user (D13)." if final else ".")]
def third_copy(r, ploidy):
    """a row of gap_copies.tsv with a verdict: which copy is the homolog's allele, what goes with it, and how sure the depth is"""
    if len(r) < 24 or r[21] == ".": return ""
    out = f"; written {r[17]} times with the homologs, where the reads make {r[18]}: the {'first' if r[21] == 'a' else 'second'} is the homolog's allele, the other this haplotype's own"
    L = [x.split(":") for x in r[22].split(",") if x != "."]
    if L: out += ", so leave out " + " and ".join(f"all of {k}" if v == "whole" else f"{k} from about {int(v.split('-')[0]):,} to {int(v.split('-')[1]):,}" for k, v in L) + " (D16)"
    B = [x.split(":") for x in r[23].split(",") if x not in ".?"]
    if B: out += ". Break at, on the chains of stage 08: " + ", ".join(f"{k} {int(x):,}" for k, x in B) + (" (D04)" if ploidy == 2 else f" (D04; at ploidy {ploidy} only where two unitigs join, since a break inside one is for ploidy 2)")
    elif "?" in r[23]: out += ". The place is not on the chains of stage 08, where D04 counts: find it by its unitig"
    if float(r[9]) >= 0.1 or float(r[18]) > int(r[17]) - 0.8: out += f". Weak: {100 * float(r[9]):.0f}% of it is repeat, and corrected reads run low there and where coverage is low, so {r[17]} true copies can read like this. Tell the copies apart with raw reads first"
    return out
def gap_copies_report(w, c, rel, when, skip=None):
    """review/gap_copies.py: sequence one scaffold holds twice, both times at a gap. An alarm outside repeat arrays; skip: at ploidy 1, the
    placed_copies.tsv of the same build, whose one_copy rows have an alarm of their own."""
    R = [r for r in rows(f"{w}/{rel}")]; P = [r for r in rows(f"{w}/{skip}") if r[13] == "one_copy"] if skip and int(c.get("ploidy", 1)) == 1 else []
    R = [r for r in R if not any(p[0] == r[0] and int(p[1]) < int(r[2]) and int(r[1]) < int(p[2]) and int(p[3]) < int(r[4]) and int(r[3]) < int(p[4]) for p in P)]
    A = [r for r in R if r[7] not in ("array", "ring")]; Q = [r for r in R if r[7] == "array"]; G = [r for r in R if r[7] == "ring"]; new = lambda r: len(r) > 28
    many = [r for r in Q if new(r) and int(r[25]) > 1]; Q = [r for r in Q if r not in many]; told = lambda r: (f", {float(r[24]):.2g}% apart" if new(r) else "") + (f", raw reads {r[26]} + {r[27]}" if new(r) and r[26] != "." else "") + (f", {r[28]}" if new(r) and r[28] not in (".", "not_told") else "")
    third = lambda r: third_copy(r, int(c.get("ploidy", 1)))
    say = lambda r: (f"{r[0]}:{int(r[1]):,}-{int(r[2]):,} and {int(r[3]):,}-{int(r[4]):,} ({int(r[6]) / 1e3:.0f} kb, {r[7]}" + (", turned round" if r[5] == "-" else "") + (f", reads {r[13]} + {r[14]}" if r[13] != "." else "") + told(r)
                     + (f"; {r[15]} | {r[16]}" if r[15] != "." else "") + third(r) + ")")
    out = [f"Facing ends of a gap that agree inside a repeat array ({rel}, kind array): {len(Q)}, {sum(int(r[6]) for r in Q) / 1e3:,.0f} kb. Equal ends need not be one copy there; no alarm: "
           + "; ".join(f"{r[0]}:{int(r[2]):,} {int(r[6]) / 1e3:.0f} kb{told(r)}" for r in Q[:8]) + ("; ..." if len(Q) > 8 else "") + "." + (" The ends agree at one length only. Whether they are one stretch the reads say that cross it: gap_consensus.py with --reads raw, after stage 13 (D18)." if any(map(new, Q)) else "")] if Q else []
    if many: out.append(f"Facing ends that agree at more than one length ({rel}, column lengths): {len(many)} gap{'s' if len(many) != 1 else ''} in arrays. The length is not known there, and nothing follows from the row.")
    one = lambda r: r[15] == r[16] and r[15] != "." and "," not in r[15]; T = [r for r in G if not one(r) or r[28] == "two_copies"]; G = [r for r in G if r not in T]      # a ring is one chain, and its shared stretch is one copy
    run = lambda v: f"{len(v)} run{'s' if len(v) != 1 else ''} between gaps or scaffold ends begin{'s' if len(v) == 1 else ''} and end{'s' if len(v) == 1 else ''} with the same stretch"
    ends = lambda v: "; ".join(f"{r[0]}:{int(r[1]):,}-{int(r[4]):,} ({'chain not known' if r[15] == '.' else r[15] if one(r) else r[15] + ' | ' + r[16]}), {int(r[6]) / 1e3:.0f} kb at each end{told(r)}" for r in v[:8]) + ("; ..." if len(v) > 8 else "")
    if T: out.append(f"{run(T)}, and no sign of a ring ({rel}, kind ring): two copies' reads, which is a real repeat at both ends, or not one chain from end to end. No alarm: {ends(T)}.")
    ra = [f"{run(G)}, all of it one chain ({rel}, kind ring): {ends(G)}"
          + f". One copy's reads there mean a ring in the graph, cut open anywhere: its ends say nothing about where it stands, and the stretch is written twice. Unplace the chain unless something inside it holds it here (D09). Where depth does not tell, look for the chain in 12_shared/ring_chains.tsv first: a real repeat at both ends reads the same ({when})."] if G else []
    if not A: return out, ra
    return out, ra + [f"{len(A)} stretch{'es stand' if len(A) != 1 else ' stands'} twice on one scaffold, both times at a gap, {sum(int(r[6]) for r in A) / 1e3:,.0f} kb ({rel}): " + "; ".join(map(say, A[:10])) + (f"; and {len(A) - 10} more in the table, longest first" if len(A) > 10 else "")
                 + ". Either one copy written twice, whose genes then count as duplicated, or both haplotypes' copies on this scaffold, or a real duplication: count the reads and the homolog (D16). same: one overlap on both sides, which an overlap:N row in edits/order_links.tsv joins (D10). alike: usually the two arms of a bubble; "
                 f"leave one out. Reads are in haplotypes: two halves are one copy; two full copies need the count on the homolog ({when})."]
def grouping_log_alarms(w, want):
    """Alarms from the numbers hic_group.log prints with hap_first (D05): a merge-score cliff above the target, a pair with almost no
    allelic bp, a pair whose next best group holds a large share of its own allelic bp, and unpaired groups. HG002 (0.3.11) showed all four."""
    f = f"{w}/10_groups/hic_group.log"; al = []
    if not os.path.exists(f): return al
    log = open(f).read()
    m = re.search(r"# merge scores \(clusters before merge, score\): (.*)", log)
    sc = [(int(k), float(v)) for k, v in (x.split(":") for x in m.group(1).split())] if m else []
    # k groups remain before the weak merge: the count the data stop at. Only drops above the target count: a steeper one after it
    # (the log prints three merges past the target) must not hide a forced merge
    drops = [(b[1] / a[1], b[0]) for a, b in zip(sc, sc[1:]) if a[1] > 0 and b[0] > want]
    if drops:
        r, k = min(drops)
        if r <= 0.4:
            n = k - want
            al.append(f"The merge scores fall at {k} groups ({r:.2f} of the merge before), above the target of {want}: the last {'merge was' if n == 1 else f'{n} merges were'} forced, and a forced merge joins two chromosomes. "
                      "Look for a group with large allelic bp to two others, and for a chromosome in two clusters, such as one with no homolog (D05).")
    for g in re.finditer(r"# pair (c\d+): ([\d.]+) \+ ([\d.]+) Mb, allelic ([\d.]+) Mb; next best for either ([\d.]+) Mb", log):
        cid, x, y, own, nxt = g.group(1), *map(float, g.groups()[1:])
        if own < 0.05 * min(x, y): al.append(f"Pair {cid} ({x} + {y} Mb) shares only {own} Mb of alleles: these groups are not homologs. A split chromosome, or one with no homolog (D05).")
        elif nxt > 0.25 * own: al.append(f"Pair {cid} has {nxt} Mb of alleles with another group, against {own} Mb within the pair: a chain of another chromosome in one of these groups, or two chromosomes merged (D05; two builds needed a group edit here). "
                                    "In an allopolyploid entered at ploidy 2, homeologs also align: if every pair shows this, read it against the homeolog divergence instead.")
    ref = re.search(r"# refine chroms: (.*)", log)
    sus = re.search(r"# suspect groups \(over ([\d.]+) x the median ([\d.]+) Mb, or unpaired\): (.*); merge-score ratio at the target (\S+)", log)
    if sus and sus.group(3) != "none" and not ref:
        r = sus.group(4); flat = r != "n/a" and float(r) < 1.1
        al.append(f"Suspect groups: {sus.group(3)} (over {sus.group(1)} x the median group of {sus.group(2)} Mb, or unpaired; 10_groups/hic_group.log)"
                  + (f", and no merge-score cliff at the target (ratio {r}): the clustering stopped where it was told to, not where the data do" if flat else "") + ". "
                  "In a collapsed sample with thin Hi-C, a haplotype's own chains are separated by shared stretches, and one early wrong merge can hold several chromosomes in one group. "
                  "`refine_chroms` re-scores only these groups' chains against every other chromosome by observed/expected Hi-C, shared chains included, and regroups the chromosomes that change: "
                  "record D05 with `--set refine_chroms=true` and `reset 07_group --keepDecision`, then read this report again. "
                  "It fixed the grouping of two builds (chromosome purity 0.96 and 0.87 to 1.00) and cannot change a build with no suspect group (D05).")
    if ref:
        al.append(f"Chromosome refinement ran (refine_chroms): {ref.group(1)}. The pair lines and unpaired warnings above it in 10_groups/hic_group.log describe the groups before refinement. "
                  "Check each regrouped chromosome's groups for allele pairing and size, and give a reason at D05 for any chain you move back (D05).")
    # D05/D06 warnings: sets left over by refinement, and the final flags of the allele repair (hap_first, ploidy 2, allele_repair).
    # On 13 test builds every wrong grouping the repair left carried one of these, naming the chains or the set to check.
    fl = re.search(r"# final flags: (\d+)", log)
    if fl and int(fl.group(1)):
        al.append(f"Allele repair (allele_repair) left {fl.group(1)} warning{'' if fl.group(1) == '1' else 's'} in 10_groups/hic_group.log: each is a place where the alleles and the Hi-C "
                  "disagree about a set, and names the chains or set to check; its `# allele relocation` and `# pair undone` lines say what was already moved (D05, D06).")
    cases = os.path.isfile(f"{w}/10_groups/groups.review.tsv") and os.path.isfile(f"{w}/10_groups/groups.decisions.tsv")
    late = {r[0] for r in rows(f"{w}/10_groups/groups.cores.tsv") if r[6] == "placed" and int(r[1]) >= 500000}   # shared after the log line was written (place_cores.py)
    for t, x in re.findall(r"# WARNING \((D0[56])\): (.*)", log):
        big = re.match(r"(\d+) chains of 500 kb or more unassigned", x)
        if big and late:
            if len(late) >= int(big.group(1)): continue
            x += f"; {len(late)} of them made shared since: {', '.join(sorted(late))}"
        if cases and ("lies beside" in x or "aligns as an allele to" in x):
            continue
        al.append(f"{x} (10_groups/hic_group.log, {t})")
    cw = re.findall(r"# WARNING \(component\): (.*)", log)
    if cw: al.append(f"{len(cw)} unseeded graph component{'' if len(cw) == 1 else 's'} with no Hi-C to any chromosome set (10_groups/hic_group.log): "
                     + "; ".join(cw[:3]) + (f"; and {len(cw) - 3} more" if len(cw) > 3 else "") + ". Each is a collapsed chromosome, or part of one. "
                     "A founded set holds only its allele pair until ordering: check its shared chains in groups.shared.tsv, and that no other "
                     "chromosome was split to make up the count (D05).")
    sw = re.findall(r"# WARNING \(seeds\): (.*)", log)
    if sw: al.append("Grouping had too few haplotype-specific seeds: " + "; ".join(sw) + " (10_groups/hic_group.log). The haplotypes are largely identical, as in an "
                     f"inbred sample, and the groups cannot be right: enter ploidy 1 ({INB}; D01) and reset to 04_chains (D05).")
    un = re.findall(r"# WARNING: unpaired group of ([\d.]+) Mb", log) if not ref else []
    if un: al.append(f"{len(un)} unpaired group{'' if len(un) == 1 else 's'} ({', '.join(un)} Mb) in 10_groups/hic_group.log (D05).")
    ps = re.findall(r"# set (c\d+): .*WARNING: (\d+) of (\d+) haplotypes", log)
    if ps: al.append(f"{len(ps)} set{'' if len(ps) == 1 else 's'} with fewer haplotypes than ploidy in 10_groups/hic_group.log: " + ", ".join(f"{c} ({n} of {p})" for c, n, p in ps) + " (D05).")
    return al
def shared_unassigned(w):
    """(lines, alarms) on shared chains with no chromosome after grouping (10_groups/groups.shared.tsv): they reach no scaffold unless
    placed at D14. IrPhSD_4153 left all 68 (121 Mb) there before 0.3.28's graph walk, and 54 Mb after it, 28 Mb of them on a
    chromosome with no seed; on 17Q015, 292 and WatsonsChoice at most 4.4 Mb."""
    S = [r for r in rows(f"{w}/10_groups/groups.shared.tsv")]
    if not S: return [], []
    tot = sum(int(r[1]) for r in S); U = sorted((r for r in S if r[2] == "unassigned"), key=lambda r: -int(r[1])); u = sum(int(r[1]) for r in U)
    lg = f"{w}/10_groups/hic_group.log"; m = re.search(r"# shared assignment: (by Hi-C .*?); unassigned", open(lg).read()) if os.path.exists(lg) else None
    t = f"Shared chains with no chromosome: {len(U)} of {len(S)}, {Mb(u)} of {Mb(tot)}" + (f"; placed {m.group(1)}" if m else "")
    if u > SHARED_UNASSIGNED_MB * 1e6 and u > SHARED_UNASSIGNED_SHARE * tot:
        return [], [f"{t}. They reach no scaffold unless placed: the Hi-C did not separate chromosomes for them, and no graph path of up to 3 hops "
                    f"reached one chromosome's chains. Largest: {', '.join(f'{r[0]} {int(r[1]) / 1e6:.1f} Mb' for r in U[:8])}. A chromosome with no "
                    "seed leaves all its shared chains here (check the 06 report and the D05 warnings). Place them at D14 from the unitig graph, "
                    "alleles and pairwise Hi-C, in edits/group_edits.tsv (D14)."]
    return [t + "."], []


def unplaced_hub_lines(w):
    """(lines, alarms) on unplaced components that hang on two-copy chains (10_groups/groups.unplaced_hubs.tsv, review/unplaced_hubs.py). One whose hubs all
    have a row in edits/group_edits.tsv is answered, and only named."""
    f = "10_groups/groups.unplaced_hubs.tsv"; ed = {r[0] for r in rows(f"{w}/edits/group_edits.tsv")}; own, new = ({r[0]: r[2] for r in rows(f"{w}/10_groups/groups.{n}.edits.tsv")} for n in ("cores", "unplaced_hubs"))
    grp = {r[0]: r[2] for r in rows(f"{w}/10_groups/groups.tsv")}; chrom = dict(r[:2] for r in rows(f"{w}/10_groups/groups.chroms.tsv")); at = lambda v: chrom.get(grp.get(v[5:]), "?") if v[:5] == "with:" else chrom.get(v, v)   # one part of a row's value
    R = list(rows(f"{w}/{f}")); done = [r for r in R if set(r[4].split(",")) <= ed]; R = [r for r in R if r not in done]; big = lambda r: int(r[1]) >= SHARED_UNASSIGNED_MB * 1e6 or (r[2] != "." and int(r[2]) >= max(0.05 * int(r[3]), 1))
    said = {"both": lambda r: f"on {r[6]} by the graph and Hi-C ({r[8]} over the next, {r[7]} links)", "thin": lambda r: f"on {r[6]} by the graph and, within counting error, by Hi-C ({r[8]} over the next, {r[7]} links)", "disagree": lambda r: f"chromosome unclear, as the graph leads to {r[9]} and Hi-C to {r[6]} ({r[8]} over the next, {r[7]} links)",
            "hic_only": lambda r: f"Hi-C leads to {r[6]} ({r[8]} over the next), and no graph link to a placed chain", "graph_only": lambda r: f"the graph leads to {r[9]}, and Hi-C is too thin", "none": lambda r: "neither the graph nor Hi-C names a chromosome"}
    def one(r):
        H = r[4].split(","); n = sum(h in own or h in new for h in H); mine = [h for h in H if h in own]
        ready = "" if not n else f"; ready rows for {n} of {len(H)} hubs" if r[10] in ("both", "thin") else "; no row from this table; groups.cores.edits.tsv puts " + ", ".join(f"{h} on {at(own[h].split(',')[0])}" for h in mine[:8]) + (" ..." if len(mine) > 8 else "") + ", by that hub alone: check it against the rest of the component"
        return f"{r[0]} chains, {Mb(int(r[1]))}" + (f", {r[2]} of the {r[3]} gene copies the groups lack" if r[2] != "." and int(r[3]) else "") + f"; hubs {', '.join(H[:8])}{' ...' if len(H) > 8 else ''}; {said[r[10]](r)}" + ready
    top = [r for r in R if big(r)]; rest = [r for r in R if not big(r)]; out = []
    if rest: out.append(f"Smaller unplaced components on two-copy chains ({f}, D14), {len(rest)}: " + ". ".join(map(one, rest[:6])) + (" ..." if len(rest) > 6 else "") + ".")
    if done: out.append(f"Unplaced components whose hubs all have a row in edits/group_edits.tsv ({f}): {len(done)}, {Mb(sum(int(r[1]) for r in done))}.")
    if not top: return out, []
    return out, [f"{len(top)} unplaced component{' hangs' if len(top) == 1 else 's hang'} on chains with two copies that are in no group ({f}): " + ". ".join(map(one, top)) + ". While the hubs are in no group, only a short path between two placed chains can use any of it, so most stays unplaced, and its genes with it. "
                 "Check the hubs' depth, then copy the rows you accept from 10_groups/groups.unplaced_hubs.edits.tsv and groups.cores.edits.tsv into edits/group_edits.tsv, before stage 08 (D14)."]
def describe_routes(path, cuts, out, alarms):
    expected = set()
    for cut in cuts:
        if cut[-1] != "check_pair" or cut[0] >= cut[15]:
            continue
        other = cut[16]
        expected.add((cut[0], "left", cut[15], other, cut[17]))
        expected.add((cut[0], "right", cut[15], "left" if other == "right" else "right", cut[18]))
    routes = list(rows(path))
    if (len(routes) != len(expected) or any(len(r) != 21 for r in routes)
            or {tuple(r[:5]) for r in routes} != expected):
        alarms.append("Inconsistent reciprocal route table. Reset 07_group before using the read comparison.")
        return
    tested = [r for r in routes if r[-1] == "compared"]
    out.append(f"See groups.phase_routes.tsv for {len(routes)} connector routes. "
               f"{len(tested)} have matched read intervals. These compare sequence inside "
               "the connector and do not verify both outer flanks.")
    for r in tested:
        if int(r[16]) or int(r[17]):
            alarms.append(f"Inspect {r[0]} {r[1]} to {r[2]} {r[3]} via {r[4]}. "
                          f"Gaps of at least 2 kb occur in {r[16]}/{r[10]} matched intervals "
                          f"on the original chains and {r[17]}/{r[10]} on the connector. "
                          "Check gap positions before attributing them to a join.")


def group_cases(w):
    """Show the highest-priority concern per case. The complete table stays available."""
    data = list(rows(f"{w}/10_groups/groups.decisions.tsv"))
    if not data:
        return [], []
    total = collections.Counter()
    for r in data:
        total[r[4]] += int(r[1])
    cases = collections.defaultdict(list)
    for case, reason, affected, evidence, alternatives in rows(f"{w}/10_groups/groups.review.tsv"):
        cases[case].append((reason, affected, evidence, alternatives))
    out = [f"Joint grouping before rescue and edits. {Mb(total['accepted'])} accepted, "
           f"{Mb(total['review'])} for review, {Mb(total['unplaced'])} unplaced. "
           f"{len(cases)} cases in 10_groups/groups.review.tsv. See groups.decisions.tsv for every chain."]
    if {r[5] for r in data if r[5] != "."} != set(cases):
        return out, ["Incomplete review tables. Reset 07_group and rerun before D05."]
    alarms = []
    junctions = f"{w}/10_groups/groups.junctions.tsv"
    if os.path.exists(junctions):
        peaks = [r for r in rows(junctions) if r[4] in ("set", "phase") and r[15] == "yes"]
        priority = [r for r in peaks if r[5] == "linear"]
        out.append(f"See 10_groups/groups.junctions.tsv for oriented alternatives. {len(peaks)} conflicting "
                   f"terminal peaks survive quarter removal, {len(priority)} with an unbranched graph path. "
                   "Allelic sequence can also produce peaks.")
        for r in priority[:6]:
            ids = ", ".join(sorted(set(r[:2])-{"."})) or "no existing case"
            alarms.append(f"Inspect {r[2]} to {r[3]} ({r[4]}, {ids}). "
                          f"{r[13]} of {r[9]} terminal contacts remain. Check both outer anchors and competing placements.")
    exchanges = [case for case, issues in cases.items() if any(row[0] == "phase_block" for row in issues)]
    if exchanges:
        out.append(f"Weak phase exchanges after withholding disputed core chains affect {len(exchanges)} "
                   f"review case{'s' if len(exchanges) != 1 else ''}. "
                   "Check every phase_block row together with its dependent placements. "
                   "Overlapping swaps are alternatives.")
    switches = sum("phase_switch" in r[6].split(",") for r in data)
    if switches:
        out.append(f"Opposite Hi-C preferences across graph joins affect {switches} "
                   f"chain{'s' if switches != 1 else ''}. Check each phase_switch row at D04 "
                   "before considering a whole-chain move.")
        path = f"{w}/10_groups/groups.phase_breaks.tsv"
        if os.path.isfile(path):
            cuts = list(rows(path))
            flagged = {r[0] for r in data if "phase_switch" in r[6].split(",")}
            if any(len(r) != 28 for r in cuts) or len(cuts) != switches or {r[0] for r in cuts} != flagged:
                alarms.append("Inconsistent phase break table. Reset 07_group before using the D04 coordinates.")
            else:
                pairs = sorted({tuple(sorted((r[0], r[15]))) for r in cuts if r[-1] == "check_pair"})
                out.append(f"See 10_groups/groups.phase_breaks.tsv for D04 coordinates and read support outside "
                           f"graph overlaps. {sum(r[-2] == '0' for r in cuts)} switches lack strong support "
                           "from both adjacent components. Treat their positions as uncertain.")
                if pairs:
                    names = ", ".join(f"{a} with {b}" for a, b in pairs[:5])
                    alarms.append(f"Check {len(pairs)} reciprocal phase alternatives together at D04, starting with "
                                  f"{names}. Verify both graph routes and unique read anchors before breaking either chain.")
                    route_file = f"{w}/10_groups/groups.phase_routes.tsv"
                    if os.path.isfile(route_file):
                        describe_routes(route_file, cuts, out, alarms)
    forks = sum("branched_phase" in r[6].split(",") for r in data)
    if forks:
        out.append(f"Withholding branched links leaves {forks} late placement{'s' if forks != 1 else ''} "
                   "below the phase threshold. Check each branched_phase row against competing paths "
                   "in groups.junctions.tsv when available.")
    repeats = [r for r in rows(f"{w}/10_groups/groups.repeat_phase.tsv") if r[8] == "1"]
    if repeats:
        out.append(f"Omitting zero-contact pairs weakens phase support below threshold for {len(repeats)} "
                   f"accepted repetitive chain{'s' if len(repeats) != 1 else ''}. "
                   "This sensitivity check is advisory. See groups.repeat_phase.tsv.")
    alone = [r for r in data if "sole_allele" in r[6].split(",")]
    if alone:
        out.append(f"{len(alone)} later placements depend on a single allele partner. "
                   "Check the partner and independent physical evidence for each sole_allele case.")
    if not cases:
        return out, alarms
    # place_cores.py runs after these tables were written: an overlap between two haplotypes is no conflict once one of the two chains is on both
    late = {r[0] for r in rows(f"{w}/10_groups/groups.cores.tsv") if r[6] == "placed" and r[8] == "fork"}
    shared_now = lambda affected: sorted(late & {x.split("=")[0] for x in affected.split()})
    done = collections.defaultdict(set)
    for case, v in cases.items():
        for reason, affected, *_ in v:
            if reason == "direct_phase":
                done[case].update(shared_now(affected))
    done = {case: v for case, v in done.items() if v}
    if done:
        out.append("Direct links between haplotypes that are no conflict any more, since one of the two chains was shared at a fork of the graph (direct_phase rows of groups.review.tsv): "
                   + "; ".join(f"{case} {', '.join(sorted(v))}" for case, v in list(done.items())[:12]) + (" ..." if len(done) > 12 else "") + ".")
    queue_path = f"{w}/10_groups/groups.queue.tsv"
    if os.path.exists(queue_path):
        queue = list(rows(queue_path))
        listed = [case for row in queue for case in row[-1].split(",")]
        if (set(listed) != set(cases) or len(listed) != len(cases)
                or any(len(r) != 9 or str(len(r[-1].split(","))) != r[2]
                       or r[0] not in {entry[0] for c in r[-1].split(",") for entry in cases[c]}
                       for r in queue)):
            return out, ["Incomplete review queue. Check groups.review.tsv and reset 07_group before D05."]
        out.append(f"{len(queue)} entries in 10_groups/groups.queue.tsv. Inspect phase links for the same group pair "
                   "together and decide each case separately.")
        preview = [(r[-1].split(",")[0], r[0], r[1], int(r[2])) for r in queue[:6]]
    else:
        # Older runs have the evidence table alone.
        priority = ("connector_set", "direct_set", "path_set", "fit_limit", "base_limit", "set_count",
                    "weak_seam", "history", "displaced", "crossing", "rejected", "fit_changed", "set_structure", "dosage")
        def rank(issue):
            return priority.index(issue[0]) if issue[0] in priority else len(priority)
        leaders = [(case, min(v, key=rank)) for case, v in cases.items()]
        preview = [(case, issue[0], ".", 1) for case, issue in sorted(leaders, key=lambda x: rank(x[1]))[:6]]
    alarms.append("Review joint grouping at D05/D06 and record changes in edits/group_edits.tsv. "
                  "Check graph paths and spanning reads before moving chains. Preview of up to six entries follows.")
    def show(t):
        return " ".join(t.split()[:4]) + (" ..." if len(t.split()) > 4 else "")
    for case, reason, view, count in preview:
        if count > 1 and reason in ("sole_allele", "branched_phase", "phase_switch"):
            alarms.append(f"Check all {count} {reason} cases in groups.review.tsv, starting with {case}.")
            continue
        if count > 1:
            alarms.append(f"{view} has {count} phase cases. Start at {case} and check every link in groups.review.tsv.")
            continue
        _, affected, evidence, alternatives = next(r for r in cases[case] if r[0] == reason)
        line = f"{case} {reason} {show(affected)}. {show(evidence) if len(evidence) > 250 else evidence}."
        if alternatives != ".":
            line += f" Compare {show(alternatives)}."
        if reason == "direct_phase" and shared_now(affected):
            line += f" No conflict any more: {', '.join(shared_now(affected))} is on both haplotypes now."
        alarms.append(line)
    return out, alarms


def one_base_line(w):
    """Hi-C reads that are one base repeated and pile up on the genome's runs of it (hic_pairs.py)"""
    f = f"{w}/09_hic_map/pairs.log"; m = re.search(r"kept=(\d+).* one_base=(\d+) one_base_G=(\d+).*one_base_top=(\S+):(\d+):(\d+):(\w)", open(f).read()) if os.path.exists(f) else None
    if not m: return []
    k, n, g, c, p, t, b = int(m[1]), int(m[2]), int(m[3]), m[4], int(m[5]), int(m[6]), m[7]
    return [f"Hi-C pairs with an end that is one base repeated: {n:,} of {k:,} ({100 * n / k:.2f}%), {g:,} of them read as G. Most on one base in one place: {t:,} within 1 kb of {c}:{p:,}, "
            + (f"read as G. Those are mostly reads without signal: they join that place to every chain and mean nothing, so look past it in a contact map, and distrust a chimera row or a contact of {c} that rests on it (D04)."
               if b == "G" else f"on a run of {b}. Such reads can be real, but which of the genome's runs they come from is uncertain (D04).")]
def foreign_alarm(w):
    """chains that look like another organism's (review/foreign_chains.py): what they are, where they stand now"""
    R = list(rows(f"{w}/10_groups/foreign.tsv"))
    if not R: return []
    t = open(f"{w}/10_groups/foreign.txt").read().strip() if os.path.exists(f"{w}/10_groups/foreign.txt") else ""; G = {r[0]: r[2] for r in rows(f"{w}/10_groups/groups.tsv")}
    F = [r for r in R if r[4] == "foreign"]; u = len(R) - len(F); V = F or R; placed = [r for r in V if G.get(r[0], "unassigned") != "unassigned"]
    now = (f" {len(placed)} of them, {Mb(sum(int(r[1]) for r in placed))}, are in a group now ({', '.join(f'{r[0]} {G[r[0]]}' for r in placed[:8])}{' ...' if len(placed) > 8 else ''})." if placed else " None is in a group now.")
    head = f"{len(V)} chains, {Mb(sum(int(r[1]) for r in V))}, "
    if F:
        return [head + "are probably another organism's (10_groups/foreign.tsv, verdict foreign)" + (f"; {u} more read as low, but their GC is nearer to this genome's" if u else "") + ". " + t + now + " Nothing was left out of the groups for it."
                + (" If you agree, take those out with `unassigned` rows (D06)," if placed else " If you agree, leave them") + " and out of the final files. Pieces under 20 kb are not listed. A sequence database would name the organism (D05)."]
    return [head + "read under half of one copy's depth and are tied to nothing else, but their GC does not set them apart, or they are too few to judge (10_groups/foreign.tsv): another organism, or a chromosome that only part of the cells hold. " + t + now + " D05 says how to tell them apart."]
def rescue_alarms(w, t="10_groups/groups.rescued.tsv"):
    """calls of the Hi-C allele rescue that no evidence of their own carries (rescue_groups.py, chrom_by)"""
    R = sorted((r for r in rows(f"{w}/{t}") if len(r) > 10 and r[3] != "unassigned"), key=lambda r: -int(r[1])); al = []
    def one(r):
        to = r[10].split(","); far = [k[2:] for k in to if k[:2] == "?>"]; near = [k for k in to if k[:2] != "?>"]
        return (f"{r[0]} ({int(r[1]) // 1000} kb, {r[2]}, {r[9]} of {r[5]} pairs with its own alleles" + (", graph links to " + ",".join(near) if set(near) - {".", "?", r[2]} else "")
                + (f", the graph leads to {' and '.join(far)} through a connector" if set(far) - {r[2]} else "") + ")")
    for k, a, b, c in (("hic_against", " is where its allele is, while its other Hi-C pairs name another chromosome", "s are where their alleles are, while their other Hi-C pairs name another chromosome", "One of the two is wrong"),
                       ("allele_follows", " placed by the Hi-C allele rescue only follows its allele", "s placed by the Hi-C allele rescue only follow their alleles", "The other pairs lead to no chromosome clearly, so such a chain is right if its allele is"),
                       ("few", " placed by the Hi-C allele rescue rests on so few pairs that counting error could turn the chromosome", "s placed by the Hi-C allele rescue rest on so few pairs that counting error could turn the chromosome", "Unsettled, not wrong")):
        v = [r for r in R if r[8] == k]
        if v: al.append(f"{len(v)} chain{a if len(v) == 1 else b}, {Mb(sum(int(r[1]) for r in v))} ({t}, chrom_by {k}): " + ", ".join(map(one, v[:10])) + (" ..." if len(v) > 10 else "") + f". {c}: check the chain and its allele by graph links and genes (D06).")
    return al
def one_copy_lines(w):
    """group_joint.py --copyDepth: a stretch that two chains hold and of which the reads make fewer copies than haplotypes would have it. Left out where joint would have put
    it on a haplotype only because that lacks the sequence; placed where other evidence did, and then to be looked at"""
    f = "10_groups/groups.one_copy.tsv"; R = list(rows(f"{w}/{f}"))
    def one(r): return (f"{r[0]} ({int(r[1]) / 1e3:.0f} kb, {r[2]} copies for {r[7]} haplotypes" + (", near the limit" if abs(float(r[2]) - int(r[7]) + 0.5) < 0.2 else "") + (f", the same as {r[4]}" + (f" in {r[5]}" if r[5] != "." else "") if r[4] != "." else "")
                        + (f"; now in {r[3]}" if r[6] != "left_out" else "") + ")")
    say = lambda v: f"{len(v)}: " + ", ".join(map(one, v[:12])) + (", ..." if len(v) > 12 else "") + "."; L, P, N = ([r for r in R if r[6] == k] for k in ("left_out", "placed", "close"))
    return ([f"Left in no group, since a longer chain holds the same sequence and the reads of all its places together make no copy for one more haplotype ({f}): {say(L)} The haplotypes without it lack it. One near the limit can be a real copy: look at its graph links (D06)."] if L else []) \
        + ([f"On another haplotype than a chain with the same sequence, though the reads make a copy less than that takes ({f}): {say(P)} One of the chains is probably spare. Look at the graph links of each, and unassign the one that adds nothing (D06)."] if P else []) \
        + ([f"Put on the haplotype that lacks the sequence, with only just the reads for it ({f}): {say(N)} Look at the graph links: if they lead only to the haplotype that has it, unassign it (D06)."] if N else [])
def r_group(w, c, s):
    G = collections.Counter(); B = collections.Counter(); want = c["chromosomes"] * c["ploidy"]
    for r in rows(f"{w}/10_groups/groups.tsv"): G[r[2]] += 1; B[r[2]] += int(r[1])
    gs = sorted(k for k in G if re.match(r"g\d+$", k)); al = foreign_alarm(w)
    # where both haplotypes of a chromosome are collapsed, its groups hold copies of shared chains only (joint grouping): groups all the same
    ch = dict(r[:2] for r in rows(f"{w}/10_groups/groups.chroms.tsv")); on = {r[2] for r in rows(f"{w}/10_groups/groups.shared.tsv")}; bare = sorted(g for g, k in ch.items() if g not in G and k in on)
    if len(gs) + len(bare) != want: al.append(f"{len(gs) + len(bare)} groups, {want} expected. See D05. Do not force the count.")
    sizes = [B[k] for k in gs]; out = [f"Groups: {len(gs) + len(bare)} of {want}" + (f" ({', '.join(bare)} hold copies of shared chains only)" if bare else "") + f"; assigned {Mb(sum(sizes))}; unassigned {Mb(B['unassigned'])}; shared {Mb(B['shared'])}.", "Size by group: " + ", ".join(f"{k} {B[k] / 1e6:.1f}" for k in gs)]
    if sizes and max(sizes) > 1.4 * st.median(sizes): al.append("A group is more than 1.4 x the median size: look for satellite chains stacked on it (D06).")
    al += grouping_log_alarms(w, want)
    notes, alarms = group_cases(w)
    out += notes + one_copy_lines(w)
    al += alarms
    o2, a2 = shared_unassigned(w); out += o2; al += a2
    o2, a2 = unplaced_hub_lines(w); out += o2; al += a2
    o2, a2 = raw_copy_lines(w, "11_ont_chains/raw_depth.tsv", c, s); out += o2; al += a2
    if isinstance(s, dict) and str(s.get("collapsed", "false")).lower() == "true": out += core_class_lines(w, s, True)
    o2, a2 = ungrouped_link_lines(w); out += o2; al += a2
    lg = f"{w}/10_groups/hic_group.log"; fl = re.search(r"# flatness index (\S+) .*?; (.*)", open(lg).read()) if os.path.exists(lg) else None
    if fl: out.append(f"Hi-C flatness index {fl.group(1)} (1.40 on a build whose Hi-C barely separated chromosomes; 1.98-3.41 on four others): {fl.group(2)}.")
    hz = [r for r in rows(f"{w}/10_groups/groups.hemizygous.tsv") if r[6] == "yes"]
    if hz: al.append(f"{len(hz)} seed{'' if len(hz) == 1 else 's'} scored as hemizygous-like, {Mb(sum(int(r[1]) for r in hz))} (10_groups/groups.hemizygous.tsv): " + ", ".join(f"{r[0]} ({int(r[1]) / 1e6:.1f} Mb, {float(r[3]):.1f} x Hi-C depth, allelic {float(r[5]):.2f})" for r in hz[:8]) + (" ..." if len(hz) > 8 else "")
                     + ". Dense unique Hi-C with no allele partner: a chromosome with no homolog, such as X or Z outside the PAR in a heterogametic sample. Expect a group that pairs with nothing, or with the other sex chromosome over the PAR only; later stages still treat it as one haplotype of a pair (D05).")
    T = collections.Counter(); tel = {r[0]: r[4] for r in rows(f"{w}/16_validate/telomeres.chains.tsv")}
    for r in rows(f"{w}/10_groups/groups.tsv"):
        if re.match(r"g\d+$", r[2]): T[r[2]] += tel.get(r[0], "--").count("T")
    over = [k for k, v in T.items() if v > 2]
    if over: al.append(f"More than 2 telomeric ends in {over}: a false member or two chromosomes merged (D06, D07).")
    if T: out.append("Telomeric ends by group: " + ", ".join(f"{k} {T[k]}" for k in gs) + ".")
    conn = {r[0] for r in rows(f"{w}/12_broken/connector_chains.tsv")}
    Un = [r[0] for r in rows(f"{w}/10_groups/groups.tsv") if r[2] == "unassigned" and r[0] not in conn]
    if conn: out.append(f"Connector chains (restored as possible bridge paths, not in any group): {len(conn)}.")
    cg = [r[0] for r in rows(f"{w}/10_groups/groups.tsv") if r[0] in conn and r[2] != "unassigned"]
    if cg: al.append(f"{len(cg)} connector chains are in a group ({', '.join(cg[:6])}{', ...' if len(cg) > 6 else ''}). A connector can serve both haplotypes: in a group it is lost to the other, which then gets a gap with the overlap written on both sides. Run stage 07 again with the current code.")
    of = {r[0]: (r[2], int(r[1])) for r in rows(f"{w}/10_groups/groups.tsv")}; none = ("unassigned", 0)
    same = [(int(r[2]), r[0], r[1]) for r in rows(f"{w}/10_groups/alleles.pairs.tsv") if float(r[4]) <= 0.0005 and int(r[2]) >= 100000 and (p := (of.get(r[0], none), of.get(r[1], none))) and int(r[2]) >= 0.9 * min(p[0][1], p[1][1])
            and p[0][0] != p[1][0] and all(re.match(r"g\d+$", x[0]) for x in p)]
    if same: out.append(f"Identical alleles (under 0.05% different over 90% of the shorter, 100 kb or more), one in each of two groups: {len(same)}: " + ", ".join(f"{x}/{y} {n / 1e3:.0f} kb" for n, x, y in sorted(same, reverse=True)[:8]) + (", ..." if len(same) > 8 else "")
                        + ". Their own sequence cannot say which haplotype holds which. Two builds that differ only in that do not differ in sequence.")
    ut = [f"{u} ({tel[u]})" for u in Un if "T" in tel.get(u, "--")]
    if ut and any(T[k] < 2 for k in gs): al.append(f"Groups with under 2 telomeric ends, and unassigned chains with a telomere: {', '.join(ut)}. Test them against those groups (D06).")
    # Long overlaps pull a hub chain's median depth down, so its class can read 1x. The middle third is the fairer figure.
    h = float(s.get("hap_depth", 0)) if isinstance(s, dict) else 0
    if h:
        W = collections.defaultdict(list); core = {r[0] for r in rows(f"{w}/10_groups/shared.core.tsv")}   # those are named above
        for r in rows(f"{w}/11_ont_chains/depth.windows.tsv"): W[r[0]].append(float(r[3]))
        hub = [f"{u} ({st.median(W[u][len(W[u]) // 3:2 * len(W[u]) // 3]):.0f}x)" for u in Un if u not in core and len(W[u]) >= 6 and 1.54 * h <= st.median(W[u][len(W[u]) // 3:2 * len(W[u]) // 3]) <= (max(int(c["ploidy"]), 2) + 0.68) * h]
        shares = isinstance(s, dict) and str(s.get("collapsed", "false")).lower() == "true"
        if hub and not shares:                                                                 # linked at both ends and with no telomere: a path that stage 08 can write in each haplotype it joins
            ends = {e for r in rows(f"{w}/10_groups/end_links.tsv") if int(r[4]) >= 5000 or int(r[2]) >= 3 for e in r[:2]}; way = [x for x in hub if {(u := x.split()[0]) + "+", u + "-"} <= ends and "T" not in tel.get(u, "--")]; tip = [x for x in hub if x not in way]
            out.append(f"Unassigned with {'2x' if int(c['ploidy']) <= 2 else '2x or more'} depth in their middle third: {len(hub)}. With collapsed false a `shared` or `shared_in` row is refused (D14)."
                       + (f" Linked in the graph at both ends, so stage 08 can use it as the path in each haplotype that it joins, and a `group` row would take that away; leave these unassigned: {', '.join(way)}." if way else "")
                       + (f" Not linked at both ends, or with a telomere, so written once at most; if its graph link, a missing telomere or Hi-C points to a haplotype, give it to that one with a `group` row: {', '.join(tip)}. Name what the others lack at D13." if tip else "") + " If such chains come to much, see D01.")
        elif hub: out.append(f"Unassigned with {'2x' if int(c['ploidy']) <= 2 else '2x or more'} depth in their middle third, candidates only; test each with review/hub_depth.py (D14): {', '.join(hub)}.")
        # a rescue fork sits where the haplotypes meet; read near 2x it is collapsed shared sequence (WatsonsChoice: 9 of 11 at >= 1.2x ended shared)
        fk = [(r[0], st.median(W[r[0]]) / h) for r in rows(f"{w}/10_groups/groups.rescued.tsv") if r[4] == "fork" and W[r[0]] and of.get(r[0], none)[0] != "shared"]
        hi = sorted([x for x in fk if x[1] >= 1.2], key=lambda x: -x[1])
        if hi and shares: out.append(f"Rescue fork chains at >= 1.2x haplotype depth (median of 10 kb windows), shared candidates for D14, {len(hi)} of {len(fk)}: "
                          + ", ".join(f"{x} ({d:.2f}x)" for x, d in hi) + ". Test each with review/hub_depth.py: its interior depth decides, not this list.")
    dos = list(rows(f"{w}/10_groups/groups.dosage.tsv"))
    if dos:
        K = collections.Counter(r[8] for r in dos); arb = [f"{r[0]} ({r[4]} of {r[4] if r[6] == '.' else int(r[4]) + len(r[6].split(','))}, {r[3]}x)" for r in dos if r[8] == "arbitrary"]
        out.append(f"Shared chains in fewer haplotypes than their chromosome has (10_groups/groups.dosage.tsv): {len(dos)}, {Mb(sum(int(r[1]) for r in dos))}; settled by " + ", ".join(f"{k} {v}" for k, v in sorted(K.items())) + ".")
        if arb: al.append(f"{len(arb)} shared chains whose haplotypes nothing separates: {', '.join(arb[:12])}{' ...' if len(arb) > 12 else ''}. Each is a guess. Test with graph position and interior depth, then name the haplotypes with a shared_in edit or unassign the chain (D14).")
    forks = f"{w}/10_groups/chain_forks.txt"
    if os.path.exists(forks):
        n = sum(1 for l in open(forks) if l.startswith("HUB")); b = sum(1 for l in open(forks) if l.startswith("BUBBLE"))
        if b: out.append(f"{b} BUBBLE rows in 10_groups/chain_forks.txt: 2x-class hubs that read under 2x on the chain itself (hub_total), so allele bubbles, not collapses. No action.")
        if n: al.append(f"{n} HUB rows in 10_groups/chain_forks.txt: 2x unitigs in a chain whose other exit reaches a homolog's chain, reading 2x on the chain itself (or with no depth to say). "
                        "Read them before going on: a break costs a read mapping (D04, D06).")
    G = {r[0]: r[2] for r in rows(f"{w}/10_groups/groups.tsv")}
    HC = collections.defaultdict(list)
    for r in rows(f"{w}/10_groups/hub_cores.tsv"): HC[r[0]].append(r)
    if HC:
        fmt = lambda kv: f"{kv[0]} ({sum(int(r[6]) for r in kv[1])} kb, {G.get(kv[0], '?')})"
        hc = sorted(HC.items(), key=lambda kv: -sum(int(r[6]) for r in kv[1])); yes = [kv for kv in hc if any(r[-1] == "yes" for r in kv[1])]; rest = [kv for kv in hc if kv not in yes]
        rest = [kv for kv in rest if G.get(kv[0]) != "shared" or any(r[-1] == "check" for r in kv[1])]   # shared since (place_cores.py): the core is on both haplotypes
        share = [kv for kv in rest if any(r[-1] == "share" for r in kv[1])]; chk = [kv for kv in rest if kv not in share and any(r[-1] == "check" for r in kv[1])]; no = [kv for kv in rest if kv not in share + chk]
        if yes: al.append(f"{len(yes)} chains classed single-copy hold a breakable core of 2x unique reads (10_groups/hub_cores.tsv): " + ", ".join(map(fmt, yes[:15])) + (" ..." if len(yes) > 15 else "")
                          + ". Each is a collapsed hub whose arms read 1x on MAPQ 0 reads. Unless a chain is already shared, break it at break_left/break_right, mark the core shared, and `reset 06_evidence --remap` in one round (D04, D06, D14).")
        al += hub_share_check(share, chk, fmt)
        if no: al.append(f"{len(no)} chains classed single-copy hold a 2x unique-read core that no D04 break can separate cleanly (10_groups/hub_cores.tsv): "
                         + ", ".join(f"{fmt(kv)[:-1]}, core_2x_frac {max(float(r[13]) for r in kv[1]):.2f})" for kv in no[:15]) + (" ..." if len(no) > 15 else "")
                         + ". Even cut at the run's edges (inside the unitigs where needed), the freed piece would read 2x in under 75% of its windows: the run is patchy or short. "
                         "Each chain's core is missing from one haplotype as placed. The choice is D14's: leave it on one haplotype, or mark the chain shared and duplicate its 1x arms; weigh the genes on each.")
    RS = [r for r in rows(f"{w}/10_groups/groups.rescued.tsv") if r[4] in ("collapsed", "redundant")]
    al += rescue_alarms(w)
    if RS:
        k = collections.defaultdict(list)
        for r in RS: k[r[4]].append(r[0])
        out.append("Rescue left unassigned (10_groups/groups.rescued.tsv): " + "; ".join(f"{x} {len(v)} ({', '.join(v[:10])}{' ...' if len(v) > 10 else ''})" for x, v in sorted(k.items()))
                   + ". collapsed: a breakable 2x unique-read core, both haplotypes, for D06 to break (10_groups/hub_cores.tsv). redundant: a near-copy of sequence every group already holds.")
    # one haplotype per group at ploidy 1, so no copies to find; a table left from a ploidy-2 run is stale (soybean soy123, 2026-12)
    if int(c["ploidy"]) >= 2: al += copies_alarm(w, "10_groups/group_copies.tsv", "D06, D14")
    for f, lab in ((f"{w}/10_groups/rescue_preview.txt", "Rescue preview (hic_allele_rescue off; what it would place, in 10_groups/rescue_preview/" + ("; diploids only, so not an option here" if int(c["ploidy"]) > 2 else "") + ")"), (f"{w}/10_groups/genes_placed.txt", "Genes in the groups")):
        if os.path.exists(f): out.append(f"{lab}: " + " ".join(open(f).read().split()))
    gp = f"{w}/10_groups/genes_placed.txt"
    if os.path.exists(gp) and int(c["ploidy"]) <= 2 and not (s.get("hic_allele_rescue") if isinstance(s, dict) else False):
        m = re.search(r"short genes made whole: (\d+) of (\d+)", open(gp).read())
        if m and int(m.group(1)) >= max(10, 0.1 * int(m.group(2))):
            al.append(f"The Hi-C allele rescue would make {m.group(1)} of {m.group(2)} short genes whole (10_groups/genes_placed.txt). If D04 did not settle it, decide now: "
                      "record D05 with `--set hic_allele_rescue=true` and `reset 07_group --keepDecision`, which keeps that setting (stages 05-06 already made its pairs). Later, it costs everything from here.")
    if os.path.exists(f"{w}/10_groups/eval_groups.txt"): out.append("Reference alarm table: 10_groups/eval_groups.txt. It says where to look, never what to change." if os.path.getsize(f"{w}/10_groups/eval_groups.txt") else "Reference alarm table: none, as eval_groups.py failed (logs/07_group.log); the groups do not rest on it.")
    return out, al
def arm_versions(w, collapsed, built=False):
    """Paths between two chain ends that differ by an insert (13_scaffold/bridges/arms.tsv, bubble_arms.py), with the reads over it. Stage 08: against the first-ranked
    path. built, stage 10 of a collapsed sample: against the arm that assign_arms2.py took; one chosen by hand is no alarm. Listed: 1 kb or more, or more reads on the path not taken. Returns lines and alarms."""
    f = "13_scaffold/bridges/arms.tsv"; bare = lambda e: e[:-1].split(".g")[0] + e[-1]; J = collections.OrderedDict(); show = collections.OrderedDict(); bad = []
    for r in rows(f"{w}/{f}"):
        if len(r) > 9: J.setdefault((r[0], r[1]), []).append(r)
    took = [((bare(r[0]), bare(r[1])), r[3], r) for r in rows(f"{w}/12_shared/choices.tsv")] if built else [(k, v[0][2], v[0]) for k, v in J.items()]
    for k, path, row in took:
        v = J.get(k)
        if not v: continue
        if path == v[0][2]: K = [(r[2], r[3], r[4], r[5], float(r[7]), float(r[8])) for r in v]
        else: K = [(r[3], r[2], r[5], r[4], float(r[8]), float(r[7])) for r in v if r[3] == path]   # another version than the first: only their pair was compared
        for mine, other, a, b, x, y in K:
            t = f"{row[0]} to {row[1]}: {mine} ({int(a):,} bp of its own, {x:g} reads) taken, {other} ({int(b):,} bp, {y:g} reads) not"; twice = not built and v[0][9] == "shared"
            if twice: t += "; another junction can take the same arm, so some of these reads may be its own"
            if not collapsed and not {e[:-1] for e in mine.split(",")} - {e[:-1] for e in other.split(",")}: t += "; the taken path has no chain of its own"
            if max(int(a), int(b)) >= 1000 or y > x and y >= 3: show.setdefault((row[0], row[1], a, b, x, y), []).append(t)   # in a tangle many paths differ in the same way
            if y >= 3 and y >= 2 * x and not twice and not (built and (row[8].startswith("edit:") or any(p == other and r is not row for q, p, r in took if q == k))): bad.append((t, row, mine, other))
    if not show: return [], []
    show = [v[0] + (f"; {len(v) - 1} more paths differ in the same way" if len(v) > 1 else "") for k, v in sorted(show.items(), key=lambda kv: -max(int(kv[0][2]), int(kv[0][3])))]
    out = [f"Paths between the same two ends that differ by an insert of 1 kb or more, or where the one not taken has more reads over the difference ({f}): {len(show)}. Reads are those over the edges of what differs, not at the seams:"] + [f"- {t}" for t in show[:15]]
    if len(show) > 15: out.append(f"- ... and {len(show) - 15} more in the table")
    if collapsed: how = "To take the other one, give the junction a row in edits/arms.tsv: end_a, end_b, path, reason; stage 10 reads it (D15)."
    else: how = "To take the other one, give a chain that only the taken path has a row `<chain><TAB>drop<TAB>.<TAB>reason` in edits/group_edits.tsv, then `reset 08_bridges`: no other junction can use that chain then (D07). A taken path with no chain of its own cannot be exchanged this way."
    out.append(how)
    return out, [f"{len(bad)} junction{'s' if len(bad) > 1 else ''} where the path not taken has at least twice the reads over what differs: " + "; ".join(t for t, *_ in bad[:8]) + (" ..." if len(bad) > 8 else "") + ". " + how] if bad else []
def r_bridges(w, c, s):
    B = list(rows(f"{w}/12_shared/graph.bridges.tsv")); y = sum(r[2] == "yes" for r in B); T = list(rows(f"{w}/12_shared/graph.tips.tsv"))
    al = []; cl = f"{w}/12_shared/copies.log"; wn = [l for l in open(cl) if l.startswith("# WARNING")] if os.path.exists(cl) else []
    if wn: al.append(f"{len(wn)} warnings in 12_shared/copies.log about the haplotypes given to shared chains, such as a graph link into a haplotype that was left out. Read them (D14).")
    if int(c["ploidy"]) >= 2: al += copies_alarm(w, "12_shared/group_copies.tsv", "a group edit and `reset 08_bridges`, or an unplace row at D09")
    ec = list(rows(f"{w}/10_groups/final.edit_conflicts.tsv"))
    if ec: al.append(f"{len(ec)} group edits put a chain in a group with its own allele (10_groups/final.edit_conflicts.tsv): " + ", ".join(f"{r[0]} with {r[2]} in {r[1]} ({int(r[3])/1e6:.2f} Mb" + (f", depth there {r[6]}x and {r[7]}x" if len(r) > 7 and "." not in r[6:8] else "") + ")" for r in ec[:6])
                     + ". Hi-C grouping never does this. Either the edit moved the wrong chain: tile the alleles and follow the graph paths before keeping it (D05, 'A chromosome in three clusters'). Or this haplotype holds the sequence twice: then each copy reads "
                     + (f"about one haplotype's depth ({float(s['hap_depth']):.0f}x)" if isinstance(s, dict) and s.get("hap_depth") else "one haplotype's depth") + ", and Hi-C and the graph run on from one chain into the other (D05, 'A duplication inside one haplotype').")
    co = list(rows(f"{w}/10_groups/final.edit_cores.tsv")); un = [r for r in co if r[0] == "unshared"]; ap = [r for r in co if r[0] == "cut_apart"]
    if un: al.append(f"{len(un)} group edit{'s take a chain' if len(un) != 1 else ' takes a chain'} out of shared (10_groups/final.edit_cores.tsv): "
                     + ", ".join(f"{r[1]} ({int(r[6])/1e6:.2f} Mb) to {r[4] if r[4] != '.' else 'no group'}" + (f", one of {r[7]} pieces of a broken chain" if int(r[7]) > 1 else "") for r in un[:6])
                     + ". The other haplotype loses its copy. A row written before D04 broke the chain now names its first piece alone: check its depth (11_ont_chains/chain_class.tsv), and drop the row if it reads 2x (D14).")
    if ap: al.append(f"Group edits part the two sides of {len(ap)} unitig cut{'s' if len(ap) != 1 else ''} (10_groups/final.edit_cores.tsv): " + ", ".join(f"{r[1]} in {r[4]} and {r[2]} in {r[5]}" for r in ap[:6])
                     + ". They were one unitig: move both, or neither (D06).")
    wm = list(rows(f"{w}/10_groups/final.with_moved.tsv"))
    if wm: al.append(f"{len(wm)} group edit{'s' if len(wm) != 1 else ''} name a chain with `with:` that the edits then moved (10_groups/final.with_moved.tsv): "
                     + ", ".join(f"{r[0]} {r[1]} with:{r[2]} went to {r[3]}, but {r[2]} is now in {r[4]}" for r in wm[:6])
                     + ". `with:` means the named chain's group or chromosome at stage 07, before any edit. Check each row: if it meant where the named chain ends up, name a chain that stays put and `reset 08_bridges --keepDecision`; if it meant the stage 07 group (one another row empties), say so at D05 (D05, D14).")
    tel = {r[0]: r[4] for r in rows(f"{w}/12_shared/telomeres.tsv") if len(r) > 4}; TT = collections.defaultdict(list)   # tips whose free end is telomeric, by tip chain
    for r in T:
        tip = r[2].split(",")[-1]
        if tel.get(tip[:-1], "--")[tip[-1] == "+"] == "T" and f"{r[0]} ({r[1]})" not in TT[tip[:-1]]: TT[tip[:-1]].append(f"{r[0]} ({r[1]})")
    tt = (f"Telomeric tips: {len(TT)} chain{'s' if len(TT) != 1 else ''} with a telomere at the free end, each with the ends whose paths reach it: "
          + "; ".join(f"{c} from {', '.join(v[:6])}{' ...' if len(v) > 6 else ''}" for c, v in sorted(TT.items())[:15]) + ("; ..." if len(TT) > 15 else "") + ". " if TT
          else "None of them ends in a telomere. " if tel else "")
    notes = [f"Bridges: {len(B)}, within a group {y}. Tips: {len(T)} (12_shared/graph.tips.tsv). {tt}A telomeric tip needs a graph link and a free end: add it to edits/group_edits.tsv and edits/order_links.tsv, then `reset 08_bridges`."]
    CB = [r for r in rows(f"{w}/13_scaffold/bridges/choices.tsv") if len(r) > 8 and r[8] != "."]; weak = [r for r in CB if r[6] == "0"]
    if weak: notes.append(f"Junctions with more than one path: {len(CB)}. At {len(weak)} of them no read runs through the whole of the first-ranked path (full_reads 0 in 13_scaffold/bridges/choices.tsv). "
                          "Paths are ranked by the reads over the places where they differ, and paths that differ by a few bases by unitig name unless one has twice the reads. The seam counts in the table change from run to run: do not take them as evidence for a path.")
    vo, va = arm_versions(w, isinstance(s, dict) and str(s.get("collapsed", "false")).lower() == "true"); notes += vo; al += va
    bp = f"{w}/12_shared/graph.beyond.tsv"; far = [r for r in rows(bp) if r[2] == "yes" and r[6] != "0"]   # ends both joined already need no longer path
    for l in open(bp) if os.path.exists(bp) else ():
        if l.startswith("# not searched"): notes.append(f"Paths longer than `hops` were {l[2:].split(' (')[0]}: the graph is too tangled there, and 12_shared/graph.beyond.tsv may lack pairs of ends (D07).")
    if far: al.append(f"The search for bridges stopped at its limit (hops) short of {len(far)} pair{'s' if len(far) != 1 else ''} of ends in one group that a longer path connects, one end or both without a link or bridge to their group (12_shared/graph.beyond.tsv): "
                      + ", ".join(f"{r[0]} to {r[1]} ({r[3]} chains, {Mb(int(r[5]))})" for r in far[:8]) + (" ..." if len(far) > 8 else "")
                      + ". No stage uses these paths, so such a pair stays a gap. If the ends belong together, record D07 with a higher `--set hops=N` and `reset 08_bridges --keepDecision` (SETTINGS, `hops`).")
    path = "13_scaffold/bridges/outer/anchors.tsv"
    panel = list(rows(f"{w}/{path}"))
    if panel:
        ranked = [r for r in panel if r[3] == "1"]
        seen = {tuple(r[:2]) for r in panel if int(r[12]) > 0}   # junctions where a read reaches both outer flanks of some path
        moved = [r for r in ranked if r[4] == "0"]; changed = [r for r in moved if tuple(r[:2]) in seen]
        impossible = [r for r in ranked if r[8] == "0"]
        supported = sum(int(r[12]) > 0 for r in ranked)
        notes.append(f"Of {len(ranked)} top-ranked paths, {supported} had qualifying outer reads "
                     f"and {len(impossible)} lacked testable flanks. See {path} for all paths. "
                     "The wider targets are for review only. Check the actual stage 10 arm choice separately.")
        if len(moved) > len(changed):
            notes.append(f"Extended targets also change the ranking at {len(moved) - len(changed)} junctions where no path has a qualifying outer read "
                         f"(ranked 1 and expanded_best 0 in {path}). These reads cannot settle them, so they are counted, not raised.")
        def preview(items):
            return ", ".join(f"{r[0]} to {r[1]}" for r in items[:5])
        if changed:
            al.append(f"Extended targets change the ranking at {len(changed)} "
                      f"junction{'s' if len(changed) != 1 else ''} ({preview(changed)}). "
                      "Compare paths and outer anchors at D07 before relying on seam counts." + (" To set the arm yourself, give the junction a row in edits/arms.tsv: end_a, end_b, path, reason, the first three as in the table; stage 10 reads it (D15). The table names a shared chain without its copy: where both haplotypes have the junction, write the copy (chain7.g03+ for the one in g03)." if isinstance(s, dict) and str(s.get("collapsed", "false")).lower() == "true" else ""))
        alternatives = [r for r in panel if r[3] == "0" and int(r[12]) > 0]
        if alternatives:
            al.append(f"Qualifying outer reads support {len(alternatives)} alternative "
                      f"path{'s' if len(alternatives) != 1 else ''} ({preview(alternatives)}). "
                      "Check competing placements even where the ranking is unchanged.")
        invalid = [r for r in panel if r[5] != "known"]
        if invalid:
            al.append(f"Unknown or overlong overlaps affect {len(invalid)} bridge "
                      f"candidate{'s' if len(invalid) != 1 else ''} ({preview(invalid)}). "
                      "Check the broken chains and graph edges.")
    return notes, al
def inward_telomeres(order, tel):
    """(group, chain+orientation, chains beyond it) for each telomeric chain end that faces other chains of its group's order.
    A telomere ends an arm, so chains beyond it are misplaced, or the telomeric chain is. hic_order.py rewards an outward telomere but never
    penalises an inward one, so the search can trade it away silently (WatsonsChoice g17: chain0135.g17- with 9 chains beyond)."""
    T = {r[0]: r[4] for r in rows(tel)}; O = collections.defaultdict(list); out = []
    for r in rows(order):
        if r[1] != ".": O[r[0]].append((r[2], r[3]))
    for g, v in sorted(O.items()):
        for k, (ch, o) in enumerate(v):
            t = T.get(ch, "--")
            if len(t) < 2: continue
            left, right = (t[0], t[1]) if o == "+" else (t[1], t[0])
            if left == "T" and k > 0: out.append((g, ch + o, k))
            if right == "T" and k < len(v) - 1: out.append((g, ch + o, len(v) - 1 - k))
    return out
RUN_MIN_BP, RUN_MAX_LLR = 1_000_000, -2000.0   # fitted to one citrus build (14Q044); the LLR is raised with Hi-C depth (cli.llr_scale, D09)
def run_orientation_alarms(w, minBp=RUN_MIN_BP, maxLLR=None):
    """Runs whose hic_orientation_llr (12_shared/order_runs.tsv, for the search's order.raw.tsv) says Hi-C alone prefers them flipped in
    place: a lead to check at D09 ("Runs Hi-C would flip"), not proof. Terminal runs with an outward telomere are skipped (the value leaves
    out the telomere bonus); a run an order edit has flipped against the rest of its group is reported, not alarmed. Returns (lines, alarms)."""
    R = [r for r in rows(f"{w}/12_shared/order_runs.tsv") if len(r) >= 8]
    if not R: return [], []
    if maxLLR is None:
        from . import cli; maxLLR = RUN_MAX_LLR * cli.llr_scale(w)
    def order(p):
        O = collections.defaultdict(list)
        for r in rows(p):
            if len(r) >= 4 and r[1] != ".": O[r[0]].append((r[2], r[3], int(r[4]) if len(r) > 4 and r[4].isdigit() else 1))
        return O
    O, F = order(f"{w}/12_shared/order.raw.tsv"), order(f"{w}/12_shared/order.tsv")
    T = {r[0]: r[4] for r in rows(f"{w}/12_shared/telomeres.tsv") if len(r) > 4}
    call = {(r[0], r[3]): r[4] for r in rows(f"{w}/10_groups/groups.rescued.tsv") if len(r) > 4}   # a call holds only in the group it placed
    dens = {r[0]: r[2] for r in rows(f"{w}/12_shared/chain_stats.tsv") if len(r) > 2}
    edited = {r[2] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 5 and r[1] == "order"}
    links = [(r[0], r[1]) for r in rows(f"{w}/12_shared/order_links.tsv") if len(r) > 1]
    fl = {"+": "-", "-": "+"}
    def telomeric(ch, o, side):   # is the left ("L") or right ("R") end of chain ch, as oriented, telomeric?
        t = T.get(ch, "--")
        if len(t) < 2: return False
        return ((t[0], t[1]) if o == "+" else (t[1], t[0]))[0 if side == "L" else 1] == "T"
    def flipped(g, inside):   # does order.tsv flip the run against the rest of the group (bp-weighted)? None if it splits the run
        fo = {c: o for c, o, _ in F.get(g, [])}
        def same(cs):
            v = [(fo[c] == o, n) for c, o, n in cs if c in fo]
            return None if not v else sum(n for x, n in v if x) * 2 > sum(n for _, n in v)
        ins = {fo.get(c) == o for c, o, _ in O[g] if c in inside and c in fo}
        if len(ins) != 1: return None
        rest = same([x for x in O[g] if x[0] not in inside])
        return rest is not None and rest != ins.pop()
    out, al = [], []
    for r in R:
        g, first, lastc, bp, llr = r[0], r[2], r[3], int(r[5]), float(r[6])
        if bp < minBp or llr >= maxLLR: continue
        names = [c + o for c, o, _ in O.get(g, [])]
        if first not in names or lastc not in names or names.index(first) > names.index(lastc): continue
        ia, ib = names.index(first), names.index(lastc); run = O[g][ia:ib + 1]
        if (ia == 0 and telomeric(*run[0][:2], "L")) or (ib == len(names) - 1 and telomeric(*run[-1][:2], "R")): continue
        inside = {c for c, _, _ in run}; ingroup = {c for c, _, _ in O[g]}; faces = {}   # chain end -> the chain end it faces in the order
        for (x, ox, _), (y, oy, _) in zip(O[g], O[g][1:]): faces[x + ox] = y + fl[oy]; faces[y + fl[oy]] = x + ox
        cross = []
        for e1, e2 in links:   # same-group links rewarded by the search, one end inside the run and one outside, not honoured
            if (e1[:-1] in inside) == (e2[:-1] in inside) or not {e1[:-1], e2[:-1]} <= ingroup or faces.get(e1) == e2: continue
            ein, eout = (e1, e2) if e1[:-1] in inside else (e2, e1); h = faces.get(ein)
            if h and h[:-1] in inside:   # a graph link inside the run holds the end
                c = h[:-1]; why = f" ({c}: rescue call {call[(c, g)]}, {dens.get(c, '?')} unique pairs/Mb)" if (c, g) in call else ""
                cross.append(f"{eout} -> {ein} not honoured, {ein} faces {h}{why}")
            else: cross.append(f"{eout} -> {ein} not honoured, {ein} at a Hi-C-only gap")
        res = [f"{c} ({call[(c, g)]})" for c, _, _ in run if (c, g) in call]
        what = (f"{g} run {r[1]} ({first}..{lastc}, {bp / 1e6:.1f} Mb): Hi-C alone prefers it flipped in place by {-llr:,.0f} (12_shared/order_runs.tsv)"
                + (f"; allele-rescued chains in it: {', '.join(res)}" if res else "") + (f"; links across its ends: {'; '.join(cross)}" if cross else "") + ".")
        fx = flipped(g, inside) if g in edited else False
        if fx is not False: out.append(f"Run orientation, {what} An order edit for {g} " + ("flips it against the rest of the group." if fx else "splits it, or order.tsv is missing: check that it addresses this run."))
        else: al.append(f"Run orientation: {what} Its junctions to the rest of the group rest on Hi-C alone. Split the value by pair class "
                        "(scripts/review/run_contrib.py) and confirm it with evidence other than projected pairs before editing the order (D09, 'Runs Hi-C would flip').")
    return out, al
def order_bonus_line(w, s):
    """the link and telomere bonuses stage 09 searched with, and where they came from (cli.order_bonus)"""
    s = s if isinstance(s, dict) else {}; f = f"{w}/state/order_bonus.json"; d = json.load(open(f)) if os.path.exists(f) else None
    pin = lambda v: v not in (None, "auto")
    lb = float(s["link_bonus"]) if pin(s.get("link_bonus")) else (d["bonus"] if d else None)
    if lb is None: return None
    tb = float(s["tel_bonus"]) if pin(s.get("tel_bonus")) else lb
    why = ("link_bonus set in config.yaml or by a decision" if pin(s.get("link_bonus")) else
           f"{d['source']}, H = {d['hic_density']:,.0f} pairs/Mb" if "hic_density" in d else d["source"])
    return (f"Order bonuses: link {lb:,.0f}, telomere {tb:,.0f} ({why}" + ("; tel_bonus set" if pin(s.get("tel_bonus")) else "")
            + "). They must outweigh the Hi-C differences between orders, which grow with library depth (SETTINGS, `link_bonus`).")
def left_out_twin_lines(w):
    """Stage 09: (lines, alarms) on chains left out whose near-identical twin is placed on one haplotype (review/left_out_twins.py). An alarm where the graph
    leads from the gap on the other haplotype to the chain."""
    f = "12_shared/left_out_twins.tsv"; R = list(rows(f"{w}/{f}")); sure = [r for r in R if r[11] not in (".", "none")]; rest = [r for r in R if r not in sure]; G = collections.defaultdict(list)
    for r in sure: G[tuple(r[8:11])].append(r)
    out = [f"Chains left out though the reads give them a copy of their own beside a near-identical twin that is placed ({f}), with no gap found that the graph leads from: {len(rest)}, {Mb(sum(int(r[1]) for r in rest))}: "
           + ", ".join(f"{r[0]} (twin {r[3]} in {r[4]}" + (f"; perhaps the gap in {r[8]} between {r[9]} and {r[10]}" if r[8] != "." else "") + ")" for r in rest[:8]) + (", ..." if len(rest) > 8 else "") + ". D16 looks at them again."] if rest else []
    if not G: return out, []
    return out, [f"A gap on one haplotype where chains left out would fit, whose near-identical twins are placed on another haplotype ({f}): "
                 + "; ".join(f"{g}, between {x} and {y}: " + ", ".join(f"{r[0]} ({int(r[1]) // 1000} kb, twin of {r[3]} in {r[4]})" for r in v) for (g, x, y), v in list(G.items())[:8]) + ("; ..." if len(G) > 8 else "")
                 + ". Hi-C has almost no unique pair to group such chains with, so the haplotype lacks the stretch and its genes. Follow the graph from the gap: it may name more chains, and a chain between the two may be in the way. Then add the chains to the group and `reset 08_bridges` (D09)."]
def unassigned_paths(w):
    """(lines, alarms): neighbours in the order that a bridge joins through a chain the group edits took out of its group. Unassigned means no place of its own:
    it may still be a path, as connectors are, so where the chain itself is wrong the edit has to say `drop` (D06)."""
    fin = {r[0]: r[2] for r in rows(f"{w}/10_groups/final.tsv")}; T = {r[0] for r in rows(f"{w}/10_groups/groups.tsv") if r[2] != "unassigned" and fin.get(r[0]) == "unassigned"}
    if not T: return [], []
    B = collections.defaultdict(list); O = collections.defaultdict(list); every = []; some = []; fl = {"+": "-", "-": "+"}
    for r in rows(f"{w}/12_shared/graph.bridges.tsv"): B[frozenset(r[:2])].append({x[:-1] for x in r[3].split(",")})
    direct = {frozenset(r[:2]) for r in rows(f"{w}/12_shared/order_links.tsv") if r[2] == "direct"}
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] != ".": O[r[0]].append((int(r[1]), r[2], r[3]))
    for g, v in sorted(O.items()):
        v.sort()
        for (_, x, a), (_, y, b) in zip(v, v[1:]):
            k = frozenset((x + a, y + fl[b])); P = B.get(k, []); via = [p for p in P if p & T]
            if via and k not in direct: (every if len(via) == len(P) else some).append(f"{g} {x + a} to {y + fl[b]} through {', '.join(sorted(set().union(*via) & T))}" + ("" if len(via) == len(P) else f" ({len(via)} of {len(P)} paths)"))
    say = lambda v: "; ".join(v[:8]) + (" ..." if len(v) > 8 else "")
    return ([f"Neighbours with a path through a chain that the group edits left unassigned, and others without it, {len(some)}: {say(some)}. Stage 10 chooses (D15)."] if some else []), \
           ([f"{len(every)} pair{'s' if len(every) != 1 else ''} of neighbours {'are' if len(every) != 1 else 'is'} joined only through a chain that the group edits left unassigned: {say(every)}. An unassigned chain can still be a path. If it only lacks a place of its own, this is right. "
              "If the chain itself is wrong, or a minority version, change its row to `drop` and `reset 08_bridges` (D06)."] if every else [])
def r_order(w, c, s):
    out = []; al = []
    b = None if os.path.exists(f"{w}/12_shared/order_flags.tsv") else order_bonus_line(w, s)   # count has no bonuses: links hold
    if b: out.append(b)
    tel = f"{w}/12_shared/telomeres.tsv"
    if os.path.exists(tel):
        fin = inward_telomeres(f"{w}/12_shared/order.tsv", tel); raw = inward_telomeres(f"{w}/12_shared/order.raw.tsv", tel)
        if fin: al.append("Telomeres facing into the chromosome in 12_shared/order.tsv: " + ", ".join(f"{g} {x} with {n} chain{'s' if n > 1 else ''} beyond it" for g, x, n in fin)
                          + ". A telomere ends an arm: the chains beyond it are misplaced, or the telomeric chain is. Check the graph links and the homolog's order there (D09).")
        gone = [x for x in raw if x[:2] not in {f[:2] for f in fin}]
        if gone: out.append("Inward telomeres in the search's order that the order edits removed: " + ", ".join(f"{g} {x}" for g, x, _ in gone) + ".")
    o, a = left_out_twin_lines(w); out += unchecked_links(w) + o; al += a; o, a = ring_lines(w); out += o; al += a
    HL = list(rows(f"{w}/12_shared/hand_links.tsv")); bad = [r for r in HL if r[0] != "old_name"]; old = [r for r in HL if r[0] == "old_name"]
    if bad:
        say = {"gone": lambda r: f"{r[1]} names no chain here" + (f" (now {r[4]})" if r[4] != "." else "") + f", so its link to {r[2]} does nothing",
               "moved_end": lambda r: f"{r[1]} to {r[2]}: the graph has that link at {r[4]}, the old chain's right end",
               "against_cut": lambda r: f"{r[1]} to {r[2]} outranks the unitig cut {r[1]}|{r[5]}"}
        al.append(f"Hand-made links in edits/order_links.tsv name the wrong end, or none, at {len(bad)} place{'s' if len(bad) != 1 else ''} (12_shared/hand_links.tsv): " + "; ".join(say[r[0]](r) for r in bad[:6]) + ("; ..." if len(bad) > 6 else "")
                  + ". After a D04 break the old name is the first piece alone. Correct or drop each row, then `reset 09_order --keepDecision` (D09).")
    if old: out.append("Hand-made links at the right end of a broken chain's first piece, with no graph link to say which end was meant (12_shared/hand_links.tsv): " + ", ".join(f"{r[1]} to {r[2]} (or {r[4]})" for r in old[:6]) + ". Right if written since the break.")
    for f, lab in ((f"{w}/12_shared/eval_order.txt", "Reference alarm"),):
        if os.path.exists(f): out.append(f"{lab}: " + (open(f).read().splitlines() or ["none, as eval_order.py failed (logs/09_order.log); the order does not rest on it"])[-1])
    o2, a2 = unassigned_paths(w); out += o2; al += a2
    N = collections.defaultdict(list)
    for r in rows(f"{w}/12_shared/order.tsv"): N[r[0]].append(r)
    N = {g: v for g, v in N.items() if all(r[1] == "." for r in v)}
    if N: al.append(f"{len(N)} group{'s have' if len(N) != 1 else ' has'} no chain that can be ordered, for want of a link, a telomere and Hi-C pairs, and will have no scaffold: " + "; ".join(f"{g} ({len(v)} chain{'s' if len(v) != 1 else ''}, {Mb(sum(int(r[4]) for r in v))})" for g, v in N.items())
                    + ". It is no haplotype of its own: look at what grouping made it from (D05), or leave its chains unplaced (D09).")
    o2, a2 = passed_paths(w); out += o2; al += a2
    WT = sorted(rows(f"{w}/12_shared/written_twice.tsv"), key=lambda r: -int(r[3])); SQ = [r for r in WT if r[6:] == ["sequence"]]; WT = [r for r in WT if r not in SQ]
    tw = lambda v: "; ".join(f"{r[0]} {r[1]}|{r[2]} {int(r[3]) / 1e3:.0f} kb" + (f" ({r[4]} between, {int(r[5]) / 1e3:.0f} kb)" if r[4] != "0" else "") for r in v[:10]) + ("; ..." if len(v) > 10 else "")
    if WT:
        al.append(f"This order writes {len(WT)} graph overlap{'s' if len(WT) != 1 else ''} twice, {sum(int(r[3]) for r in WT) / 1e3:,.0f} kb (12_shared/written_twice.tsv): two chains whose facing ends are the same sequence, "
                  "not joined by a link. Genes there will count as duplicated, and the size and gap count are too high. " + tw(WT)
                  + ". A chain between them is usually the other arm of a bubble, or belongs elsewhere: unplace it, or join the two in edits/order_links.tsv. Neighbours with nothing between have lost a bridge, often because a chain that should serve both haplotypes was put in one group (D09).")
    nb = [r for r in SQ if r[4] == "0"]; far = [r for r in SQ if r[4] != "0"]
    if nb:
        al.append(f"{len(nb)} pair{'s' if len(nb) != 1 else ''} of neighbours {'have' if len(nb) != 1 else 'has'} the same sequence at the facing ends with no graph link between them, {sum(int(r[3]) for r in nb) / 1e3:,.0f} kb (12_shared/written_twice.tsv): {tw(nb)}. "
                  "As it stands, the build holds each on both sides of a gap. Most are one stretch that both chains reach into. 12_shared/overlap_joins.edits.tsv has the row that joins each: check it, then copy it into edits/order_links.tsv (D10).")
    ch = [r for r in rows(f"{w}/12_shared/overlap_joins.edits.tsv") if "CHECK: " in r[-1]]
    if ch: al.append(f"{len(ch)} of the ready-made rows in 12_shared/overlap_joins.edits.tsv may take the other haplotype's chain: " + "; ".join(f"{r[0]} {r[1]}: {r[3].split('CHECK: ')[1]}" for r in ch[:6])
                     + ". The end named there has no neighbour in its own group. Compare the two arrangements before copying the row (D10).")
    al += short_link_alarm(w)
    tu = list(rows(f"{w}/12_shared/order_turns.tsv"))
    if tu: al.append(f"Neighbours whose ends would be the same sequence if one lay the other way round (12_shared/order_turns.tsv): " + "; ".join(f"{r[0]} {r[1]}|{r[2]}, {int(r[3]) / 1e3:.0f} kb with {r[4].replace('+', ' and ')} turned" for r in tu[:6])
                     + ". Hi-C often cannot tell which way a short chain lies; the sequence can. Check the orientation, and join the two in edits/order_links.tsv if it holds (D09, D10).")
    if far: out.append(f"The same sequence at two facing ends, with chains between and no graph link (12_shared/written_twice.tsv): {tw(far)}. Often a repeat; a small chain between may belong elsewhere (D09).")
    XC = list(rows(f"{w}/12_shared/order_crosscheck.tsv"))
    HJ = collections.defaultdict(dict)   # stage 3's homolog-contradicted junctions, keyed as order_crosscheck.py writes them
    for r in rows(f"{w}/12_shared/order_junctions.tsv"):
        if len(r) > 13 and r[1] == "current" and r[13] not in (".", "0"): HJ[r[0]][frozenset((r[2], r[3]))] = f"{r[13]} homolog{'s' if r[13] != '1' else ''}, Hi-C {'confirms' if r[11] == 'yes' else 'weak'}"
    if os.path.exists(f"{w}/12_shared/order_crosscheck.tsv"):
        out.append(f"Order cross-check (a second search with shared-shared pairs at half weight; 12_shared/order_crosscheck.tsv): {len(XC)} group{'s' if len(XC) != 1 else ''} ordered differently"
                   + (": " + ", ".join(f"{r[0]} {r[1]} ({float(r[2]):+,.0f})" if r[2] != "." else f"{r[0]} {r[1]}" for r in XC) if XC else "") + ".")
        acc = {r[2] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 5 and r[1] == "order"}
        for r in XC:
            if r[1] == "better" and r[0] not in acc:
                al.append(f"In {r[0]} the cross-check search found an order the real search's own objective prefers by {float(r[2]):,.0f} (Hi-C alone {float(r[3]):+,.0f}; links {r[4]} -> {r[5]}): "
                          "the real search stopped in a local optimum. Compare the two orders' junctions; accept by copying the group's row from "
                          "12_shared/order_crosscheck.edits.tsv into edits/order_edits.tsv and `reset 09_order --keepDecision`, or record at D09 why not.")
            elif r[1] in ("disagrees", "worse"):   # "worse" in work directories from before 0.3.15
                js = [j for j in (r[8].split(",") if len(r) > 8 else []) if j and j != "."]
                why = []; hj = HJ.get(r[0], {})
                hit = [j for j in js if frozenset(j.split("|")) in hj]
                if hit: why.append("stage 3 found the homolog contradicting " + ", ".join(f"{j} ({hj[frozenset(j.split('|'))]})" for j in hit))
                if float(r[3]) > 0: why.append(f"Hi-C alone prefers the cross-check's order by {float(r[3]):+,.0f}")
                where = (f"at {', '.join(js)}" if js else f"(links lost {r[6]}, gained {r[7]})")
                if why and r[0] not in acc:
                    al.append(f"In {r[0]} the cross-check search disagrees with the real order {where}: the real order there rests on pairs between shared copies, which carry the other haplotype's Hi-C "
                              f"(real objective {float(r[2]):+,.0f} for the cross-check's order, Hi-C alone {float(r[3]):+,.0f}); and {'; and '.join(why)}. "
                              "Check each such junction against the homolog's order and the graph links there now, and record at D09 what you find. On two builds, "
                              "3 of the 4 groups the cross-check disagreed on held a junction later changed by hand, two only at D12 (a run's orientation, an inversion call). "
                              "The cross-check's own order is not the answer either: in one of the three it broke the right junction but put the run at the wrong end.")
                else:
                    out.append(f"- {r[0]}: the cross-check disagrees {where} (real objective {float(r[2]):+,.0f}, Hi-C alone {float(r[3]):+,.0f}); the real order there rests on shared-shared pairs"
                               + (": an order edit replaces this group's order, so check it settles these junctions." if r[0] in acc else ", with no other signal at the same junction."))
    E = list(rows(f"{w}/12_shared/order_edit_check.tsv")); SC = collections.defaultdict(dict)
    for r in rows(f"{w}/12_shared/order_edit_check.scores.tsv"): SC[r[1]][r[0]] = (float(r[3]), float(r[5]))
    for r in E:
        g = r[0]; d = SC.get(g, {})
        sc = (f"; search objective {d['edited'][0] - d['raw'][0]:+,.0f}, Hi-C alone {d['edited'][1] - d['raw'][1]:+,.0f}"
              + (" (search order without the unplaced chains)" if r[3] == "raw_less_unplaced" else "")) if "raw" in d and "edited" in d else "; not scored (different chains)"
        out.append(f"Order edits, {g} (12_shared/order_edit_check.tsv): links honoured {r[4]} -> {r[5]}; lost {r[6]}; gained {r[7]}" + (f"; lost with unplaced chains {r[9]}" if len(r) > 9 and r[9] != "." else "") + f"{sc}.")
        if r[6] != "." or r[8] != ".":
            why = ([f"lose links the search honoured ({r[6]})"] if r[6] != "." else []) + ([f"join neighbours at ends their link does not join: {r[8]}"] if r[8] != "." else [])
            al.append(f"The order edits in {g} " + " and ".join(why) + ". Check each chain's orientation in the row against order_links.tsv; a lost link is right only when the edit means to break it (D09).")
    u = f"{w}/12_shared/unhonoured.txt"
    if os.path.exists(u): out += ["Reference-free order tests (12_shared/unhonoured.txt):", "```"] + open(u).read().splitlines()[:25] + ["```"]
    every = sorted(glob.glob(f"{w}/12_shared/by_chrom/c*.log"))
    logs = [f for f in every if not re.search(r"\.(xcheck|stage3)\.log$", f)]   # the real search's, one per chromosome
    slow, capped = [], []
    for f in every:
        for l in open(f):
            if l.startswith("# order kernel not used"): slow.append(f"{os.path.basename(f)}: " + l[2:].strip())
            elif re.match(r"^# \S+: score tables need ", l): slow.append(f"{os.path.basename(f)}: " + l[2:].strip())
            elif f in logs and re.match(r"^# \S+: climbs stopped by the round cap", l): capped.append(l[2:].split(":")[0])
    if slow: al.append("The order search ran slowly (same orders, but days on groups of hundreds of chains): " + "; ".join(slow) + ".")
    if capped: al.append(f"The order search stopped at its round cap in {', '.join(capped)}, before it had settled: the order there may not be the best it can find "
                         "(hic_order.py --roundsPerChain, D09).")
    # random restarts of the order search, per group (hic_order.py): improved = the first search was a local optimum
    R = []; N = {}
    for f in logs:
        for l in open(f):
            m = re.match(r"^# (\S+): (\d+) ordered", l)
            if m: N[m.group(1)] = int(m.group(2))
            m = re.match(r"^# (\S+): restarts (\d+) of at most \d+ \(patience \d+\), improved (\d+), reached the best order (\d+)", l)
            if m: R.append((m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))))
    if R:
        imp = [f"{g} ({i} of {n})" for g, n, i, r in R if i]; none = [f"{g} ({N.get(g, '?')} chains)" for g, n, i, r in R if not r]
        out.append(f"Order restarts (12_shared/by_chrom/*.log): {len(R)} groups, {sum(n for _, n, _, _ in R)} restarts; improved the first search in {len(imp)}"
                   + (f": {', '.join(imp)}" if imp else "") + f". Groups no restart reached the best order: {len(none)}" + (f" ({', '.join(none[:12])})" if none else "") + ".")
        if imp: al.append(f"Random restarts found better orders than the first search in {', '.join(imp)}: the search has local optima there, so the order may still be one. "
                          "Read those groups' orientation_llr and position_llr (by_chrom/cN.order.tsv) before trusting junctions with small values (D09).")
    # the search's own line per group (hic_order.py 0.3.18): escapes after the first climb, margin, links and telomeres
    Q = []
    for f in logs:
        for l in open(f):
            m = re.match(r"^# (\S+): search: escapes improved the first climb by ([-\d.]+) .*?; margin ([-\w.]+) ", l)
            if m: Q.append((m.group(1), float(m.group(2)), m.group(3)))
    if Q:
        esc = [ f"{g} (+{d:,.0f})" for g, d, _ in Q if d > 0 ]
        tie = [ g for g, _, mg in Q if mg in ("0.0", "-0.0") ]
        out.append(f"Order search (12_shared/by_chrom/*.log): {len(Q)} groups; escapes improved the first climb in {len(esc)}" + (f": {', '.join(esc)}" if esc else "")
                   + f". Groups whose best single block move ties the order (margin 0): {len(tie)}" + (f" ({', '.join(tie[:12])})" if tie else "") + ".")
    o3, a3 = count_report(w) if os.path.exists(f"{w}/12_shared/order_flags.tsv") else stage3_report(w)
    if os.path.exists(f"{w}/12_shared/order_flags.tsv"): a3 += density_only(w, s)
    ro, ra = run_orientation_alarms(w); a3 += rdna_alarms(w); lo, la = left_out(w, "12_shared/order.left_out.tsv", c.get("sample")); o3 += lo + taken_out(w) + unplaced_paths(w); a3 += la
    return out + o3 + ro, al + a3 + ra
def count_report(w):
    """order_count.py (settings.order_method: count, D09): its flags, its uncertain junctions, and proposals from the homologs"""
    F = list(rows(f"{w}/12_shared/order_flags.tsv")); J = [r for r in rows(f"{w}/12_shared/order_junctions.tsv") if r[1] == "current"]; P = list(rows(f"{w}/12_shared/order_proposals.tsv"))
    acc = {r[2] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 5 and r[1] == "order"}; by = collections.defaultdict(list); al = []
    for g, k, t in (r[:3] for r in F):
        if k != "rdna_proposal" or g not in acc: by[k].append(f"{g}: {t}")
    val = [float(r[5]) for r in J if r[5] not in (".", "inf")]
    out = [f"Order by pair counts (order_method: count; 12_shared/order_count.log): {len(J)} junctions between runs, {sum(v < 5 for v in val)} with confidence under 5, {sum(5 <= v < 10 for v in val)} from 5 to 10. "
           f"{len(F)} flags (12_shared/order_flags.tsv), {len(P)} proposals from the homologs (12_shared/order_proposals.tsv)."]
    say = dict(ring="Links make a ring, so one had to be broken", telomere_inside="A telomere has chains linked beyond it", not_converged="The order search stopped before it had settled",
               hard_search="Few of the repeated searches came back to the best order, so a better one may exist", telomeres="More telomeric ends facing out than a scaffold has",
               telomere_against_hic="A telomere is held at an end against the Hi-C", link_against_hic="Hi-C speaks against a link that was kept", homolog_against="A homolog's joined sequence contradicts a junction", few_pairs="Neighbours with far fewer Hi-C pairs across their junction than neighbours show, whatever the confidence: look at the sequence between them")
    say.update(rdna_proposal="An order that joins two ends in ribosomal DNA scores higher once the missing part of the array is left out of the count. Not applied: check the join by the homologs, the graph and the telomeres, then copy the group's row from 12_shared/order_proposals.edits.tsv into edits/order_edits.tsv and `reset 09_order --keepDecision`",
               rdna_apart="Two ends in ribosomal DNA may be the two sides of one array, but this order keeps them apart")
    say.update(uncertain="Competing orders have similar scores", uncertain_turn="Run orientation is uncertain",
               link_left_out="Review competing end links", pile_up="Check duplicated sequence or a misjoin")
    decisions = list(rows(f"{w}/12_shared/order_decisions.tsv"))
    if decisions:
        counts = collections.Counter(r[3] for r in decisions)
        pending = collections.defaultdict(list)
        for g, x, y, status, reasons, *_ in decisions:
            if status == "review":
                pending[g].append(f"{x}|{y} ({reasons})")
        out.append(f"Before edits, including links within runs, {counts['accepted']} accepted joins, "
                   f"{counts['review']} for review across {len(pending)} groups, {counts['unplaced']} unplaced chains.")
        if pending or counts["unplaced"]:
            examples = ", ".join(f"{g} {v[0]}" for g, v in list(pending.items())[:5])
            al.append(f"Check 12_shared/order_decisions.tsv at D09 and record changes in edits/order_edits.tsv. {examples}")
    for k, v in by.items():
        if k in say: al.append(f"{say[k]} ({len(v)}): " + "; ".join(v[:8]) + (f"; {len(v) - 8} more in 12_shared/order_flags.tsv" if len(v) > 8 else "") + " (D09).")
        else: out.append(f"- {k.replace('_', ' ')} ({len(v)}): " + "; ".join(v[:12]) + ("; ..." if len(v) > 12 else ""))
    for r in P:
        out.append(f"- Proposal {r[0]} ({'accepted in edits/order_edits.tsv' if r[0] in acc else 'not accepted'}): move runs {r[2]}; homolog-supported junctions {r[3]} -> {r[4]}; created {r[5].replace(';', '; ')}.")
        if r[0] not in acc: al.append(f"The homologs support another order for {r[0]} that Hi-C cannot tell from the one found (12_shared/order_proposals.tsv). Accept it by copying its row from "
                                      "12_shared/order_proposals.edits.tsv into edits/order_edits.tsv, then `reset 09_order --keepDecision`; or record at D09 why not. D09.")
    return out, al
RDNA_SEES = "Found by exact motifs of plant 45S genes (18S, 5.8S, 25S): other organisms, and arrays the assembly left out, can give nothing"
def rdna_alarms(w):
    """stage 09: ribosomal DNA on both sides of a junction, or at two ends of a group that face something else (review/rdna_edges.py)"""
    R = list(rows(f"{w}/12_shared/order_rdna.tsv")); say = lambda v: ", ".join(f"{r[0]} {r[1]} with {r[2]} (gene copies {r[4]} and {r[5]})" for r in v[:8]) + (" ..." if len(v) > 8 else "")
    J = [r for r in R if r[3] == "joined" and r[6] == "one"]; T = [r for r in R if r[3] == "joined" and r[6] == "turned"]; A = [r for r in R if r[3] == "apart"]; K = [r for r in R if r[3] == "linked"]
    if not R: return []
    return ["Ribosomal DNA at chain ends (12_shared/order_rdna.tsv; copies reading towards the end/away from it): "
            + "; ".join(([f"on both sides of a junction, in one direction as in one array: {say(J)}"] if J else []) + ([f"on both sides of a junction, but turned against each other, so a chain there may lie the wrong way round: {say(T)}"] if T else [])
                        + ([f"on both sides of a junction joined by a link, which proves nothing if it is of reads alone (graph_overlap -1 in 12_shared/end_links.tsv): {say(K)}"] if K else [])
                        + ([f"at two ends of a group that are not joined, though they could be the two sides of one array: {say(A)}"] if A else []))
            + ". Megabases can be missing between such ends, so few Hi-C pairs across them is what a true join shows; a read there fits any copy and proves nothing. "
              f"Decide by the graph, the homologs and the telomeres (D09). {RDNA_SEES}."]
def rdna_gaps(w):
    """stage 11: gaps with ribosomal DNA on both sides, for the hand-over"""
    J = [r for r in rows(f"{w}/13_scaffold/rdna_gaps.tsv") if r[3] == "joined"]
    return [f"Gaps with ribosomal DNA on both sides (13_scaffold/rdna_gaps.tsv): {', '.join(r[1] for r in J)}. The N there can stand for megabases of one array: name them in the hand-over (D13). {RDNA_SEES}."] if J else []
def density_only(w, s, under=10):
    """chains the order is unsure of (position confidence under `under`), with no link to a neighbour and no telomere, that stage 11 will still place:
    build_scaffolds.py keeps any chain with enough Hi-C pairs inside itself, which says nothing about where it belongs. Chains an order row moved are left out"""
    s = s if isinstance(s, dict) else {}; pin = s.get("min_within"); f = f"{w}/state/hic_density.json"
    mw = float(pin) if pin not in (None, "auto") else json.load(open(f))["min_within"] if os.path.exists(f) else None
    if mw is None: return []
    dens = {r[0]: float(r[2]) for r in rows(f"{w}/12_shared/chain_stats.tsv")}; T = {r[0]: r[4] for r in rows(f"{w}/12_shared/telomeres.tsv") if len(r) > 4}
    hand = {r[2] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 5 and r[1] == "order"}; O = collections.defaultdict(list); v = []
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] != "." and len(r) > 8: O[r[0]].append(r)
    for g, R in O.items():
        for k, r in enumerate(R):
            linked = r[8] == "yes" or (k + 1 < len(R) and R[k + 1][8] == "yes")
            if linked or float(r[7]) >= under or dens.get(r[2], 0) < mw or "T" in T.get(r[2], "--") or (g in hand and r[6] == r[7] == "0"): continue
            v.append((int(r[4]), r[2], g, float(r[7]), dens[r[2]]))
    if not v: return []
    v.sort(reverse=True)
    return [f"{len(v)} chain{'s' if len(v) != 1 else ''}, {Mb(sum(x[0] for x in v))}, will be placed though the order is unsure of {'them' if len(v) != 1 else 'it'} (confidence under {under}, no link, no telomere): "
            + ", ".join(f"{c} in {g} ({n / 1e3:.0f} kb, confidence {q:.0f})" for n, c, g, q, _ in v[:12]) + (" ..." if len(v) > 12 else "")
            + f". The builder keeps any chain with {mw:,.0f} pairs/Mb or more within itself, wherever it stands. If nothing else supports the place, `unplace` the chain in edits/order_edits.tsv now; after stage 11 it costs a reset to here (D09)."]
def stage3_report(w):
    """stage 3 of hic_order.py (D09): proposals from the homologs where Hi-C is blind, and junctions a homolog contradicts"""
    out = []; al = []; st = f"{w}/12_shared/order_stage3.txt"
    if not os.path.exists(st): return out, al
    acc = {r[2] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 5 and r[1] == "order"}
    P = list(rows(f"{w}/12_shared/order_proposals.tsv"))
    lines = open(st).read().splitlines()
    con = [l[len("# CONTRADICTED "):] for l in lines if l.startswith("# CONTRADICTED ")]
    gated = [l[2:] for l in lines if "homolog-supported candidate" in l]
    J = list(rows(f"{w}/12_shared/order_junctions.tsv")); cur = [r for r in J if r[1] == "current"]
    out.append(f"Stage 3 (homolog order where Hi-C is blind; 12_shared/order_junctions.tsv): {len(cur)} junctions between runs, {sum(r[10] == 'yes' for r in cur)} blind; "
               f"{len(P)} proposals (12_shared/order_proposals.tsv), {len(con)} junctions a homolog contradicts (12_shared/order_stage3.txt).")
    for r in P:
        state = "accepted in edits/order_edits.tsv" if r[0] in acc else "not accepted"
        out.append(f"- Proposal {r[0]} ({state}): move runs {r[2]}; homolog-supported junctions {r[3]} -> {r[4]}; created {r[5].replace(';', '; ')}.")
        if r[0] not in acc:
            al.append(f"Stage 3 proposes a new order for {r[0]} where Hi-C cannot see the junctions or the runs it moves (12_shared/order_proposals.tsv). "
                      "Accept it by copying its row from 12_shared/order_proposals.edits.tsv into edits/order_edits.tsv, then `reset 09_order --keepDecision`; "
                      "or record at D09 why not (raw reads across a junction, a D12 SV call). D09.")
    adj = collections.defaultdict(set); prev = {}
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] == ".": continue
        if r[0] in prev: adj[r[0]].add(frozenset((prev[r[0]], r[2])))
        prev[r[0]] = r[2]
    def still(c):   # "g12: chainA|chainB: ..." still adjacent in the order after edits
        g, j = c.split(": ")[:2]; x, y = j.split("|"); return frozenset((x, y)) in adj[g]
    resolved = [c.split(": ")[0] + ": " + c.split(": ")[1] for c in con if not still(c)]; con = [c for c in con if still(c)]
    if resolved: out.append("Contradicted junctions an accepted order edit removed: " + ", ".join(resolved) + ".")
    blind = [c for c in con if "(blind)" in c or "(Hi-C weak)" in c]; seen = [c for c in con if "(Hi-C confirms)" in c]
    turn = [c for c in con if "(Hi-C fits either way round)" in c]
    if turn: al.append("Junctions a homolog's graph joins contradict, with as many Hi-C pairs, or nearly, if a run beside them is turned round (12_shared/order_stage3.txt): " + "; ".join(turn)
                       + ". The pairs show that the two are near each other and not which way the run lies, so look for an order error before calling an SV (D09).")
    if blind: al.append("Junctions Hi-C cannot see that a homolog's graph joins contradict (12_shared/order_stage3.txt): " + "; ".join(blind)
                        + ". Each is a guess the homolog disputes: covered by a proposal above, or to be judged at D09.")
    if seen: out.append("Junctions Hi-C confirms that a homolog contradicts (SV candidates for D12, no order change): " + "; ".join(seen) + ".")
    if gated: out.append("Not proposed because a moved run is one Hi-C can see (--maxInformative): " + "; ".join(gated) + ".")
    return out, al
def remade(w, a):
    """{chain of the run whose outputs are in archive a: the chain that holds the same unitigs now, or None}. A reset to stage 04 or 06 renumbers chains, so one name can be two
    chains. That run's chains are in a, or in the first later archive that has them; None when they are the present ones"""
    f = next((x for x in sorted(glob.glob(f"{w}/archive/*/12_broken/chains.agp")) if x >= a), None); now = f"{w}/12_broken/chains.agp"
    if not f or not os.path.exists(now): return None
    def held(p):
        U = collections.defaultdict(set); n = {}
        for r in rows(p):
            n[r[0]] = max(n.get(r[0], 0), int(r[2]))
            if r[4] not in "NU": U[r[0]].add(r[5])
        return {c: frozenset(u) for c, u in U.items()}, n
    (old, m), (new, n) = held(f), held(now); by = collections.defaultdict(list)
    for c, u in new.items(): by[u].append(c)
    same = lambda c: [x for x in by.get(old[c], ()) if abs(n[x] - m[c]) <= max(2000, m[c] // 100)]      # pieces of a cut unitig (D04) keep their names when the cut moves; an overlap can move a length a little (T26)
    return {c: (c if c in v else v[0]) if (v := same(c)) else None for c in old}, m
def run_before(w, sample):
    """(chains in the build, {chain: group}, bp of each chain of 100 kb or more in it that no chain is now) of the last run before a reset, from archive/: its placement table (stage 11's, or the pre-build's), or stage 09's order less
    the chains it left out. Chains by their present names. None when no archive has one"""
    def named(a, built, group):
        M = remade(w, a)
        if not M: return built, group, []
        M, n = M; base = lambda c: c.partition(".g")[0]                                             # a shared chain's copy is CHAIN.gNN
        new = {c: M.get(base(c), base(c)) and M.get(base(c), base(c)) + c[len(base(c)):] for c in set(group) | built}
        return {new[c] for c in built if new[c]}, {new[c]: g for c, g in group.items() if new[c]}, [n[b] for b in {base(c) for c in built if not new[c]} if n[b] >= 100000]
    for a in sorted(glob.glob(f"{w}/archive/*/"), reverse=True):
        for f in (f"13_scaffold/{sample}.graph.placement.tsv", f"12_shared/pre/{sample}.placement.tsv"):
            P = list(rows(a + f))
            if P: return named(a, {r[0] for r in P if r[4] == "placed"}, {r[0]: r[2] for r in P})
        O = list(rows(f"{a}12_shared/order.tsv"))
        if O and os.path.exists(f"{a}12_shared/order.left_out.tsv"): return named(a, {r[2] for r in O} - {r[0] for r in rows(f"{a}12_shared/order.left_out.tsv")}, {r[2]: r[0] for r in O})
    return None
def left_out(w, p, sample, minBp=100000):
    """Chains that are in a group and that the builder leaves out (build_scaffolds.py, Placement; p: its left_out.tsv), each with the rule, and what changed against the run
    before the last reset: an edit elsewhere in the group can move a chain's confidence across the limit. One that an order edit moved has none of its own
    (apply_order_edits.py), so only Hi-C density, a link or a telomere keeps it"""
    T = {r[0]: r for r in rows(f"{w}/{p}")}; n = lambda c: f"{c} {int(T[c][1]) / 1e6:.2f} Mb"
    def why(c):
        _, _, g, rule, conf, need, dens, mw, k = T[c][:9]
        if rule == "too_few_pairs": return f"{n(c)} in {g}: not ordered, for want of Hi-C pairs to its group and of a link"
        return f"{n(c)} in {g}: " + (f"its place has confidence {float(conf):,.0f}, {need} needed" if need != "." else f"none of the {int(k) + 1} chains linked here has what it takes") + f", with {dens} Hi-C pairs/Mb in itself, {mw} needed"
    O = {r[2]: r for r in rows(f"{w}/12_shared/order.tsv") if len(r) > 7}; E = list(rows(f"{w}/edits/order_edits.tsv")); G = {r[2] for r in E if len(r) > 2 and r[1] == "order"}; A = {r[0] for r in E if len(r) > 1 and r[1] in ("append", "prepend")}
    big = [c for c in T if int(T[c][1]) >= minBp]; hand = [c for c in big if T[c][3] != "too_few_pairs" and c in O and (c in A or (O[c][0] in G and O[c][6] == O[c][7] == "0"))]
    out = [f"In a group and not in the build ({p}): {len(T)} chains, {Mb(sum(int(r[1]) for r in T.values()))}; of {minBp // 1000} kb or more, {len(big)}{': ' if big else ''}" + "; ".join(map(why, big)) + ". A chain needs one of these: enough Hi-C pairs in itself, a sure place, a telomere that faces out at a scaffold's end, or a link to a chain that has one."] if T else []
    told = {r[0] for r in rows(f"{w}/12_shared/order.left_out.tsv")} if p != "12_shared/order.left_out.tsv" else set()   # raised by the 09 report already
    if any(c in told for c in hand): out.append(f"Moved by edits/order_edits.tsv and left out, as the 09 report says: {', '.join(n(c) for c in hand if c in told)}.")
    by_hand = hand; hand = [c for c in hand if c not in told]
    al = [f"{len(hand)} chain{'s' if len(hand) != 1 else ''} that edits/order_edits.tsv moved {'are' if len(hand) != 1 else 'is'} left out of the build: " + ", ".join(map(n, hand)) + ". A chain moved by hand has no Hi-C confidence, and these have no link or telomere and "
          "little Hi-C. If the evidence for the place is good, hold it with a hand-made link in edits/order_links.tsv in place of the order row; if not, leave it out, and say so at D13 (D09)."] if hand else []
    B = run_before(w, sample)
    if B:
        L = {r[2]: int(r[4]) for r in O.values()} | {r[0]: int(r[1]) for r in rows(f"{w}/12_shared/groups.tsv")}; now = set(O) - set(T); size = lambda v: sorted((c for c in v if L.get(c, 0) >= minBp), key=lambda c: -L[c])
        lost = size(c for c in B[0] & set(T) if c not in by_hand); gone = size(B[0] - set(O)); came = size(c for c in now - B[0] if c in B[1]); say = lambda v, more=lambda c: "": ", ".join(f"{c} {L[c] / 1e6:.2f} Mb{more(c)}" for c in v[:12]) + (", ..." if len(v) > 12 else "")
        way = collections.defaultdict(set); b = f"{w}/{p.removesuffix('.left_out.tsv')}"; built = os.path.exists(b + ".placement.tsv")        # stages 10 and 11 have a build to look at
        for r in rows(b + ".junctions.tsv") if built else ():
            for x in r[7].split(",") if len(r) > 7 else (): way[x[:-1]].add(r[0])
        tail = {r[0] for r in rows(b + ".placement.tsv") if r[4] == "placed"} if built else set(); still = lambda c: f" (a path in {' and '.join(sorted(way[c]))})" if c in way else " (a tail)" if c in tail else ""
        if gone: out.append(f"In the build of the run before the last reset, and in no group's order now: {say(gone, still)}. Edits took them out, or grouping changed" + ("." if built and "/pre/" not in p else "; a tail comes in at stage 11." if built else "; as a path between two chains, or as a tail, one can still be in the build."))
        if B[2]: out.append(f"Not compared with the run before the last reset: {len(B[2])} chain{'s' if len(B[2]) != 1 else ''} of 0.1 Mb or more ({Mb(sum(B[2]))}) that it had in the build {'are' if len(B[2]) != 1 else 'is'} made of other unitigs now.")
        if came: out.append(f"Left out in the run before the last reset, and placed now: {say(came)}.")
        old = [c for c in lost if c in told]; lost = [c for c in lost if c not in told]
        if old: out.append(f"In the build of the run before the last reset, and left out now, as the 09 report says: {say(old)}.")
        if lost: al.append(f"{len(lost)} chain{'s' if len(lost) != 1 else ''} that the run before the last reset had in the build {'are' if len(lost) != 1 else 'is'} left out now: " + "; ".join(map(why, lost)) + ". How sure a place is depends on what else is in the group, so an edit to one chain can do this to another. "
                           "Look at what stands beside it in 12_shared/order.tsv: a spare copy or a chain of few pairs next to it is enough. Take that one out, or hold this one with a link in edits/order_links.tsv if there is evidence for its place (D09).")
    return out, al
def taken_out(w):
    """stage 09: chains that order_edits.tsv takes out before the search, each with the links it had in its group that the order does not use now. The search never saw them, so
    the comparison with its order (order_edit_check.py) cannot name them (D09)"""
    E = [r for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 2 and r[1] in ("unplace", "append", "prepend")]; G = {r[0]: r[2] for r in rows(f"{w}/12_shared/groups.tsv")}; fl = {"+": "-", "-": "+"}; O = collections.defaultdict(list); K = {}
    if not E: return []
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] != ".": O[r[0]].append((r[2], r[3]))
    side = {frozenset((x + a, y + fl[b])) for v in O.values() for (x, a), (y, b) in zip(v, v[1:])}; named = collections.defaultdict(list)
    for c in G: named[c.split(".g")[0]].append(c)
    for a, b, *_ in rows(f"{w}/12_broken/cut_links.tsv"): K.update({(x + a[-1], y + b[-1]): "one unitig, cut" for x in named[a[:-1]] for y in named[b[:-1]]})
    for r in rows(f"{w}/12_shared/end_links.tsv"):
        if int(r[4]) >= 5000 or int(r[2]) >= 3: K.setdefault((r[0], r[1]), f"{int(r[4]):,} bp" if int(r[4]) >= 5000 else f"{r[2]} reads")
    for r in rows(f"{w}/12_shared/graph.bridges.tsv"):
        if r[2] == "yes": K.setdefault((r[0], r[1]), "bridge")
    v = []
    for c, act, to, *_ in E:
        g = G.get(c, "unassigned"); lost = [f"{x}/{y} {how}" for k, how in K.items() for x, y in (k, k[::-1]) if x[:-1] == c and g != "unassigned" and G.get(y[:-1]) == g and frozenset(k) not in side]
        was = "in no group before" if g == "unassigned" else g if act == "unplace" else f"from {g}" if g != to else ""
        v.append(f"{c} ({'unplaced' if act == 'unplace' else 'added to ' + to}{', ' if was else ''}{was})" + (f": {', '.join(lost)}" if lost else "" if g == "unassigned" else ": none lost"))
    return ["Taken out before the search by edits/order_edits.tsv, each with the links it had in its group and has no more: " + "; ".join(v) + ". An `unplace` row means to give these up; if one is a true neighbour, the chain is not spare (D09)."]
def unplaced_paths(w):
    """stage 09: chains an `unplace` row took out that the graph links to both chains now side by side: as `unassigned` they could be the path between them (D09)"""
    U = {r[0] for r in rows(f"{w}/edits/order_edits.tsv") if len(r) > 1 and r[1] == "unplace"}; fl = {"+": "-", "-": "+"}; K = collections.defaultdict(set); prev = {}; v = []
    if not U: return []
    for r in rows(f"{w}/12_shared/end_links.tsv"):
        if int(r[4]) >= 5000 or int(r[2]) >= 3: K[r[0]].add(r[1]); K[r[1]].add(r[0])
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] == ".": continue
        if r[0] in prev and r[8] != "yes":
            x, y = prev[r[0]], r[2] + fl[r[3]]; v += [f"{e[:-1]} between {x} and {y}" for e in sorted(K[x]) if e[:-1] in U and y in K[e[:-1] + fl[e[-1]]]]
        prev[r[0]] = r[2] + r[3]
    return [f"Chains that edits/order_edits.tsv unplaces and that the graph links to both neighbours of the gap they leave: {'; '.join(v)}. `unplace` leaves the gap. If the chain is the way through, give it an `unassigned` row in edits/group_edits.tsv in its place, "
            "and `reset 08_bridges`: stage 08 can then use it as the path (D09)."] if v else []
def joined_ends(w, build=None):
    """{two chain ends: the groups or scaffolds that join them}: neighbours in the order that the builder keeps (stage 09), or the direct joins of a build (its junctions.tsv)"""
    fl = {"+": "-", "-": "+"}; J = collections.defaultdict(list); prev = {}; out = {r[0] for r in rows(f"{w}/12_shared/order.left_out.tsv")}
    if build:
        for r in rows(build):
            if r[4] == "direct": J[frozenset((r[2], r[3][:-1] + fl[r[3][-1]]))].append(r[0])
        return J
    for r in rows(f"{w}/12_shared/order.tsv"):
        if r[1] == "." or r[2] in out: continue
        if r[0] in prev: J[frozenset((prev[r[0]], r[2] + fl[r[3]]))].append(r[0])
        prev[r[0]] = r[2] + r[3]
    return J
def passed_paths(w, build=None, told=None):
    """Stages 09 to 11: neighbours the builder joins by their graph link although a path through further chains joins them too, with the reads for each way
    (13_scaffold/bridges/direct.tsv, direct_or_path.py). An alarm where the reads favour the path; the others in a line. told: the stage before, whose pairs are not named again.
    A hand-made link (overlap:N) over a path that stage 08 ranked first is taken too: a line of its own, without a count for the link"""
    f = "13_scaffold/bridges/direct.tsv"; base = lambda e: e[:-1].split(".g")[0] + e[-1]; T = {frozenset(r[:2]): r for r in rows(f"{w}/{f}") if len(r) > 12}
    C = {frozenset(r[:2]): r for r in rows(f"{w}/13_scaffold/bridges/choices.tsv") if r[2] == "yes"}
    H = {q: int(r[2][8:]) for r in rows(f"{w}/12_shared/order_links.tsv") if len(r) > 2 and r[2].startswith("overlap:") and (q := frozenset(map(base, r[:2]))) in C and q not in T}
    if not T and not H: return [], []
    at = lambda b: {k: v for k, v in joined_ends(w, b).items() if frozenset(map(base, k)) in T or frozenset(map(base, k)) in H}
    had = {frozenset(map(base, k)) for k in at(told if told != "09_order" else None)} if told else set(); P = {}
    for k, v in at(build).items():
        q = frozenset(map(base, k))
        if q not in had: P.setdefault(q, []).extend((g, k) for g in v)
    def one(q):
        r = T[q]; n = "not counted" if r[12] == "." else f"{r[6]} over the link, {r[7]} and {r[8]} on the path where the first chain stops and where the last begins" + (f" ({r[9]}, {r[10]} and {r[11]} with those that fit both)" if r[6:9] != r[9:12] else "")
        return f"{r[0]} to {r[1]} in {' and '.join(sorted(g for g, _ in P[q]))}: link {int(r[2]):,} bp, path {r[3]} ({int(r[4]) / 1e3:.0f} kb), which makes the scaffold {abs(int(r[5])) / 1e3:.1f} kb {'longer' if int(r[5]) >= 0 else 'shorter'}; reads {n}"
    G, was = ({r[0]: r[2] for r in rows(f"{w}/{d}/groups.tsv")} for d in ("12_shared", "10_groups"))
    def edit(q):
        ends = [next(x for x in k if base(x) == T[q][0])[:-1] for _, k in P[q]]; to = sorted({G.get(e, "?") for e in ends})
        stay = [e[:-1] for e in sorted(P[q][0][1], key=lambda x: base(x) != T[q][0]) if was.get(e[:-1]) == to[0]]   # with: is the group at stage 07, so an end that an edit moved will not do
        where = f"shared_in<TAB>{','.join(to)}" if len(to) > 1 else f"group<TAB>{'with:' + stay[0] if stay else to[0]}"
        return [f"`{c[:-1]}<TAB>{where}<TAB>reason`" for c in T[q][3].split(",")]
    hand = [q for q in P if q in H]; al = [q for q in P if q in T and T[q][12] == "path"]; rest = [q for q in P if q in T and q not in al]; s = lambda v: "s" if len(v) != 1 else ""
    out = [f"Neighbours joined by a graph link where a path through further chains joins them too, {len(rest)} that the reads do not settle for the path ({f}): " + "; ".join(map(one, rest[:10])) + (" ..." if len(rest) > 10 else "") + ". The builder takes the link (D09)."] if rest else []
    if hand: out.append(f"Overlap rows in edits/order_links.tsv that join two ends which a path joins too, {len(hand)}: " + "; ".join(f"{C[q][0]} to {C[q][1]} in {' and '.join(sorted(g for g, _ in P[q]))}: overlap {H[q]:,} bp, path {C[q][3]} ({int(C[q][7]) / 1e3:.0f} kb) with {C[q][4]} and {C[q][5]} reads at its two ends" for q in hand[:10])
                        + (" ..." if len(hand) > 10 else "") + " (13_scaffold/bridges/choices.tsv). The builder takes the row, and the reads over it are not counted. Without the row it takes the path (D09).")
    return out, [f"{len(al)} pair{s(al)} of neighbours that the builder joins by a graph link, passing over a path that the reads favour ({f}): " + "; ".join(map(one, al[:10])) + (" ..." if len(al) > 10 else "")
                 + ". Counted are reads that fit one way only. The link wins in the builder whatever the reads say. To put the path in, give each of its chains a row in edits/group_edits.tsv, here " + ", ".join(x for q in al[:10] for x in edit(q)) + ", and `reset 08_bridges`: in the group, it is ordered between the two. First look at what it holds: a second copy in tandem that this haplotype has, or another haplotype's version (D09)."] if al else []
def thin_arm_lines(w, s):
    """stage 10: arms that assign_arms2.py gave no weight because few reads carry them, with how near the bound each is"""
    U = sorted((r for r in rows(f"{w}/12_shared/arm_usage.tsv") if r[-1] == "thin"), key=lambda r: -float(r[3])); h = float(s.get("hap_depth") or 0) if isinstance(s, dict) else 0
    return [f"Arms given no weight, under 0.36 x haplotype depth beside another that reaches it (thin in 12_shared/arm_usage.tsv, D15): {len(U)}, the deepest first: "
            + ", ".join(f"{r[0]} ({r[3]}x" + (f", {float(r[3]) / h:.2f} x haplotype depth" if h else "") + (", still used" if int(r[5]) else "") + ")" for r in U[:12]) + (", ..." if len(U) > 12 else "")
            + ". One just under the bound is a close call, though its junction says coverage: look at the reads through both arms."] if U else []
def pinned_names(w):
    """stage 10: rows of edits/names.tsv that do not fit the order or the groups they are used on (auto_names.py --pinned)"""
    f = "12_shared/names.check.tsv"; K = collections.defaultdict(list)
    for r in rows(f"{w}/{f}"): K[r[4]].append(r)
    say = lambda k: ", ".join(f"{r[1]} ({r[0]}{', its chains are in ' + r[5] if k == 'moved' else ''})" for r in K[k]); al = []
    out = [f"Names from edits/names.tsv whose flip was changed, since the order is now written from its other end: {say('turned')}. The scaffolds keep the direction they had when the names were set ({f})."] if K["turned"] else []
    if K["moved"]: al.append(f"edits/names.tsv gives names to groups that hold other chains now: {say('moved')}. A regrouping renumbers the groups, so these names may be on the wrong scaffolds. Correct the group column, or empty the file for automatic names, then `reset 10_arms_tails` ({f}).")
    if K["against"]: al.append(f"edits/names.tsv has a flip that the reference does not give for this order, and no `chains` column to tell why: {say('against')}. If the order was written from its other end since, the scaffold now comes out reversed: change the flip, or say that it is meant ({f}).")
    if K["unclear"]: al.append(f"edits/names.tsv: the longest chains of {say('unclear')} lie the other way in the order than when the names were set, but the reference does not show that the scaffold was turned with them, and the flip was left alone. Look whether the order was written from its other end or only those chains were turned. In the first case (possible where the file has no `ref` column and the flip was set against the reference) the scaffold now comes out reversed: change the flip ({f}).")
    if K["gone"]: al.append(f"edits/names.tsv: none of the chains it lists for {say('gone')} is in the order under that name now (broken or built again since?), so nothing shows whether the flip still fits. Compare the scaffold with the last build, then take the row's `chains` and `ref` from an automatic 13_scaffold/names.tsv ({f}).")
    return out, al
def r_arms(w, c, s):
    T = list(rows(f"{w}/12_shared/tails.tsv")); C = list(rows(f"{w}/12_shared/tail_checks.tsv")); L = collections.Counter(r[3] for r in T); placed = sum(int(r[2]) - int(r[1]) + 1 for r in rows(f"{w}/12_shared/pre/{c['sample']}.agp") if r[4] == "W"); out = [f"Pre-build placed {Mb(placed)}."]
    out.append(f"Tail candidates: {len(T)}, {Mb(sum(int(r[5]) for r in T))}; labels {dict(L)}. Tests: 12_shared/tail_checks.tsv; passing {sum(r[-1] == 'pass' for r in C)}.")
    out.append("Nothing is placed without edits/accepted_tails.tsv. Keep the tails.tsv columns; the reason goes in the decision.")
    tg = list(rows(f"{w}/12_shared/tail_genes.tsv"))
    if tg: out.append("Genes on tails (12_shared/tail_genes.tsv; short = no full set of copies placed elsewhere): " + ", ".join(f"{r[0]} {r[4]} ({r[5]} short)" for r in tg if int(r[4])) + ". "
                      "A tail left out keeps its genes as unlocalized sequence only where stage 15 can name its chromosome, and not if its unplaced component is under 300 kb (D16).")
    UG = [r for r in rows(f"{w}/12_shared/unplaced_genes.tsv") if int(r[4])]
    if UG: out.append(f"Unplaced chains, off every tail, carrying genes short of a full set placed (12_shared/unplaced_genes.tsv): {len(UG)} chains, {sum(int(r[4]) for r in UG)} genes; most: "
                      + ", ".join(f"{r[0]} {r[4]}{' via LOST from ' + r[5] if r[5] != '.' else ''}" for r in UG[:8]) + ". The cost of leaving them out, for the D16 tangle check. 16_validate/unloc/*.unloc.skipped.tsv will say which stay out of the unlocalized sequence, and why (stage 15).")
    PH = list(rows(f"{w}/12_shared/phase_reads.pre.tsv", "scaffold"))
    if PH:
        K = collections.Counter(r[-1] for r in PH); out.append("Arbitrary arms in the pre-build, by raw reads (12_shared/phase_reads.pre.tsv, settings.raw_phase_early): " + ", ".join(f"{k} {v}" for k, v in K.most_common()) + "."); out += unfit_arms(PH)
    A = list(rows(f"{w}/12_shared/arm_report.tsv"))
    out += thin_arm_lines(w, s)
    if A: out.append("Arm labels: " + str(dict(collections.Counter(r[3] for r in A if len(r) > 3))))
    al = direction_alarms(w, "12_shared/homolog_direction.tsv"); no, na = pinned_names(w); out += no; al += na
    if A: vo, va = arm_versions(w, True, built=True); out += vo; al += va
    po, pa = placed_copies_report(w, c, "12_shared/placed_copies.tsv"); out += po; al += pa
    go, ga = gap_copies_report(w, c, "12_shared/gap_copies.tsv", "D16: fix it now, before the build is mapped", "12_shared/placed_copies.tsv"); out += go; al += ga
    oo, oa = overlap_copy_lines(w); out += oo; al += oa
    far = [r for r in C if "far_end_repeats_next_chain" in r[-1]]
    if far: al.append(f"{len(far)} tail{'s end' if len(far) != 1 else ' ends'} in the sequence that starts the chain across the gap: " + ", ".join(f"{r[0]} {r[3]} into {r[-3]} ({int(r[-2]) / 1e3:.0f} kb)" for r in far)
                      + ". Placed as it is, the build holds that stretch on both sides of the gap. The tail may be the piece that closes it: order it there as a chain, with an overlap:N row for the far end (D16, D10); or leave it out.")
    lo, la = left_out(w, f"12_shared/pre/{c['sample']}.left_out.tsv", c["sample"]); out += lo; al += la
    po, pa = passed_paths(w, f"{w}/12_shared/pre/{c['sample']}.junctions.tsv", "09_order"); out += po; al += pa
    al += swap_alarms(f"{w}/12_shared/rescue_swaps.tsv", pre=True)
    al += [f"{r[0]}:{r[1]}: arm phase conflict by raw reads, reads to specific sequence here {int(r[8]) + int(r[9])}, on the homolog {r[11]} (12_shared/phase_reads.pre.tsv). "
           "Look before D15: the arm's choice may be the other haplotype's." for r in PH if r[-1] == "conflict"]
    FB = sum(1 for r in rows(f"{w}/12_shared/chain_forks.tsv") if r[0] == "BUBBLE")
    if FB: out.append(f"{FB} BUBBLE rows in 12_shared/chain_forks.tsv: forks that would be HUB or LOST, but the chain reads under 2x over the hub (allele bubbles). No action.")
    F = [r for r in rows(f"{w}/12_shared/chain_forks.tsv") if r[0] == "LOST"]
    if F:
        pairs = sorted({(r[1], r[9], int(r[13])) for r in F}, key=lambda x: -x[2])
        on = {r[9]: r for r in F}; P = int(c.get("ploidy", 2)); al.append(f"{len(pairs)} lost-route forks in 12_shared/chain_forks.tsv (LOST): a placed or tail chain runs through a 2x hub whose other exit reaches an unplaced 1x chain: "
                  + ", ".join(f"{x}->{t} ({n // 1000} kb{lost_same(on.get(t), P)})" for x, t, n in pairs[:12]) + (". Where every haplotype holds most of the lost chain (99.8% identity or better), a break gains only the part a scaffold lacks (on_scaffolds, not_held)" if any("every" in lost_same(on.get(t), P) for _, t, _ in pairs) else "") + ". Do the tangle check in D16 (docs/TANGLES.md) before choosing tails: a break at break_at needs `reset 06_evidence --remap`.")
    return out, al
def ring_lines(w):
    """Stage 09: chains whose end the graph links to their own start (12_shared/ring_chains.tsv). An alarm where one has a place in the order."""
    f = "12_shared/ring_chains.tsv"; R = list(rows(f"{w}/{f}")); at = [r for r in R if " of " in r[6]]; off = [r for r in R if r not in at]; kb = lambda r: f"{r[0]} ({int(r[1]) / 1e6:.2f} Mb, {int(r[2]) / 1e3:.0f} kb shared"
    out = [f"Chains that close on themselves in the graph and have no place in the order ({f}): " + ", ".join(kb(r) + ")" for r in off[:8]) + (" ..." if len(off) > 8 else "") + "."] if off else []
    return out, [f"{len(at)} place{'s' if len(at) != 1 else ''} in the order {'are' if len(at) != 1 else 'is'} held by a chain that closes on itself in the graph ({f}): " + "; ".join(f"{kb(r)}) in {r[5]}, {r[6]}, between {r[7]} and {r[8]}, confidence {r[9]}" for r in at[:8]) + ("; ..." if len(at) > 8 else "")
                 + ". Such a ring was cut open anywhere: it has no ends to be joined by, its direction means nothing, and the shared stretch is written twice. Hi-C can name its chromosome, seldom its place. Unplace it unless reads or a link in other_links tie it to a neighbour; its two neighbours may then join each other (D09)."] if at else []
def overlap_copy_lines(w):
    """Stage 10: the copies of the overlap that an overlap:N row joins, where they differ, and the reads for each (12_shared/overlap_copies.tsv)"""
    f = "12_shared/overlap_copies.tsv"; R = list(rows(f"{w}/{f}")); D = [r for r in R if r[4].isdigit() and r[5] != "."]; T = [r for r in D if r[8] == "second"]
    say = lambda r: f"{r[0]} {r[1]} ({int(r[2]) / 1e3:.0f} kb, {r[3]} differences): {r[5]} reads fit the copy that is written, {r[6]} the other"
    out = [f"Overlaps joined by an overlap:N row whose two copies differ ({f}): {len(D)} of {len(R)}. " + "; ".join(map(say, D[:8])) + ("; ..." if len(D) > 8 else "") + "."] if D else []
    return out, [f"The reads fit the copy that is not written at {len(T)} joined overlap{'s' if len(T) != 1 else ''} ({f}): " + "; ".join(map(say, T)) + ". The builder writes the copy of the row's first chain: turn the row round in edits/order_links.tsv (second end first) and `reset 09_order --keepDecision` (D09, D10)."] if T else []
def lost_same(r, ploidy, whole=0.8):
    """a LOST row of chain_forks.tsv: who holds the lost chain already, with the shares, and how much of it no scaffold holds"""
    if len(r) < 21: return ""
    if r[17] == ".": return ", no copy placed"
    S = [x.rsplit(":", 1) for x in r[17].split(",")]; n = max(collections.Counter(x.rpartition("_h")[0] for x, v in S if float(v) >= whole).values(), default=0)
    m = sum(int(y) - int(x) + 1 for x, y in (z.split("-") for z in r[20].split(",") if z != "."))
    return ", " + ("held by " if n < ploidy else "every haplotype holds most of it: ") + ", ".join(f"{x} {v}" for x, v in S) + (f"; {m / 1000:.0f} kb on no scaffold" if m else "")
def r_build(w, c, s):
    p = f"{w}/13_scaffold/{c['sample']}.graph"; L = fai(p + ".fasta.fai"); J = collections.Counter(r[4] for r in rows(p + ".junctions.tsv") if len(r) > 4)
    al = direction_alarms(w, "13_scaffold/homolog_direction.tsv"); co, ca = cut_link_alarms(w, p + ".junctions.tsv"); lo, la = left_out(w, f"13_scaffold/{c['sample']}.graph.left_out.tsv", c["sample"])
    cur = [l.strip() for l in (open(f"{w}/13_scaffold/build.log") if os.path.exists(f"{w}/13_scaffold/build.log") else []) if l.startswith("curated overlap")]; no = [l for l in cur if "not joined" in l]
    if no: al.append(f"{len(no)} overlap:N row{'s' if len(no) != 1 else ''} in edits/order_links.tsv did not pass the sequence check, and the junction is a gap with the overlap on both sides: " + "; ".join(" ".join(l.split()[2:6]) for l in no) + ". Measure N again or take the row out (D10).")
    po, pa = passed_paths(w, p + ".junctions.tsv", f"{w}/12_shared/pre/{c['sample']}.junctions.tsv"); co += po; ca += pa
    tc, ta = tail_cut_alarms(w); go, ga = gap_copies_report(w, c, "13_scaffold/gap_copies.tsv", "D16, D10; after stage 12 the same edit costs a second mapping"); ta += ga; tc += go
    return [f"Scaffolds {len(L)}, {Mb(sum(L.values()))}. Junction types: {dict(J)}."] + co + ["Build log: 13_scaffold/build.log."] + ([f"Overlap joins (edits/order_links.tsv, D10): {len(cur) - len(no)} of {len(cur)} joined."] if cur else []) + [l[2:].strip() for l in (open(f"{w}/13_scaffold/build.log") if os.path.exists(f"{w}/13_scaffold/build.log") else []) if l.startswith("# placed on")] + lo + tc + rdna_gaps(w), al + ca + la + ta + swap_alarms(f"{w}/13_scaffold/rescue_swaps.tsv")
def tail_cut_alarms(w):
    """stage 11: accepted tails (D16) cut short because the order already places one of their chains (build_scaffolds.py's 'tail at' lines).
    The order's placement wins in the build, but it can rest on a coin flip (a rescue call such as cut_arm_arbitrary) while the tail is a
    graph path a curator accepted: each cut is an alarm, with the chain's rescue call when it has one"""
    p = f"{w}/13_scaffold/build.log"
    cuts = list(dict.fromkeys(l.strip() for l in (open(p) if os.path.exists(p) else []) if l.startswith("tail at ")))
    if not cuts: return [], []
    rp = f"{w}/10_groups/groups.rescued.tsv"; call = {r[0]: r[4] for r in rows(rp) if len(r) > 4} if os.path.exists(rp) else {}
    txt = []
    for l in cuts:
        end, z = l.split()[2].rstrip(":"), l.split()[3]
        txt.append(f"{end} before {z}" + (f" (rescue call {call[z]})" if z in call else ""))
    return ([f"Tails cut because the order places one of their chains: {len(cuts)} (13_scaffold/build.log)."],
            [f"{len(cuts)} accepted tail{'s were' if len(cuts) != 1 else ' was'} cut short because the order already places a chain on {'them' if len(cuts) != 1 else 'it'}: "
             + "; ".join(txt) + ". The build follows the order. Where the order's call is weak (arbitrary, cut_arm_arbitrary) and the tail is a graph "
             "path, the tail may be right: move the chain to the tail's group (D06, D14) or take the tail out (D16)."])
MIXED_REVERSE = 0.8   # share reversed: 1.00 on a scaffold written backwards, 0.70 on one that also held a real 4 Mb inversion; 0.53 and 0.55 where a chain stood in the wrong place
def direction_alarms(w, p):
    """Homologs that would end up in opposite directions once stage 12 has applied edits/flip.txt (review/homolog_direction.py measures them before it).
    With much sequence in both directions the order inside a scaffold is the first suspect, not its direction."""
    fl = {r[0] for r in rows(f"{w}/edits/flip.txt")}; al = []
    for r in rows(f"{w}/{p}"):
        inv = r[4] == "inverted"; turned = [x for x in r[:2] if x in fl]
        if r[4] == "no_alignment" or inv == (len(turned) == 1): continue
        fw, rv = int(r[2]), int(r[3]); had = f"({Mb(rv)} inverted, {Mb(fw)} forward; {p})"
        if not inv:
            al.append(f"edits/flip.txt turns {turned[0]} round, but it is written forward against {r[1] if turned[0] == r[0] else r[0]} {had}: stage 12 would turn a right scaffold backwards. "
                      "The row is probably from before a reset. Take it out before 12_fill, or say why it stays (D12).")
        elif turned: al.append(f"{r[0]} is written in reverse against {r[1]} {had}, and edits/flip.txt turns both round, which changes nothing between them: list one of the two (D12).")
        elif rv < MIXED_REVERSE * (fw + rv):
            al.append(f"{r[0]} against {r[1]} has much sequence in both directions {had}: not a simple writing direction. A large chain or block in the wrong place or turned round does this, "
                      "and so does a real inversion; a flip would hide either. Check the order of both scaffolds first (D09, back to 09_order if it is wrong). List one of the two in edits/flip.txt only if the order stands (D12).")
        else: al.append(f"{r[0]} is written in reverse against {r[1]} {had}. A direction flag, not biology: "
                        "list one of the two in edits/flip.txt now, before 12_fill, which applies it. Found after stage 12, it costs `reset 12_fill` (D12).")
    return al
def swap_alarms(p, pre=False):
    """Hi-C gaps that swapping two chains between homologs would close (review/rescue_swaps.py). pre: the stage 10 pre-build, before any
    scaffold is built, when a swap costs only stages 08-10; ask the user then rather than at D13."""
    S = list(rows(p))
    if not S: return []
    when = ("Ask the user now (D16): before the build a swap is a group edit and `reset 08_bridges` (stages 08-10); after it, the same swap also reruns stages 11-15." if pre
            else "Hand the choice to D13, unless the user already answered at D16 (a swap is a group edit and `reset 08_bridges`).")
    return [f"{len(S)} Hi-C gaps would close if two chains swapped homologs ({'/'.join(p.split('/')[-2:])}): " + ", ".join(f"{r[0]}:{r[1]} {r[4]} ({r[5]}) <-> {r[6]} ({r[8]})" for r in S[:10])
            + (" ..." if len(S) > 10 else "") + ". The graph links both pairs the other way. Neither the graph link nor a Hi-C allele call is proof where haplotypes are near-identical: "
            "read the junction reads. " + when]
def fill_reports(w, c):
    return sorted(glob.glob(f"{w}/14_readfill/h*/fill.h*.report.tsv") + glob.glob(f"{w}/14_readfill/*.graph.report.tsv"))
def homolog_lengths(fa_fai, agp, minBp=1000000, minFrac=0.05):
    """Scaffolds much shorter than their longest homolog. Sequence may lie behind a gap on the short side (D11)."""
    H, gaps = collections.defaultdict(dict), collections.Counter()
    if not os.path.exists(fa_fai): return []
    for n, L in fai(fa_fai).items():
        k, _, h = n.rpartition("_h")
        if k: H[k][n] = L
    if os.path.exists(agp):
        for r in rows(agp):
            if len(r) > 4 and r[4] in ("N", "U"): gaps[r[0]] += 1
    out = []
    for k, v in sorted(H.items()):
        top = max(v.values())
        for n, L in sorted(v.items()):
            if top - L >= minBp and (top - L) / top >= minFrac: out.append(f"{n} is {Mb(top - L)} ({100 * (top - L) / top:.0f}%) shorter than its longest homolog, " + (f"with {gaps[n]} gap{'s' if gaps[n] > 1 else ''}: look behind, or say why not (D11)." if gaps[n] else "with no gaps: check its telomeres before calling the difference real (D11)."))
    return out
def homolog_short(x):
    """scaffold and shortfall, to 0.1 Mb, of a homolog_lengths alarm"""
    s = x.split(); return s[0], f"{s[2]} {s[3]}"
def tail_alarms(p):
    """Gap edges where at least 2 reads, and at least half of them, continue into one unplaced sequence. Tails entering a scaffold are mostly homologs at divergent ends, or repeats: counted, not listed."""
    out = []; other = set(); dup = []
    if os.path.exists(p):
        for r in rows(p):
            if r[4] == "." or r[4] == r[0] or int(r[5]) < 2 or 2 * int(r[5]) < int(r[3]): continue
            if r[4].startswith("unplaced") and len(r) > 11 and 2 * int(r[11]) >= int(r[5]): dup.append(f"{r[0]}:{r[1]} {r[2]} -> {r[4][9:]}")
            elif r[4].startswith("unplaced"): out.append(f"{r[0]}:{r[1]} {r[2]} edge: {r[5]} of {r[3]} q20 read tails enter {r[4]} ({p.split('/')[-2]}/gap_tails.tsv). A candidate only: test the graph path, homolog and Hi-C (D11).")
            else: other.add((r[0], r[1], r[2]))
    if dup: out.append(f"{len(dup)} gap edges have read tails entering unplaced sequence that duplicates placed sequence (also_placed, {p.split('/')[-2]}/gap_tails.tsv): {', '.join(dup[:8])}{' ...' if len(dup) > 8 else ''}. Not candidates for the gap.")
    if other: out.append(f"{len(other)} gap edges have read tails mostly entering another scaffold ({p.split('/')[-2]}/gap_tails.tsv). Usually homologs at divergent ends, or repeats.")
    return out
def component_alarms(p, minMb=1.0):
    """Large unplaced tangles with graph contact to a scaffold."""
    out = []
    if os.path.exists(p):
        for l in open(p):
            m = re.match(r"(\d+) chains, ([\d.]+) Mb; graph contacts: (\{.*\})", l)
            if m and float(m[2]) >= minMb: out.append(f"Unplaced tangle of {m[1]} chains, {m[2]} Mb, graph contacts {m[3]} (unplaced_components.txt). Report it; do not place it on this alone.")
    return out
def fill_rows(w, c):
    """Per-gap fill rows; a fill_retry pass (14_readfill/retry_<scaffold>/) replaces the first pass for its scaffold."""
    g = {}
    for f in fill_reports(w, c) + sorted(glob.glob(f"{w}/14_readfill/retry_*/fill.report.tsv")):
        for r in rows(f): g[r[0]] = r
    return list(g.values())
def two_haplotypes(F, d):
    """closures between flanks of two haplotypes, as the note of readfill.py says"""
    x = [f"{r[0]} {r[1][:-1]}|{r[2][:-1]}" for r in F if r[5] == "yes" and "two_haplotypes:" in r[16]]
    return [f"Closed between flanks that no read fits both of ({d}, note column): {', '.join(x)}. The length holds; the phase may change there, unless one flank is sequence both haplotypes share (D11, D17)."] if x else []
def conflict_lines(F, files, d):
    """read_conflict gaps of readfill.py: where their reads go (.conflicts.tsv). Those that a trim would let cross are alarms with the trim, the others one line"""
    T = collections.defaultdict(list); al = []; rest = []
    for f in files:
        new = collections.defaultdict(list); [new[r[0]].append(r) for r in rows(f)]; T.update(new)      # a retry comes last, and replaces
    for g in (r for r in F if r[4] == "read_conflict"):
        C = T.get(g[0], []); n = f"{g[0]} {g[1][:-1]}|{g[2][:-1]}"; way = lambda r: f"{r[5]} from the {'left' if r[1] == 'L' else 'right'} edge to {r[2]}:{int(r[3]):,}" + (" turned round" if r[4] == "opposite" else ""); cut = [r for r in C if r[8] != "."]
        if not cut: rest.append(n + ": " + (", ".join(map(way, C)) if C else g[16])); continue
        r = max(cut, key=lambda r: int(r[5])); side, bp = r[8].split(":"); more = [way(x) for x in C if x is not r]
        al.append(f"Reads skip the end of a flank at the gap {n} ({d}, read_conflict): {r[5]} uniquely placed reads leave its {'left' if r[1] == 'L' else 'right'} edge and go on {int(bp):,} bp into the {side} flank, at {r[2]}:{int(r[3]):,}; {r[6]} cross the gap as it is, and {r[7]} "
                  f"run over that place as it is written" + (f". Others go on elsewhere: {', '.join(more)}" if more else "") + f". If those {int(bp) / 1000:.0f} kb do not belong there, a row in edits/fill_retry.tsv with `maxTrim={(int(bp) // 1000 + 2) * 1000}` lets the reads cross (D11, 'A flank the reads leave early').")
    return [f"Left open as read_conflict, more unique reads leave the gap's edges than cross it ({d}): {'; '.join(rest)}. Candidates for a misjoin, or repeats; no trim closes them (D11)."] if rest else [], al
def r_fill(w, c, s):
    K = collections.Counter(); F = fill_rows(w, c)
    for r in F: K[(r[4], r[5])] += 1
    out = ["Outcomes: " + ", ".join(f"{k[0]}/{k[1]} {v}" for k, v in K.most_common())]
    st_ = f"{w}/15_final/stats.txt"
    if os.path.exists(st_): out.append(open(st_).read().strip())
    al = []
    for k, why in (("array_depth", "a flank lies in an array, whose length the reads do not show"), ("ambiguous_repeat", "the reads do not prove the length, mostly in a repeat (the note column says what may be missing)"),
                   ("other_haplotype", "the reads across it are not of the haplotype written in the flanks")):
        x = [f"{r[0]} ({r[6]} unique, {r[7]} low-MAPQ reads)" for r in F if r[4] == k]
        if x: out.append(f"Left open as {k}, {why}: {', '.join(x)}. Do not retry or fill these (D11).")
    out += two_haplotypes(F, "14_readfill")
    o_, a_ = conflict_lines(F, [f[:-len("report.tsv")] + "conflicts.tsv" for f in fill_reports(w, c) + sorted(glob.glob(f"{w}/14_readfill/retry_*/fill.report.tsv"))], "14_readfill"); out += o_; al += a_
    lm = []
    for r in F:
        if r[5] == "no" and int(r[7]) >= 10 and int(r[6]) < 2 and r[4] != "array_depth": lm.append(r[0])
    if lm: al.append(f"Many low-MAPQ spanning reads at {lm}: consider edits/fill_retry.tsv (D11).")
    lt = [f"{r[0]} ({r[6]} unique)" for r in F if r[4] == "local_realign_failed" and r[5] == "no" and int(r[6]) >= 5]
    if lt: al.append(f"Unique reads span {', '.join(lt)} but leave a flank more than --maxTrim from its end (note column). Find out why before trimming: "
                     "a flank end that runs into a graph fork, with the reads agreeing on where they leave it, belongs to the other path; then a "
                     "`maxTrim=N` row in edits/fill_retry.tsv can close it (D11, 'A flank the reads leave early').")
    sm = c["sample"]; al += homolog_lengths(f"{w}/15_final/{sm}.final.fasta.fai", f"{w}/15_final/{sm}.final.agp") + tail_alarms(f"{w}/14_readfill/gap_tails.tsv")
    return out, al
def overlap_join_reads(f, name, reads, raw=None):
    """Joins made by an overlap:N row (D10), checked with reads (validate/join_reads.py --overlaps). Corrected reads end where the chains end,
    so only raw reads can turn away at an edge; with corrected reads the counts through the overlap are what there is. raw: stage 13's table, whose counts stage 15 gives beside its own."""
    OJ = list(rows(f)); out = []; al = []
    if not OJ: return out, al
    ok = [r for r in OJ if r[-1] != "not_found"]; RT = {(r[0], r[3], r[4]): r[6] for r in rows(raw) if r[-1] != "not_found"} if raw else {}; rawN = lambda r: RT.get((r[0], r[3], r[4]))
    none = [r for r in ok if r[-1] == "unspanned"]; crossed = [r for r in none if int(rawN(r) or 0)]; none = [r for r in none if r not in crossed]; who = "No read reaches" if reads == "raw" else "No corrected read reaches"
    out.append(f"Joins made by an overlap:N row, with {reads} reads ({name}): " + "; ".join(f"{r[3]}|{r[4]} {int(r[5]) / 1e3:.0f} kb: {r[6]} through" + (f" ({rawN(r)} raw)" if rawN(r) else "") + (f", {r[8]} and {r[9]} pass its edges, {r[10]} and {r[11]} turn away" if reads == "raw" else "") for r in ok) + "."
               + (f" {who} across " + ", ".join(f"{r[3]}|{r[4]}" for r in crossed) + f", but raw reads do ({raw[raw.index('17_raw_reads'):]})." if crossed else "")
               + (f" {who} across " + ", ".join(f"{r[3]}|{r[4]}" for r in none) + (", and no raw read" if RT and all(rawN(r) for r in none) else "") + ": for those, the other haplotype and the edges are the evidence (D10)." if none else ""))
    bad = [r for r in OJ if r[-1] == "turns"]; lost = [r for r in OJ if r[-1] == "not_found"]
    if bad: al.append(f"Reads turn away at an edge of a joined overlap ({name}): " + "; ".join(f"{r[3]}|{r[4]} on {r[0]}, {r[10]} at {r[1]} and {r[11]} at {r[2]} (reads passing: {r[8]}, {r[9]})" for r in bad)
                      + ". Each chain may hold a copy of its own there, and the join has then deleted one: look at those reads, and take the row out of edits/order_links.tsv if they agree with each other (D10).")
    if lost: al.append("Overlap joins not found in the AGP, so not checked with reads: " + ", ".join(f"{r[3]}|{r[4]}" for r in lost) + ".")
    return out, al
def end_join_lines(w):
    """Stage 13: ends of scaffolds and gap edges that raw reads join to an unplaced chain, followed from chain to chain, or to each other
    (17_raw_reads/end_joins.tsv, rows called join). Returns lines and alarms."""
    f = "17_raw_reads/end_joins.tsv"; R = list(rows(f"{w}/{f}")); J = [r for r in R if r[10] == "join"]
    if not R: return [], []
    loose = lambda e: e.startswith(("unplaced_", "repeat_")); at = collections.defaultdict(list); L = {}; tel = {r[0]: r[4] for r in rows(f"{w}/16_validate/telomeres.chains.tsv")}
    for t in glob.glob(f"{w}/13_scaffold/*.graph.placement.tsv"): L.update((r[0], int(r[1])) for r in rows(t))
    for r in J:
        for a, b, x, y in ((r[0], r[1], r[8], r[9]), (r[1], r[0], r[9], r[8])): at[a].append((b, x, y, r))
    name = lambda e, c: f"{e} ({c})" if c != "." else e; runs = []; used = set(); al = []; ends = collections.defaultdict(list)
    for r in J:
        for a, b in ((r[0], r[1]), (r[1], r[0])):
            if loose(a) or not loose(b): continue
            t = name(a, r[8] if a == r[0] else r[9]); e = a; seen = set()
            while True:
                n = [z for z in at[e] if loose(z[0]) and z[2][:-1] not in seen]
                if len(n) != 1: break
                b, _, c, q = n[0]; seen.add(c[:-1]); t += f" > {c} {q[3]} of {q[2]} reads, {int(q[5]):+,} bp"; e = b.rsplit(":", 1)[0] + (":START" if b.endswith(":END") else ":END")
            if "T" == tel.get(c[:-1], "--")[0 if c[-1] == "+" else 1]: t += ", ends in a telomere"
            runs.append(t); used |= seen; [ends[x].append(a) for x in seen]
    side = lambda e: e.rsplit(":", 1)[0] if ":gap" in e else e; two = {x: v for x, v in ends.items() if len(v) > 1}
    shut = sorted(x for x, v in two.items() if len({side(e) for e in v}) == 1); torn = sorted(set(two) - set(shut))
    note = (f" Reached from both edges of one gap, so the run may fill it: {', '.join(shut)}." if shut else "") + (f" Reached from two places, of which at most one is right unless the chain is in both haplotypes: {', '.join(torn)}." if torn else "")
    both = [f"{name(r[0], r[8])} and {name(r[1], r[9])} {r[3]} of {r[2]} reads, {int(r[5]):+,} bp" for r in J if not loose(r[0]) and not loose(r[1])]
    K = collections.Counter(r[10] for r in R)
    out = [f"Pairs of ends with 3 or more raw reads between them ({f}): {len(R)}; " + ", ".join(f"{k} {v}" for k, v in K.most_common()) + ". `join`: the reads agree on the spacing and neither end has a rival. Most are between two unplaced chains, and are not listed here."]
    if runs: al.append(f"Raw reads run from {len(runs)} scaffold end{'s or gap edges' if len(runs) > 1 else ' or gap edge'} into unplaced chains, {len(used)} of them, {Mb(sum(L.get(x, 0) for x in used))} ({f}): " + "; ".join(runs)
                       + ". The number is the read between the two ends, negative where they overlap." + note + " Candidates for a place: look at them at D18.")
    if both: al.append(f"Raw reads join two placed ends that the build keeps apart ({f}): " + "; ".join(both) + ". One of the two may be misplaced or turned round: look at the order there (D09, D18).")
    return out, al
def ungrouped_link_lines(w):
    """Stage 07: corrected reads that run from the end of a chain in a group to a chain in none (10_groups/end_links.tsv). Connectors are left out: they are bridge
    candidates and never get a group. The alarm asks for 3 reads, no other partner of either end with a third as many, and no graph overlap: with one, stage 08 sees the chain."""
    g = {r[0]: r[2] for r in rows(f"{w}/10_groups/groups.tsv")}; n = {r[0]: int(r[1]) for r in rows(f"{w}/10_groups/groups.tsv")}; conn = {r[0] for r in rows(f"{w}/12_broken/connector_chains.tsv")}
    R = [r for r in rows(f"{w}/10_groups/end_links.tsv") if int(r[2]) > 0]; H = []; strong = []
    for r in R:
        for a, b in ((r[0], r[1]), (r[1], r[0])):
            if re.match(r"g\d+$", g.get(a[:-1], "")) and g.get(b[:-1]) == "unassigned" and b[:-1] not in conn:
                rival = max((int(q[2]) for q in R if q is not r and {a, b} & set(q[:2])), default=0); t = f"{a} ({g[a[:-1]]}) to {b} ({n[b[:-1]] / 1e3:.0f} kb), {r[2]} read{'s' if r[2] != '1' else ''}" + (f", graph overlap {int(r[4]):,}" if r[4] != "-1" else "")
                H.append((int(r[2]), t)); strong += [t] if int(r[2]) >= 3 and 3 * rival < int(r[2]) and r[4] == "-1" else []
    if not H: return [], []
    out = [f"Corrected reads from the end of a grouped chain to an ungrouped one (10_groups/end_links.tsv), {len(H)}: " + "; ".join(t for _, t in sorted(H, key=lambda x: -x[0])[:20]) + (" ..." if len(H) > 20 else "") + "."]
    return out, [f"Reads join {len(strong)} ungrouped chain{'s' if len(strong) > 1 else ''} to the end of a grouped one, with no rival and no graph overlap: " + "; ".join(strong) + ". Hi-C is too thin in satellite to group such a chain. Look at it now: later it costs a reset to here (D06)."] if strong else []
def trim_kept_note(r):
    """audit.tsv: where a trim with no copy in the kept flank is still held, if on the homolog: the edge of a D04 inside cut can be its arm"""
    if len(r) < 22 or "trim_has_no_copy" not in r[-1]: return ""
    h = sorted({t for x in r[20].split(";") for t in x.partition(":")[2].split(",") if t != r[3] and t.rpartition("_h")[0] == r[3].rpartition("_h")[0] != ""})
    return f". {' and '.join(h)} holds the trimmed bases whole: near a unitig cut inside (D04) they can be that haplotype's arm. Compare them with both before rejecting (D18)" if h else ""
def unfit_arms(P):
    """phase_reads.tsv: a line for arms with more trans_unfit reads than chance gives (0 to 15 an arm on 20 saved builds); the class leaves those reads out, yet a switch can hide there"""
    v = [f"{r[0]}:{r[1]} {r[12]} unfit, {r[11]} trans ({r[-1]})" for r in P if len(r) > 14 and int(r[12]) >= 20]
    return ["Arms with 20 or more reads that go on in specific sequence of the homolog, but not where the homologous arm was put (trans_unfit): " + "; ".join(v) + ". The place can be wrong and the switch real: see where those reads go (D15)."] if v else []
def r_raw(w, c, s):
    a = f"{w}/17_raw_reads/audit.tsv"; V = list(rows(a)); al = []; ok = [r for r in V if r[-1] == "pass"]; out = [f"Joins audited: {len(V)}; suggested pass {len(ok)}. Table: 17_raw_reads/audit.tsv."]
    for r in V:
        if r[-1] != "pass": al.append(f"{r[0]} ({r[1]}, {r[2]}): {r[-1]}" + trim_kept_note(r))
    mix = [r for r in V if len(r) > 21 and r[10].isdigit() and max(int(r[18]), int(r[19])) >= max(3, int(r[10]) / 5)]
    if mix: out.append("Clean reads through a join that differ from it further off, by an indel over 50 bp more than 2 kb away (left of the join, right of it, of the clean reads): "
                       + "; ".join(f"{r[0]} {r[18]}, {r[19]} of {r[10]}" for r in mix) + ". Beside a shared chain these are reads of the other haplotype: there the clean count shows that the join is possible, not that this haplotype has it (D18).")
    cmp = f"{w}/17_raw_reads/cmp.sites.tsv"
    if os.path.exists(cmp):
        H = open(cmp).readline().rstrip("\n").split("\t"); S = [dict(zip(H, l.rstrip("\n").split("\t"))) for l in open(cmp).readlines()[1:]]
        for k in ("gap", "ctl"):   # per site, not pooled: one repeat array once held 37 of 40 spanners (T13)
            x = [g for g in S if g["kind"] == k]
            if not x: continue
            R = [int(g["raw_spanq20"]) for g in x]; O = [int(g["corr_spanq20"]) for g in x]
            out.append(f"{k}: {len(x)} sites; with a q20 spanning read: raw {sum(r > 0 for r in R)}, corrected {sum(o > 0 for o in O)}; "
                       f"median q20 spanners per site raw {st.median(R):g}, corrected {st.median(O):g}.")
        # MAPQ 20 does not make a read fit: how well the best raw read across each gap matches, beside what is usual for reads there (D18)
        G = [g for g in S if g["kind"] == "gap" and int(g["raw_spanq20"]) and g.get("raw_spanq20_match", ".") != "."]
        if G: out.append("Gaps with a raw q20 spanning read, and how well its best one matches (matching bases per aligned base; usual for reads there in brackets): "
                         + "; ".join(f"{g['t']}:{int(g['gs']) + 1} {g['raw_spanq20']} reads, {float(g['raw_spanq20_match']):.2f} ({float(g['raw_match_med']):.2f})" for g in G)
                         + ". A read far under what is usual there is not evidence for the join (D18).")
    rf = sorted(glob.glob(f"{w}/17_raw_reads/fill/fill.report.tsv") + glob.glob(f"{w}/17_raw_reads/fill/h*/fill.report.tsv")); F = [r for f in rf for r in rows(f)]; out += two_haplotypes(F, "17_raw_reads/fill")
    o_, a_ = conflict_lines(F, [f[:-len("report.tsv")] + "conflicts.tsv" for f in rf], "17_raw_reads/fill"); out += o_; al += a_
    al += tail_alarms(f"{w}/17_raw_reads/gap_tails.tsv"); o_, a_ = end_join_lines(w); out += o_; al += a_
    o_, a_ = raw_copy_lines(w, "17_raw_reads/raw_depth.tsv", c, s); out += o_; al += a_
    ph = list(rows(f"{w}/17_raw_reads/phase_reads.tsv", "scaffold"))
    if ph:
        K = collections.Counter(r[-1] for r in ph); out.append(f"Arbitrary arms, by raw reads (phase_reads.tsv): " + ", ".join(f"{k} {v}" for k, v in K.most_common()) + "."); out += unfit_arms(ph)
        al += [f"{r[0]}:{r[1]}: {r[-1]}, reads to specific sequence here {int(r[8]) + int(r[9])}, on the homolog {r[11]} (D15)." for r in ph if r[-1] == "conflict"]
    o_, a_ = overlap_join_reads(f"{w}/17_raw_reads/overlap_join_reads.tsv", "17_raw_reads/overlap_join_reads.tsv", "raw"); out += o_; al += a_
    return out, al
def manual_fills(w):
    """Fills put in by hand (edits/manual_fills.tsv), as stage 14 applied them: hand edits, so D13 lists them for the user"""
    R = list(rows(f"{w}/15_final_raw/manual_fills.applied.tsv"))
    return [f"Gaps closed by hand (edits/manual_fills.tsv), {len(R)}; name each to the user with its evidence (D13): "
            + "; ".join(f"{r[0]}:{r[1]}-{r[2]} {r[3]}|{r[4]}, " + (f"{r[6]} bp put in" if r[5] != "none" else "nothing put in") + (f", {r[7]} and {r[8]} bp of the flanks trimmed" if r[7] != "0" or r[8] != "0" else "") + f": {r[10]}" for r in R)] if R else []
def join_rows(w):
    """stage 14: what each row of edits/join_decisions.tsv did (apply_join_decisions.py)"""
    R = list(rows(f"{w}/15_final_raw/join_decisions.applied.tsv")); idle = [r for r in R if r[3] == "open_already"]
    return ([f"Joins reopened by edits/join_decisions.tsv: {len(R) - len(idle)} of {len(R)} rows."] if R else []) + ([f"The other {len(idle)} did nothing, since the join is not made any more and the gap is open: " + "; ".join(f"{r[0]} {r[1]}|{r[2]}" for r in idle) + ". Such a row can be taken out."] if idle else [])
def r_apply(w, c, s):
    f = f"{w}/15_final_raw/stats.txt"; return ([open(f).read().strip()] if os.path.exists(f) else ["Final files unchanged."]) + join_rows(w) + manual_fills(w), []
def completeness_alarms(V, c, minComplete=95.0, maxRecoverable=1.0):
    """Low gene completeness on the placed scaffolds, and gene copies that unplaced sequence could add: a placement problem, not a sequence one."""
    al = []; bus = c.get("compleasm") or {}; lo = float(bus.get("min_complete", minComplete))
    for x in sorted(glob.glob(f"{V}/compleasm/h*/summary.txt")):
        name = x.split("/")[-2]
        if "_" in name: continue
        z = {m.group(1): float(m.group(2)) for m in (re.match(r"^([SD]):([\d.]+)%", l) for l in open(x)) if m}
        u = f"{V}/compleasm/{name}_unloc/summary.txt"; zu = {}
        if os.path.exists(u): zu = {m.group(1): float(m.group(2)) for m in (re.match(r"^([SD]):([\d.]+)%", l) for l in open(u)) if m}
        cu = zu.get("S", 0) + zu.get("D", 0) if zu else None
        if z and (cu if cu is not None else z.get("S", 0) + z.get("D", 0)) < lo:
            al.append(f"compleasm {name}: complete {z.get('S', 0) + z.get('D', 0):.2f}%" + (f", {cu:.2f}% with its unlocalized scaffolds" if cu is not None else "") + f", under {lo:g}% (compleasm.min_complete). Read complement.txt: genes complete in unplaced "
                      "sequence point to placement, not to missing sequence (D09, D16; unloc/ for chains with a known chromosome).")
    cg = f"{V}/compleasm/complement.txt"
    if os.path.exists(cg):
        m = re.search(r"short of \d+ per gene, on any scaffold: (\d+) of (\d+) \(([\d.]+)%\), in (\d+) genes; (\d+) of them complete in unplaced", open(cg).read())
        if m and float(m.group(3)) > maxRecoverable and int(m.group(5)) > 0:
            al.append(f"{m.group(1)} gene copies ({m.group(3)}%) short on the scaffolds, in {m.group(4)} genes; {m.group(5)} of those genes are complete in unplaced sequence. "
                      "Find which unplaced chains carry them (compleasm/unplaced) and why they were not placed: Hi-C rescue, tails (D16), tangles, or unloc/.")
    return al
def short_link_alarm(w):
    """Stage 09: neighbours that a graph link shorter than the builder's minimum joins (written_twice.py --short), with the ready-made row's reasons for and against"""
    S = list(rows(f"{w}/12_shared/short_links.tsv")); why = {(r[0], r[1]): r[3].partition(" joins by itself")[2].lstrip(".; ") for r in rows(f"{w}/12_shared/overlap_joins.edits.tsv") if len(r) > 3}
    if not S: return []
    one = lambda r: f"{r[0]} {r[1]}|{r[2]} {int(r[3]):,} bp" + (f" ({why[r[1], r[2]] or 'no other link, under half repeat'})" if (r[1], r[2]) in why else f" ({r[4]} differences, too many to join: no row)")
    return [f"{len(S)} pair{'s' if len(S) != 1 else ''} of neighbours {'have' if len(S) != 1 else 'has'} a graph overlap under 5 kb, which the builder does not join (12_shared/short_links.tsv): " + "; ".join(map(one, S[:15])) + (f" and {len(S) - 15} more" if len(S) > 15 else "")
            + ". Left so, there is a gap with the overlap on both sides of it, and stage 10 may offer a third chain that runs through as a tail. Where the two do belong side by side, the link is nearly always right; an order not yet curated can put them there wrongly, so check their places too. No count of reads here means that they were not looked at, not that none cross. 12_shared/overlap_joins.edits.tsv has the rows: check, and copy into edits/order_links.tsv now, since after stage 10 it costs a reset (D10)."]
def join_base_lines(w):
    """Stage 15: joins without a gap where bases are missing or stand twice (16_validate/join_bases.tsv, join_bases.py)"""
    f = "16_validate/join_bases.tsv"
    if not os.path.exists(f"{w}/{f}"): return [], []
    with open(f"{w}/{f}") as h: n = h.readline().split()[1]
    R = sorted((r for r in rows(f"{w}/{f}") if r[5] != "."), key=lambda r: -int(r[5])); D = [r for r in rows(f"{w}/{f}") if r[5] == "."]; at = lambda r: f"{r[0]}:{r[1]} {r[2]}|{r[3]}"
    out = [f"Joins without a gap, compared base by base ({f}): {n}" + ("" if R else ", none with bases missing or written twice") + (f"; at {len(D)} the two sides differ too much there to tell: {', '.join(map(at, D[:6]))}{' ...' if len(D) > 6 else ''}" if D else "") + "."]
    L, T = ([r for r in R if r[4] == k] for k in ("lost", "twice"))
    return out, [f"Bases missing at {len(L)} of {n} joins without a gap ({sum(int(r[5]) for r in L):,} bp) and written twice at {len(T)} ({sum(int(r[5]) for r in T):,} bp; {f}): " + "; ".join(f"{at(r)} {r[5]} bp {r[4]}" for r in R[:6]) + (f" and {len(R) - 6} more" if len(R) > 6 else "")
                 + ". The overlap was taken off at the wrong length. Chains built by an older version have such joins; elsewhere read filling made them. A join inside a gene matters most; name them to the user (D13)."] if R else []
def organelle_lines(w, given=False):
    """Stage 15: unplaced sequences that look like an organelle's genome, by review/organelles.py; a likeness unless a FASTA was given (inputs.organelles)"""
    f = "16_validate/organelles.tsv"; R = list(rows(f"{w}/{f}")); K = collections.defaultdict(list); M = collections.defaultdict(list)
    if not R: return ["inputs.organelles is given, but organelles.py made no table: the stage's log says why."] if given and not os.path.exists(f"{w}/{f}") else []
    for r in R:
        if r[3] != ".": K[r[3]].append(r)
        if r[11] != "." and float(r[12]) >= 0.5: M[r[11]].append(r)
    bp = lambda v: Mb(sum(int(r[1]) for r in v)); rest = [r for r in R if r[3] == "." and r not in [x for v in M.values() for x in v]]
    size = lambda v: " and ".join(f"{int(x[6]) / 1e3:.0f} kb at {float(x[8]):.0%} GC" + (f", linked in the graph to {x[10]} other unitig{'s' if x[10] != '1' else ''}" if int(x[10]) else "") for x in {r[2]: r for r in v}.values())
    out = f"Unplaced sequences that look like an organelle ({f}): " + ("; ".join(f"{k} {len(v)}, {bp(v)} (one genome written many times: {size(v)})" for k, v in sorted(K.items())) or "none") + "."
    if M: out += " By the FASTA of inputs.organelles: " + "; ".join(f"{k} {len(v)}, {bp(v)}" for k, v in sorted(M.items())) + "."
    elif K: out += " By size, GC and depth, with no gene looked at: say `looks like` in the hand-over: a large nuclear repeat, which has graph links to other unitigs, or a bacterium of that size and GC reads the same (D13). " + ("No sequence matches the FASTA of inputs.organelles." if given else "A FASTA in inputs.organelles names them.")
    return [out + (f" Other repeat unitigs: {len(rest)}, {bp(rest)}." if rest else "") + (" If they are, they are no part of the nuclear genome: tell the user, who may want them in a file of their own (D13)." if K or M else "")]
def weak_join_lines(w):
    """Stage 15: merged joins with too few corrected reads across (16_validate/join_reads.tsv, flag weak: under 3 with 10 kb on each side). An alarm where
    even 2 kb on each side finds under 3 and no audit of the raw reads (stage 13) passed the join; the others are named in a line."""
    f = "16_validate/join_reads.tsv"; R = [r for r in rows(f"{w}/{f}")]; W = sorted((r for r in R if r[-1] == "weak"), key=lambda r: (int(r[4]), int(r[6])))
    if not W: return [], []
    RJ = {(r[0], r[2], r[3]): (r[4], r[6]) for r in rows(f"{w}/17_raw_reads/overlap_joins.merged.tsv")}   # raw reads at the same joins, on builds where stage 13 counted them
    C = {}; last = {}; A = [r for r in rows(f"{w}/17_raw_reads/audit.tsv") if len(r) > 10 and r[4].isdigit()]
    for r in rows(f"{w}/12_shared/chains.agp"):
        if len(r) > 5 and r[4] == "W":
            if r[0] in last: C.setdefault(frozenset((last[r[0]], r[5])), re.sub(r"\.g\d+$", "", r[0]))
            last[r[0]] = r[5]
    def name(r):
        ch = C.get(frozenset((r[2][:-1], r[3][:-1]))); q = audited(r); n = None if q else RJ.get((r[0], r[2], r[3]))
        return f"{r[0]}:{r[1]} {r[2]}|{r[3]}{f' inside {ch}' if ch else ''} {r[4]}, {r[6]}" + (f" (raw reads: {q[10]} clean, {q[-1]})" if q else f" (raw reads: {n[0]}, {n[1]})" if n else "")
    audited = lambda r: next((x for x in A if x[3] == r[0] and int(x[4]) - 100 <= int(r[1]) <= int(x[4]) + int(x[5]) + 100), None)   # joins made by read filling
    bad = [r for r in W if int(r[4]) < 3 and (audited(r) or "?")[-1] != "pass"]; rest = [r for r in W if r not in bad]; out = []; al = []; key = "reads with 2 kb and with 10 kb each side"
    if len(rest) > 0.1 * len(R): out.append(f"Merged joins flagged weak, under 3 corrected reads with 10 kb on each side, but crossed by 3 or more with 2 kb ({f}): {len(rest)} of {len(R)}. So many mean that the reads are too short for the 10 kb count.")
    elif rest: out.append(f"Merged joins flagged weak ({f}; {key}), {len(rest)} of {len(R)} that shorter reads or the raw-read audit do hold: " + "; ".join(map(name, rest[:40])) + (" ..." if len(rest) > 40 else "") + ".")
    if bad: al.append(f"{len(bad)} of {len(R)} merged joins have under 3 corrected reads across, even with 2 kb on each side ({f}; {key}): " + "; ".join(map(name, bad[:20])) + (" ..." if len(bad) > 20 else "")
                      + ". The build shows no gap there. Look at the graph overlap, raw reads and Hi-C across each; if nothing holds it, break it (`inside`, a chain's own join: D04; a filled one: D18) or name it to the user (D13).")
    return out, al
def r_validate(w, c, s):
    V = f"{w}/16_validate"; out = []; al = []
    if os.path.exists(f"{V}/stats.txt"): out.append(open(f"{V}/stats.txt").read().strip())
    out += manual_fills(w)
    T = list(rows(f"{V}/telomeres.final.tsv", "#")); T = [r for r in T if len(r) >= 5 and r[0] != "seq"]
    out.append(f"Telomeric ends {sum(r[4].count('T') for r in T)} of {2 * len(T)}; telomere to telomere {sum(r[4] == 'TT' for r in T)} of {len(T)}.")
    for x in sorted(glob.glob(f"{V}/compleasm/*/summary.txt")):
        name = x.split("/")[-2]; z = [l.strip() for l in open(x) if re.match(r"^[SDFIMN]:", l)]; out.append(f"compleasm {name}: {' '.join(z)}")
    cg = f"{V}/compleasm/complement.txt"
    if os.path.exists(cg): out.append(open(cg).read().strip().replace("\n", "\n\n"))
    al += completeness_alarms(V, c)
    sc = f"{V}/juicebox/out_JBAT.scale"
    if os.path.exists(sc) and open(sc).read().strip() not in ("", "1"):
        al.append(f"The Juicebox map is scaled by {open(sc).read().strip()} (assembly over 2.1 Gb; 16_validate/juicebox/out_JBAT.scale). Say so in the hand-over, and check that scaffold edges fall where the .assembly puts them: a scaled map has not been tried here.")
    ut = f"{V}/unloc/unloc.txt"
    if os.path.exists(ut): out.append("Unlocalized scaffolds, part of the assembly handed over (leaving them out is the user's call, D13): " + open(ut).read().strip().replace("\n", "\n\n"))
    ct = f"{V}/maps/specific/crosstalk.tsv"
    if os.path.exists(ct):
        i = o = 0
        for r in rows(ct):
            try: i += float(r[2]); o += float(r[3])
            except (ValueError, IndexError): pass
        out.append(f"Specific-pair homolog fraction: {o / max(i + o, 1):.4f}")
    # homologs wholly inverted: a direction flag, not biology
    for f in sorted(glob.glob(f"{V}/sv/inv/*_vs_*.paf")):
        fw = rv = 0
        for l in open(f):
            q = l.split("\t")
            if int(q[10]) >= 100000:
                if q[4] == "+": fw += int(q[10])
                else: rv += int(q[10])
        if rv > fw: al.append(f"{os.path.basename(f)}: more inverted ({Mb(rv)}) than forward ({Mb(fw)}): check direction before calling anything an inversion; edits/flip.txt fixes direction (D12).")
    K = collections.defaultdict(list); lap = collections.Counter(); sat = collections.Counter()   # two_x_notes.py: windows that a shared chain's end explains are no collapse
    for r in rows(f"{V}/depth.2x_chains.tsv"):
        n = r[5] if len(r) > 5 else "."
        if n.startswith("overlap:"): lap[f"{r[4]} with {n[8:]}"] += 1
        else: K[(r[4], r[0])].append(float(r[3])); sat[(r[4], r[0])] += n == "satellite"
    if lap: out.append(f"Windows of 50 kb at 2x that are the end of a shared chain, held by the chain beside it, so no collapse (16_validate/depth.2x_chains.tsv, note overlap), {sum(lap.values())}: " + ", ".join(f"{x} ({50 * n} kb)" for x, n in lap.most_common(8)) + (" ..." if len(lap) > 8 else "") + ".")
    HC = {r[0] for r in rows(f"{w}/10_groups/hub_cores.tsv")}
    k2 = sorted(((c, sc, v) for (c, sc), v in K.items() if len(v) >= 2), key=lambda t: -len(t[2]))
    if k2: al.append(f"{len(k2)} chains placed as haplotype-specific read about 2x over 100 kb or more (16_validate/depth.2x_chains.tsv): "
                     + ", ".join(f"{c} on {sc} ({50 * len(v)} kb{', hub core' if c in HC else ''}{', satellite' if 2 * sat[c, sc] >= len(v) else ''})" for c, sc, v in k2[:15]) + (" ..." if len(k2) > 15 else "")
                     + ". Each holds both haplotypes collapsed: a hub to break and share (10_groups/hub_cores.tsv, D06, D14), or a shared chain placed once (D14). " + ("In satellite this depth counts no copies: use raw reads (17_raw_reads/raw_depth.tsv, D14). " if any(2 * sat[c, sc] >= len(v) for c, sc, v in k2[:15]) else "") +
                     f"Single windows ({sum(1 for v in K.values() if len(v) == 1)}) are counted, not listed.")
    m = f"{V}/sv/inv/merged.tsv"
    if os.path.exists(m) and not glob.glob(f"{V}/sv/inv/*_vs_*.paf"): out.append("Inverted homolog blocks: not tested, as no chromosome has two haplotypes to align.")
    elif os.path.exists(m):
        out.append(f"Inverted homolog blocks to test, of 400 kb aligned or more: {sum(1 for _ in open(m))} (sv/inv/merged.tsv, sv/bp_reads.tsv, sv/inversion_test.txt).")
        sm = [l.rstrip("\n").split("\t") for l in open(f"{V}/sv/inv/small.tsv")] if os.path.exists(f"{V}/sv/inv/small.tsv") else []
        if sm: out.append(f"Smaller inverted blocks, 100 to 400 kb aligned, listed but not tested (sv/inv/small.tsv): {len(sm)}: " + ", ".join(f"{r[0]} ({r[2].split()[1]} kb)" for r in sm[:12]) + (" ..." if len(sm) > 12 else "")
                          + ". Hi-C says little about the direction of blocks this small. Grade one only after its own test (D12).")
    o_, a_ = overlap_join_reads(f"{V}/overlap_join_reads.tsv", "16_validate/overlap_join_reads.tsv", "corrected", f"{w}/17_raw_reads/overlap_join_reads.tsv"); out += o_; al += a_
    o_, a_ = weak_join_lines(w); out += o_; al += a_
    o_, a_ = join_base_lines(w); out += o_; al += a_
    al += swap_alarms(f"{w}/13_scaffold/rescue_swaps.tsv")
    al += placed_copies_report(w, c, "16_validate/placed_copies.tsv", final=True)[1]
    o_, a_ = gap_copies_report(w, c, "16_validate/gap_copies.tsv", "D13: tell the user, or join and rebuild", "16_validate/placed_copies.tsv"); out += o_; al += a_
    F = "15_final_raw" if os.path.exists(f"{w}/15_final_raw/{c['sample']}.final.agp") else "15_final"
    ln = homolog_lengths(f"{w}/{F}/{c['sample']}.final.fasta.fai", f"{w}/{F}/{c['sample']}.final.agp"); d11 = {homolog_short(x) for x in homolog_lengths(f"{w}/15_final/{c['sample']}.final.fasta.fai", "")}
    old = [x for x in ln if homolog_short(x) in d11]; al += [x for x in ln if x not in old]   # stage 12 raised these, and D11 answered them
    if old: out.append(f"Scaffolds much shorter than their longest homolog, as at stage 12 and answered at D11, {len(old)}: " + ", ".join(f"{a} by {b}" for a, b in map(homolog_short, old)) + ". For the hand-over (D13).")
    al += component_alarms(f"{V}/unplaced_components.txt"); out += organelle_lines(w, bool((c.get("inputs") or {}).get("organelles")))
    # Hand tables set aside by a reset. Coordinates and haplotype numbers can change in a re-run, so these are lists to re-check, never rows to copy back.
    old = [os.path.relpath(f, w) for pat in ("16_validate/sv/sv_calls.tsv", "16_validate/curation_targets.tsv") for f in sorted(glob.glob(f"{w}/archive/*/{pat}")) if any(True for _ in rows(f))]
    if old: al.append("Hand tables from before a reset: " + ", ".join(old) + ". Re-test each row against this build and write the result in the new tables. Do not copy rows across: scaffold names and coordinates may have changed (D12, D13).")
    out.append("Hand the user the Juicebox files and the SV table (D13).")
    return out, al
FN = {"01_inputs": r_inputs, "03_depth": r_depth, "04_chains": r_chains, "05_hic_chains": r_hic, "06_evidence": r_evidence, "07_group": r_group, "08_bridges": r_bridges, "09_order": r_order, "10_arms_tails": r_arms, "11_build": r_build, "12_fill": r_fill, "13_rawreads": r_raw, "14_apply_joins": r_apply, "15_validate": r_validate}

def write(w, sid, c, s, active=lambda cond: True):
    st_ = BY_ID[sid]; out, al = FN[sid](w, c, s) if sid in FN else ([], [])
    with open(f"{w}/reports/{sid}.md", "w") as o:
        o.write(f"# {sid}: {st_.title}\n\n")
        for l in out: o.write(l + "\n\n" if not l.startswith(("```", "  ")) and not re.match(r"^\s*\d+x ", l) else l + "\n")
        if al:
            o.write("## Alarms\n\n"); [o.write(f"- {x}\n") for x in al]; o.write("\n")
        if st_.gates:
            o.write("## Decisions\n\n"); [o.write(f"- {g}: docs/decisions/{GUIDES[g]}\n") for g, cond in st_.gates if active(cond)]
