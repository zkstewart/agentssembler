#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''
Reference-free grouping of chains into haplotypes from Hi-C and allelic conflicts.

Score between chains = Hi-C links / sqrt(depth_a * depth_b). Two chains conflict (cannot share a
haplotype) when alleles.pairs.tsv shows >= --minConflict bp and >= --minConflictFrac of the shorter.
  1. Chains >= --seedLen are clustered into --chroms chromosomes by average linkage on Hi-C.
  2. Within each, average-linkage clustering into --ploidy haplotypes, never across a conflict, then
     single-chain moves while the same-haplotype link density improves.
  3. Shorter chains join the best non-conflicting group if they have >= --minLinks links there and
     >= --ratio times the next best; otherwise they stay unassigned.
Chains whose within-chain Hi-C density is below --minWithin (see chain_stats.py; --stats) do not seed
steps 1-2: their reads rarely place uniquely, so they carry little linkage and their "allelic" hits are
often repeats. They are only placed in step 3.

Shared chains (--shared, one chain per line): sequence collapsed over all haplotypes of a chromosome, found from read
depth. Their Hi-C comes from every haplotype, so they help step 1 but would merge haplotypes in steps 2-3. They are kept
out of those steps, then assigned to a chromosome: >= --minLinks links, and >= --ratio times the next chromosome by
links per group depth. Written to out_prefix.shared.tsv, with out_prefix.chroms.tsv (group to chromosome). A shared chain
is never in out_prefix.tsv as a member of a group: see make_shared_copies.py.

Dosage (--classDepth with --hap): above ploidy 2 a shared chain need not be in every haplotype. Its dosage is its median depth
over haplotype depth, from 2 to the number of haplotype groups of its chromosome. A chain below that number goes to
out_prefix.dosage.tsv with the groups chosen to carry it, ranked by: a graph link to a member (--endLinks), then no allele of
the chain among the members, then Hi-C links per group depth. The call column says what separated the chosen groups from
the rest: graph, alleles, hic (>= --ratio times the best group left out), or arbitrary. No file is written when every shared
chain is in every haplotype, which is always so at ploidy 2.

--hapFirst replaces steps 1-2: all seeds are clustered straight to chroms x ploidy haplotype groups under the conflict
constraint, and groups are then gathered into chromosomes, --ploidy at a time, by allele alignment. Each aligned chain pair
counts its allelic bp times (1 - divergence)^--deWeight, so that homologs outrank homeologs of similar aligned length.
Use it when homologs are divergent: Hi-C between homologs can then be as weak as between chromosomes, so forcing the
chromosome count first splits one chromosome by haplotype and merges two others. The merge scores around the target are
printed: a cliff right after the target is independent support for it. Tested at ploidy 2 only.

Chromosome refinement (--refineChroms, with --hapFirst; settings.refine_chroms): every haplotype-first run prints its suspect groups,
those over --suspectSize times the median group bp and those of a chromosome with other than --ploidy groups, with the merge-score ratio
at the target. With --refineChroms and any suspect group, each chromosome becomes the set of its groups' chains plus the shared seeds
called to it by observed/expected Hi-C, and the chains of suspect groups are re-scored against every set as sum(links)/(depth x sum(depth)),
leaving out their own group. A chain moves when another set scores --refineRatio times its own; chains go longest first, each move counts
at once, and a chain stops after three moves. Changed chromosomes are re-clustered into --ploidy haplotypes under the allele constraint.
Sets are never merged: more sets than --chroms is a D05 warning. A run with no suspect group is unchanged. It fixed two heavily collapsed
builds with thin Hi-C and left five others unchanged; re-scoring every group (leave-one-out) moved a correct chromosome's chain on one.

Hemizygous-like seeds (--hemiDensity, --hemiAllelic; ploidy 2 and up): a chain with no homolog, such as X or Z outside the
PAR in a heterogametic sample, keeps nearly all its Hi-C reads, because none tie with a homolog at MAPQ 0. A pair is kept
only when both ends map uniquely, so a chain's Hi-C depth (read ends on it, from links.tsv) grows with the square of its
unique-mapping rate, and its links to another chain with the product of the two rates. Average linkage divides links by
depth, so it scores such a chain's links too low by its rate's excess: on HG002 X's depth per Mb was 25 x the median and the
two halves of X scored below a merge of two chromosomes. A seed whose depth per Mb is at least --hemiDensity times the median
(length-weighted, over seeds neither shared nor at 1.5 x --hap or more), and whose allelic bp in alleles.pairs.tsv (satellite
partners excluded, as for conflicts) is under --hemiAllelic of its length, gets the depth sqrt(depth x length x median): the
geometric mean of its own and what a chain of its length would have at the median. That cancels the excess rate in every
links-per-depth score. Placing short chains (step 3) divides by the square root of group depth, where the rate already
cancels, so it uses the depth as measured. Collapsed sequence looks the same to Hi-C and alleles (one copy for both
haplotypes, no partner), so shared chains, and with --classDepth chains at 1.5 x --hap or more, are never called: on one
collapsed citrus build six such chains passed the density and allele tests. Every seed's figures go to
out_prefix.hemizygous.tsv, with call yes, no, shared or collapsed (passed the Hi-C and allele tests, but one copy for both
haplotypes), or off (--hemiDensity 0, or ploidy 1, where no chain has alleles).
Usage: hic_group.py links.tsv alleles.pairs.tsv chains.fai out_prefix --chroms N --ploidy N [--stats chain_stats.tsv] [--shared shared.txt]
         [--hapFirst [--refineChroms]] [--classDepth chain_class.tsv --hap H [--endLinks end_links.tsv]] [--hemiDensity 5 --hemiAllelic 0.1]
         [--flatGate 1.7] [--foundSets]
Flat libraries and collapsed chromosomes (0.3.29): a flatness index is printed; under --flatGate every Hi-C score uses balanced
inter-chain marginals. Chain-graph components (--endLinks) with no haplotype-specific seed are tested against the sets by Hi-C; one
that attaches to none is reported, and with --foundSets becomes a set of its own on its largest allele pair. Shared chains still
unassigned then take their component's chromosome (flat library or unseeded component only).
'''
import argparse, math, collections, io, contextlib
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("links"); p.add_argument("alleles"); p.add_argument("fai"); p.add_argument("out")
p.add_argument("--chroms",type=int,required=True); p.add_argument("--ploidy",type=int,required=True); p.add_argument("--shared"); p.add_argument("--hapFirst",action="store_true"); p.add_argument("--seedLen",type=int,default=1000000)
p.add_argument("--maxConflictDe",type=float,help="ignore allele pairs whose median divergence (alleles.pairs.tsv median_de) is above this: in a genome with old duplications, paralogs align like alleles and would forbid true merges. Off by default; the citrus genomes did not need it"); p.add_argument("--minConflict",type=int,default=50000); p.add_argument("--minConflictFrac",type=float,default=0.1)
p.add_argument("--stats"); p.add_argument("--minWithin",type=float,default=700)
p.add_argument("--repeat",help="chain_repeat.tsv: conflicts involving a chain above --maxRepeat are ignored, because satellite arrays align to each other without being alleles")
p.add_argument("--maxRepeat",type=float,default=0.5)
p.add_argument("--minLinks",type=int,default=10); p.add_argument("--ratio",type=float,default=2.0)
p.add_argument("--deWeight",type=float,default=10,help="--hapFirst: allelic bp of a chain pair count times (1 - median divergence) to this power")
p.add_argument("--classDepth",help="chain_class.tsv: median depth per chain, for the dosage of shared chains"); p.add_argument("--hap",type=float,help="haplotype depth, with --classDepth")
p.add_argument("--hemiDensity",type=float,default=5.0,help="hemizygous-like seed: Hi-C depth per Mb at least this many times the median seed's (0: off)"); p.add_argument("--hemiAllelic",type=float,default=0.1,help="... and allelic bp under this fraction of its length")
p.add_argument("--endLinks",help="end_links.tsv: graph links from a shared chain to a group's members rank that group first for its dosage"); p.add_argument("--minOverlap",type=int,default=5000)
p.add_argument("--graphHops",type=int,default=3,help="with --endLinks: a shared chain takes the one chromosome of the grouped chains this many graph hops away or nearer, when Hi-C names no other (0: off)")
p.add_argument("--flatGate",type=float,default=1.7,help="use balanced inter-chain marginals in place of read-end depth for every Hi-C score, when the flatness index is under this (0: never)")
p.add_argument("--foundSets",action="store_true",help="--hapFirst, ploidy 2, with --endLinks: a graph component with no seed and no Hi-C to any set becomes a chromosome set of its own, its largest allele pair the two groups")
p.add_argument("--foundMin",type=float,default=0.25,help="unseeded component: at least this many dosage-weighted chromosomes"); p.add_argument("--foundMax",type=float,default=1.5,help="--foundSets: no set from a component over this many chromosomes")
p.add_argument("--attachOE",type=float,default=1.15,help="a component attaches to a set when its balanced O/E lower bound is at least this ..."); p.add_argument("--attachRatio",type=float,default=1.1,help="... and this many times the next set's")
p.add_argument("--refineChroms",action="store_true",help="--hapFirst: re-score the chains of suspect groups (oversized or unpaired) against each chromosome's other chains, shared ones included, by observed/expected Hi-C (see above)")
p.add_argument("--suspectSize",type=float,default=1.6,help="a group over this many times the median group bp is suspect"); p.add_argument("--refineRatio",type=float,default=1.3,help="--refineChroms: a chain moves when another chromosome scores this many times its own"); p.add_argument("--refineRounds",type=int,default=10)
a=p.parse_args()
if a.classDepth and not a.hap: p.error("--classDepth needs --hap")
if a.refineChroms and not a.hapFirst: p.error("--refineChroms needs --hapFirst")
L={l.split("\t")[0]:int(l.split("\t")[1]) for l in open(a.fai)}
lk=collections.defaultdict(dict); dep={}
for l in open(a.links):
    x,y,n=l.rstrip().split("\t")
    if y==".": dep[x]=int(n)
    else: lk[x][y]=int(n); lk[y][x]=int(n)
w=lambda x,y: lk[x].get(y,0)/math.sqrt(max(dep.get(x,1),1)*max(dep.get(y,1),1))
conf=collections.defaultdict(set); sat=set()
if a.repeat:
    sat={l.split("\t")[0] for l in open(a.repeat) if l[0]!="#" and float(l.split("\t")[2])>a.maxRepeat}
    print(f"# {len(sat)} chains above repeat fraction {a.maxRepeat}: {sum(L[c] for c in sat)/1e6:.1f} Mb; their conflicts are ignored")
for l in open(a.alleles):
    if l[0]=="#": continue
    s=l.split("\t"); x,y,bx,by=s[0],s[1],int(s[2]),int(s[3])
    if x in sat or y in sat: continue
    if a.maxConflictDe is not None and len(s)>4 and s[4].strip()!="nan" and float(s[4])>a.maxConflictDe: continue
    if min(bx,by)>=a.minConflict and min(bx,by)>=a.minConflictFrac*min(L[x],L[y]): conf[x].add(y); conf[y].add(x)   # fraction of the shorter
lowinfo=set()
if a.stats:
    for l in open(a.stats):
        if l[0]=="#": continue
        r=l.split("\t")
        if float(r[2])<a.minWithin: lowinfo.add(r[0])
shared=set(l.split()[0] for l in open(a.shared) if l.strip() and l[0]!="#") if a.shared else set()
seeds=[c for c in L if L[c]>=a.seedLen and dep.get(c,0)>0 and c not in lowinfo]
print(f"# {len(seeds)} seeds; low-information chains >= seedLen held back: {sum(1 for c in lowinfo if L[c]>=a.seedLen)}, {sum(L[c] for c in lowinfo if L[c]>=a.seedLen)/1e6:.1f} Mb")
# Hemizygous-like seeds get the geometric mean of their depth and the median depth for their length (see above).
# Run on HG002 (only its two X chains called, at 25 and 26 x) and eight citrus builds (none called, groups unchanged).
dep0=dict(dep)                                                  # as measured, for placing short chains (step 3)
if seeds:
    md={l.split("\t")[0]:float(l.split("\t")[2]) for l in open(a.classDepth) if l[0]!="#"} if a.classDepth else {}
    dx={c:md[c]/a.hap for c in seeds if c in md}
    ref=[c for c in seeds if c not in shared and dx.get(c,0)<1.5] or seeds   # the median excludes one-copy-for-both chains
    D=sorted((dep[c]/(L[c]/1e6),L[c]) for c in ref); half=sum(n for _,n in D)/2; acc=0
    for H,n in D:
        acc+=n
        if acc>=half: break
    alb=collections.Counter(); hemi=[]; on=a.hemiDensity>0 and a.ploidy>=2
    for l in open(a.alleles):
        if l[0]=="#": continue
        r=l.split("\t")
        if r[0] in sat or r[1] in sat: continue
        if a.maxConflictDe is not None and len(r)>4 and r[4].strip()!="nan" and float(r[4])>a.maxConflictDe: continue
        alb[r[0]]+=int(r[2]); alb[r[1]]+=int(r[3])
    with open(a.out+".hemizygous.tsv","w") as o:
        o.write("#chain\tlength\thic_ends_per_mb\tx_median\tallelic_bp\tallelic_frac\tcall\tdepth_x_hap\n")
        for c in sorted(seeds,key=lambda c:-dep[c]/L[c]):
            x=dep[c]/(L[c]/1e6)/H; f=min(alb[c]/L[c],1.0); d=dx.get(c)
            # call: yes; shared or collapsed (passed the Hi-C and allele tests, but one copy for both haplotypes); no; off
            call="off" if not on else "no" if not (x>=a.hemiDensity and f<a.hemiAllelic) else "shared" if c in shared else "collapsed" if d is not None and d>=1.5 else "yes"
            if call=="yes": hemi.append(c)
            o.write(f"{c}\t{L[c]}\t{dep[c]/(L[c]/1e6):.0f}\t{x:.2f}\t{alb[c]}\t{f:.3f}\t{call}\t{'.' if d is None else f'{d:.2f}'}\n")
    for c in hemi: dep[c]=math.sqrt(dep[c]*max(L[c]/1e6*H,1.0))
    print(f"# hemizygous-like seeds (Hi-C depth >= {a.hemiDensity:g} x the median {H:.0f} read ends/Mb, allelic < {a.hemiAllelic:g} of length): {len(hemi)}, {sum(L[c] for c in hemi)/1e6:.1f} Mb"
          +("; depth rescaled: "+", ".join(hemi) if hemi else "")+("" if on else " (off at ploidy 1)" if a.hemiDensity>0 else " (off)"))
# Flat libraries and collapsed chromosomes (0.3.29; review/seedless_chromosome). Read-end depth (dep) counts both ends of every
# within-chain pair, a share that falls with chain length, so dividing by it biases long against short chains by more than the
# 1.3-1.5 x cis signal of a flat library. Balanced marginals (expected links x-y = b[x] b[y], fitted to each chain's inter-chain
# total) remove that. The flatness index is the 95th percentile over the median of balanced O/E for pairs of chains of 1 Mb or more
# with at least 20 expected links: 1.40 on the flat build, 1.98-3.41 on four others. Under --flatGate every Hi-C score uses b.
bal={}; ch=[c for c in L if lk.get(c)]
if ch:
    bal={c:1.0 for c in ch}; T={c:sum(lk[c].values()) for c in ch}
    for it in range(200):
        s_=sum(bal.values()); mx=0
        for c in ch:
            e=bal[c]*(s_-bal[c]); r=T[c]/e if e>0 else 1; mx=max(mx,abs(r-1)); bal[c]*=r**0.5
        if mx<1e-4: break
def pct(v,q):
    v=sorted(v); x=q*(len(v)-1); i=int(x); return v[i]+(v[min(i+1,len(v)-1)]-v[i])*(x-i)
big=[c for c in L if L[c]>=1e6 and c in bal]
ov=[lk[x].get(y,0)/(bal[x]*bal[y]) for i,x in enumerate(big) for y in big[i+1:] if bal[x]*bal[y]>=20]
flat=pct(ov,0.95)/pct(ov,0.5) if len(ov)>=20 and pct(ov,0.5)>0 else None
balanced=flat is not None and flat<a.flatGate
print(f"# flatness index {'n/a' if flat is None else f'{flat:.2f}'} (95th percentile over median of balanced O/E, chain pairs >= 1 Mb); "
      +(f"under {a.flatGate:g}: Hi-C scores use balanced marginals" if balanced else "scores use read-end depth"))
if balanced: dep={c:bal.get(c,0.0) for c in dep}
FL=1e-9 if balanced else 1
def lower_oe(A,B):
    """balanced O/E lower bound of the links between chain sets A and B, (O - 2 sqrt O)/E, or None under 30 expected links"""
    o=sum(lk[x].get(y,0) for x in A for y in B); e=sum(bal.get(x,0) for x in A)*sum(bal.get(y,0) for y in B)
    return (o-2*math.sqrt(o))/e if e>=30 else None
# Components of the chain graph (--endLinks at --minOverlap). Collapse joins a chromosome's haplotypes in the unitig graph, so the most
# collapsed chromosomes are the best-connected components, and the ones haplotype-first grouping cannot seed.
nbr=collections.defaultdict(set)
if a.endLinks:
    for l in open(a.endLinks):
        if l[0]=="#": continue
        r=l.rstrip("\n").split("\t"); u,v=r[0][:-1],r[1][:-1]
        if u!=v and u in L and v in L and int(r[4])>=a.minOverlap: nbr[u].add(v); nbr[v].add(u)
comp={}; comps=[]
for c in sorted(L):
    if c in comp: continue
    S={c}; st=[c]
    while st:
        x=st.pop()
        for y in nbr[x]:
            if y not in S: S.add(y); st.append(y)
    for x in S: comp[x]=len(comps)
    comps.append(S)
mdep={l.split("\t")[0]:float(l.split("\t")[2]) for l in open(a.classDepth) if l[0]!="#"} if a.classDepth else {}
dosw=lambda S: sum(L[c]*(max(1,round(mdep[c]/a.hap)) if c in shared and c in mdep else 1) for c in S)   # a shared chain counts once per haplotype
mean_chr=dosw(L)/a.chroms
def dsum(S): return max(sum(dep.get(x,0) for x in S),FL)
def avg(A,B): return sum(lk[x].get(y,0) for x in A for y in B)/(dsum(A)*dsum(B))  # average linkage: unbiased by size
def clash(A,B): return any(conf[x]&B for x in A)
def agglomerate(items,k,constrained):
    C={i:{c} for i,c in enumerate(items)}
    while len(C)>k:
        best=None; ks=list(C)
        for i,g in enumerate(ks):
            for h in ks[i+1:]:
                s=avg(C[g],C[h])
                if (best is None or s>best[0]) and not (constrained and clash(C[g],C[h])): best=(s,g,h)
        if best is None or best[0]==0: print(f"# stopped at {len(C)} clusters (wanted {k})"); break
        C[best[1]]|=C.pop(best[2])
    return C
G={}; MS={}; unpaired=set(); pinned=set(); pin_cid=set(); tgt=a.chroms*a.ploidy; attached=False; found=[]
def hap_cluster(hs,target):
    G={}; MS={}; unpaired=set()
    C={i:{c} for i,c in enumerate(hs)}; scores=[]; snap=None
    while len(C)>target-4:
        if len(C)==target: snap={k:set(v) for k,v in C.items()}
        best=None; ks=list(C)
        for i,g in enumerate(ks):
            for h in ks[i+1:]:
                x=avg(C[g],C[h])
                if (best is None or x>best[0]) and not clash(C[g],C[h]): best=(x,g,h)
        if best is None or best[0]==0: break
        scores.append((len(C),best[0]*1e9)); MS[len(C)]=best[0]
        C[best[1]]|=C.pop(best[2])
    print("# merge scores (clusters before merge, score):"," ".join(f"{k}:{v:.1f}" for k,v in scores if k<=target+4))
    if snap is None: snap={k:set(v) for k,v in C.items()}; print(f"# WARNING: clustering stopped at {len(C)} groups and never passed through {target}")
    # Gather groups into chromosomes, --ploidy at a time, by allelic bp. The sets are chosen on identity-weighted bp; plain bp is
    # what is reported, and what numbers the chromosomes.
    gl=list(snap); owner={c:g for g,S in snap.items() for c in S}; bp=collections.Counter(); wbp=collections.Counter()
    for l in open(a.alleles):
        if l[0]=="#": continue
        r=l.split("\t"); x,y=r[0],r[1]
        if x in sat or y in sat or x not in owner or y not in owner or owner[x]==owner[y]: continue
        k=frozenset((owner[x],owner[y])); n=min(int(r[2]),int(r[3])); bp[k]+=n; wbp[k]+=n*max(0.0,1-float(r[4]))**a.deWeight
    S={g:[g] for g in gl}; made=[]
    while True:
        best=None; ks=list(S)
        for i,g in enumerate(ks):
            for h in ks[i+1:]:
                if len(S[g])+len(S[h])>a.ploidy: continue
                x=sum(wbp[frozenset((u,v))] for u in S[g] for v in S[h])/(len(S[g])*len(S[h]))
                if x>0 and (best is None or x>best[0]): best=(x,g,h)
        if best is None: break
        S[best[1]]+=S.pop(best[2])
        if best[1] not in made: made.append(best[1])
        if best[2] in made: made.remove(best[2])
    inside=lambda M: [bp[frozenset((u,v))] for i,u in enumerate(M) for v in M[i+1:]]
    keys={k:k for k in bp}; cid=0; word="pair" if a.ploidy==2 else "set"
    for g in sorted(made,key=lambda g:-sum(inside(S[g]))):
        M=S[g]; M=list(keys.get(frozenset(M),M)) if len(M)==2 else M
        for j,x in enumerate(M): G[(cid,j)]=set(snap[x])
        out=max((w for q,w in bp.items() if len(q&set(M))==1),default=0)
        print(f"# {word} c{cid}: {' + '.join(f'{sum(L[c] for c in snap[x])/1e6:.1f}' for x in M)} Mb, allelic {min(inside(M))/1e6:.1f} Mb{'' if len(M)==2 else ' in its weakest pair'}; next best for {'either' if len(M)==2 else 'any member'} {out/1e6:.1f} Mb"+("" if len(M)==a.ploidy else f"; WARNING: {len(M)} of {a.ploidy} haplotypes"))
        cid+=1
    for g in gl:
        if g in S and g not in made: G[(cid,0)]=set(snap[g]); unpaired.add((cid,0)); cid+=1; print(f"# WARNING: unpaired group of {sum(L[c] for c in snap[g])/1e6:.1f} Mb")
    return G,MS,unpaired
def comp_line(S):
    return f"component of {sum(L[c] for c in S)/1e6:.1f} Mb ({len(S)} chains, {sum(L[c] for c in S if c in shared)/1e6:.1f} Mb shared, {dosw(S)/mean_chr:.2f} of a chromosome)"
def attach(S,sets):
    """(set, line): the set a component's Hi-C names (balanced O/E lower bound >= --attachOE and --attachRatio x the next), or None"""
    sc=sorted(((lower_oe(S,T) or 0.0,k) for k,T in sets.items()),reverse=True)
    if not sc: return None,"no set to test"
    nx=sc[1][0] if len(sc)>1 else 0.0
    return (sc[0][1] if sc[0][0]>=a.attachOE and sc[0][0]>=a.attachRatio*nx else None),f"best O/E c{sc[0][1]} {sc[0][0]:.2f}, next {nx:.2f}"
if a.hapFirst:
    target=a.chroms*a.ploidy; hs=[c for c in sorted(seeds,key=lambda c:-L[c]) if c not in shared]
    print(f"# haplotype-first: {len(hs)} seeds, {sum(L[c] for c in hs)/1e6:.1f} Mb, target {target} groups")
    if len(hs)<target: print(f"# WARNING (seeds): {len(hs)} haplotype-specific seeds for {target} haplotype groups; {len(seeds)-len(hs)} seeds are shared")
    # Unseeded components: no haplotype-specific seed, at least --foundMin of a dosage-weighted chromosome. A first clustering, silent, gives
    # the sets to test each against; one whose Hi-C names no set is a collapsed chromosome, and the groups split another to reach the target.
    hset=set(hs); cand=[S for S in comps if not S&hset and dosw(S)>=a.foundMin*mean_chr] if a.endLinks and a.ploidy>=2 else []
    found=[]
    if cand:
        with contextlib.redirect_stdout(io.StringIO()): G1,_,_=hap_cluster(hs,target)
        sets1=collections.defaultdict(set)
        for g,S in G1.items(): sets1[g[0]]|=S
        nf=0
        for S in sorted(cand,key=lambda S:-dosw(S)):
            k,why=attach(S,sets1)
            if k is not None: attached=True; print(f"# unseeded {comp_line(S)}: Hi-C places it with the chromosome of {min(sets1[k],key=lambda c:(-L[c],c))} ({why}); its shared chains follow it"); continue
            pairs=sorted(((min(L[x],L[y]),x,y) for x in S for y in conf[x] if y in S and x<y and x not in shared and y not in shared),reverse=True)
            if not a.foundSets: act="found_sets is off: the groups are probably splitting another chromosome to reach the target (D05)"
            elif a.ploidy!=2: act="no set is founded above ploidy 2 (untested): the groups are probably splitting another chromosome (D05)"
            elif dosw(S)>a.foundMax*mean_chr: act=f"over {a.foundMax:g} chromosomes, so no set is founded: it may join two collapsed chromosomes (D05)"
            elif not pairs: act="no allele pair in it to found a set on (D05)"
            elif nf+1>max(1,a.chroms//4) or len(hs)<target-2*(nf+1): act="more unseeded components than sets may be founded, or too few seeds left for the rest: none founded for this one (D05)"
            else:
                _,x,y=pairs[0]; found.append((x,y)); pinned|={x,y}; nf+=1
                act=f"founded a chromosome set on its allele pair {x} ({L[x]/1e6:.2f} Mb) and {y} ({L[y]/1e6:.2f} Mb); check it at D05"
            print(f"# WARNING (component): unseeded {comp_line(S)} has no Hi-C to any set ({why}): a collapsed chromosome; {act}")
    if found: hs=[c for c in hs if c not in pinned]; target-=a.ploidy*len(found); tgt=target; print(f"# founded sets: {len(found)}; target for the rest {target} groups")
    G,MS,unpaired=hap_cluster(hs,target)
    for x,y in found:
        k=max((g[0] for g in G),default=-1)+1; G[(k,0)]={x}; G[(k,1)]={y}; pin_cid.add(k)
        print(f"# founded set c{k}: {x} + {y}")
else:
    # Stage 1: chromosomes. Stage 2: haplotypes within each, never across an allelic conflict.
    chroms=agglomerate(seeds,a.chroms,False)
    print("# chromosome cluster sizes Mb:",sorted((round(sum(L[c] for c in S)/1e6,1) for S in chroms.values()),reverse=True))
    for cid,S in chroms.items():
        hs=sorted((c for c in S if c not in shared),key=lambda c:-L[c])
        print(f"# chromosome {cid}: {len(S)} seeds, {len(hs)} haplotype-specific, {sum(L[c] for c in S if c in shared)/1e6:.1f} Mb shared, {sum(L[c] for c in hs)/1e6:.1f} Mb specific")
        for j,H in enumerate(agglomerate(hs,a.ploidy,True).values()): G[(cid,j)]=set(H)
    z=sum(1 for S in chroms.values() if not any(c not in shared for c in S))
    if a.ploidy>1 and z and 4*z>=len(chroms): print(f"# WARNING (seeds): {z} of {len(chroms)} chromosomes have no haplotype-specific seed")
def suspects(G,unpaired):
    """Groups over --suspectSize x the median group bp, and groups of a chromosome with other than --ploidy haplotypes (unpaired)."""
    gbp={g:sum(L[c] for c in S) for g,S in G.items()}; med=sorted(gbp.values())[len(gbp)//2] if gbp else 0
    n=collections.Counter(g[0] for g in G)
    return {g for g in G if gbp[g]>a.suspectSize*med}|{g for g in G if g in unpaired or n[g[0]]!=a.ploidy},gbp,med
if a.hapFirst:
    # The suspect check is printed on every haplotype-first run, so that the D05 alarm can say when --refineChroms would act.
    T=tgt; cliff=MS[T+1]/MS[T] if MS.get(T) and MS.get(T+1) else None
    sus,gbp,med=suspects(G,unpaired)
    print(f"# suspect groups (over {a.suspectSize:g} x the median {med/1e6:.1f} Mb, or unpaired): "+(", ".join(f"c{g[0]} {gbp[g]/1e6:.1f} Mb" for g in sorted(sus,key=lambda g:-gbp[g])) or "none")
          +f"; merge-score ratio at the target {'n/a' if cliff is None else f'{cliff:.2f}'}")
if a.refineChroms and sus:
    # Chromosome refinement (settings.refine_chroms). In a heavily collapsed sample a haplotype's own chains are separated by shared
    # stretches, Hi-C directly between them is close to background, and a wrong early merge in the clustering above (several chromosomes
    # in one group) cannot be undone. Each chromosome is taken as the set of its groups' chains plus the shared seeds called to it. A chain
    # of a suspect group is scored against every set as observed/expected Hi-C, sum(links)/(depth_c x sum(depth)), leaving out its own
    # group: inside a mixed group a chromosome's chains link to each other and hold the group together. It moves when another set scores
    # --refineRatio times its own. Chains are taken longest first and each move counts at once; a chain that has moved three times stops.
    # Chromosomes that changed are re-clustered into --ploidy haplotypes under the allele constraint (step 2 above). Sets are never merged:
    # when more sets than --chroms remain, the smallest are reported for D05. Leave-one-out on every group was tried and moved 4.1 Mb of a
    # well-grouped build to the wrong chromosome; only suspect groups move here, so a build with none is untouched.
    cof={c:g[0] for g,S in G.items() for c in S}; hg0={c:S for g,S in G.items() for c in S}
    def sets():
        M=collections.defaultdict(set)
        for c,k in cof.items(): M[k].add(c)
        return M
    def oe(c,X):
        X=[y for y in X if y!=c]; E=dep.get(c,0)*sum(dep.get(y,0) for y in X)
        return sum(lk[c].get(y,0) for y in X)/E if E else 0.0
    def place_shared(c,M):
        r=sorted(((oe(c,M[k]),k) for k in M),reverse=True)
        if r and r[0][0]>=a.refineRatio*max(r[1][0] if len(r)>1 else 0,1e-12): return r[0][1]
    sh=[c for c in seeds if c in shared]
    for c in sh:
        k=place_shared(c,sets())
        if k is not None: cof[c]=k
    cof0=dict(cof); movable={c for g in sus for c in G[g]}-pinned; nmv=collections.Counter(); total=0
    for rnd in range(a.refineRounds):
        n=0; bp=0
        for c in sorted(movable,key=lambda c:(-L[c],c)):
            M=sets(); cur=cof[c]; ex=hg0[c]
            if not M[cur]-ex:
                # Its set is its own group alone (an unpaired group with no shared seed): with no reference left, scoring against 0 moved
                # the whole group into whatever set had any Hi-C, often the one holding its allele partners through mis-mapped reads
                # (IrPhSD_4346 84.1 Mb in a wrong set, HG002 v1 285 Mb). Such a chain is placed as a shared chain is: the best set over
                # the runner-up by --refineRatio, its allele partners left out of every set.
                r=sorted(((oe(c,M[k]-ex-conf[c]),k) for k in M if k!=cur and k not in pin_cid),reverse=True)
                if r and r[0][0]>=a.refineRatio*max(r[1][0] if len(r)>1 else 0,1e-12):
                    cof[c]=r[0][1]; nmv[c]+=1; n+=1; bp+=L[c]
                    if nmv[c]>2: movable.discard(c)
                continue
            own=oe(c,M[cur]-ex); best=max(((oe(c,M[k]-ex),k) for k in M if k!=cur and k not in pin_cid),default=(0,None))   # nothing moves into a founded set
            if best[1] is not None and best[0]>=a.refineRatio*max(own,1e-12):
                cof[c]=best[1]; nmv[c]+=1; n+=1; bp+=L[c]
                if nmv[c]>2: movable.discard(c)
        M=sets()
        for c in sh:
            if c not in cof:
                k=place_shared(c,M)
                if k is not None: cof[c]=k; n+=1; bp+=L[c]
        print(f"# refine round {rnd+1}: {n} moves, {bp/1e6:.1f} Mb"); total+=n
        if not n: break
    M=sets(); changed={cof0.get(c) for c in cof if cof0.get(c)!=cof[c]}|{cof[c] for c in cof if cof0.get(c)!=cof[c]}
    moved=[c for c in cof if c in cof0 and cof0[c]!=cof[c] and c not in shared]
    if len(M)>a.chroms:
        print(f"# WARNING (D05): {len(M)} chromosome sets for {a.chroms} chromosomes after refinement; not merged: "
              +", ".join(f"c{k} {sum(L[c] for c in S)/1e6:.1f} Mb" for k,S in sorted(M.items(),key=lambda kv:sum(L[c] for c in kv[1]))[:len(M)-a.chroms])
              +" (smallest). Merge by hand from alleles or graph links, if they belong to another chromosome.")
    G0=G; G={g:S for g,S in G0.items() if g[0] not in changed}
    for k in sorted(k for k in M if k in changed):
        hs=sorted((c for c in M[k] if c not in shared),key=lambda c:-L[c])
        print(f"# refined chromosome c{k}: {sum(L[c] for c in M[k])/1e6:.1f} Mb, {sum(L[c] for c in M[k] if c in shared)/1e6:.1f} Mb shared")
        for j,H in enumerate(agglomerate(hs,a.ploidy,True).values()): G[(k,j)]=set(H)
    sus2,gbp2,med2=suspects(G,{g for g in unpaired if g[0] not in changed})   # a regrouped chromosome's pairing is its group count
    print(f"# refine chroms: {total} moves, {len(moved)} haplotype-specific seeds changed chromosome ({sum(L[c] for c in moved)/1e6:.1f} Mb); "
          f"{len(changed)} chromosomes regrouped; {len(G)} groups; suspect after: "+(", ".join(f"c{g[0]} {gbp2[g]/1e6:.1f} Mb" for g in sorted(sus2,key=lambda g:-gbp2[g])) or "none"))
elif a.refineChroms: print("# refine chroms: no suspect group, nothing to refine")
# Single-chain moves while same-haplotype links per depth improve. A chain may change chromosome, because
# whole-chain linkage in step 1 can be diluted for a chain that only touches its neighbours at one end
of={c:g for g,S in G.items() for c in S}
changed=True; rounds=0
while changed and rounds<50:
    changed=False; rounds+=1
    for c in sorted(of,key=lambda c:L[c]):
        cur=of[c]
        if c in pinned: continue                            # a founded set's pair stays, and nothing joins it here: a tiny group's depth is noise
        val=lambda g:sum(lk[c].get(x,0) for x in G[g] if x!=c)/max(sum(dep.get(x,0) for x in G[g] if x!=c),FL)
        bg,bs=cur,val(cur)
        for g in G:
            if g==cur or conf[c]&G[g] or G[g]&pinned: continue
            if val(g)>bs*1.05: bg,bs=g,val(g)
        if bg!=cur and len(G[cur])>1: G[cur].discard(c); G[bg].add(c); of[c]=bg; changed=True
print("# move rounds",rounds)
# shorter chains
unas=[]
for c in sorted((c for c in L if c not in of and c not in shared),key=lambda c:-L[c]):
    sc=[]
    for g,S in G.items():
        n=sum(lk[c].get(x,0) for x in S)
        sc.append((n/math.sqrt(max(sum(dep0.get(x,0) for x in S),1)),n,g,bool(conf[c]&S)))   # measured depth: the rate cancels here
    sc.sort(reverse=True)
    allowed=[x for x in sc if not x[3]]
    if allowed and allowed[0][1]>=a.minLinks and (len(allowed)<2 or allowed[0][0]>=a.ratio*max(allowed[1][0],1e-12)):
        G[allowed[0][2]].add(c); of[c]=allowed[0][2]
    else: unas.append(c)
order=sorted(G,key=lambda g:-sum(L[c] for c in G[g]))
with open(a.out+".tsv","w") as o:
    o.write("#chain\tlength\tgroup\n")
    for i,g in enumerate(order,1):
        for c in sorted(G[g],key=lambda c:-L[c]): o.write(f"{c}\t{L[c]}\tg{i:02d}\n")
    for c in unas: o.write(f"{c}\t{L[c]}\tunassigned\n")
    for c in sorted(shared,key=lambda c:-L[c]): o.write(f"{c}\t{L[c]}\tshared\n")
rank={g:f"g{i:02d}" for i,g in enumerate(order,1)}
with open(a.out+".chroms.tsv","w") as o:
    for g in order: o.write(f"{rank[g]}\tc{g[0]}\n")
if shared:
    # Links per unit of chromosome depth. Assigned shared chains join their chromosome for the next round, because a
    # mostly collapsed chromosome has little haplotype-specific sequence to link to.
    # The graph first. On a library whose cis and trans contacts differ little (same-chromosome pairs of chains 1.3 x others,
    # against 2.3-4.8 on other builds), no shared chain may pass the Hi-C ratio, though most sit within a few unitig-graph hops of
    # their chromosome's chains, through short chains left out of every group (bubble arms beside the collapse). A shared chain
    # takes the chromosome when every grouped (or already assigned) chain at the nearest hop, up to --graphHops, is on that one
    # chromosome, unless Hi-C passes the ratio for another. Tested against a reference in D14_shared_chains.md: 3 hops made no
    # wrong call, 5 made one.
    cids=sorted({g[0] for g in G}); mem={k:set().union(*(G[g] for g in G if g[0]==k)) for k in cids}; call={}; how={}
    def graph_chrom(c,where):
        seen={c}; front={c}
        for h in range(a.graphHops):
            front={y for x in front for y in nbr[x]}-seen; seen|=front
            ks={where[y] for y in front if y in where}
            if ks: return ks.pop() if len(ks)==1 else None
            if not front: return None
        return None
    for rnd in range(20):   # assigned chains extend the walk: 11 rounds on the flat library
        new={}; nh={}
        where={x:k for k in cids for x in mem[k]}; where.update(call)
        for c in shared:
            sc=[]
            for k in cids:
                X=mem[k]|{x for x,y in call.items() if y==k and x!=c}
                n=sum(lk[c].get(x,0) for x in X); sc.append((n/max(sum(dep.get(x,0) for x in X),FL),n,k))
            sc.sort(reverse=True); b=sc[0]; r=b[0]/max(sc[1][0],1e-12) if len(sc)>1 else float('inf')   # one chromosome seeded (an inbred sample at ploidy 2)
            hic=b[2] if b[1]>=a.minLinks and r>=a.ratio else None
            gk=graph_chrom(c,{x:k for x,k in where.items() if x!=c}) if nbr and a.graphHops>0 else None
            if gk is not None and hic in (None,gk): new[c]=gk; nh[c]="graph" if hic is None else "hic"
            elif hic is not None: new[c]=hic; nh[c]="hic"
        if new==call: break
        call,how=new,nh
    print(f"# shared assignment rounds {rnd+1}")
    # By component, for those still unassigned: a component whose grouped and called chains are all of one chromosome gives it to its
    # shared chains; one with none takes the set its Hi-C names (balanced O/E lower bound, as above); one with two or more is left
    # for D14 (a translocation, or a false graph join). Only on a flat library, or when an unseeded component was found: elsewhere the
    # Hi-C and graph calls above stand alone, as before 0.3.29 (an inbred sample at ploidy 2 has components of every kind).
    if nbr and (balanced or found or attached):
        setof={x:g[0] for g,S in G.items() for x in S}; setof.update(call)
        for S in sorted(comps,key=lambda S:-sum(L[c] for c in S)):
            un=[c for c in S if c in shared and c not in call]
            if not un: continue
            ks={setof[c] for c in S if c in setof}
            if len(ks)==1: k=ks.pop(); hw="component"
            elif not ks and sum(L[c] for c in S)>=5e6:
                sets=collections.defaultdict(set)
                for x,kk in setof.items(): sets[kk].add(x)
                k,why=attach(S,sets); hw="component_hic"
                print(f"# shared {comp_line(S)} with no set: "+(f"to c{k} by Hi-C ({why})" if k is not None else f"no call ({why})"))
            else:
                if len(ks)>1: print(f"# shared chains left in a {comp_line(S)} joining c"+", c".join(str(x) for x in sorted(ks))+": "+", ".join(sorted(un,key=lambda c:-L[c])[:12])+" (D14)")
                continue
            if k is None: continue
            for c in un: call[c]=k; how[c]=hw
    gr=[c for c in call if how.get(c)=="graph"]; cm=[c for c in call if how.get(c,"").startswith("component")]; un=[c for c in shared if c not in call]
    print(f"# shared assignment: by Hi-C {len(call)-len(gr)-len(cm)}, {sum(L[c] for c in call if c not in gr and c not in cm)/1e6:.1f} Mb; by graph only {len(gr)}, {sum(L[c] for c in gr)/1e6:.1f} Mb; "
          +(f"by component {len(cm)}, {sum(L[c] for c in cm)/1e6:.1f} Mb; " if cm else "")+
          f"unassigned {len(un)}, {sum(L[c] for c in un)/1e6:.1f} Mb of {sum(L[c] for c in shared)/1e6:.1f} Mb")
    if gr: print("# shared by graph only: "+", ".join(f"{c} c{call[c]}" for c in sorted(gr,key=lambda c:-L[c])))
    # Dosage: which haplotypes of its chromosome carry each assigned shared chain
    med={}; glink=collections.defaultdict(collections.Counter)
    if a.classDepth: med={l.split("\t")[0]:float(l.split("\t")[2]) for l in open(a.classDepth) if l[0]!="#"}
    if a.endLinks:
        for l in open(a.endLinks):
            if l[0]=="#": continue
            r=l.rstrip("\n").split("\t")
            if int(r[4])<a.minOverlap: continue
            u,v=r[0][:-1],r[1][:-1]
            for s,t in ((u,v),(v,u)):
                if s in shared and t in of: glink[s][of[t]]+=1
    carry={}; dos=[]
    for c in sorted(call,key=lambda c:-L[c]):
        gs=[g for g in G if g[0]==call[c]]; d=min(max(int(round(med[c]/a.hap)),2),len(gs)) if c in med else len(gs)
        if d>=len(gs): carry[c]=gs; continue
        R=sorted(((glink[c][g]>0,not conf[c]&G[g],sum(lk[c].get(x,0) for x in G[g])/dsum(G[g]),g) for g in gs),key=lambda r:r[:3],reverse=True); In,Out=R[:d],R[d:]
        ratio=min(r[2] for r in In)/max(max(r[2] for r in Out),1e-12)
        how="graph" if all(r[0] for r in In) and not any(r[0] for r in Out) else "alleles" if all(r[1] for r in In) and not any(r[1] for r in Out) else "hic" if ratio>=a.ratio else "arbitrary"
        carry[c]=[g for g in gs if g in {r[3] for r in In}]
        dos.append((c,L[c],f"c{call[c]}",f"{med[c]:.1f}",d,",".join(rank[g] for g in carry[c]),",".join(rank[r[3]] for r in Out),f"{min(ratio,999):.2f}",how))
    if dos:
        with open(a.out+".dosage.tsv","w") as o:
            o.write("#chain\tlength\tchrom\tmedian_depth\tdosage\tgroups\tleft_out\thic_ratio\tcall\n")
            for r in dos: o.write("\t".join(map(str,r))+"\n")
        print(f"# dosage: {len(dos)} shared chains in fewer haplotypes than their chromosome has, {sum(r[1] for r in dos)/1e6:.1f} Mb; calls {dict(collections.Counter(r[-1] for r in dos))}")
    with open(a.out+".shared.tsv","w") as o:
        o.write("#chain\tlength\tchrom\tlinks\tgroups\tscore_ratio\n")
        for c in sorted(shared,key=lambda c:-L[c]):
            sc=[]
            for k in cids:
                X=mem[k]|{x for x,y in call.items() if y==k and x!=c}
                n=sum(lk[c].get(x,0) for x in X); sc.append((n/max(sum(dep.get(x,0) for x in X),FL),n,k))
            sc.sort(reverse=True); b=sc[0]; r=b[0]/max(sc[1][0],1e-12) if len(sc)>1 else float('inf'); ok=c in call
            gs=",".join(rank[g] for g in carry[c]) if ok else "."
            o.write(f"{c}\t{L[c]}\t{'c'+str(call[c]) if ok else 'unassigned'}\t{b[1]}\t{gs}\t{r:.2f}\n")
