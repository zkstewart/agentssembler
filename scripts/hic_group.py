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

Allele repair (--hapFirst, ploidy 2; off with --noAlleleRepair; settings.allele_repair): on a flat library, Hi-C between allele partners
(mis-mapped reads) can match Hi-C within a haplotype, so clustering joins two chromosomes' haplotypes in one group or puts a chain in the
set of its allele partners. After clustering and after the move loop, a part of a group whose alleles lie in another set moves there when
Hi-C does not hold it: X = Hi-C(A,B) x Hi-C(p,u) / (Hi-C(A,u) x Hi-C(B,p)) under max(1.25, sqrt(cis)), and its Hi-C to its own group under
1.10 x that to the group it would join. An unpaired group joins the set its alleles name as a further group; after short chains, while
there are fewer sets than --chroms, a set whose two allele-linked parts have no Hi-C tie (X under max(1.2, 0.4 cis)) is split. The final
flags (# WARNING (D05)/(D06), counted on the "# final flags" line) name every place where alleles and Hi-C still disagree. On 13 test
builds: 8 grouped correctly, and each of the other 5 carried a warning.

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
import argparse, math, collections, io, contextlib, os
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("links"); p.add_argument("alleles"); p.add_argument("fai"); p.add_argument("out")
p.add_argument("--chroms",type=int,required=True); p.add_argument("--ploidy",type=int,required=True); p.add_argument("--shared"); p.add_argument("--hapFirst",action="store_true"); p.add_argument("--seedLen",type=int,default=1000000)
p.add_argument("--maxConflictDe",type=float,help="ignore allele pairs whose median divergence (alleles.pairs.tsv median_de) is above this: in a genome with old duplications, paralogs align like alleles and would forbid true merges. Off by default; the citrus genomes did not need it"); p.add_argument("--minConflict",type=int,default=50000); p.add_argument("--mergeVetoes",default="foreign",help="tests a merge of a set's third group must pass (merge_extra), comma-separated: foreign (default), foreignall, bridge, or none"); p.add_argument("--minConflictFrac",type=float,default=0.1)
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
p.add_argument("--noAlleleRepair",action="store_true",help="--hapFirst, ploidy 2: skip the allele repair after clustering (relocation of allele-discordant parts, attaching unpaired groups, splitting a set that holds two chromosomes) and its final warnings")
p.add_argument("--refineChroms",action="store_true",help="--hapFirst: re-score the chains of suspect groups (oversized or unpaired) against each chromosome's other chains, shared ones included, by observed/expected Hi-C (see above)")
p.add_argument("--breaks",help="breaks.txt (stage 06): a shared core broken out of a chain lends its Hi-C to the longest non-shared piece of that chain for clustering (see below)")
p.add_argument("--cutLinks",help="cut_links.tsv: pieces joined across a unitig cut are one chain for --breaks")
p.add_argument("--coreFrac",type=float,default=0.25,help="--breaks: lend only when the unit's shared cores are at most this fraction of that piece's length")
p.add_argument("--suspectSize",type=float,default=1.6,help="a group over this many times the median group bp is suspect"); p.add_argument("--refineRatio",type=float,default=1.3,help="--refineChroms: a chain moves when another chromosome scores this many times its own"); p.add_argument("--refineRounds",type=int,default=10)
a=p.parse_args()
VETOES={v.strip() for v in a.mergeVetoes.split(",") if v.strip()}
if not VETOES<={"foreign","foreignall","bridge","none"} or ("none" in VETOES and len(VETOES)>1): p.error(f"--mergeVetoes {a.mergeVetoes!r}: choose from foreign, foreignall, bridge (comma-separated), or none")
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
# Cut cores (--breaks). A 2x core broken out of a chain is shared, and shared chains are left out of clustering; the core then no longer
# carries the Hi-C that tied its chain to the chain's neighbours (IrPhSD_3252: chain0003's 1.1 Mb end core was the bridge to two chr06
# chains, which went to another chromosome without it). For clustering only, each such core's rows count for the longest non-shared
# piece of its cut unit, as before the cut. Its contacts come from both haplotypes, so it is lent only when small beside that piece
# (--coreFrac): a 0.9 Mb core beside a 1.0 Mb arm moved the arm to the other haplotype. The shared assignment uses the core's own rows.
lk_own=None
if a.breaks and os.path.exists(a.breaks) and shared:
    par={}
    def root(x):
        while par.get(x,x)!=x: x=par[x]
        return x
    def join(u,v):
        if u in L and v in L: par.setdefault(u,u); par.setdefault(v,v); par[root(u)]=root(v)
    broken={l.split()[0] for l in open(a.breaks) if l.strip() and l[0]!="#"}
    for x in L:   # break_chain.py names the pieces of chainNNNN chainNNNN, chainNNNNb, chainNNNNc, ...
        b=x.rstrip("bcdefghijklmnopqrstuvwxyz")
        if b in broken: join(x,b)
    if a.cutLinks and os.path.exists(a.cutLinks):
        for l in open(a.cutLinks):
            if l[0]!="#" and l.strip(): join(*[x.rstrip("+-") for x in l.split("\t")[:2]])
    units=collections.defaultdict(list)
    for x in par: units[root(x)].append(x)
    lend={}
    for m in units.values():
        cores=[x for x in m if x in shared]; rest=[x for x in m if x not in shared]
        if not cores or not rest: continue
        t=max(rest,key=lambda x:(L[x],x))
        if sum(L[x] for x in cores)<=a.coreFrac*L[t]: lend.update((x,t) for x in cores)
    if lend:
        lk_own={x:dict(v) for x,v in lk.items()}; dep_own=dict(dep)
        for c,t in lend.items():
            dep[t]=dep.get(t,0)+dep.pop(c,0)
            for y,n in list(lk[c].items()):
                del lk[y][c]
                y=lend.get(y,y)
                if y!=t: lk[t][y]=lk[t].get(y,0)+n; lk[y][t]=lk[t][y]
            lk[c]={}
        print(f"# cut cores lent to their chain for clustering: "+", ".join(f"{c}>{t}" for c,t in sorted(lend.items())))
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
# Allele repair (--hapFirst, ploidy 2; off with --noAlleleRepair). Allelic bp between chains from every non-satellite row of the
# allele table: plain (ABP) and identity-weighted (AWB, as for pairing), and each chain's partners over at least 10 kb (ALANY).
REPAIR=a.hapFirst and a.ploidy==2 and not a.noAlleleRepair
ABP=collections.defaultdict(collections.Counter); AWB=collections.defaultdict(collections.Counter); ALANY=collections.defaultdict(set)
if REPAIR:
    for l in open(a.alleles):
        if l[0]=="#": continue
        r=l.split("\t"); x,y=r[0],r[1]
        if x in sat or y in sat or x not in L or y not in L: continue
        de_=float(r[4]) if len(r)>4 and r[4].strip()!="nan" else 0.0
        if a.maxConflictDe is not None and de_>a.maxConflictDe: continue
        n=min(int(r[2]),int(r[3])); w_=n*max(0.0,1-de_)**a.deWeight
        ABP[x][y]+=n; ABP[y][x]+=n; AWB[x][y]+=w_; AWB[y][x]+=w_
        if n>=10000: ALANY[x].add(y); ALANY[y].add(x)
def g_abp(A,B): return sum(ABP[x][y] for x in A for y in ABP[x] if y in B)
def g_awb(A,B): return sum(AWB[x][y] for x in A for y in AWB[x] if y in B)
def s_bp(A): return sum(L[x] for x in A)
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
        if g in S and g not in made: G[(cid,0)]=set(snap[g]); unpaired.add((cid,0)); cid+=1; print(f"# {'unpaired group (before allele repair)' if REPAIR else 'WARNING: unpaired group'} of {sum(L[c] for c in snap[g])/1e6:.1f} Mb")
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
# ---- Allele repair (0.3.31; review/flat_grouping/FINAL_REVIEW.md). On a library with little cis/trans contrast, Hi-C between allele
# partners (mostly short cis pairs with one end mis-mapped to the other haplotype, MAPQ 1-9) can be as strong as Hi-C within a
# haplotype, and clustering joins two chromosomes' haplotypes in one group, or a chain sits in the set of its allele partners. The
# alleles then disagree with the grouping. Each repair is checked by a Hi-C statistic that needs no background:
#   X(A,B,p,u) = Hi-C(A,B) x Hi-C(p,u) / (Hi-C(A,u) x Hi-C(B,p))
# for a part B of group g that is allelic to group u of another set, A the rest of g that is allelic to g's partner p. The four terms
# share their chains, so depth bias cancels: X is 1.0 when B is foreign to g and the cis signal when it is not (a translocated or
# duplicated segment). Alleles break a Hi-C tie; they do not overrule Hi-C. Founded sets are never touched.
# Measured: true merges X 1.02-1.12; one chromosome 1.27 (flat library) to over 6. Correct on 8 of 13 test builds, every wrong one flagged.
def tri_class(G,g,p_,u):
    """(call, A, B, R, text) for a group g with set partner p_ that is also allelic to group u (of another set): 'merge' when g holds two
    chromosomes' haplotypes (part A allelic to p_, part B to u, and R = sqrt(X) under 1.2), else 'same'."""
    A={c for c in G[g] if g_awb({c},G[p_])>g_awb({c},G[u])}; B={c for c in G[g] if g_awb({c},G[u])>g_awb({c},G[p_])}
    if clash(G[p_],G[u]): return 'same',A,B,None,"its pair and the other group are allelic to each other"
    if s_bp(B)<1e6 or s_bp(A)<1e6: return 'same',A,B,None,"no part of at least 1 Mb is more allelic to the other group"
    ab,pu,au,bp_=avg(A,B),avg(G[p_],G[u]),avg(A,G[u]),avg(B,G[p_])
    if au<=0 or bp_<=0: return 'same',A,B,None,"no Hi-C to test"
    R=math.sqrt(ab*pu/(au*bp_))
    return ('merge' if R<1.2 else 'same'),A,B,R,f"Hi-C within over across the two candidate chromosomes {R:.2f}"
def hemi_like(U):
    """an unpaired group that is the hemizygous kind (X, Y): over half of it in hemizygous-like seeds, or under 10% of it allelic to anything"""
    return s_bp(U&set(hemi))>=0.5*s_bp(U) or sum(sum(ABP[c].values()) for c in U)<0.10*s_bp(U)
def aw(t): print(t.replace("# WARNING (D05)","# D05 note (see the final flags)"))   # the warnings are those of final_flags()
def attach_v3(G,unpaired,tag=""):
    """An unpaired group joins the set its alleles name (at least --minConflict and 10% of it, twice the next set) as a further group of
    that set, unless the set's allelic group looks like two chromosomes' haplotypes (tri_class). The set then has three groups."""
    for u in sorted(unpaired,key=lambda u:-s_bp(G[u])):
        if u not in G or any(h[0]==u[0] and h!=u for h in G): unpaired.discard(u); continue   # no longer alone in its set
        U=G[u]
        if u[0] in pin_cid or hemi_like(U): continue
        mem=collections.defaultdict(set)
        for g,S in G.items():
            if g!=u and g not in unpaired and g[0] not in pin_cid: mem[g[0]]|=S
        sc=sorted(((g_awb(U,S),g_abp(U,S),k) for k,S in mem.items()),reverse=True)
        if not sc or sc[0][1]<max(a.minConflict,0.10*s_bp(U)) or (len(sc)>1 and sc[0][0]<2.0*sc[1][0]):
            aw(f"# WARNING (D05): unpaired group c{u[0]} of {s_bp(U)/1e6:.1f} Mb: its alleles name no one set"+(f" (best c{sc[0][2]} {sc[0][1]/1e6:.1f} Mb"+(f", next c{sc[1][2]} {sc[1][1]/1e6:.1f} Mb)" if len(sc)>1 else ")") if sc and sc[0][1] else "")); continue
        k=sc[0][2]; gs=sorted((g for g in G if g[0]==k),key=lambda g:-g_awb(U,G[g])); g=gs[0]
        if len(gs)==2:
            call,A,B,R,why=tri_class(G,g,gs[1],u)
            if call=='merge': aw(f"# WARNING (D05): unpaired group c{u[0]} of {s_bp(U)/1e6:.1f} Mb is allelic to c{k} over {sc[0][1]/1e6:.1f} Mb, where a group looks like two chromosomes' haplotypes ({why}); not attached"); continue
        else: why="the set already has other than two groups"
        n=max(h[1] for h in gs)+1; G[(k,n)]=U; del G[u]; unpaired.discard(u); EXTRA.discard(u); ADDED.discard(u); ADDED.add((k,n))
        bl=sorted(((ABP[x][y],x,y) for x in U for h in gs[1:] for y in conf[x]&G[h]),reverse=True)
        aw(f"# WARNING (D05): unpaired group of {s_bp(U)/1e6:.1f} Mb{tag} is allelic to c{k} over {sc[0][1]/1e6:.1f} Mb ({why}) and was added to it as group {n+1}: "
           +(f"it could not join the group it is not allelic to because of the conflict {bl[0][1]} x {bl[0][2]} ({bl[0][0]/1e6:.2f} Mb aligned)" if bl else "no conflict keeps it from the other group; Hi-C did not join them")
           +"; a duplication within one haplotype, a phase error, or a misjoin (check graph links and depth)")
def two_block(G,k):
    """Is set k (two groups) one chromosome? Its chains are joined into blocks by the allele conflicts between the two groups, the blocks
    clustered into two parts by Hi-C (within and across groups pooled), and each block moved to the part it links more. X = Hi-C between
    the parts within a group over Hi-C between them across the groups: the cis signal for one chromosome, 1.0 for two chromosomes merged
    as a pair of merged groups. Returns (X, bp of part 1, bp of part 2, (part 1, part 2), links within, links across) or None."""
    gs=sorted(g for g in G if g[0]==k)
    if len(gs)!=2: return None
    ga,gb=G[gs[0]],G[gs[1]]; par={c:c for c in ga|gb}
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for x in sorted(ga):   # sorted: set order follows the hash seed, and the blocks' order breaks ties and names the parts
        for y in sorted(conf[x]&gb): par[find(x)]=find(y)
    bl=collections.defaultdict(set)
    for c in sorted(ga|gb): bl[find(c)].add(c)
    B=[S for S in bl.values() if S&ga and S&gb]
    if len(B)<2: return None
    side=lambda S: (S&ga,S&gb)
    def terms(P,Q):
        (pa,pb),(qa,qb)=side(P),side(Q); ln=lambda U,V: sum(lk[x].get(y,0) for x in U for y in V)
        return ln(pa,qa)+ln(pb,qb),dsum(pa)*dsum(qa)*bool(pa and qa)+dsum(pb)*dsum(qb)*bool(pb and qb),ln(pa,qb)+ln(pb,qa),dsum(pa)*dsum(qb)*bool(pa and qb)+dsum(pb)*dsum(qa)*bool(pb and qa)
    n=len(B); M={(i,j):terms(B[i],B[j]) for i in range(n) for j in range(i+1,n)}; cl={i:{i} for i in range(n)}
    def tot(I,J):
        t=[0,0,0,0]
        for i in I:
            for j in J:
                for q,v in enumerate(M[(min(i,j),max(i,j))]): t[q]+=v
        return t
    while len(cl)>2:
        best=None; ks=list(cl)
        for a_,i in enumerate(ks):
            for j in ks[a_+1:]:
                t=tot(cl[i],cl[j]); sc=(t[0]+t[2])/(t[1]+t[3]) if t[1]+t[3]>0 else 0
                if best is None or sc>best[0]: best=(sc,i,j)
        cl[best[1]]|=cl.pop(best[2])
    (i,I),(j,J)=cl.items()
    for it in range(5):
        ch_=0
        for b in range(n):
            mine,other=(I,J) if b in I else (J,I)
            if len(mine)<2: continue
            t1=tot({b},mine-{b}); t2=tot({b},other); s1=(t1[0]+t1[2])/(t1[1]+t1[3]) if t1[1]+t1[3]>0 else 0; s2=(t2[0]+t2[2])/(t2[1]+t2[3]) if t2[1]+t2[3]>0 else 0
            if s2>s1: mine.discard(b); other.add(b); ch_+=1
        if not ch_: break
    t=tot(I,J)
    if not (t[1]>0 and t[3]>0 and t[2]>0): return None
    P1=set().union(*(B[x] for x in I)); P2=set().union(*(B[x] for x in J))
    return (t[0]/t[1])/(t[2]/t[3]),s_bp(P1),s_bp(P2),(P1,P2),t[0],t[2]
XEFF=[1.25,1.2]; FLAGS=[]; EXTRA=set(); ADDED=set(); VETOED={}   # EXTRA: further groups made for a part in conflict with both haplotypes of its new set; ADDED: every further group the repair made
def thresholds(G,stage):
    """X thresholds from the build's cis signal (the median two_block X over its two-group sets; 1.0 with fewer than three): a part is
    foreign to its group under max(1.25, sqrt(cis)), a set is two chromosomes under max(1.2, 0.4 x cis). Fixed on a flat library."""
    v=sorted(r[0] for r in (two_block(G,k) for k in {g[0] for g in G} if k not in pin_cid) if r); c=v[len(v)//2] if len(v)>=3 else 1.0
    XEFF[0]=max(1.25,math.sqrt(c)); XEFF[1]=max(1.2,0.4*c)
    print(f"# allele repair ({stage}): cis signal X {c:.2f} (median over two-group sets); a part is foreign to its group under X {XEFF[0]:.2f}, a set is two chromosomes under X {XEFF[1]:.2f}")
def reloc_v3(G,unpaired,stage,dry=False):
    """Relocation of allele-discordant parts. In a group g of set k, the seeds whose alleles lie in another set m (identity-weighted: 3 x
    those to their own set's other groups and 2 x any third set; at least 100 kb and 20% of the chain) form part B; A is the part of g
    allelic to g's own partner group p, u the group of m most allelic to B. B moves when X < the foreign threshold and its Hi-C to A is
    under 1.10 x its Hi-C to t, the group of m it would join (allele partners of B left out). When u is m's only group, B becomes u's pair
    on X alone, if allelic to u over a quarter of what A is to p (two merged chromosomes). When B conflicts with every group of m it
    becomes a further group of m. With no A, a pair the pairing step made with next to no alleles is undone. dry=True moves nothing and
    prints a warning for every part that would be tested (the final flags)."""
    nmv=0; said=set(); XT=XEFF[0]
    def note(t):
        if t not in said and dry: said.add(t); print(t)
    def warn(t):
        if t not in said: said.add(t); FLAGS.append(t); print(t)
    for pas in range(3):
        n=0; of_={c:g for g,S in G.items() for c in S}
        for g in sorted(list(G),key=lambda g:-s_bp(G[g])):
            k=g[0]
            if g not in G or k in pin_cid: continue
            sibs=[h for h in G if h[0]==k and h!=g]
            if not sibs: continue
            sibc=set().union(*(G[h] for h in sibs)); Bm=collections.defaultdict(set); anch=set()
            for c in G[g]:
                if c in pinned or L[c]<a.seedLen: continue   # seeds only: a short chain placed in step 3 is not re-judged here
                ow=g_awb({c},sibc); per=collections.Counter(); perb=collections.Counter()
                if g_abp({c},sibc)>=max(1e5,0.05*L[c]): anch.add(c)
                for y,wv in AWB[c].items():
                    h=of_.get(y)
                    if h is None or h[0]==k or h[0] in pin_cid: continue
                    per[h[0]]+=wv; perb[h[0]]+=ABP[c][y]
                if not per: continue
                r=per.most_common(2); m,wm=r[0]
                if perb[m]>=max(1e5,0.20*L[c]) and wm>=3.0*max(ow,1.0) and (len(r)<2 or wm>=2.0*r[1][1]): Bm[m].add(c)
            for m,B in sorted(Bm.items(),key=lambda kv:-s_bp(kv[1])):
                B=B&G[g]
                if not B or m not in {h[0] for h in G}: continue
                A=(anch-B)&G[g]; us=[h for h in G if h[0]==m]; u=max(us,key=lambda h:g_awb(B,G[h])); bu=g_abp(B,G[u])
                nm=f"{len(B)} chains, {s_bp(B)/1e6:.2f} Mb" if len(B)>1 else f"{next(iter(B))} ({s_bp(B)/1e6:.2f} Mb)"
                if not A:
                    inb=g_abp(G[g],sibc)
                    if dry: warn(f"# WARNING (D05): {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb and no chain of its group is allelic to the group's pair: the group is probably paired with the wrong set"); continue
                    if bu>=max(1e6,10*inb) and s_bp(B)>=0.5*s_bp(G[g]) and g not in unpaired:
                        # the pairing step joined two leftover groups with next to no alleles between them: undo it, so that each is treated as unpaired
                        nk=max(h[0] for h in G)+1; G[(nk,0)]=G.pop(g); unpaired.add((nk,0)); EXTRA.discard(g); ADDED.discard(g); n+=1
                        for h in sibs:
                            if len(sibs)==1: unpaired.add(h)
                        for c in G[(nk,0)]: of_[c]=(nk,0)
                        print(f"# pair undone ({stage}): a c{k} group of {s_bp(G[(nk,0)])/1e6:.1f} Mb is allelic to its pair over {inb/1e6:.2f} Mb and to c{m} over {bu/1e6:.2f} Mb; it is now the unpaired c{nk}"); break
                    note(f"# NOTE ({stage}): {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb and no other chain of its group is allelic to the group's pair: left for D05"); continue
                p_=max(sibs,key=lambda h:g_awb(A,G[h])); Bal=set().union(*(ALANY[c] for c in B))
                ab,pu,au,bp_=avg(A,B),avg(G[p_],G[u]),avg(A,G[u]),avg(B,G[p_])
                X=ab*pu/(au*bp_) if au>0 and bp_>0 and pu>0 else None
                if X is None: note(f"# NOTE ({stage}): {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb; too little Hi-C to test, left in place"); continue
                own=avg(B,A)
                if dry:
                    tg=[h for h in us if h!=u and not clash(B,G[h])]; tgt=avg(B,G[max(tg,key=lambda h:avg(B,G[h]-Bal))]-Bal) if tg else avg(B,set().union(*(G[h] for h in us))-Bal)
                    ot=own/tgt if tgt>0 else 99.0; part=sorted((y for c in B for y in conf[c] if of_.get(y,(None,))[0]==m),key=lambda y:(-L[y],y))[:3]
                    if min(X,ot)<1.5: warn(f"# WARNING (D06): {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb and to its own set over {g_abp(B,sibc)/1e6:.2f} Mb, and Hi-C does not decide (X {X:.2f}, own over target {ot:.2f}): it, or its allele partner {', '.join(part)} in c{m}, may be in the wrong set; check graph links")
                    else: note(f"# NOTE: {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb; Hi-C keeps it in c{k} (X {X:.2f}, own over target {ot:.2f}): a translocated or duplicated segment")
                    continue
                if len(us)==1 and u in unpaired:
                    inb=g_abp(A,G[p_])
                    if bu<max(1e6,0.25*inb): continue   # too small a part to pair with the unpaired group
                    if X>=XT: continue                  # Hi-C holds it: u is probably a piece of k's other haplotype
                    t=(m,max(h[1] for h in us)+1); G[t]=set(); unpaired.discard(u); how=f"it is now the pair of the unpaired c{m}"; ot=""   # not (m,1): u, the sibling of an undone pair, can be (m,1)
                else:
                    tg=[h for h in us if h!=u and not clash(B,G[h])]
                    if tg: t=max(tg,key=lambda h:avg(B,G[h]-Bal)); tgt=avg(B,G[t]-Bal); how=f"joined the c{m} group it has no conflict with"
                    else: t=None; tgt=avg(B,set().union(*(G[h] for h in us))-Bal); how=f"it conflicts with every group of c{m} and is now a further group of it"
                    ot=f", own over target Hi-C {own/tgt:.2f}" if tgt>0 else ", no Hi-C to the target"
                    if X>=XT or tgt<=0 or own>=1.10*tgt: continue   # Hi-C keeps it in k: a translocated or duplicated segment (a NOTE in the final flags)
                    if t is None: t=(m,max(h[1] for h in us)+1); G[t]=set(); EXTRA.add(t); ADDED.add(t)
                rest=set()
                if s_bp(B)>=0.25*s_bp(G[g]):
                    for c in sorted(G[g]-A-B,key=lambda c:(-L[c],c)):
                        if c not in pinned and avg({c},B-ALANY[c])>avg({c},A-ALANY[c]): rest.add(c)
                G[g]-=B|rest; G[t]|=B|rest; n+=1; nmv+=1
                for c in B|rest: of_[c]=t
                print(f"# allele relocation ({stage}): {nm} in c{k} is allelic to c{m} over {bu/1e6:.2f} Mb and to its own set over {g_abp(B,sibc)/1e6:.2f} Mb; Hi-C does not hold it in c{k} (X {X:.2f}{ot}); {how}"
                      +(f"; {s_bp(rest)/1e6:.1f} Mb with no alleles followed by Hi-C ({', '.join(sorted(rest,key=lambda c:(-L[c],c))[:8])})" if rest else ""))
        if not n: break
    return nmv
def split_sets(G,unpaired):
    """While there are fewer sets than chromosomes (hemizygous-like unpaired groups counted as one), the two-group set whose two
    allele-linked parts have the least Hi-C tie (two_block X under the set threshold, each part at least 2 Mb, at least 30 links) is split
    into two sets; chains in no allele block follow their Hi-C within their group."""
    while True:
        n=collections.Counter(g[0] for g in G); nh=sum(1 for g in G if n[g[0]]==1 and g[0] not in pin_cid and hemi_like(G[g]))
        if len(n)>=a.chroms+max(0,nh-1): break
        c_=[]
        for k in n:
            if n[k]==2 and k not in pin_cid:
                r=two_block(G,k)
                if r and r[0]<XEFF[1] and min(r[1],r[2])>=2e6 and r[4]+r[5]>=30: c_.append((r[0],k,r))
        if not c_: print(f"# set split: {len(n)} sets for {a.chroms} chromosomes, but no set has two allele-linked parts without a Hi-C tie"); break
        X,k,r=min(c_); P1,P2=r[3]; nk=max(g[0] for g in G)+1
        for j,g in enumerate(sorted(g for g in G if g[0]==k)):   # the keys, not (k,0),(k,1): an undone pair can leave a set at (k,1),(k,2)
            S=G.pop(g); q1,q2=S&P1,S&P2
            for c in sorted(S-P1-P2,key=lambda c:(-L[c],c)): (q2 if avg({c},q2)>avg({c},q1) else q1).add(c)
            G[(k,j)]=q1; G[(nk,j)]=q2
        FLAGS.append(f"set split c{k}"); print(f"# WARNING (D05): set split: {len(n)} sets for {a.chroms} chromosomes; c{k} had two allele-linked parts with no more Hi-C between them within a haplotype than across (X {X:.2f}): split into c{k} ({s_bp(G[(k,0)]|G[(k,1)])/1e6:.1f} Mb) and c{nk} ({s_bp(G[(nk,0)]|G[(nk,1)])/1e6:.1f} Mb)")
def merge_extra(G,stage):
    """A set with one group over --ploidy (at ploidy 2, three groups, one made by attach_v3 or reloc_v3) is merged back to two groups when
    exactly one pair of its groups has no allele conflict: the alleles then choose the merge. On a flat library Hi-C cannot phase across a
    collapsed stretch, so a haplotype's phase block that the alleles place in the right set stays a group of its own (IrPhSD_3252 chr03,
    merged by hand in the curated build). With no conflict-free pair, or two or more, nothing changes and the set is a D05 warning.
    --mergeVetoes (0.3.33 review, review/flat_grouping/CARBON_REVIEW_0333.md) sets the tests a merge must also pass: foreign (the default),
    no seed of the smaller group (foreignall: of either group) mostly allelic to another set; bridge, a chain of the third group allelic to
    both groups merged (one haplotype either side of the collapsed stretch, not a phase switch in the third group). Over 135 citrus and 8
    HG002 shadow runs, foreign kept every right merge at full depth and blocked 3 of 4 wrong thinned ones; bridge also blocked IrPhSD_3252
    chr03 and every HG002 merge, so it is off by default. The set's groups are renumbered from 0, as split_sets
    and the pairing code expect. Each merge is a D05 warning; a vetoed merge is a note beside the set's D05 warning."""
    if a.ploidy!=2: return
    vet=VETOES-{"none"}
    of_={c:g[0] for g,S in G.items() for c in S}
    def foreign(S,O,k):
        for c in sorted(S,key=lambda c:(-L[c],c)):
            if L[c]<a.seedLen: continue
            out=collections.Counter(); ob=collections.Counter()
            for y,wv in AWB[c].items():
                m=of_.get(y)
                if m is not None and m!=k: out[m]+=wv; ob[m]+=ABP[c][y]
            if out:
                m,wm=out.most_common(1)[0]
                if ob[m]>=max(1e5,0.15*L[c]) and wm>2.0*max(g_awb({c},O),1.0): return c,m,ob[m]
        return None
    lead=lambda S:", ".join(sorted(S,key=lambda c:(-L[c],c))[:4])
    for k in sorted({g[0] for g in G}):
        gs=sorted(g for g in G if g[0]==k)
        if k in pin_cid or len(gs)!=a.ploidy+1: continue
        free=[(x,y) for i,x in enumerate(gs) for y in gs[i+1:] if not clash(G[x],G[y])]
        if len(free)!=1: continue
        e,h=sorted(free[0],key=lambda g:(s_bp(G[g]),g)); o=[g for g in gs if g not in (e,h)][0]
        E,H,O=G[e],G[h],G[o]
        tag=lambda g:" (added by the allele repair)" if g in ADDED else ""
        names=f"the {s_bp(E)/1e6:.1f} Mb group{tag(e)} ({lead(E)}) and the {s_bp(H)/1e6:.1f} Mb group{tag(h)} ({lead(H)})"
        why=[]
        if "bridge" in vet:
            br=sorted((c for c in O if g_abp({c},E)>=a.minConflict and g_abp({c},H)>=a.minConflict),key=lambda c:(-L[c],c))
            if not br: why.append("no chain of the third group is allelic to both (a phase switch in it is as likely)")
        if vet&{"foreign","foreignall"}:
            f=foreign(E,O,k) or (foreign(H,O,k) if "foreignall" in vet else None)   # not also on an added larger piece: tried after the 0.3.33 review, it lost two right merges and blocked no wrong one
            if f: why.append(f"{f[0]} is allelic to c{f[1]} over {f[2]/1e6:.2f} Mb, more than to the third group")
        if why:
            if VETOED.get(k)!="; ".join(why): print(f"# NOTE ({stage}): c{k}: {names} have no allele conflict, but are not merged: "+"; ".join(why))
            VETOED[k]="; ".join(why); continue
        al=g_abp(E,O)+g_abp(H,O); hi=avg(E,H); ho=avg(E,O)
        for g in gs: EXTRA.discard(g); ADDED.discard(g)
        VETOED.pop(k,None)
        G[h]=H|E; del G[e]
        for j,S in enumerate([G.pop(g) for g in sorted(g for g in G if g[0]==k)]): G[(k,j)]=S
        t=(f"# WARNING (D05): c{k}: {names} have no allele conflict, and each conflicts with the third group{tag(o)} ({s_bp(O)/1e6:.1f} Mb, {lead(O)}; {al/1e6:.2f} Mb allelic): "
           f"merged as one haplotype ({stage}). Hi-C did not join them (smaller to larger over smaller to third "+(f"{hi/ho:.2f}" if ho>0 else "n/a")+
           "), as across a collapsed stretch: the alleles chose the haplotype. A phase switch in the third group, or a chain of "
           "another chromosome in either group, would make this wrong; check graph links across the stretch")
        FLAGS.append(t); print(t)
def final_flags(G,unpaired):
    """Every allele-repair warning on the groups as written, after all moves (the D05/D06 alarm in the 07 report reads these lines)."""
    reloc_v3(G,unpaired,"final",dry=True)
    n=collections.Counter(g[0] for g in G); nh=0; W=lambda t:(FLAGS.append(t),print(t))
    for k in sorted(n):
        gs=sorted(g for g in G if g[0]==k); tot=s_bp(set().union(*(G[g] for g in gs)))
        if k in pin_cid: continue
        if n[k]==1:
            if hemi_like(G[gs[0]]): nh+=1; print(f"# unpaired group c{k} of {tot/1e6:.1f} Mb is hemizygous-like (hemizygous-like seeds, or under 10% of it allelic to anything): expected for X or Y, no warning")
            else: W(f"# WARNING (D05): c{k} is one unpaired group of {tot/1e6:.1f} Mb with no set to join: "+", ".join(sorted(G[gs[0]],key=lambda c:(-L[c],c))[:6]))
        elif n[k]>a.ploidy:
            nf=sum(1 for i,x in enumerate(gs) for y in gs[i+1:] if not clash(G[x],G[y]))
            why=("every pair of its groups has an allele conflict, so a piece is kept out of its haplotype (a duplication within one haplotype, a phase error or a misjoin)" if nf==0 else
                 f"{nf} pairs of its groups have no allele conflict, so the alleles do not choose a merge" if nf>1 and n[k]==a.ploidy+1 else
                 f"one pair of its groups has no allele conflict, but the merge was not made ({VETOED.get(k,'see the NOTE above')})" if n[k]==a.ploidy+1 else
                 "a conflict keeps a piece out of its haplotype (a duplication within one haplotype, a phase error or a misjoin)")
            W(f"# WARNING (D05): c{k} has {n[k]} groups for ploidy {a.ploidy} ("+" + ".join(f"{s_bp(G[g])/1e6:.1f}" for g in gs)+f" Mb): {why}; merge or re-phase at D05")
        else:
            r=two_block(G,k)
            if r:
                sm=min(r[3],key=s_bp); nm=", ".join(sorted(sm,key=lambda c:(-L[c],c))[:6])
                if r[4]+r[5]<30: W(f"# WARNING (D05): c{k}: its two allele-linked parts ({r[1]/1e6:.1f} + {r[2]/1e6:.1f} Mb) share only {r[4]+r[5]} Hi-C links, too few to say they are one chromosome: {nm}")
                elif r[0]<XEFF[1] and min(r[1],r[2])>=1e6: W(f"# WARNING (D05): c{k}: a part of {s_bp(sm)/1e6:.1f} Mb has no more Hi-C to the rest of c{k} within a haplotype than across haplotypes (X {r[0]:.2f}), so Hi-C does not tie it to this set (two chromosomes in one set, or chains Hi-C cannot place): {nm}")
    ex=a.chroms+max(0,nh-1)
    if len(n)!=ex: W(f"# WARNING (D05): {len(n)} chromosome sets for {a.chroms} chromosomes"+(f" ({nh} of them hemizygous-like, counted as one chromosome)" if nh>1 else "")+": "+("a set holds two chromosomes, or a chromosome has no seed" if len(n)<ex else "a chromosome is in two sets, or a set is contamination or organelle"))
    print(f"# final flags: {len(FLAGS)}")
if REPAIR:
    thresholds(G,"after clustering"); reloc_v3(G,unpaired,"after clustering"); attach_v3(G,unpaired)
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
    unpaired={g for g in unpaired if g[0] not in changed}   # a regrouped chromosome's pairing is its group count
    EXTRA-={g for g in EXTRA if g[0] in changed}; ADDED-={g for g in ADDED if g[0] in changed}   # nor its further groups
    sus2,gbp2,med2=suspects(G,unpaired)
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
            if g==cur or conf[c]&G[g] or G[g]&pinned or g in EXTRA: continue   # nor a further group made by the allele repair
            if val(g)>bs*1.05: bg,bs=g,val(g)
        if bg!=cur and len(G[cur])>1: G[cur].discard(c); G[bg].add(c); of[c]=bg; changed=True
print("# move rounds",rounds)
if REPAIR: thresholds(G,"after moves"); reloc_v3(G,unpaired,"after moves"); attach_v3(G,unpaired," (after moves)"); merge_extra(G,"after moves"); of={c:g for g,S in G.items() for c in S}
# shorter chains
unas=[]
for c in sorted((c for c in L if c not in of and c not in shared),key=lambda c:-L[c]):
    sc=[]
    for g,S in G.items():
        if g in EXTRA: continue   # a further group made for a part that conflicts with both haplotypes takes no short chains
        n=sum(lk[c].get(x,0) for x in S)
        sc.append((n/math.sqrt(max(sum(dep0.get(x,0) for x in S),1)),n,g,bool(conf[c]&S)))   # measured depth: the rate cancels here
    sc.sort(reverse=True)
    allowed=[x for x in sc if not x[3]]
    if allowed and allowed[0][1]>=a.minLinks and (len(allowed)<2 or allowed[0][0]>=a.ratio*max(allowed[1][0],1e-12)):
        G[allowed[0][2]].add(c); of[c]=allowed[0][2]
    else: unas.append(c)
if REPAIR: thresholds(G,"final"); attach_v3(G,unpaired," (after short chains)"); merge_extra(G,"after short chains"); split_sets(G,unpaired); of={c:g for g,S in G.items() for c in S}; final_flags(G,unpaired)
order=sorted(G,key=lambda g:-sum(L[c] for c in G[g]))
with open(a.out+".tsv","w") as o:
    o.write("#chain\tlength\tgroup\n")
    for i,g in enumerate(order,1):
        for c in sorted(G[g],key=lambda c:(-L[c],c)): o.write(f"{c}\t{L[c]}\tg{i:02d}\n")
    for c in unas: o.write(f"{c}\t{L[c]}\tunassigned\n")
    for c in sorted(shared,key=lambda c:-L[c]): o.write(f"{c}\t{L[c]}\tshared\n")
rank={g:f"g{i:02d}" for i,g in enumerate(order,1)}
with open(a.out+".chroms.tsv","w") as o:
    for g in order: o.write(f"{rank[g]}\tc{g[0]}\n")
if lk_own is not None: lk=collections.defaultdict(dict,lk_own); dep=dep_own   # the shared assignment reads each core's own rows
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
