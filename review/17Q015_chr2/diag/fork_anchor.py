# 17Q015 chr2_h1 start: raw reads that start in X (anchor before the end of utg000019l at construct 150000) and cross the point where
# utg000067l and utg000068l diverge (construct 187512), with identity >= 0.97 in both windows. Input: e.paf (minimap2 -x lr:hq -c --eqx
# --secondary=yes -N 10 constructs.fa reads.fq), constructs from fork_constructs.py. See PLAN.md "chain0062".
import re, collections
def local(ts,cg,a,b):
    p=ts; m=x=i=d=0
    for n,op in re.findall(r"(\d+)([=XIDM])",cg):
        n=int(n)
        if op in "=X":
            lo,hi=max(p,a),min(p+n,b)
            if hi>lo:
                if op=="=": m+=hi-lo
                else: x+=hi-lo
            p+=n
        elif op=="D":
            lo,hi=max(p,a),min(p+n,b); d+=max(0,hi-lo); p+=n
        elif op=="I" and a<=p<b: i+=n
    t=m+x+i+d; return m/t if t else 0
res=collections.defaultdict(dict)
for l in open("e.paf"):
    f=l.rstrip("\n").split("\t"); r,c,ts,te=f[0],f[5],int(f[7]),int(f[8])
    cg=[y for y in f[12:] if y.startswith("cg:Z:")][0][5:]
    for an in (120000,130000,140000):
        for w in (2000,5000):
            if ts<=an and te>=187512+w:
                k=(c[:2],an,w); v=min(local(ts,cg,an,150000),local(ts,cg,187512,187512+w)); res[k][r]=max(res[k].get(r,0),v)
for k in sorted(res):
    v=sorted(res[k].values(),reverse=True); print(k, len(v), "both windows id>=0.97:", sum(x>=0.97 for x in v))
