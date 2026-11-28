import collections, re
# (construct, test): (anchor_start, window_start, window_end): read must align over [anchor_start, window_end]; identity is measured in [window_start, window_end]
T={("C1_068_chain0062","X>068"):(140000,150000,160000), ("C3_067_340_current","X>067"):(140000,150000,160000),
   ("C1_068_chain0062","068>0062"):(200553,210553,220553), ("C2_068_chain0063","068>0063"):(200553,210553,220553),
   ("C3_067_340_current","067>340"):(184074,194074,204074)}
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
            lo,hi=max(p,a),min(p+n,b)
            if hi>lo: d+=hi-lo
            p+=n
        elif op=="I":
            if a<=p<b: i+=n
    t=m+x+i+d
    return m/t if t else 0
res=collections.defaultdict(dict)
for l in open("e.paf"):
    f=l.rstrip("\n").split("\t"); r,c,ts,te=f[0],f[5],int(f[7]),int(f[8])
    cg=[y for y in f[12:] if y.startswith("cg:Z:")][0][5:]
    for (cc,t),(an,a,b) in T.items():
        if cc==c and ts<=an and te>=b:
            v=local(ts,cg,a,b); res[t][r]=max(res[t].get(r,0),v)
for t in ["X>067","X>068","067>340","068>0062","068>0063"]:
    v=sorted(res[t].values(),reverse=True)
    print(f"{t:9s} reads {len(v):3d}  window id>=0.97 {sum(x>=0.97 for x in v):3d}  >=0.90 {sum(x>=0.90 for x in v):3d}  ids {[round(x,3) for x in v[:12]]}")
def h2h(t1,t2):
    R=set(res[t1])|set(res[t2]); w=collections.Counter()
    for r in R:
        a,b=res[t1].get(r,0),res[t2].get(r,0)
        w[t1 if a>b+0.02 else t2 if b>a+0.02 else "tie"]+=1
    print("head to head",dict(w))
h2h("X>067","X>068"); h2h("068>0062","068>0063")
open("x068.ids","w").write("\n".join(r for r,v in res["X>068"].items() if v>=0.97)+"\n")
open("x067.ids","w").write("\n".join(r for r,v in res["X>067"].items() if v>=0.97)+"\n")
