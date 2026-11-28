import sys
S={}; n=None
for l in open(sys.argv[1]):
    l=l.strip()
    if l[0]==">": n=l[1:]; S[n]=[]
    else: S[n].append(l)
S={k:"".join(v) for k,v in S.items()}
rc=lambda s: s[::-1].translate(str.maketrans("ACGTNacgtn","TGCANtgcan"))
u=lambda n,o: S[n] if o=="+" else rc(S[n])
FL=150000; MAXIN=300000
def build(name, steps):
    # steps: [(unitig, orient, overlap_with_previous)]; first is the X flank (last FL bp of utg000019l+)
    seq=u("utg000019l","+")[-FL:]; marks=[("utg000019l+",0,len(seq))]
    for un,o,ov in steps:
        s=u(un,o)[ov:]
        start=len(seq); seq+=s; marks.append((un+o,start,len(seq)))
    seq=seq[:FL+MAXIN+200000]
    return seq, marks
C={"C1_068_chain0062":[("utg000068l","+",19379),("utg000031l","-",47554),("utg000060l","-",59099)],
   "C2_068_chain0063":[("utg000068l","+",19379),("utg000011l","-",15926)],
   "C3_067_340_current":[("utg000067l","-",37832),("utg000340l","+",5771)]}
with open(sys.argv[2],"w") as o, open(sys.argv[3],"w") as m:
    for k,v in C.items():
        s,mk=build(k,v); o.write(f">{k}\n{s}\n")
        for x in mk:
            if x[1]<len(s): m.write(f"{k}\t{x[0]}\t{x[1]}\t{min(x[2],len(s))}\n")
