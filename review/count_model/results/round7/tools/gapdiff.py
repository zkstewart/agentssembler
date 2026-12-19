"""gapdiff.py CHAINS_AGP OLD_AGP NEW_AGP: gaps (by the chains on each side) only in one final AGP."""
import collections, sys
U={}
for l in open(sys.argv[1]):
    s=l.split("\t")
    if l[0]!="#" and len(s)>5 and s[4]=="W": U[s[5]]=s[0]
def gaps(f):
    R=[l.rstrip("\n").split("\t") for l in open(f) if l[0]!="#"]; out=[]
    for i,r in enumerate(R):
        if r[4] in "NU": out.append((r[0],r[1],U.get(R[i-1][5],R[i-1][5]),U.get(R[i+1][5],R[i+1][5])))
    return out
go=gaps(sys.argv[2]); gn=gaps(sys.argv[3]); co=collections.Counter((a,b) for _,_,a,b in go); cn=collections.Counter((a,b) for _,_,a,b in gn)
print(f"gaps old {len(go)} new {len(gn)}")
for s,p,a,b in gn:
    if cn[(a,b)]>co[(a,b)]: print("only_new",s,p,a,b)
for s,p,a,b in go:
    if co[(a,b)]>cn[(a,b)]: print("only_old",s,p,a,b)
