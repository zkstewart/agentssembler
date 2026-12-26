import csv,collections
K=[{k.lstrip('#'):v for k,v in r.items()} for r in csv.DictReader(open('key.tsv'),delimiter='\t')]
V={r['place']:r for r in csv.DictReader(open('verdicts.tsv'),delimiter='\t')}
def res(v,k): return k['run_X'] if v=='X' else k['run_Y'] if v=='Y' else v
T=collections.defaultdict(lambda:[collections.Counter() for _ in range(3)]);L=collections.defaultdict(list)
for k in K:
    v=V[k['place']];c=(k['level'],)+tuple(sorted((k['run_X'],k['run_Y'])))
    f=v['verdict']
    if k['place'] in('P17','P20','P32'): f={'X':'Y','Y':'X'}[f]
    for t,x in zip(T[c],(v['verdict'],v['near_exact'],f)): t[res(x,k)]+=1
    L[c].append(f"{k['place']}({int(k['moved_bp'])/1e6:.2f}Mb) {res(v['verdict'],k)} {v['confidence']}"+('' if v['near_exact']==v['verdict'] else ' [ne '+v['near_exact']+']'))
for c,t in sorted(T.items()):
    print(*c,'n',sum(t[0].values()));print('  verdict',dict(t[0]));print('  near_exact',dict(t[1]));print('  without both-sides check',dict(t[2]))
    for l in L[c]: print('   ',l)
