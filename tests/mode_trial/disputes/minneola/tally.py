import csv,collections
K=[{k.lstrip('#'):v for k,v in r.items()} for r in csv.DictReader(open('key.tsv'),delimiter='\t')]
V={r['place']:r for r in csv.DictReader(open('verdicts.tsv'),delimiter='\t')}
def res(v,k): return k['run_X'] if v=='X' else k['run_Y'] if v=='Y' else v
T=collections.defaultdict(lambda:[collections.Counter() for _ in range(3)]);L=collections.defaultdict(list)
for k in K:
    v=V[k['place']];c=(k['level'],)+tuple(sorted((k['run_X'],k['run_Y'])))
    for t,x in zip(T[c],(v['own'],v['verdict'],v['near_exact'])): t[res(x,k)]+=1
    L[c].append(f"{k['place']}({int(k['moved_bp'])/1e6:.2f}Mb) {res(v['own'],k)} {v['own_confidence']} q{v['question']}"+('' if v['near_exact']==v['verdict'] else ' [ne '+res(v['near_exact'],k)+']'))
for c,t in sorted(T.items()):
    print(*c,'n',sum(t[0].values()));[print('  '+n,dict(x)) for n,x in zip(('own','verdict','near_exact'),t)]
    for l in L[c]: print('   ',l)
