import json,numpy as np,collections
G=collections.defaultdict(list)
for l in open('mocks.jsonl'): r=json.loads(l);G[r['kind'],r['which']].append(r)
for k,v in sorted(G.items()):
    x=np.array([r['x'] for r in v]);e=np.array([r['e'] for r in v]).mean()
    print(k,len(v),'B %.3f sd %.3f err %.3f'%(x[:,0].mean(),x[:,0].std(ddof=1) if len(v)>1 else 0,e),'| nohid %.3f same %.3f a1 %.3f |'%tuple(np.mean([r[q] for r in v]) for q in('Bnohid','Bsame','Ba1')),x[:,1:8].mean(0).round(3))
