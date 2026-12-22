from D import grade
import numpy as np
f=np.load('D_main.npz');D,e=f['D'],f['e'];p=np.load('res_replay.npy',allow_pickle=True).item()
print('none',grade(D,e,np.ones(4)))
for m in p:
    if m in('none','start'):continue
    print(m,np.round(p[m]/p['none'],3),'S %.2f lnA %.3f'%grade(D,e,p[m]/p['none']),'sA=.24: S %.2f lnA %.3f'%grade(D,e,p[m]/p['none'],.24),'rings1-3 only S %.2f'%grade(D[:3],e[:3],(p[m]/p['none'])[:3])[0], 'none 1-3 %.2f'%grade(D[:3],e[:3],np.ones(3))[0])
rng=np.random.default_rng(1);E=np.sqrt(e**2+.05**2)
for t in ('none','can0','can0.95','can3.5'):
    pt=np.ones(4) if t=='none' else p[t]/p['none']
    S={u:[] for u in ('none','can0','can0.95','can3.5')}
    for _ in range(2000):
        y=pt*np.exp(rng.normal(size=4)*E+rng.normal()*.12)
        for u in S: S[u].append(grade(y,e,np.ones(4) if u=='none' else p[u]/p['none'])[0])
    print('truth',t,{u:(round(np.median(v),2),'share<3 %.2f'%np.mean(np.array(v)<3),'>=5 %.2f'%np.mean(np.array(v)>=5)) for u,v in S.items()})
