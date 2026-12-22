import numpy as np, sim
s,lm=sim.match(); o=np.argsort(-s['mp'],kind='stable'); l2=np.empty(len(s)); l2[o]=np.sort(lm)[::-1]
k=l2>9.95; S=s[k];LM=l2[k];pos=np.mod(S['pos'][:,:3].astype(float),250.);pos[pos>=250]=0
sim.load=lambda:(S,LM,pos,S['pos'][:,3:].astype(float))
np.save('sp_sham.npy',sim.sim_pairs())
from D import *
D,e,A,B=go('main','sham',nb=60);p=np.load('res_replay.npy',allow_pickle=True).item()
print('none S %.2f lnA %.2f'%grade(D,e,np.ones(4)),{m:round(float(grade(D,e,p[m]/p['none'])[0]),2) for m in p if m not in('none','start')})
