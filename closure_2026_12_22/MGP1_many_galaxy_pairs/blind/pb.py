from replay import *
from D import grade
P=np.load('P.npy',allow_pickle=True).item();n=len(P['x']);D=dirs(n,4);f=np.load('D_main.npz');r={k:np.load('run_%s.npz'%k) for k in('none','can0','can0.95')}
rng=np.random.default_rng(2);o={'can0':[],'can0.95':[]}
r={k:(z['x'],z['v']) for k,z in r.items()}
for _ in range(25):
    i=rng.integers(0,n,n);w={k:widths(x[i],v[i],P['mt'][i],P['w'][i],D[:,i])[0][:,0] for k,(x,v) in r.items()}
    for k in o:o[k].append(w[k]/w['none'])
for k in o:print(k,'p err',np.round(np.std(o[k],0),3),'S scatter',np.round(np.std([grade(f['D'],f['e'],p)[0] for p in o[k]]),2))
