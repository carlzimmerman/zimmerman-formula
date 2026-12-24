import numpy as np,time
from hps1b import *
S=satellites()
for f in A0:
    H=Host(f); print(f,'edge',round(H.edge,1),'v(20),(50)',[round(float(np.sqrt(np.interp(r,H.r,H.g)*r)),0) for r in (8,20,50,100)])
    for s in S:
        r=np.linalg.norm(s['x'])
        if r>=H.edge: continue
        t,X,V=orbit(H,s['x'],s['v'],10/GYR,back=True,stop=True); rr=np.linalg.norm(X,axis=1)
        E=.5*(V**2).sum(1)+np.interp(rr,H.r,H.phi); e=[]
        for k in 'HLG': b=body(f,s['Rh'],s['sig'],s['Ms'],k); e.append(f"{k} w{b.w:.3g} re{b.re/s['Rh']:.1f}Rh M{b.Mctot:.1e} s{b.s:.1f} a{b.a0/A0[f]:.2g} g{np.interp(s['Rh'],b.r,b.g):.0f}")
        print(f"{s['name']:17s} r{r:.0f} T{t[-1]*GYR:.2f} rmin{rr.min():.0f} dE{np.ptp(E)/abs(E).mean():.0e} gh{H.g[np.searchsorted(H.r,r)]:.0f} | "+' | '.join(e))
