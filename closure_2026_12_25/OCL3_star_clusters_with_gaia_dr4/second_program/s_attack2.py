"""Attacks, all chosen AFTER the main reading (information only; no word rests on them)."""
from s_read import *
import s_tool as T
c0=clusters(); S0=stars(c0,True); c1=clusters(seen=True); S1=stars(c1,True)
def A_of(c,J,note=''):
    out=[]
    for a in T.A0: out.append(fitA(c,J,a)[0][0])
    S,eS,lw=slopes(c,J,25); print(f'{note:52s} n {len(c):4d} A {out[0]:.3f} / {out[1]:.3f} width {10**S[0]:.3f} slopes mass {S[1]:+.2f}+-{eS[0]:.2f} size {S[2]:+.2f}+-{eS[1]:.2f} dist {S[3]:+.2f}+-{eS[2]:.2f}',flush=True); return S,lw
print('spread (dex) of log mass, size, distance: FRESH',design(c0)[:,1:].std(0).round(3),'SEEN',design(c1)[:,1:].std(0).round(3))

# 3 straight-line ordered motion (growth, shear, turning) inside each cluster taken out star by star
def ordered(c,s,keep=False):
    c,s,J,Z=prepare(c,s=s); K=kernels(s,c); G=dict(tuple(s.groupby('id'))); L=[]; 
    for x,(v,e) in zip(c.itertuples(),Z):
        t=G[x.id]; X=np.c_[np.ones(len(t)),t.xt,t.yt]; X[:,1:]*=x.d*1000; w=1/(.2**2+e**2)
        for _ in range(15): b=np.linalg.solve(X.T@(w[:,None]*X),X.T@(w*v)); u=v-X@b; w=1/(.2**2+e**2)*4/(3+u*u/(.2**2+e**2))
        h=np.sqrt(len(t)/(len(t)-2)); L.append(T.like(u*h,e*h,*K[kbin(x.d)]))
    return c,J,T.Joint(L)
for n,c,s in(('FRESH',c0,S0),('SEEN',c1,S1)):
    c,J,J2=ordered(c,s); A_of(c,J2,n+' ordered motion taken out'); ag=c.logAge50.values
    for lo,hi in((0,7.5),(7.5,8),(8,8.5),(8.5,11)):
        w=(ag>=lo)&(ag<hi)
        if w.sum()>25: q=c[w].reset_index(drop=True); A_of(q,T.Joint(J.L[w]),f'  {n} log age {lo} to {hi}'); A_of(q,T.Joint(J2.L[w]),f'      same, ordered motion out')
