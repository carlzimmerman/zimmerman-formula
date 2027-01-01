"""ECS1 C3 at the edge: points hidden from far only by a hair (n = 2). How far can the free number move slices outside the hole as b -> b_visible?"""
import sys, warnings, numpy as np
from scipy.optimize import brentq
warnings.filterwarnings('ignore')
import ecs1_core as E
from ecs1_core import *
from ecs1_scan import touching, ray as rayout, bis
bv=None
def vis(b): q=rayout(Cloud(2,b),1e-10); return q is not None and q>2
lo,hi=25.9,25.95
for _ in range(44):
    mid=.5*(lo+hi)
    if vis(mid): hi=mid
    else: lo=mid
bv=hi; db=float(sys.argv[1]); b=bv-db if db>0 else bv-db
sys.argv=['x','2',repr(b)]; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import importlib; H=importlib.import_module('ecs1_hidden_lib')
cl=H.cl; p=H.p; Tp=p['T']; Rb_list=np.concatenate([np.linspace(H.Rof(p['tb'])*.97,2.6,8),np.geomspace(.6,1e-4,14)+2.0,2-np.geomspace(1e-4,.35,10)]); A=[]
for R in Rb_list:
    t=H.tsb-(2/3)/S2*R**1.5; C,e,out,T=H.edges(t)[1]
    if out and np.isfinite(T): A.append((T-Tp,C,R))
A=np.array(sorted(A)); print("b = b_visible - %.0e = %.8f (b_visible %.8f), T_p = %.4f: most-pull slices followed to T_p + %.1f"%(db,b,bv,Tp,A[-1,0]))
best=[0,0,0]; at=[0,0,0]
from ecs1_after import past
nx=np.linspace(-5,-.3,30); N=[]
for x in nx:
    r=past(cl,np.log(cl.b)+x)
    if r and r['ok']: N.append((r['T']-Tp,r['C']))
N=np.array(sorted(N))
for dT in np.linspace(1,min(A[-1,0],80),60):
    c1=np.interp(dT,A[:,0],A[:,1]); c0=np.interp(dT,N[:,0],N[:,1]) if dT<N[-1,0] else CC*(1+1e-9)
    for k,R in enumerate((2.,3.,10.)):
        s=abs(H.tpg(c1,Tp+dT,R)-H.tpg(c0,Tp+dT,R))
        if s>best[k]: best[k],at[k]=s,dT
print("   largest shift at R = 2: %.2f (at T_p + %.0f) | R = 3: %.2f (at + %.0f) | R = 10: %.3f (at + %.0f)   [G M/c^3]   smallest C %.3f"%(best[0],at[0],best[1],at[1],best[2],at[2],A[:,1].min()))
