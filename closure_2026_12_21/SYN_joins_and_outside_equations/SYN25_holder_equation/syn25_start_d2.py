"""SYN25, added after the blind repeat: the other reading of start D ("at the law's radii with twice the charge"): the radii of the single charge, every shell twice as heavy. The largest field is then about 1.8 a0, outside the equation. Graded against the resting edge of the doubled charge and, beside it, of the single one.
python3 -B syn25_start_d2.py <footing> <alpha>      Footings never pooled; kappa = 1/2 FITTED."""
import sys,json,numpy as np
from syn25_shells import *
ft=sys.argv[1]; al=float(sys.argv[2]); res=[]; N=1500
for M in GAL:
    rh,X=GAL[M]; a,Mb=matter(M,rh); r,re1=rest(M,rh,X*M,A0[ft],N); re2=rest(M,rh,2*X*M,A0[ft],N)[1]; m=np.full(N,2*X*M/N); Q=(np.arange(N)+.5)*m; g=G*(Mb(r)+Q)/r**2; w=np.random.default_rng(1).normal(size=(N,3))*np.sqrt(g*r/2)[:,None]; u,J=w[:,0],r*np.hypot(w[:,1],w[:,2])
    for nm,re in (("doubled",re2),("single",re1)):
        R=np.geomspace(2.,.8*re,8); O,c=go(r,u,J,m,M,rh,A0[ft],al,R=R); d,s=grade(O,M,ft,R,re); ok=bool(abs(d).max()<=.1 and s.max()<=.1); res.append(dict(M=M,edge_of=nm,ok=ok,d=d.round(3).tolist(),swing=s.round(3).tolist(),largest_D_over_a0=float((G*Q/r**2/A0[ft]).max()))); print("D2",ft,al,f"{M:.0e}",nm,"SETTLES" if ok else "no",d.round(2),"largest D/a0",round(res[-1]["largest_D_over_a0"],2),flush=True)
json.dump(res,open(f"{HERE}/parts/start_d2_{ft}_{al}.json","w"))
