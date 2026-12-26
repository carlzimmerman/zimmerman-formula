# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# wide form of claim A in TNG300 with the lane's own functions, other draws: share against at 60-120 by host mass
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
sys.path.insert(0,_L)
w=sys.argv[1]; sys.argv=['x']
from cir1_sky import *
t0=time.time(); *v,L,H,asc=box(w); k=v[2]>8.6; pos,vel,m,Mh,up,lost=(q[k] for q in v)
first=np.zeros(len(m),bool); s=np.lexsort((-Mh,up)); first[s[np.r_[True,up[s][1:]!=up[s][:-1]]]]=True; sg=1082.9*(.6774*Mh/1e15)**.3361
for b in (0.,.3):
    A=np.zeros(8)
    for ax in range(3):
        oth=[q for q in range(3) if q!=ax]; r=np.random.default_rng([77,ax]); x=r.normal(size=len(m)); Q=dict(XY=pos[:,oth]%L,Sz=pos[:,ax]*H+vel[:,ax]+b*sg*first*x+r.normal(0,12,len(m)),m=m,Mh=Mh,up=up,lost=lost,L=L,LV=L*H,asc=asc,rng=r)
        T=claim_a(Q,CUT['wide']); a=T[:,1]; y=T[:,2]<0; q=(a>=60)&(a<120); lo=T[:,3]<11; A+=[y[q&lo].sum(),(q&lo).sum(),y[q&~lo].sum(),(q&~lo).sum(),y[q].sum(),q.sum(),y[a<15].sum(),(a<15).sum()]
    print('%s own %.1f: against at 60-120, hosts below 11: %.4f (%d), above: %.4f (%d), all %.4f; 0-15 %.4f  (%.0fs)'%(w,b,A[0]/A[1],A[1],A[2]/A[3],A[3],A[4]/A[5],A[6]/A[7],time.time()-t0),flush=True)
