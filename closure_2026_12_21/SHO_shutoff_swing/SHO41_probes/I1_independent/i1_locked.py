"""I1: the locked group, once. python3 -I i1_locked.py dir"""
import sys; sys.path.insert(0,sys.argv[1]); import time,json
from multiprocessing import Pool
from i1_fit import *
h=np.log([.015,.062,.067,.617,1.16])      # practice group, fixed before
def boot(a):
    law,seed,p=a; s=Sam('locked',law); r=np.random.default_rng(seed); s.w=np.bincount(r.integers(0,s.ng,s.ng),minlength=s.ng).astype(float)
    sp=SP.copy(); q,f,e,_=s.fit(h,p=np.array(p),sp=sp); return law,q.tolist()
if __name__=='__main__':
    print(time.strftime('%Y-%m-%d %H:%M'),flush=True); P={}; J=[]
    for law in 'AB':
        s=Sam('locked',law); p,f,e,_=s.fit(h); P[law]=p; print(law,'galaxies',s.ng,'radii',s.n.sum()/2,'size %.3f curvature error %.3f'%(p[7],e[7]),'a0 %.3fe-10'%np.exp(p[0]),'p',p.round(3),'-2lnL %.2f'%f,flush=True)
        for z in (0.,1.):
            q,ff,_,_=s.fit(h,fixed={7:z},hess=False); print('  size held',z,'-2lnL %.2f'%ff,'a0 %.3f'%np.exp(q[0]),q.round(3),flush=True)
        J+=[(law,i,p.tolist()) for i in range(60)]
    with Pool(5) as po: R=po.map(boot,J,chunksize=2)
    for law in 'AB':
        a=np.array([r[1] for r in R if r[0]==law]); print(law,'resampled: mean %.3f sd %.3f 16-84 %.3f %.3f'%(a[:,7].mean(),a[:,7].std(ddof=1),*np.percentile(a[:,7],[16,84])),'a0 sd ln %.3f'%a[:,0].std(),flush=True)
    print(time.strftime('%Y-%m-%d %H:%M'))
