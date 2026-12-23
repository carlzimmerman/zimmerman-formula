"""Where do the made-up skies of 1e13 come from? The lane's quadratic stand-in at the truths of reading S, for errors x 1 and x 1.5."""
import os,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); E=os.path.join(H,'../../../_external_data/'); z=np.load(E+'rds1_blind/r2_nodes.npz'); dm,ds=z['dm'],z['ds']; rng=np.random.default_rng(4); n=len(dm)
def poly(u): return np.concatenate([np.ones((1,)+u.shape[1:]),u]+[(u[i]*u[j])[None] for i in range(4) for j in range(i,4)])
for hal in('table','c5','c1'):
    p=np.load(E+f'rds1/sharp_poly_canonical_{hal}_0.2_0.5.npz')
    for md in('live1','live2'):
        for EX in(1.,1.5):
            kM,kS=max(1-(EX*.2/dm.std())**2,.05),max(1-(EX*.1/ds.std())**2,.05); w=[];cl=[]
            for _ in range(60):
                u=EX*rng.normal(size=(4,n)); u[0]=-(1-kM)*dm/.2+kM**.5*u[0]; u[1]=-(1-kS)*ds/.1+kS**.5*u[1]; cl.append((abs(u)>4).any(0).mean()); r=(p[md]*poly(np.clip(u,-4,4))).sum(0)-p[md][0]; w.append(r[np.isfinite(r)])
            w=np.concatenate(w)/np.log(10); print(hal,md,'errors x',EX,'bend over table bend: 99.9 per cent %.1f, largest 10^%.1f; share above 30: %.1e; beyond the clip %.3f'%(10**np.percentile(w,99.9),w.max(),(w>1.48).mean(),np.mean(cl)))
