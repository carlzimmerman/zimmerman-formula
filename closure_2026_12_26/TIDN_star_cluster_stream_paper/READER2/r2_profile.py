"""Second reader, second look. Is F with a free constant a mark of the TIDE, or only of 'flatter outside'? Give every cluster the SAME flattening at the same distance from its middle (the mean of the real ones, ring by ring, in tidal radii), whatever its squeeze, direction, mass or age. Then ask the authors' own fit. Only their tables of asked shapes and their fit are used."""
import os,sys,numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../TID2_the_shape_of_star_clusters"); sys.path.insert(0,D)
from tid2_lib import *
c,m=clusters(); H=radii(m); O=np.load(os.path.join(BIG2,"real_shapes.npz"))["all"]; k0=~c.seen664.values
R=np.array([0,.05,.15,.25,.35,.45,.55,.65,.75,.9,1.01]); C=np.array([0,-.001,.017,.046,.072,.121,.178,.227,.263,.356,.40])
U=np.array([(H[i]*np.interp(H[i],R,C)).sum()/H[i].sum() for i in c.id]); g=np.random.default_rng(4); Cs=np.cos(2*c.f.values); ls=np.log(np.clip(c.sq.values,.3,5.5))
print("what a flattening alike in all clusters gives: mean Q %.3f, scatter from cluster to cluster %.3f"%(U[k0].mean(),U[k0].std()))
for nm,t in (("each cluster's own list",("base","law")),("four curves",("four_newton_far","four_canonical_far")),("one curve",("one_newton_far","one_canonical_far"))):
    N,L=(askedof(a,c,H) for a in t); v=noise(N,c.n.values); k=k0&np.isfinite(N[:,0])&np.isfinite(L[:,0])&np.isfinite(O[:,0]); fr=[]
    for s in range(12): q=U+g.normal(size=len(U))*np.sqrt(v+.003); fr.append((*Fit(q[k],N[k,0],L[k,0],v[k],k=False).fit()[0],*Fit(q[k],N[k,0],L[k,0],v[k]).fit()[0]))
    fr=np.array(fr); b,e=Fit(O[k,0],N[k,0],L[k,0],v[k]).read()
    print("%-24s SAME PROFILE: F %.2f nothing free; %.2f +- %.2f (one sky), constant %+.3f | real %.2f +- %.2f | asked shape against that profile, r %.2f"%(nm,fr[:,0].mean(),fr[:,1].mean(),fr[:,1].std(ddof=1),fr[:,2].mean(),b[0],e[0],np.corrcoef(U[k],N[k,0])[0,1]))
    f=Fit(O[k,0]-U[k]+L[k,0],N[k,0],L[k,0],v[k]); b,e=f.read(); 
    f=Fit(O[k,0],N[k,0],L[k,0],v[k]); f.X=np.c_[f.X,U[k]]; [setattr(f,"t2",np.clip(f.t2*np.mean(np.clip(f.fit()[1]**2/(f.v+f.t2),0,9))/.985,1e-5,.2)) for _ in range(25)]; b,e=f.read(); print("   real shapes, a free constant AND a free share of the same profile: F %.2f +- %.2f, share %.2f +- %.2f"%(b[0],e[0],b[2],e[2]))
k=k0&np.isfinite(O[:,0]); N=askedof("base",c,H); v=noise(N,c.n.values); k&=np.isfinite(v)
f=Fit(O[k,0],np.ones(k.sum()),np.zeros(k.sum()),v[k],k=False); f.X=np.c_[np.ones(k.sum()),U[k]-U[k].mean(),ls[k]-ls[k].mean(),Cs[k]-Cs[k].mean()]; b,e=f.read(); print("no model: real Q on constant, same profile, log squeeze, cos 2f: "+", ".join("%.3f +- %.3f"%z for z in zip(b,e)))
