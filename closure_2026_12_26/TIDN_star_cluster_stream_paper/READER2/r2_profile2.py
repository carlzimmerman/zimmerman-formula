"""Second reader. Checks on r2_profile.py: (1) does the squeeze still show with distance, height, star number, size and age free, no model; (2) Newton made-up skies put through the same no-model fit are not available as tables here, so only the real sky; (3) the same-profile null with the profile bent by +-20 per cent and with 40 seeds."""
import os,sys,numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../TID2_the_shape_of_star_clusters"); sys.path.insert(0,D)
from tid2_lib import *
c,m=clusters(); H=radii(m); O=np.load(os.path.join(BIG2,"real_shapes.npz"))["all"]; k0=~c.seen664.values
R=np.array([0,.05,.15,.25,.35,.45,.55,.65,.75,.9,1.01]); C=np.array([0,-.001,.017,.046,.072,.121,.178,.227,.263,.356,.40]); g=np.random.default_rng(5)
P=lambda p:np.array([(H[i]*np.interp(H[i],R,C*(np.clip(R,.01,1)/.6)**p)).sum()/H[i].sum() for i in c.id])
N,L=askedof("base",c,H),askedof("law",c,H); v=noise(N,c.n.values); k=k0&np.isfinite(N[:,0])&np.isfinite(L[:,0])&np.isfinite(O[:,0])&np.isfinite(v)
for p in (-.2,0,.2):
    U=P(p); x=np.array([Fit((U+g.normal(size=len(U))*np.sqrt(v+.003))[k],N[k,0],L[k,0],v[k]).fit()[0][0] for s in range(40)]); print("own list, profile bent by %+.1f: F with a constant free %.2f, scatter %.2f"%(p,x.mean(),x.std(ddof=1)))
U=P(0); z=lambda a:(a-a[k].mean())/a[k].std(); ls=np.log(np.clip(c.sq.values,.3,5.5)); d=c.distance_50.values; b=np.radians(c.b.values)
for nm,ex in (("plain",[]),("+ log distance, star number",[np.log(d),np.log(c.n.values)]),("+ height, latitude, age, mass too",[np.log(d),np.log(c.n.values),np.abs(d*np.sin(b)),np.abs(np.sin(b)),c.age.values,np.log(c.M.values)])):
    X=np.c_[tuple([np.ones(k.sum())]+[z(a)[k] for a in [U,ls,np.cos(2*c.f.values)]+ex])]; f=Fit(O[k,0],np.ones(k.sum()),np.zeros(k.sum()),v[k],k=False); f.X=X; q,e=f.read(); print("no model, %s (per one scatter): profile %.4f+-%.4f, squeeze %.4f+-%.4f, direction %.4f+-%.4f"%(nm,q[1],e[1],q[2],e[2],q[3],e[3]))
