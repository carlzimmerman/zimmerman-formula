# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# real list, claim B: an extra random speed on every big galaxy, many draws
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, time
from scipy.spatial import cKDTree
t0=time.time(); C=299792.458
z=np.load(_X + 'cir1/bgs.npz')
k=(z['m']>10.08)&(z['z']>.005)&(z['z']<.16); u,zz,m,old=(z[q][k] for q in ('u','z','m','old'))
g=np.linspace(0,.3,6001); f=1/np.sqrt(.3089*(1+g)**3+.6911); dc=np.r_[0,np.cumsum((f[1:]+f[:-1])/2*np.diff(g))]*C/67.74; DA=np.interp(zz,g,dc)/(1+zz)
T=cKDTree(u); H=np.where((m>11)&(m<11.5)&(zz>.01)&(zz<.15))[0]; nb=T.query_ball_point(u[H],2*np.sin(np.minimum(1/DA[H],.6)/2)); n=np.fromiter((len(a) for a in nb),int,len(nb)); h=np.repeat(np.arange(len(H)),n); j=np.concatenate([np.array(a,int) for a in nb]); q=j!=H[h]; h,j=h[q],j[q]; o=np.lexsort((-m[j],h)); h,j=h[o],j[o]
i=H[h]; e=np.stack([-u[i,1],u[i,0],0*u[i,0]],1); e/=np.linalg.norm(e,axis=1)[:,None]; nn=np.cross(u[i],e); w=u[j]-u[i]; x=(w*e).sum(1)*DA[i]*1e3; y=(w*nn).sum(1)*DA[i]*1e3; R=np.hypot(x,y); pa=np.arctan2(x,y); dv0=C*(zz[j]-zz[i])/(1+zz[i]); q=(abs(dv0)<2000)&(R<1000); h,j,i,R,pa,dv0=(a[q] for a in (h,j,i,R,pa,dv0)); mh=m[H]
def one(kick):
    dv=dv0-kick[h]; near=abs(dv)<1000; bad=np.zeros(len(H),bool); bad[h[near&((m[j]>mh[h])|((m[j]>mh[h]-.4)&(R<500)))]]=True
    c=np.flatnonzero(near&~bad[h]&(R>100)&(abs(dv)>35.4)); hc=h[c]; st=np.r_[True,hc[1:]!=hc[:-1]]; a1=np.flatnonzero(st[:-1]&(hc[1:]==hc[:-1])); a1,a2=c[a1],c[a1+1]
    an=180-np.degrees(abs((pa[a1]-pa[a2]+np.pi)%(2*np.pi)-np.pi)); s=dv[a1]*dv[a2]>0; nw=(zz[i[a1]]>.065)|~(old[i[a1]]&old[j[a1]]&old[j[a2]]); q=nw&(an<90); return s[q].mean(),q.sum()
print('no kick',one(np.zeros(len(H))))
for s in (20,40,58,80):
    A=np.array([one(np.random.default_rng([3,s,d]).normal(0,s,len(H)))[0] for d in range(100)]); print('kick %d km/s: mean %.4f, draw to draw %.4f'%(s,A.mean(),A.std(ddof=1)),flush=True)
print('%.0fs'%(time.time()-t0))
