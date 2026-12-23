"""SUP2 addendum A3: how much of the pairs' lensing information each sky cell holds, from positions and redshifts only, and the order of the download. python3 -B sup2_order.py -> _external_data/sup2/order.npy (first and last cell of each block), info_map.npy; prints the share on disk"""
import sys, os, glob, numpy as np, healpy as hp, warnings; warnings.filterwarnings("ignore"); R=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..",""); sys.path.insert(0,R+"closure_2026_12_22/SUP1_do_two_pull_like_two"); sys.dont_write_bytecode=True
from sup1_catalog import DC, flat, CC; from scipy.spatial import cKDTree
X=R+"_external_data/"; W=X+"sup2/"; pix=lambda a,b:hp.ang2pix(64,a,b,nest=True,lonlat=True); U=lambda a,b:np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
mp=np.genfromtxt(X+"sup1/map.csv",delimiter=",",skip_header=1).astype(int); n=np.zeros(49152); n[mp[:,0]]=mp[:,1]; need=np.load(X+"sup1/need.npy"); need2=np.load(W+"need2.npy")
def info(q,zb=(.33,.505,.715,.91)): return sum(np.clip(1-DC(q)/DC(np.array([b]))[0],0,None)**2*(b>q+.2) for b in zb)
A=dict(np.load(X+"sup1/allpairs.npz")); k=np.isin(pix(A["ra"],A["de"]),need)&(n[pix(A["ra"],A["de"])]>3); a=(A["ra"][k],A["de"][k],A["z"][k])
sky=np.load(X+"fsk1/sky.npz"); M=sky["FRESH"]|sky["OLD"]; i=((a[0]-float(sky["R0"]))/float(sky["C"])).astype(int); j=((a[1]-float(sky["D0"]))/float(sky["C"])).astype(int); o=(i>=0)&(j>=0)&(i<M.shape[0])&(j<M.shape[1]); kd=np.zeros(len(i),bool); kd[o]=M[i[o],j[o]]; a=tuple(v[~kd] for v in a)
D=np.load(W+"sdss.npz"); ra,de,z,m=(D[k].astype(float) for k in("ra","dec","z","lm")); ok=D["new"]&(m>=10.5)&(m<11.4)&(z>.04)&(z<.2)&(m-.2>D["lim"]); u=U(ra,de); DA=DC(z)/(1+z); big=np.flatnonzero(ok); p,q=flat(cKDTree(u).query_ball_point(u[big],1./DA[big],workers=1)); g=big[p]; dv=np.abs(z[q]-z[g])/(1+z[g])*CC; k=(g!=q)&(dv<1000)&(m[q]>m[g]-.4); p,g,h,dv=p[k],g[k],q[k],dv[k]; di=np.sqrt(((u[h]-u[g])**2).sum(1))*DA[g]; c=np.bincount(p,minlength=len(big)); one=np.full(len(z),-1); w1=c[p]==1; one[g[w1]]=h[w1]; k=w1&(g<h)&(one[h]==g)&ok[h]&(di>.02)&(di<.3)&(dv<500); c_=(ra[g[k]],de[g[k]],z[g[k]])
print("pairs: DESI on new sky",len(a[2]),"SDSS",len(c_[2])); u0=info(np.array([.267]))[0]; E=np.zeros((2,49152)); rng=np.random.default_rng(0)
for t,(r,d,zz) in enumerate((a,c_)):
    I=info(zz)/u0; th=np.degrees(1./(DC(zz)/(1+zz))); print("  information in DESI-pair units %.0f"%I.sum())
    for f in range(16): rr=th*np.sqrt((f+.5)/16); ph=rng.random(len(r))*2*np.pi; np.add.at(E[t],pix((r+rr*np.cos(ph)/np.cos(np.radians(d)))%360,np.clip(d+rr*np.sin(ph),-89,89)),I/16)
E[:,n<1]=0; have=np.zeros(49152,bool)
for f in glob.glob(W+"raw/*_*.npy"):
    if "tmp" in f: continue
    x,y=os.path.basename(f)[:-4].split("_"); have[int(x):int(y)+1]=True
T=E.sum(0); print("already on disk: share of information DESI %.2f SDSS %.2f"%tuple((E*have).sum(1)/E.sum(1)))
todo=np.setdiff1d(np.union1d(need,need2),np.flatnonzero(have)); todo=todo[n[todo]>0]
# quads of neighbouring cells, most information per row first
miss=~have&(n>0); # parents of 16 cells
qd=todo//16; uq=np.unique(qd); B=[]
for s_ in uq:
    v=todo[qd==s_]; cutat=[i+1 for i in range(len(v)-1) if have[v[i]:v[i+1]+1].any() or v[i+1]-v[i]>3]     # small gaps are fetched along; a cell on disk or a wide gap splits a run
    for c in np.split(v,cutat): c=np.arange(c.min(),c.max()+1); B.append((T[c].sum()/(12+.15*n[c].sum()),c))   # information per second: a request costs about 12 s and 0.15 s per thousand rows
B.sort(key=lambda v:-v[0]); cum=np.cumsum([T[c].sum() for _,c in B])+ (T*have).sum(); rows=np.cumsum([n[c].sum() for _,c in B])/1e3
for f in (.5,.6,.7,.75,.8,.85,.9,.95,.99): i=np.searchsorted(cum/T.sum(),f); s=np.isin(np.arange(49152),np.concatenate([c for _,c in B[:i+1]]))|have; print("information %.2f: %d more blocks, %.1f M rows; DESI %.2f SDSS %.2f"%(f,i+1,rows[i],*((E*s).sum(1)/E.sum(1))))
np.save(W+"order.npy",np.array([[c.min(),c.max()] for _,c in B])); np.save(W+"info_map.npy",E)
