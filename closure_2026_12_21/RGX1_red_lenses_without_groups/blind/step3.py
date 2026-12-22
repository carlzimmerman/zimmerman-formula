from lib import *; from mask import Map; import time, glob, csv
from astropy.io import fits
from scipy.stats import qmc
M=Map(); l=dict(np.load(D+'lens.npz')); n=len(l['ra']); rd=np.load(D+'rand.npz'); t=time.time()
b=np.load(D+'bright.npz'); k=np.where(b['masked']==0)[0]
cb=Cat(b['ra'][k],b['dec'][k]); bm=np.ascontiguousarray(b['r'][k][cb.o].astype('f4')); bz=np.ascontiguousarray(b['z'][k][cb.o].astype('f4'))
c,o=loadsrc()
lim=lambda z: np.minimum(DM(z)-20.3+1.2*z,22.6)
q=qmc.Sobol(2,seed=5); p1=q.random(256); p2=q.random(512)
def frac(ra,dec,z):
    ra=wrap(np.asarray(ra)); D_=np.degrees(1/Da(z)); fi=np.empty(len(ra)); fa=np.empty(len(ra))
    for i in range(0,len(ra),4000):
        s=slice(i,i+4000); cd=np.cos(np.radians(dec[s]))[:,None]
        for P_,r0,r1,f in ((p1,0,.5,fi),(p2,2.,4.,fa)):
            r=np.sqrt(r0**2+(r1**2-r0**2)*P_[:,0])[None]*D_[s][:,None]; th=2*np.pi*P_[:,1][None]
            y=dec[s][:,None]+r*np.sin(th); x=ra[s][:,None]+r*np.cos(th)/np.cos(np.radians((y+dec[s][:,None])/2)); f[s]=M(x,y).mean(1)
    return fi,fa
def count(ra,dec,z):
    L_=lim(z); a=counts(cb,bm,bz,ra,dec,z,np.minimum(L_,20.),0.,.04); s=counts(c,o['mag'],o['zb'],ra,dec,z,L_,20.,.08)
    fi,fa=frac(ra,dec,z); g=.25/12.*fi/np.maximum(fa,1e-9)
    return a,s,fi,fa,g
def rep(nm,a,s,fi,fa,g,z):
    ok=fa>.05; e=(a+s); nb=e[:,0]-e[:,1]*g; print(nm,'n',ok.sum(),'<in> %.3f <bkg> %.3f'%(e[ok,0].mean(),(e[ok,1]*g[ok]).mean()),'excess mean %.3f +- %.3f'%(nb[ok].mean(),nb[ok].std()/np.sqrt(ok.sum())),'sd %.2f'%nb[ok].std(),'fi %.3f fa %.3f'%(fi[ok].mean(),fa[ok].mean()),'bright part %.3f src part %.3f'%((a[ok,0]-a[ok,1]*g[ok]).mean(),(s[ok,0]-s[ok,1]*g[ok]).mean()),flush=True)
    for z0,z1 in ((.1,.2),(.2,.3),(.3,.4),(.4,.5)):
        w=ok&(z>z0)&(z<z1); print('    z',z0,z1,w.sum(),'excess %.3f +- %.3f'%(nb[w].mean(),nb[w].std()/np.sqrt(w.sum())),'bkg %.2f'%(e[w,1]*g[w]).mean(),'ge7 %.4f'%(nb[w]>=7).mean())
    return nb
L=count(l['ra'],l['dec'],l['z']); nb=rep('LENS',*L,l['z']); print('t %.0f'%(time.time()-t))
for q_,s in (('red',l['red']),('blue',~l['red'])): print(q_,'mean excess %.3f'%nb[s].mean(),'ge7 %.4f'%(nb[s]>=7).mean(),'quartiles',np.percentile(nb[s],[25,50,75]).round(3))
m=3*n; zr=l['z'][rd['parent'][:m]]; Q=count(rd['ra'][:m],rd['dec'][:m],zr); nr=rep('RANDOM',*Q,zr); print('t %.0f'%(time.time()-t))
np.savez(D+'counts.npz',nb=nb,fi=L[2],fa=L[3],a=L[0],s=L[1],nr=nr,fir=Q[2],far=Q[3],ar=Q[0],sr=Q[1])
# magnitude zero points: bright galaxies that are also in the source catalogue
from scipy.spatial import cKDTree
u=lambda ra,dec: np.c_[np.cos(np.radians(dec))*np.cos(np.radians(ra)),np.cos(np.radians(dec))*np.sin(np.radians(ra)),np.sin(np.radians(dec))]
w=np.where(o['mag']<20.6)[0]; ext=np.load(D+'s_ext.npy')[c.o]
sra=c.ra[w]; sde=np.degrees(np.arcsin(c.sd[w])); T=cKDTree(u(sra,sde)); f=np.where((b['r']>19.6)&(b['masked']==0))[0]; d,j=T.query(u(wrap(b['ra'][f]),b['dec'][f]),distance_upper_bound=np.radians(1/3600)); g=np.isfinite(d)
dm=o['mag'][w][j[g]]-b['r'][f][g]; print('bright in source cat',g.sum(),'of',len(f),'MAG_AUTO-CALIB pct',np.percentile(dm,[5,50,95]).round(3),'minus ext_r',np.percentile(dm-ext[w][j[g]],[5,50,95]).round(3))
