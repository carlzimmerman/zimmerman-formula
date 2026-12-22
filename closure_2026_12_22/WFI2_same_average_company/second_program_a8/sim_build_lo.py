# raw simulated pair lists, before any star-mass mapping. three lines of sight.
import numpy as np, time
from scipy.spatial import cKDTree
u=np.load('um88.npy'); sm=np.log10(u['obs_sm']); k=sm>8.8; u=u[k]; sm=sm[k]
a=0.842842; h=0.678; L=250.; EH=100*np.sqrt(0.307/a**3+0.693)*a  # km/s per comoving Mpc/h
pos=u['pos'][:,:3].astype(float)%L; vel=u['pos'][:,3:].astype(float)
H=np.where(sm>9.85)[0]; print('gal',len(u),'hosts',len(H))
t=time.time(); out={}
rm=1.04*h/a   # comoving Mpc/h for 1.04 physical Mpc (room for the H0=70 variant)
for los in range(3):
    ax=[i for i in range(3) if i!=los]
    XY=np.minimum(pos[:,ax],L*(1-1e-9)); T=cKDTree(XY,boxsize=L)
    PI=[];PJ=[];PR=[];PV=[];P3=[]
    for i in range(0,len(H),20000):
        hh=H[i:i+20000]; Q=T.query_ball_point(XY[hh],rm); n=np.array([len(x) for x in Q])
        I=np.repeat(hh,n); J=np.concatenate(Q).astype(int); q=I!=J; I=I[q]; J=J[q]
        d=pos[J]-pos[I]; d-=L*np.round(d/L)
        dv=vel[J,los]-vel[I,los]+EH*d[:,los]
        # wrap in redshift space too
        W=EH*L; dv-=W*np.round(dv/W)
        q=np.abs(dv)<1500; I=I[q];J=J[q];d=d[q];dv=dv[q]
        PI.append(I);PJ.append(J);PV.append(dv);PR.append(np.hypot(d[:,ax[0]],d[:,ax[1]])*a/h*1000);P3.append(np.sqrt((d**2).sum(1))*a/h*1000)
    for n,p in zip('IJRV3',(PI,PJ,PR,PV,P3)):
        x=np.concatenate(p); out[f'{n}{los}']=x.astype('i4') if n in 'IJ' else x.astype('f4')
    print(los,len(out[f'I{los}']),time.time()-t,flush=True)
cen=u['upid']==-1
out.update(sm=sm,mh=np.log10(np.where(cen,u['m'],u['mp'])/h),cen=cen,ssfr=np.log10(np.maximum(u['obs_sfr'],1e-6))-sm,
   strip=np.log10(np.maximum(u['m'],1)/np.maximum(u['mp'],1)),upid=u['upid'],id=u['id'],sfr=np.log10(np.maximum(u['obs_sfr'],1e-6)))
np.savez('sim_pairs_lo.npz',**out)
