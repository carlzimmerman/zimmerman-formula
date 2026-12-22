import numpy as np
from scipy.spatial import cKDTree
from pairs import R,Dc,c
f=R+'universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin'
dt=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4'),('updist','f4'),('pos','f4',6),('vmp','f4'),('lvmp','f4'),('mp','f4'),('m','f4'),('v','f4'),('r','f4'),('rank1','f4'),('rank2','f4'),('ra','f4'),('rarank','f4'),('A_UV','f4'),('sm','f4'),('icl','f4'),('sfr','f4'),('obs_sm','f4'),('obs_sfr','f4'),('obs_uv','f4'),('empty','f4')])
mm=np.memmap(f,dtype=dt,mode='r');P=[]
for s in range(0,len(mm),2000000):
    b=np.array(mm[s:s+2000000]);k=((b['flags']&16)==0)&(b['obs_sm']>10**9.3);b=b[k]
    P.append((b['id'],b['upid'],b['pos'],b['m'],b['r'],b['obs_sm'],b['mp']))
id_,up,pos,m,r,sm,mp=[np.concatenate(v) for v in zip(*P)]
print('sim kept',len(id_),'centrals',(up==-1).mean())
h=.678;a=.842842;L=250.
# abundance matching
lm,z,mr,q=np.load('desi_near_lm.npy').T
zl=np.linspace(.02,.13,400);dm=5*np.log10(Dc(zl)*(1+zl))
V=lambda z:2680*(np.pi/180)**2/3*(Dc(z)**3-Dc(.02)**3)
dmmax=19.5-mr+5*np.log10(Dc(z)*(1+z));zmax=np.clip(np.interp(dmmax,dm,zl),z,.13)
w=1/V(zmax)/.8038;k=lm>8.8;o=np.argsort(-lm[k]);n=np.cumsum(w[k][o]);ls=lm[k][o]
Vs=(L/h)**3
so=np.argsort(-sm);lms=np.empty(len(sm));lms[so]=np.interp((np.arange(len(sm))+.5)/Vs,n,ls)
for t in (9.8,10.2,10.6,11,11.3): 
    j=np.argmin(abs(lms-t));print('DESI %.1f = UM %.3f, n=%.2e'%(t,np.log10(sm[j]),(lms>t).sum()/Vs))
srt=np.argsort(id_);
def look(i):
    p=np.searchsorted(id_[srt],i);p=np.clip(p,0,len(srt)-1);g=srt[p];return np.where(id_[g]==i,g,-1)
host=np.where(up==-1,np.arange(len(id_)),look(up));print('satellites with missing host',(host<0).sum(),'of mass>10.6',((host<0)&(lms>10.6)).sum())
# chained hosts
for _ in range(4):
    g=host>=0;host[g]=np.where(up[host[g]]==-1,host[g],host[host[g]])
rng=np.random.default_rng(1);H=100*np.sqrt(.307/a**3+.693)  # km/s per Mpc/h physical
out=[]
for ax in range(3):
    pr=[i for i in range(3) if i!=ax]
    xy=pos[:,pr]%L;zz=pos[:,ax]%L;v=pos[:,3+ax]
    un=rng.random(len(sm))<.196
    s=(zz+v/(a*H))%L                          # redshift space, comoving Mpc/h
    ph=a/h*1000                               # comoving Mpc/h -> physical kpc
    ok=(~un)&(lms>10.1);G=np.where(ok)[0];T=cKDTree(xy[G],boxsize=L)
    C=np.where((~un)&(lms>=10.6)&(lms<=11.4))[0];TC=cKDTree(xy[C],boxsize=L)
    pp=TC.query_pairs(500/ph,output_type='ndarray');A,B=C[pp[:,0]],C[pp[:,1]]
    per=lambda d:(d+L/2)%L-L/2
    dv=per(s[A]-s[B])*a*H+rng.normal(0,15,len(A))
    Rp=np.hypot(*(per(xy[A]-xy[B]).T))*ph
    k=(abs(dv)<1000)&(Rp>50)&(abs(lms[A]-lms[B])<=.5);A,B,dv,Rp=A[k],B[k],dv[k],Rp[k];good=np.ones(len(A),bool)
    U=np.where(un&(lms>10.5))[0];TU=cKDTree(xy[U],boxsize=L);lo=np.minimum(lms[A],lms[B])
    for M in (A,B):
        nb=T.query_ball_point(xy[M],1000/ph);rr=np.repeat(np.arange(len(M)),[len(x) for x in nb]);nn=G[np.concatenate(nb).astype(int)]
        bad=(nn!=A[rr])&(nn!=B[rr])&(lms[nn]>lo[rr]-.4)&(abs(per(s[nn]-s[M][rr])*a*H)<1500);good[rr[bad]]=0
        nb=TU.query_ball_point(xy[M],300/ph);rr=np.repeat(np.arange(len(M)),[len(x) for x in nb]);nn=U[np.concatenate(nb).astype(int)]
        good[rr[lms[nn]>=lo[rr]]]=0
    A,B,dv,Rp=A[good],B[good],dv[good],Rp[good];print('axis',ax,'pairs',len(A))
    out.append(np.c_[np.full(len(A),ax),A,B,Rp,dv])
O=np.concatenate(out);A,B=O[:,1].astype(int),O[:,2].astype(int)
print('same host',(host[A]==host[B]).mean(),'both central',((up[A]==-1)&(up[B]==-1)).mean(),'median log m',np.median(np.log10(m[A]/h)))
np.savez('sim.npz',O=O,host=host,up=up,pos=pos,m=m/h,r=r*a/h,lms=lms,mp=mp/h)
