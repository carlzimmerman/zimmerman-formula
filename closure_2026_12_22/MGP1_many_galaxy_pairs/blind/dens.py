import numpy as np
from astropy.cosmology import FlatLambdaCDM
d=np.load('desi.npz');c=FlatLambdaCDM(70,.3);fl=d['Z_ASSIGNED_FLAG'];z=d['Z'];lm=d['LOGMSTAR'];mag=d['APP_MAG_R']
meas=(fl==0)|(fl==-1); A=3833*(np.pi/180)**2
b=np.arange(10,12.01,.2); f=meas.sum()/len(z);print('measured share',f)
zz=[.02,.05,.07,.09,.11,.13]
for s,e in list(zip(zz[:-1],zz[1:]))+[(.02,.13)]:
    V=A/3*(c.comoving_distance(e).value**3-c.comoving_distance(s).value**3)
    k=meas&(z>s)&(z<e); print(s,e,'%.2e'%V,np.round(np.histogram(lm[k],b)[0]/V/f*1e5,2))
k=meas&(z>.02)&(z<.13)
kk=k&(z>.11)
for l,h in zip(b[:-1],b[1:]):
    q=kk&(lm>l)&(lm<h); print(l, q.sum(), np.percentile(mag[q],[50,90,98]))
s=np.load('sim.npy',mmap_mode='r');ls=np.log10(s['obs_sm']);print(np.round(np.histogram(ls,b)[0]/(250/.678)**3*1e5,2))
print(np.percentile(ls-np.log10(s['sm']),[2,16,50,84,98]))
