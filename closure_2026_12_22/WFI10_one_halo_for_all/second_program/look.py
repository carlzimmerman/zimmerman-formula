import numpy as np
from astropy.io import fits
E='_external_data/'
x=np.load(E+'fsk1/legacy_north.npy',mmap_mode='r'); print(x.shape,x.dtype,flush=True)
n=x.shape[1]
for i in range(x.shape[0]):
    v=np.array(x[i,n//2:n//2+20000]); print(i,np.percentile(v,[0,5,50,95,100]),flush=True)
h=fits.open(E+'wfi10/ML/bgs-groups-dr1-v1.0.fits',memmap=True); h.info(); print(h[1].columns.names,h[1].columns.formats)
d=h[1].data
c={k:np.array(d[k]) for k in ('RA','DEC','Z','LOGMSTAR','QUIESCENT','Z_ASSIGNED_FLAG','APP_MAG_R')}
np.savez('cat.npz',**c)
for k,v in c.items(): print(k,v.dtype,np.percentile(v[np.isfinite(v)],[0,1,5,50,95,99,100]),(~np.isfinite(v)).sum())
print(np.unique(c['Z_ASSIGNED_FLAG'],return_counts=True),np.unique(c['QUIESCENT'],return_counts=True))
S=np.load(E+'fsk1/sky.npz'); print({k:(S[k].shape,S[k].dtype) for k in S.files})
L=np.load(E+'lvm1/light.npz'); print({k:(L[k].shape) for k in L.files}); print(L['GR'],L['cal'],L['cal3'])
