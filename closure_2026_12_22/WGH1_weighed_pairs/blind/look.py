import numpy as np
from astropy.io import fits
s=np.load('fsk1/legacy_north.npy',mmap_mode='r');print(s.shape,s.dtype)
q=np.array(s[:,::200]);
for r in q: print(np.percentile(r,[0,1,50,99,100]))
z=np.load('fsk1/sky.npz')
for k in z: print(k,z[k].shape,z[k].dtype,z[k].sum() if z[k].dtype==bool else '')
M=z['FRESH']|z['OLD'];ra=120+.1*(np.arange(1250)+.5);d=-7+.1*(np.arange(140)+.5)
print('area',(M*np.cos(np.radians(d))).sum()*.01, ra[M.any(1)][[0,-1]],d[M.any(0)][[0,-1]])
h=fits.open('desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits');h.info();t=h[1].data;print(h[1].columns)
for k in ['RA','DEC','Z','LOGMSTAR','APP_MAG_R','QUIESCENT','Z_ASSIGNED_FLAG']: print(k,np.percentile(np.nan_to_num(t[k].astype(float),nan=-99),[0,1,50,99,100]))
print(np.unique(t['Z_ASSIGNED_FLAG'],return_counts=True))
lm=np.load('mss1_blind/lm_cor.npy');print(lm.shape,np.isnan(lm).sum(),np.nanpercentile(lm-t['LOGMSTAR'],[1,16,50,84,99]))
