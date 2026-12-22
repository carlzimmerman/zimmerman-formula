"""Blind check: compare the column caches with the FITS file and look at the lens tables."""
import numpy as np, sys
from astropy.io import fits
f='real_research/data/lensing_rar/KiDS_DR4.1_SOM_gold_WL_cat.fits'
c={r:np.load(f'_external_data/gap1/src_{r}.npy',mmap_mode='r') for r in('north','south')}
h=fits.open(f,memmap=True); d=h[1].data; n=len(d)
cols=['RAJ2000','DECJ2000','e1','e2','weight','Z_B']
rng=np.random.default_rng(1)
# contiguous blocks spread over the file; each row must be found in the cache of its hemisphere
tot=0;bad=0
for s in np.sort(rng.integers(0,n-200,12)):
    b=np.array([np.asarray(d[s:s+200][k],float) for k in cols])
    r='north' if b[1,0]>-15 else 'south'
    a=c[r]
    ra=a[0]
    i=np.flatnonzero(np.asarray(ra)==b[0,0])
    ok=False
    for j in i:
        ok|=np.array_equal(np.asarray(a[:,j:j+200]),b)
    tot+=1; bad+=(not ok)
    print(s,r,i[:3],'match' if ok else 'NO MATCH')
print('blocks',tot,'bad',bad,'rows',n,sum(a.shape[1] for a in c.values()))
for r,a in c.items():
    a=np.asarray(a)
    print(r,[(k,float(np.min(x)),float(np.max(x)),float(np.mean(x))) for k,x in zip(cols,a)])
    w=a[4]; print(' weighted mean e1,e2',np.sum(w*a[2])/w.sum(),np.sum(w*a[3])/w.sum())
B=fits.getdata('_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits',1)
L=fits.getdata('_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample_LePhare.fits',1)
print('same order',np.array_equal(B['ID'],L['ID']),np.abs(B['RAJ2000']-L['RAJ2000']).max())
print('masked',np.unique(B['masked'],return_counts=True))
g=B['masked']==0
for k in('zphot_ANNz2','MAG_AUTO_CALIB'): print(k,np.percentile(B[k],[0,1,50,99,100]))
for k in('MAG_ABS_u','MAG_ABS_r','REDSHIFT','MASS_MED','MASS_BEST'): print(k,np.percentile(L[k],[0,0.5,1,50,99,100]),'n<=-90',np.sum(np.abs(L[k])>=90))
print('REDSHIFT-zphot',np.nanmax(np.abs(L['REDSHIFT']-B['zphot_ANNz2'])))
G=fits.getdata('_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',1)
for k in('RA','DEC','Z','L_GAL','ABS_MAG_R','LOGMSTAR','APP_MAG_R'): print(k,np.nanpercentile(G[k],[0,1,50,99,100]),'nan',np.isnan(G[k]).sum())
print('flag',np.unique(G['Z_ASSIGNED_FLAG'],return_counts=True))
