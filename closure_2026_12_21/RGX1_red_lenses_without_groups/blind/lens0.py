import numpy as np
from astropy.io import fits
R='REPO/_external_data/lam1_kids_bright_2026_11_03/'
a=fits.getdata(R+'KiDS_DR4_brightsample.fits',1); b=fits.getdata(R+'KiDS_DR4_brightsample_LePhare.fits',1)
print('row match', np.abs(a['RAJ2000']-b['RAJ2000']).max(), np.abs(a['DECJ2000']-b['DECJ2000']).max(), (a['ID']==b['ID']).all())
o=dict(ra=a['RAJ2000'],dec=a['DECJ2000'],z=a['zphot_ANNz2'],r=a['MAG_AUTO_CALIB'],masked=a['masked'],med=b['MASS_MED'],best=b['MASS_BEST'],mr=b['MAG_ABS_r'],mu=b['MAG_ABS_u'],zl=b['REDSHIFT'])
o={k:np.asarray(v).astype('f8') for k,v in o.items()}
np.savez('bright.npz',**o)
for k,v in o.items(): print(k,np.isfinite(v).mean(),np.nanpercentile(v,[0,.1,1,50,99,99.9,100]))
print('masked==0',(o['masked']==0).sum(), np.unique(o['masked'],return_counts=True))
m=(o['masked']==0)&(o['z']>.1)&(o['z']<.5)
bad=o['med']<0; lm=np.where(bad,o['best'],o['med'])
for lo in (9,10,10.5,10.72,11,11.3): 
    s=m&(lm>lo)&(lm<lo+.3); print(lo,s.sum(),'blank med',bad[s].mean())
ok=m&~bad&(lm>10.5); d=(o['best']-o['med'])[ok]; print('best-med',np.percentile(d,[5,16,50,84,95]))
print('|z-zl|',np.abs(o['z']-o['zl']).max())
