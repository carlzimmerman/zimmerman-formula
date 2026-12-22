from astropy.io import fits
import numpy as np
R='REPO/'
for f in ['_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits','_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample_LePhare.fits','real_research/data/lensing_rar/KiDS_DR4.1_SOM_gold_WL_cat.fits','real_research/data/erass1cl_primary_v3.2.fits']:
    h=fits.open(R+f,memmap=True)
    for x in h: 
        if x.header.get('XTENSION','').startswith('BINTABLE'):
            print(f,x.name,x.header['NAXIS2'],[ (c.name,c.format) for c in x.columns][:200])
for s in ('north','south'):
    a=np.load(R+f'_external_data/gap1/src_{s}.npy',mmap_mode='r'); print(s,a.shape,a.dtype,a[:,:5],a[:, ::100000].min(1),a[:, ::100000].max(1))
