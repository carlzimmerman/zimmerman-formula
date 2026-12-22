import numpy as np, time
from astropy.io import fits
f='REPO/real_research/data/lensing_rar/KiDS_DR4.1_SOM_gold_WL_cat.fits'
h=fits.open(f,memmap=True)
hd=h['OBJECTS']; dt=hd.columns.dtype.newbyteorder('>'); off=hd._data_offset; n=hd.header['NAXIS2']; assert dt.itemsize==hd.header['NAXIS1'],(dt.itemsize,hd.header['NAXIS1'])
h.close()
cols=dict(ra='RAJ2000',dec='DECJ2000',e1='e1',e2='e2',w='weight',zb='Z_B',mag='MAG_AUTO',ext='EXTINCTION_r',mask='MASK')
out={k:np.empty(n,dtype=('f8' if k in('ra','dec') else ('i4' if k=='mask' else 'f4'))) for k in cols}
step=250000; t=time.time()
with open(f,'rb') as fh:
    fh.seek(off)
    for i in range(0,n,step):
        m=min(step,n-i); a=np.fromfile(fh,dtype=dt,count=m)
        for k,c in cols.items(): out[k][i:i+m]=a[c]
        if (i//step)%10==0: print(i,round(time.time()-t),flush=True)
for k,v in out.items(): np.save(f's_{k}.npy',v)
print('done',n,time.time()-t)
