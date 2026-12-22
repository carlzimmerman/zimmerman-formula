import json
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
src=json.load(open('files.json'))
for n in ('128087','200090','030123','215093'):
    h=fits.open(src[n][0]); d=h['EVENTS'].data; im=h[0].data; ex=fits.getdata(src[n][1],0)
    w=WCS(h[0].header); x,y=w.all_world2pix(d['RA'],d['DEC'],0); ix=np.round(x).astype(int); iy=np.round(y).astype(int)
    inn=(ix>=0)&(ix<3240)&(iy>=0)&(iy<3240)
    print(n,'rows',len(d),'image sum',im.sum(),'in frame',inn.sum(),'x range',x.min(),x.max(),y.min(),y.max(),'exp med',np.median(ex),(ex>0).mean())
    rr=np.hypot(x-1619.5,y-1619.5); print(' events beyond r 1619.5+:',(rr>1620).sum())
    H=np.zeros((3240,3240),int); np.add.at(H,(iy[inn],ix[inn]),1); print(' |image - hist|',np.abs(H-im).sum())
    e=ex[iy[inn],ix[inn]]; print(' exposure at events zero frac',(e==0).mean())
    # flags
    ff=d['FLAG']; print(' flags hex',{hex(int(v)&0xffffffff):int(c) for v,c in zip(*np.unique(ff,return_counts=True)) if c>50})
    s=[k for k in h[1].header if k.startswith('DSVAL') or k.startswith('DSTYP')]; print([(k,h[1].header[k]) for k in s][:12]); print('EVW',np.unique(d['EV_WEIGHT'])[:5])
    # duplicates
    print(' uniq',len(np.unique(np.c_[d['TIME'],d['RAWX'],d['RAWY'],d['TM_NR']],axis=0)))
