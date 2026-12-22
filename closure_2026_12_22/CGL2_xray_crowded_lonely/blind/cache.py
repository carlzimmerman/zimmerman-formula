# photon positions (pixel, in frame) and 4x4-binned exposure per tile
import json,numpy as np,warnings,os
from multiprocessing import Pool
warnings.simplefilter('ignore')
from astropy.io import fits
B='SCRATCH/blind_x/'
src=json.load(open(B+'files.json')); names=sorted(src)
def f(n):
    h=fits.open(src[n][0]); d=h['EVENTS'].data; hd=h[0].header
    r=np.radians(np.array(d['RA'],float)); de=np.radians(np.array(d['DEC'],float)); r0,d0=np.radians([hd['CRVAL1'],hd['CRVAL2']])
    s=np.degrees(1)/hd['CDELT2']
    x=1619.5-np.cos(de)*np.sin(r-r0)*s; y=1619.5+(np.sin(de)*np.cos(d0)-np.cos(de)*np.sin(d0)*np.cos(r-r0))*s
    k=(x>-.5)&(x<3239.5)&(y>-.5)&(y<3239.5)
    e=np.array(fits.getdata(src[n][1],0),np.float32)
    np.savez(B+'cache/'+n+'.npz',x=x[k].astype(np.float32),y=y[k].astype(np.float32),pi=np.array(d['PI'],np.float32)[k],e=e.reshape(810,4,810,4).mean((1,3)))
    im=h[0].data.sum()
    ix=np.round(x[k]).astype(int);iy=np.round(y[k]).astype(int); ez=(e[iy,ix]<=0).sum()
    return n,len(k),k.sum(),int(im),float(np.median(e)),float((e<5).mean()),int(ez)
if __name__=='__main__':
    os.makedirs(B+'cache',exist_ok=True)
    with Pool(4) as p: o=p.map(f,names,chunksize=2)
    a=np.array([x[1:] for x in o])
    print('tiles',len(o),'events in frame',a[:,1].sum(),'image counts',a[:,2].sum(),'max diff',np.abs(a[:,1]-a[:,2]).max(),'median exposure of tiles: min/med/max',a[:,3].min(),np.median(a[:,3]),a[:,3].max(),'tiles with >half below 5 s',(a[:,4]>.5).sum(),'photons at zero exposure',a[:,5].sum())
