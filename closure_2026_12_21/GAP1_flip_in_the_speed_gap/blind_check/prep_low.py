"""Blind check, extra: lighter lenses (log M* 9.6 to 10.6), same rules, to see where N stands below the frozen bins."""
import numpy as np
from astropy.io import fits
from common import *
rng=np.random.default_rng(4411); D='_external_data/lam1_kids_bright_2026_11_03/'
B=fits.getdata(D+'KiDS_DR4_brightsample.fits',1); L=fits.getdata(D+'KiDS_DR4_brightsample_LePhare.fits',1); f=lambda x:np.asarray(x,dtype=float)
ra,dec,z,r=wrap(f(B['RAJ2000'])),f(B['DECJ2000']),f(B['zphot_ANNz2']),f(B['MAG_AUTO_CALIB']); Mu,Mr,med,mb=[f(L[k]) for k in('MAG_ABS_u','MAG_ABS_r','MASS_MED','MASS_BEST')]
un=(np.asarray(B['masked'])==0)&(Mr>-30)&(Mr<-5); m=np.where(med>0,med,mb)+.15; idx=np.arange(len(ra)); i=idx[un&(z>.1)&(z<.5)&(m>=9.6)&(m<10.6)]
best,_=neigh(ra[i],dec[i],z[i],Mr[i],i,ra[un],dec[un],z[un],Mr[un],idx[un],0.04)
W=dict(id=i,ra=ra[i],dec=dec[i],z=z[i],r=r[i],Mr=Mr[i],ur=(Mu-Mr)[i],med=np.where(med>0,med+.15,np.nan)[i],m=m[i],best=best); W['south']=W['dec']<-15; W['central']=best>0
np.savez(TMP+'L.npz',**W); print(len(i),W['central'].sum())
for reg in('north','south'):
    a=np.load(f'_external_data/gap1/src_{reg}.npy',mmap_mode='r'); x=wrap(np.asarray(a[0])); y=np.asarray(a[1]); h=.02; x0,y0=x.min(),y.min(); nx=int((x.max()-x0)/h)+1; ny=int((y.max()-y0)/h)+1
    c=np.bincount(((y-y0)/h).astype(int)*nx+((x-x0)/h).astype(int),minlength=nx*ny); occ=np.flatnonzero(c>0); p=np.cos(np.deg2rad(y0+(occ//nx+.5)*h)); p/=p.sum()
    ii=np.flatnonzero(W['central']&(W['south']==(reg=='south'))); own=np.repeat(ii,5); cc=occ[rng.choice(len(occ),len(own),p=p)]
    np.savez(TMP+f'rand_L_{reg}.npz',own=own,ra=x0+(cc%nx+rng.random(len(own)))*h,dec=y0+(cc//nx+rng.random(len(own)))*h)
