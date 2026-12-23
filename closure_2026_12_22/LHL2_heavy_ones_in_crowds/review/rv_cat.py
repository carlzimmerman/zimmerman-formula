"""LHL2 review: DESI's catalogue by itself; density of heavy galaxies by redshift, flags, colours; own code, nothing of the lane imported."""
import os,numpy as np
from astropy.io import fits
R=os.path.abspath(__file__).split('/closure_')[0]; X=R+'/_external_data/'
D=fits.open(X+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',memmap=True)[1].data
c={k:np.array(D[k]) for k in ('RA','DEC','Z','LOGMSTAR','QUIESCENT','Z_ASSIGNED_FLAG','ABS_MAG_R','APP_MAG_R','G_R','IGRP','WEIGHT','VMAX')}
np.savez(X+'lhl2_review/cat.npz',**c)
z,m,f=c['Z'],c['LOGMSTAR'],c['Z_ASSIGNED_FLAG']
print('flags',dict(zip(*[a.tolist() for a in np.unique(f,return_counts=True)])))
zz=np.linspace(0,.4,4001);E=np.sqrt(.3*(1+zz)**3+.7);DC=np.r_[0,np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*299792.458/70
print('z bin | N>=10.6 per 1e4 (rel vol) all | meas share | flag0 share of meas | q frac 10.6-10.8 | mean app r 10.6-10.7, 99pct | N>=11 rel')
for a in np.arange(.02,.26,.02):
    k=(z>=a)&(z<a+.02); V=np.interp(a+.02,zz,DC)**3-np.interp(a,zz,DC)**3
    h=k&(m>=10.6); me=h&(f<=0); s=k&(m>=10.6)&(m<10.7)&(f<=0)
    print('%.2f %8.3f %6.3f %6.3f %6.3f %6.2f %6.2f %8.4f'%(a,h.sum()/V*1e3,(h&((f==0)|(f==-1))).sum()/h.sum(),(h&(f==0)).sum()/me.sum(),c['QUIESCENT'][s].mean(),c['APP_MAG_R'][s].mean(),np.percentile(c['APP_MAG_R'][s],99),(k&(m>=11)).sum()/V*1e3))
u=np.load(X+'lhl2/um.npz');print('box: n(>10.6) per (Mpc)^3 h.678:',(u['lm']>=10.6).sum()/(250/.678)**3, 'n>11',(u['lm']>=11).sum()/(250/.678)**3,'lost share >10.6',u['orp'][u['lm']>=10.6].mean(), {k:u[k].shape for k in u.files})
print('DESI area needed: density N/V*3/(omega)')
h=(z>.05)&(z<.12)&(m>=10.6);V=(np.interp(.12,zz,DC)**3-np.interp(.05,zz,DC)**3)/3
# area by counting occupied healpix-like cells
ra,sd=c['RA'],np.sin(np.radians(c['DEC']));cell=np.floor(ra/1.).astype(int)*400+np.floor((sd+1)*114.6/2*2/1.).astype(int);k=z<.3
n=len(np.unique(cell[k]));A=n*np.radians(1.)*(1/57.3/2*1.0*2/2*2)
print('occupied cells',n)
