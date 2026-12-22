# Lead's own count: how many of the record's "isolated" KiDS lenses keep a neighbour that breaks their rule once blank star masses are filled. Counts only, no shear. python3 -B count13.py
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
here=os.path.dirname(os.path.abspath(__file__)); repo=os.path.abspath(os.path.join(here,*['..']*4)); D=os.path.join(repo,'real_research','data','lensing_rar')
b=fits.open(os.path.join(D,'KiDS_DR4_brightsample.fits'),memmap=True)[1].data; p=fits.open(os.path.join(D,'KiDS_DR4_brightsample_LePhare.fits'),memmap=True)[1].data
col=lambda t,n: np.asarray(t[n],float)
ra,de,z,r=col(b,'RAJ2000'),col(b,'DECJ2000'),col(b,'zphot_ANNz2'),col(b,'MAG_AUTO_CALIB'); un=np.asarray(b['masked'])==0
med,best=col(p,'MASS_MED')+.15,col(p,'MASS_BEST')+.15
base=un&(r<20)&(z>.1)&(z<.5); has=base&(med>7); blank=base&~(med>7)&(best>7); none=base&~(med>7)&~(best>7)
print('pool',has.sum(),'blank MASS_MED but MASS_BEST present',blank.sum(),'neither',none.sum(),'raw blank values',np.unique(np.round(med[blank]-.15,1))[:5])
print('blank ones: median r %.2f, z %.2f, log M* %.2f; the others: %.2f, %.2f, %.2f'%(np.median(r[blank]),np.median(z[blank]),np.median(best[blank]),np.median(r[has]),np.median(z[has]),np.median(best[has])))
c=FlatLambdaCDM(H0=70,Om0=.3); g=np.linspace(0,.6,3000); chi=np.interp(z,g,c.comoving_distance(g).value)
L=np.load(os.path.join(D,'lr_lenses.npz')); n=len(L['ra']); old=np.load(os.path.join(repo,'_external_data','gap1','lr_lenses_missed_neighbour.npy'))
s=np.random.default_rng(13).choice(n,6000,replace=False)
def broken(pool,mass,w0,w1):
    k=np.flatnonzero(pool); o=np.argsort(de[k]); k=k[o]; d=de[k]; out=np.zeros(len(s),bool)
    for j,i in enumerate(s):
        th=np.degrees(3./L['chi'][i]); a,e=np.searchsorted(d,(L['dec'][i]-th,L['dec'][i]+th)); q=k[a:e]
        dra=(ra[q]-L['ra'][i]+180)%360-180; sep=np.hypot(dra*np.cos(np.radians(L['dec'][i])),de[q]-L['dec'][i]); dl=np.abs(chi[q]-L['chi'][i])
        out[j]=np.any((sep<th)&(sep>1e-7)&(dl>=w0)&(dl<w1)&(mass[q]>L['logM'][i]-1))
    return out
new=broken(blank,best,0,10); print('6000 random lenses: my broken share %.4f, the stored mask %.4f, disagreements %d'%(new.mean(),old[s].mean(),(new!=old[s]).sum()))
print('known answer, neighbours the record did count: broken share %.4f (should be 0)'%broken(has,med,0,10).mean())
sh=broken(blank,best,100,110); print('sham, the same blank galaxies 100 to 110 Mpc away along the line of sight: %.4f'%sh.mean())
sh2=broken(has,med,100,110); print('sham, counted galaxies 100 to 110 Mpc away: %.4f'%sh2.mean())
