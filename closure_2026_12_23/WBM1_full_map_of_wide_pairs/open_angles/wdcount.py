# COUNTS ONLY: positions, parallaxes, and a loose bound-velocity pairing cut; no scaled speeds kept.
import numpy as np,glob
from astropy.io import fits
from scipy.spatial import cKDTree
P='REPO/real_research/data/widebinaries/dr4_extract_bulk/chunk_%02d.fits'
c=['ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','phot_g_mean_mag','bp_rp','ruwe']
L=[]
for i in range(12):
    h=fits.open(P%i,memmap=True)[1].data
    a=np.array([np.asarray(h[k],float) for k in c]); ok=(a[2]/a[3]>20)&(a[2]>4)&(a[8]<18.5)&np.isfinite(a[9]); L.append(a[:,ok])
a=np.concatenate(L,1); D=dict(zip(c,a)); print('stars plx>4,S/N>20,G<18.5,|b|>10:',a.shape[1])
MG=D['phot_g_mean_mag']+5*np.log10(D['parallax']/100); wd=(MG>9+3.3*D['bp_rp']) &(MG>9.5)
print('white dwarfs',wd.sum())
r,dd=np.radians(D['ra']),np.radians(D['dec']); X=np.c_[np.cos(dd)*np.cos(r),np.cos(dd)*np.sin(r),np.sin(dd)]
ms=np.where(~wd)[0]; W=np.where(wd)[0]; T=cKDTree(X[ms]); out=[]
for i in W:
    d=1000/D['parallax'][i]; 
    for j in ms[T.query_ball_point(X[i],30000/d/206264.8)]:
        th=np.linalg.norm(X[i]-X[j])*206264.8; s=th*d/1000
        if s<.3 or th<3: continue
        dp=abs(D['parallax'][i]-D['parallax'][j]); 
        if dp>4*np.hypot(D['parallax_error'][i],D['parallax_error'][j]): continue
        dm=np.hypot(D['pmra'][i]-D['pmra'][j],D['pmdec'][i]-D['pmdec'][j]); v=4.74047e-3*dm*d
        e=4.74047e-3*d*np.sqrt((D['pmra_error'][i]**2+D['pmra_error'][j]**2+D['pmdec_error'][i]**2+D['pmdec_error'][j]**2)/2)
        M=.6+np.interp(MG[j],[2,3.5,4.67,6,7.5,9,11,13],[1.6,1.25,1.0,.80,.66,.55,.35,.2])
        if v>2.1*(5/s)**.5*.942/2.1+2*e: continue
        out.append((s,d,M,e/(.942*np.sqrt(M/s)),D['ruwe'][j]))
o=np.array(out); g=6.674e-11*1.989e30*o[:,2]/(o[:,0]*1.496e14)**2
print('WD+MS pairs .3-30 kau',len(o)); q=(o[:,3]<.25)&(o[:,4]<1.4); lo=g<1.2e-10
print(' error/vc<.25, RUWE<1.4:',q.sum(),'; 2-30 kau',(q&(o[:,0]>2)).sum(),'; gN<a0',(q&lo).sum(),'; <.3a0',(q&(g<.36e-10)).sum(),' med d',np.median(o[q,1]))
