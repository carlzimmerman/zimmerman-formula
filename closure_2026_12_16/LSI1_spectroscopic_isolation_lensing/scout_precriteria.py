import numpy as np, sys
from astropy.io import fits
from scipy.spatial import cKDTree
R=sys.argv[1]
d=fits.open(f"{R}/_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits",memmap=True)[1].data
k=fits.open(f"{R}/_external_data/lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits",memmap=True)[1].data
kra=np.asarray(k['RAJ2000'],float); kde=np.asarray(k['DECJ2000'],float)
cell=lambda ra,de: (np.floor(ra/0.5).astype(np.int64)*1000+np.floor((de+90)/0.5).astype(np.int64))
foot=set(np.unique(cell(kra,kde)))
ra=np.asarray(d['RA'],float); de=np.asarray(d['DEC'],float); z=np.asarray(d['Z'],float)
ok=(np.asarray(d['Z_ASSIGNED_FLAG'])==0)&np.isfinite(np.asarray(d['LOGMSTAR'],float))
inf=np.isin(cell(ra,de),list(foot))
c=299792.458; H0=70; Om=0.3
zz=np.linspace(0,0.6,601); Ez=np.sqrt(Om*(1+zz)**3+1-Om); chi=np.concatenate([[0],np.cumsum((1/Ez[1:]+1/Ez[:-1])/2*np.diff(zz))])*c/H0
dA=lambda zv: np.interp(zv,zz,chi)/(1+zv)
lm=np.asarray(d['LOGMSTAR'],float); rmag=np.asarray(d['APP_MAG_R'],float); sat=np.asarray(d['IS_SAT']).astype(bool)
lens=ok&inf&(~sat)&(z>=0.05)&(z<=0.5)&(rmag<=18.75)
print("DESI rows in KiDS footprint (reliable z):",int((ok&inf).sum()),"candidate centrals:",int(lens.sum()))
nb=ok&inf
x=np.cos(np.radians(de))*np.cos(np.radians(ra)); y=np.cos(np.radians(de))*np.sin(np.radians(ra)); w=np.sin(np.radians(de))
T=cKDTree(np.c_[x,y,w][nb]); nbi=np.where(nb)[0]
L=np.where(lens)[0]; iso1=np.ones(len(L),bool); iso2=np.ones(len(L),bool)
for j,i in enumerate(L):
    th=2.0/ dA(z[i]); r=2*np.sin(th/2)
    for m in T.query_ball_point([x[i],y[i],w[i]],r):
        n=nbi[m]
        if n==i or abs(c*(z[n]-z[i])/(1+z[i]))>=1000 or lm[n]<=lm[i]+np.log10(0.5): continue
        sep=np.arccos(np.clip(x[i]*x[n]+y[i]*y[n]+w[i]*w[n],-1,1))*dA(z[i])
        if sep<2.0: iso2[j]=False
        if sep<1.0: iso1[j]=False
print("1-Mpc veto isolated:",int(iso1.sum()),"  2-Mpc veto:",int(iso2.sum()))
print("1-Mpc isolated by z: <0.1",int((iso1&(z[L]<0.1)).sum()),"0.1-0.2",int((iso1&(z[L]>=0.1)&(z[L]<0.2)).sum()),">=0.2",int((iso1&(z[L]>=0.2)).sum()))
