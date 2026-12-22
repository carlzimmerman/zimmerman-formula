"""Blind check: lens tables, own central and company rules, randoms inside the shear footprint, sky patches."""
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from common import *
rng=np.random.default_rng(730421)
D='_external_data/'
B=fits.getdata(D+'lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample.fits',1)
L=fits.getdata(D+'lam1_kids_bright_2026_11_03/KiDS_DR4_brightsample_LePhare.fits',1)
f=lambda x:np.asarray(x,dtype=float)
ra,dec,z,r,un=wrap(f(B['RAJ2000'])),f(B['DECJ2000']),f(B['zphot_ANNz2']),f(B['MAG_AUTO_CALIB']),np.asarray(B['masked'])==0
Mu,Mr,med,mb=f(L['MAG_ABS_u']),f(L['MAG_ABS_r']),f(L['MASS_MED']),f(L['MASS_BEST']); idx=np.arange(len(ra))
good=(Mr>-30)&(Mr<-5)
med=np.where(med>0,med+.15,np.nan); mbest=np.where(mb>0,mb+.15,np.nan)
m_any=np.where(np.isfinite(med),med,mbest)
sel=un&good&(z>.1)&(z<.5)&(m_any>=10.45)
i=idx[sel]; print('wide candidates',len(i),'with MASS_MED',np.isfinite(med[i]).sum())
out={}
for tag,nb in(('un',un&good),('all',good)):
    out['best_'+tag],out['cnt_'+tag]=neigh(ra[i],dec[i],z[i],Mr[i],i,ra[nb],dec[nb],z[nb],Mr[nb],idx[nb],0.04)
W=dict(id=i,ra=ra[i],dec=dec[i],z=z[i],r=r[i],Mr=Mr[i],ur=(Mu-Mr)[i],med=med[i],mbest=mbest[i],m=m_any[i],best=out['best_un'],cnt=out['cnt_un'],best_all=out['best_all'],cnt_all=out['cnt_all'])
W['south']=W['dec']<-15; W['central']=W['best']>0; W['alone']=W['best']>1.3072      # nobody above 0.3 of its light
print('central',W['central'].mean(),'central if masked neighbours count',(W['best_all']>0).mean())
# ---- DESI
Gc=fits.getdata(D+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',1)
b=(Gc['RA']>120)&(Gc['RA']<246)&(Gc['DEC']>-7)&(Gc['DEC']<7); Gc=Gc[b]
gr,gd,gz,gL,gm,gf,ga=f(Gc['RA']),f(Gc['DEC']),f(Gc['Z']),f(Gc['L_GAL']),f(Gc['LOGMSTAR']),np.asarray(Gc['Z_ASSIGNED_FLAG']),f(Gc['APP_MAG_R'])
gM=-2.5*np.log10(gL); gi=np.arange(len(gr))
xyz=lambda a,d:np.c_[np.cos(np.deg2rad(d))*np.cos(np.deg2rad(a)),np.cos(np.deg2rad(d))*np.sin(np.deg2rad(a)),np.sin(np.deg2rad(d))]
u=idx[un]; t=cKDTree(xyz(ra[u],dec[u])); ds,j=t.query(xyz(gr,gd),distance_upper_bound=np.deg2rad(1/3600.))
ok=np.isfinite(ds)&(gf==0)&(gz>.05)&(gz<.45); k=gi[ok]; mt=u[j[ok]]
print('DESI matched measured',ok.sum(),'median sep arcsec',np.rad2deg(np.median(ds[ok]))*3600, 'dup',len(mt)-len(np.unique(mt)))
out={}
for tag,nb in(('all',np.ones(len(gi),bool)),('meas',gf==0)):
    out['b_'+tag],_=neigh(gr[k],gd[k],gz[k],gM[k],k,gr[nb],gd[nb],gz[nb],gM[nb],gi[nb],1000/CL)
S=dict(id=mt,did=k,ra=gr[k],dec=gd[k],z=gz[k],r=ga[k],Mr=gM[k],ur=(Mu-Mr)[mt],med=med[mt],mbest=mbest[mt],md=gm[k],zp=z[mt],best=out['b_all'],best_all=out['b_meas'])
S['south']=S['dec']<-15; S['central']=S['best']>0; S['alone']=S['best']>1.3072
# photometric company flag for the same galaxies, for the purity test
nb=un&good; S['pbest'],_=neigh(ra[mt],dec[mt],z[mt],Mr[mt],mt,ra[nb],dec[nb],z[nb],Mr[nb],idx[nb],0.04)
print('DESI central',S['central'].mean(),'flag-0 neighbours only',(S['best_all']>0).mean())
d=S['zp']-S['z']; q=(S['med']>11.1); print('zphot scatter/(1+z) heavy',np.percentile((d/(1+S['z']))[q],[16,50,84]))
for a,c in zip([10.6,10.9,11.1,11.3,11.5],[10.9,11.1,11.3,11.5,11.7]):
    q=(S['med']>=a)&(S['med']<c); print('KiDS mass %.1f-%.1f n %d  DESI-KiDS median %.3f'%(a,c,q.sum(),np.median((S['md']-S['med'])[q])))
# ---- randoms : uniform on occupied 0.02 deg cells of the source map
for reg in('north','south'):
    a=np.load(f'_external_data/gap1/src_{reg}.npy',mmap_mode='r'); x=wrap(np.asarray(a[0])); y=np.asarray(a[1])
    h=0.02; x0,y0=x.min(),y.min(); nx=int((x.max()-x0)/h*1)+1; ny=int((y.max()-y0)/h)+1
    c=np.bincount(((y-y0)/h).astype(int)*nx+((x-x0)/h).astype(int),minlength=nx*ny).reshape(ny,nx)
    occ=np.flatnonzero(c.ravel()>0); cd=np.cos(np.deg2rad(y0+(occ//nx+.5)*h)); p=cd/cd.sum()
    print(reg,'area deg2',cd.sum()*h*h,'sources per arcmin2',len(x)/(cd.sum()*h*h*3600))
    for nm,T,mk in(('W',W,'m'),('S',S,'med')):
        s=(T['south']==(reg=='south'))&T['central']; ii=np.flatnonzero(s)
        if len(ii)==0: continue
        m=T[mk][ii] if nm=='W' else np.fmax(np.nan_to_num(T['med'][ii]),T['md'][ii])
        n=np.where(m<11.1,5,np.where(m<11.3,12,40))
        own=np.repeat(ii,n); cc=occ[rng.choice(len(occ),len(own),p=p)]
        np.savez(TMP+f'rand_{nm}_{reg}.npz',own=own,ra=x0+(cc%nx+rng.random(len(own)))*h,dec=y0+(cc//nx+rng.random(len(own)))*h)
        print(nm,reg,'lenses',len(ii),'randoms',len(own))
# ---- 40 patches: split by RA into 10 equal-count strips (quantiles of random points), each into 2 by Dec, per hemisphere
pat={}
for reg in('north','south'):
    q=np.load(TMP+f'rand_W_{reg}.npz'); e=np.quantile(q['ra'],np.arange(1,10)/10); st=np.searchsorted(e,q['ra'])
    md=np.array([np.median(q['dec'][st==k]) for k in range(10)]); pat[reg+'_e']=e; pat[reg+'_m']=md
np.savez(TMP+'patches.npz',**pat)
np.savez(TMP+'W.npz',**W); np.savez(TMP+'S.npz',**S)
# full neighbour tables kept for the company test on random points
np.savez(TMP+'nb.npz',ra=ra[nb],dec=dec[nb],z=z[nb],Mr=Mr[nb])
