"""LHL2 review: who is missing near the middle? For DESI's crowds (masses as published): catalogue galaxies without a measured redshift by ring; the excess over background; separations in arcsec; fibre size 62 arcsec; near and far."""
import os,numpy as np
from scipy.spatial import cKDTree
import rv_desi as D
T=dict(np.load(D.O+'desi_old.npz')); fl,z,U,DA,lm,ap=D.fl,D.z,D.U,D.DA,D.OLD,D.c['APP_MAG_R']; me=(fl==0)|(fl==-1)
RE=[(50,100),(100,200),(200,350),(400,800)]
for nm,zr in (('all',(.02,.2)),('near',(.02,.12)),('far',(.12,.2))):
    k=(T['cl']<3)&(T['z']>zr[0])&(T['z']<zr[1]); h=np.unique(T['h'][k]); th=T['r'][k]/1e3/DA[T['h'][k]]*206265; n=np.array([(T['ring'][k]==i).sum() for i in range(4)])
    print(nm,'crowds',len(h),'measured companions',n,'over outer',(n[:3]/n[3]).round(3),'share closer than 62 arcsec',[round((th[T['ring'][k]==i]<62).mean(),3) for i in range(4)])
    un=np.flatnonzero(~me); 
    for lab,s in (('unmeasured',un),('measured',np.flatnonzero(me))):
        tr=cKDTree(U[s]); nb=tr.query_ball_point(U[h],.8/DA[h]); m=np.array([len(x) for x in nb]); I=np.repeat(np.arange(len(h)),m); J=s[np.concatenate([np.array(x,int) for x in nb])]; r=np.sqrt(((U[J]-U[h[I]])**2).sum(1))*DA[h[I]]*1e3
        # brightness that puts it within .5 dex of the centre at the centre's distance: r mag no more than 1.4 fainter (half a dex and 0.15 for colour), not brighter
        q=(ap[J]<ap[h[I]]+1.4)&(ap[J]>ap[h[I]]); c=np.array([(q&(r>=a)&(r<b)).sum() for a,b in RE]); ar=np.array([b*b-a*a for a,b in RE])
        ab=(np.abs(D.C*(z[J]-z[h[I]])/(1+z[h[I]]))<2000); c2=np.array([(q&ab&(r>=a)&(r<b)).sum() for a,b in RE]); print('  ',lab,'bright enough',c,'per area, outer=1',(c/ar/(c[3]/ar[3])).round(2),'; at the centre\'s redshift by the listed z',c2)
        if lab=='unmeasured': cu=c
        else: print('   share unmeasured by ring',(cu/(cu+c)).round(3),' mended numbers over outer',((n/(1-cu/(cu+c)))[:3]/(n/(1-cu/(cu+c)))[3]).round(3))
