"""LHL2 review: the unmeasured share again, by what the catalogue itself lists (mass and redshift), flag by flag. Same rule for measured and unmeasured: listed log star mass at most 0.5 below the centre's and not above it, listed redshift within 2,000 km/s."""
import numpy as np, rv_desi as D
from scipy.spatial import cKDTree
T=dict(np.load(D.O+'desi_old.npz')); h=np.unique(T['h'][T['cl']<3]); tr=cKDTree(D.U); nb=tr.query_ball_point(D.U[h],.8/D.DA[h]); m=np.array([len(x) for x in nb]); I=h[np.repeat(np.arange(len(h)),m)]; J=np.concatenate([np.array(x,int) for x in nb]); r=np.sqrt(((D.U[J]-D.U[I])**2).sum(1))*D.DA[I]*1e3
for lab,q in (('with listed mass and redshift',(D.OLD[J]>=D.OLD[I]-.5)&(D.OLD[J]>=10.6)&(D.OLD[J]<D.OLD[I])&(abs(D.C*(D.z[J]-D.z[I])/(1+D.z[I]))<2000)&(I!=J)),('every catalogue galaxy on the sky',I!=J)):
    for a,b in ((50,100),(100,200),(200,350),(400,800)):
        k=q&(r>=a)&(r<b); f=D.fl[J[k]]; print(lab,a,b,'n',k.sum(),'unmeasured',round(((f>0)|(f<-1)).mean(),3),'flag>0',round((f>0).mean(),3),'flag -3',round((f==-3).mean(),3),'SDSS',round((f==-1).mean(),3))
u=(D.fl==-3); print('flag -3: listed mass quantiles',np.nanpercentile(D.OLD[u],[5,50,95]),'z',np.percentile(D.z[u],[5,50,95]))
