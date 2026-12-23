"""LHL2 review: DESI's crowds by own code, with the star masses as published and on one scale (MSS2's columns). Saves companion tables."""
import os,sys,numpy as np
from scipy.spatial import cKDTree
R=os.path.abspath(__file__).split('/closure_')[0]; X=R+'/_external_data/'; O=X+'lhl2_review/'
c=np.load(O+'cat.npz'); C=299792.458
ra,de,z,fl=np.radians(c['RA']),np.radians(c['DEC']),c['Z'],c['Z_ASSIGNED_FLAG']; U=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
g=np.linspace(0,1,20001);E=np.sqrt(.3*(1+g)**3+.7);DA=np.interp(z,g,np.r_[0,np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(g))])*C/70/(1+z)
OLD=c['LOGMSTAR']; NEW=np.load(X+'mss2/columns.npz')['LOGMSTAR']; RE=np.array([50,100,200,350,400,800.])
def table(lm,use,lo=10.6,zr=(.02,.20)):
    k=np.flatnonzero(use&(lm>=lo)&(z>zr[0]-.01)&(z<zr[1]+.01)); u,zz,l,da=U[k],z[k],lm[k],DA[k]; T=cKDTree(u); nb=T.query_ball_point(u,1/da); n=np.array([len(x) for x in nb]); I=np.repeat(np.arange(len(k)),n); J=np.concatenate([np.array(x,int) for x in nb])
    dv=C*(zz[J]-zz[I])/(1+zz[I]); q=(I!=J)&(np.abs(dv)<2000); I,J,dv=I[q],J[q],dv[q]; r=np.sqrt(((u[J]-u[I])**2).sum(1))*da[I]*1e3; m=len(k); cl=np.abs(dv)<1500; hv=np.zeros(m,bool); hv[I[cl&(l[J]>=l[I])]]=True; N=np.bincount(I[cl],minlength=m)
    q=~hv[I]&(N[I]>=2)&(l[I]<12)&(l[J]>=l[I]-.5)&(r>=50)&(r<800)&~((r>=350)&(r<400))&(zz[I]>zr[0])&(zz[I]<zr[1]); I,J,r,dv=I[q],J[q],r[q],dv[q]
    return dict(h=k[I],j=k[J],r=r,dv=dv,N=N[I],z=zz[I],zj=zz[J],lh=l[I],lj=l[J],fh=fl[k[I]],fj=fl[k[J]],ring=np.array([0,1,2,-1,3])[np.searchsorted(RE,r,'right')-1],cl=np.searchsorted([2,3,5,9],N[I],'right')-1,u=u[I])
if __name__=='__main__':
    me=(fl==0)|(fl==-1)
    for nm,a in dict(old=(OLD,me),new=(NEW,me),own=(OLD,fl==0),ownnew=(NEW,fl==0),old107=(OLD,me,10.7),new107=(NEW,me,10.7)).items():
        T=table(*a); np.savez(O+'desi_'+nm+'.npz',**T); v=T['cl']<3; print(nm,'companions',v.sum(),'crowds',len(np.unique(T['h'][v])),[[int(((T['ring']==i)&(T['cl']==j)).sum()) for j in range(4)] for i in range(4)],'flag -1 share of hosts/companions near',round((T['fh'][v&(T['z']<.12)]==-1).mean(),3),round((T['fj'][v&(T['z']<.12)]==-1).mean(),3),'far',round((T['fh'][v&(T['z']>=.12)]==-1).mean(),3),round((T['fj'][v&(T['z']>=.12)]==-1).mean(),3),flush=True)
