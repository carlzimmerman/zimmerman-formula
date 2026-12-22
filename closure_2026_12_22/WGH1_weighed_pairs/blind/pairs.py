import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid
R='REPO/_external_data/'
c=299792.458
zg=np.linspace(0,3,30001);Dg=c/70*cumulative_trapezoid(1/np.sqrt(.3*(1+zg)**3+.7),zg,initial=0)
Dc=lambda z:np.interp(z,zg,Dg)
def vec(ra,de):
    a,d=np.radians(ra),np.radians(de);return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def lone_pairs(X,Da,z,ap,lm,meas,vmax=1000.):
    pass
if __name__=='__main__':
    t=fits.open(R+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits')[1].data
    ra,de,z,mr,fl,q=[np.array(t[k]).astype(float) for k in ['RA','DEC','Z','APP_MAG_R','Z_ASSIGNED_FLAG','QUIESCENT']]
    lm=np.load(R+'mss1_blind/lm_cor.npy');d=lm-np.array(t['LOGMSTAR'])
    print('changed share',(d!=0).mean(),'by flag',[(f,(d[fl==f]!=0).mean().round(3),np.median(d[(fl==f)&(d!=0)]) if (d[fl==f]!=0).any() else 0) for f in (-1,0)])
    meas=(fl==0)|(fl==-1);print('measured share',meas.mean())
    ok=meas&(z>.012)&(z<.32)
    i=np.where(ok)[0];X=vec(ra[i],de[i]);Da=Dc(z[i])/(1+z[i])
    I=np.where((z[i]>.02)&(z[i]<.30)&(lm[i]>=10.6)&(lm[i]<=11.4))[0]
    T=cKDTree(X);TI=cKDTree(X[I]);U=np.where(~meas)[0];TU=cKDTree(vec(ra[U],de[U]))
    # candidate pairs in z slices
    out=[]
    zi=z[i];lmi=lm[i]
    nb=TI.query_ball_point(X[I],.5/Da[I]*1.02,workers=4)
    a=np.repeat(np.arange(len(I)),[len(n) for n in nb]);b=np.concatenate([np.array(n,int) for n in nb])
    k=a<b;a,b=I[a[k]],I[b[k]]
    zm=(zi[a]+zi[b])/2;dv=c*(zi[a]-zi[b])/(1+zm)
    D=Dc(zm)/(1+zm);th=2*np.arcsin(np.linalg.norm(X[a]-X[b],axis=1)/2);Rp=th*D*1e3
    k=(abs(dv)<1000)&(abs(lmi[a]-lmi[b])<=.5)&(Rp>50)&(Rp<500);a,b,zm,dv,D,Rp=[v[k] for v in (a,b,zm,dv,D,Rp)]
    print('candidates',len(a))
    good=np.ones(len(a),bool)
    mlo=np.minimum(lmi[a],lmi[b])-.4;mf=np.maximum(mr[i][a],mr[i][b])
    for m in (a,b):
        nb=T.query_ball_point(X[m],1./D,workers=4)
        r=np.repeat(np.arange(len(m)),[len(n) for n in nb]);n=np.concatenate([np.array(x,int) for x in nb])
        bad=(n!=a[r])&(n!=b[r])&(lmi[n]>mlo[r])&(abs(c*(zi[n]-zi[m][r])/(1+zi[m][r]))<1500)
        good[r[bad]]=0
        nb=TU.query_ball_point(X[m],.3/D,workers=4)
        r=np.repeat(np.arange(len(m)),[len(n) for n in nb]);n=np.concatenate([np.array(x,int) for x in nb]).astype(int)
        good[r[mr[U[n]]<=mf[r]]]=0
    a,b,zm,dv,D,Rp=[v[good] for v in (a,b,zm,dv,D,Rp)]
    A,B=i[a],i[b]
    s=np.load(R+'fsk1/sky.npz');M=s['FRESH']|s['OLD']
    def ins(ra,de,M=M):
        x=np.floor((ra-120)*10).astype(int);y=np.floor((de+7)*10).astype(int);g=(x>=0)&(x<1250)&(y>=0)&(y<140);o=np.zeros(len(ra),bool);o[g]=M[x[g],y[g]];return o
    sa,sb=ins(ra[A],de[A]),ins(ra[B],de[B])
    from astropy.coordinates import SkyCoord
    for n,k in (('all sky',np.ones(len(A),bool)),('both in',sa&sb),('either',sa|sb)):
        print(n,[int((k&(zm>lo)&(zm<hi)).sum()) for lo,hi in ((.02,.13),(.13,.2),(.2,.3))])
    k=sa&sb;A,B=A[k],B[k]
    np.savez('pairs.npz',raA=ra[A],deA=de[A],raB=ra[B],deB=de[B],zA=z[A],zB=z[B],z=zm[k],dv=dv[k],R=Rp[k],lA=lm[A],lB=lm[B],qA=q[A],qB=q[B],fresh=ins(ra[A],de[A],s['FRESH']))
    # controls: massive galaxies on lensing sky; and DESI near mass counts
    k=ins(ra,de)&meas&(lm>11.3)&(z>.05)&(z<.3);np.savez('ctrl.npz',ra=ra[k],de=de[k],z=z[k],lm=lm[k]);print('controls',k.sum())
    k=meas&(z>.02)&(z<.13);np.save('desi_near_lm.npy',np.c_[lm[k],z[k],mr[k],q[k]])
