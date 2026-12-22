import numpy as np
from scipy.spatial import cKDTree
from astropy.cosmology import FlatLambdaCDM
C=299792.458
def desi_pairs(zmax=0.13,third=0.4,vcut=1000.,both=False):
    d=np.load('desi.npz'); z=d['Z'].astype(float);lm=d['LOGMSTAR'].astype(float);fl=d['Z_ASSIGNED_FLAG']
    ra=np.radians(d['RA'].astype(float));de=np.radians(d['DEC'].astype(float));mag=d['APP_MAG_R'].astype(float);q=d['QUIESCENT']
    X=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
    meas=(fl==0)|(fl==-1)
    zg=np.linspace(1e-3,.2,3000);DA=FlatLambdaCDM(70,.3).angular_diameter_distance(zg).value
    da=lambda x:np.interp(x,zg,DA)
    # clean-up of exact duplicates on sky (<1")
    M=np.where(meas&(z>.01)&(z<.145)&(lm>9.9))[0]
    p=np.where(meas&(z>.02)&(z<zmax)&(lm>=10.6)&(lm<=11.4)&((fl==0)|(not both)))[0]
    t=cKDTree(X[p]);
    # neighbours to 0.5 Mpc at each z: do bins in z
    pr=[]
    rad=0.5/da(z[p])*1.02
    nb=t.query_ball_point(X[p],2*np.sin(rad/2),return_sorted=False)
    for i,n in enumerate(nb):
        for j in n:
            if j>i: pr.append((p[i],p[j]))
        if False: pass
    pr=np.array(pr); 
    # radius depends on i only; also pairs with j<i whose own radius reaches: symmetrise
    e=[(p[j],p[i]) for i,n in enumerate(nb) for j in n if j<i]
    pr=np.unique(np.sort(np.concatenate([pr,np.array(e)]),1),axis=0)
    a,b=pr.T; zm=(z[a]+z[b])/2; th=2*np.arcsin(np.linalg.norm(X[a]-X[b],axis=1)/2)
    R=th*da(zm)*1e3; dv=C*(z[a]-z[b])/(1+zm)
    k=(R>=50)&(R<500)&(abs(dv)<vcut)&(abs(lm[a]-lm[b])<=.5); a,b,zm,R,dv=a[k],b[k],zm[k],R[k],dv[k]
    n0=len(a); lo=np.minimum(lm[a],lm[b])-third; faint=np.maximum(mag[a],mag[b])
    tm=cKDTree(X[M]); U=np.where(~meas)[0]; tu=cKDTree(X[U]); ok=np.ones(n0,bool); okm=ok.copy()
    for s in (a,b):
        r1=2*np.sin(1/da(zm)/2); r3=2*np.sin(.3/da(zm)/2)
        nb=tm.query_ball_point(X[s],r1); nu=tu.query_ball_point(X[s],r3)
        for i in range(n0):
            n=M[nb[i]]; n=n[(n!=a[i])&(n!=b[i])]
            if np.any((lm[n]>lo[i])&(abs(z[n]-z[s[i]])*C/(1+zm[i])<1500)): ok[i]=okm[i]=False
            u=U[nu[i]]
            if np.any(mag[u]<=faint[i]): ok[i]=False
    print('desi pairs before lone',n0,'after third-galaxy',okm.sum(),'after unmeasured',ok.sum())
    a,b=a[ok],b[ok]
    return dict(R=R[ok],dv=dv[ok],mt=np.log10(10**lm[a]+10**lm[b]),l1=lm[a],l2=lm[b],z=zm[ok],q1=q[a],q2=q[b],a=a,b=b,ra=d['RA'][a],dec=d['DEC'][a])
if __name__=='__main__':
    V={'main':{},'z10':dict(zmax=.10),'t06':dict(third=.6),'v1500':dict(vcut=1500.),'both':dict(both=True)}
    for n,k in V.items():
        o=desi_pairs(**k); np.savez('dp_%s.npz'%n,**o); print(n,len(o['R']),np.histogram(o['R'],[50,100,200,350,500])[0],'median z',np.median(o['z']))
