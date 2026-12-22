# sky pair lists. Own code, written from the text of the criteria only.
import numpy as np, sys, time
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.integrate import quad
F='bgs-groups-dr1-v1.0.fits'   # the repaired copy ML of wfi2_a5_build.py; path removed for the repository
C=299792.458; H0=70.; OM=0.3
zg=np.linspace(0,0.6,6001); E=1/np.sqrt(OM*(1+zg)**3+1-OM)
chi=np.concatenate([[0],np.cumsum((E[1:]+E[:-1])/2)*(zg[1]-zg[0])])*C/H0
def DC(z): return np.interp(z,zg,chi)
SAMP=dict(near=(0.02,0.09,9.5),far=(0.09,0.15,10.0),deep=(0.15,0.20,10.3))
if __name__=='__main__':
    t=time.time()
    d=fits.open(F,memmap=True)[1].data
    ra=np.asarray(d['RA'],float); de=np.asarray(d['DEC'],float); z=np.asarray(d['Z'],float)
    lm=np.asarray(d['LOGMSTAR'],float); q=np.asarray(d['QUIESCENT']).astype(bool)
    fl=np.asarray(d['Z_ASSIGNED_FLAG']).astype(int); mag=np.asarray(d['APP_MAG_R'],float)
    meas=(fl==0)|(fl==-1)
    a=np.radians(ra); b=np.radians(de)
    X=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]
    T=cKDTree(X)
    # crowding = number of OTHER targets within 100 arcsec
    r100=2*np.sin(np.radians(100/3600)/2)
    crowd=T.query_ball_point(X,r100,return_length=True)-1
    print('crowd mean',crowd.mean(),time.time()-t,flush=True)
    # share of neighbours with a redshift by separation and the neighbour's own crowding
    rng=np.random.default_rng(1)
    cen=rng.choice(len(X),400000,replace=False)
    se=np.array([0,5,10,20,30,40,50,60,75,90,110,140,180,240,320,400.])
    ce=np.array([0,1,2,3,4,5,6,8,11,1000])
    num=np.zeros((len(se)-1,len(ce)-1)); den=num.copy(); num2=num.copy(); den2=num.copy(); num3=num.copy(); den3=num.copy()
    rm=2*np.sin(np.radians(se[-1]/3600)/2)
    for i in range(0,len(cen),20000):
        c=cen[i:i+20000]; L=T.query_ball_point(X[c],rm)
        n=np.array([len(x) for x in L]); I=np.repeat(c,n); J=np.concatenate(L).astype(int)
        k=I!=J; I=I[k]; J=J[k]
        s=np.degrees(2*np.arcsin(np.linalg.norm(X[I]-X[J],axis=1)/2))*3600
        ks=np.digitize(s,se)-1; ks=np.minimum(ks,len(se)-2)
        kc=np.digitize(crowd[J],ce)-1; kh=np.digitize(crowd[I],ce)-1
        np.add.at(den,(ks,kc),1); np.add.at(num,(ks,kc),meas[J])
        m=meas[I]; np.add.at(den3,(ks[m],kc[m]),1); np.add.at(num3,(ks[m],kc[m]),meas[J][m])
        np.add.at(den2,(ks,kh),1); np.add.at(num2,(ks,kh),meas[J])
    np.set_printoptions(precision=3,suppress=True,linewidth=160)
    c1=num/np.maximum(den,1); c2=num2/np.maximum(den2,1); c3=num3/np.maximum(den3,1); tot3=(num3.sum(1)/den3.sum(1))[:,None]; c3=np.where(den3>200,c3,tot3)
    tot=(num.sum(1)/den.sum(1))[:,None]
    c1=np.where(den>200,c1,tot); c2=np.where(den2>200,c2,tot)
    print('share by sep (rows) and crowding of neighbour'); print(np.c_[se[:-1],c1])
    print('same, crowding of centre'); print(np.c_[se[:-1],c2])
    print('same, neighbour crowding, centre measured'); print(np.c_[se[:-1],c3])
    out={}
    for name,(z1,z2,cut) in SAMP.items():
        h=np.where(meas&(z>=z1)&(z<z2)&(lm>=10.25)&(lm<12.0))[0]
        DA=DC(z[h])/(1+z[h])*1000 # kpc
        ang=1000/DA; rad=2*np.sin(ang/2)
        g=np.where(meas&(z>z1-0.007)&(z<z2+0.007)&(lm>=min(cut,10.0)))[0]
        Tg=cKDTree(X[g]); un=np.where(~meas)[0]; Tu=cKDTree(X[un])
        dmax=np.full(len(h),-9.0); bad=np.zeros(len(h),bool); P=[]
        for i in range(0,len(h),5000):
            hh=h[i:i+5000]; L=Tg.query_ball_point(X[hh],rad[i:i+5000]); n=np.array([len(x) for x in L])
            I=np.repeat(np.arange(i,i+len(hh)),n); J=g[np.concatenate(L).astype(int)]
            k=h[I]!=J; I=I[k]; J=J[k]
            dv=C*(z[J]-z[h[I]])/(1+z[h[I]])
            k=np.abs(dv)<1500; I=I[k]; J=J[k]; dv=dv[k]
            th=2*np.arcsin(np.linalg.norm(X[h[I]]-X[J],axis=1)/2); R=th*DA[I]
            np.maximum.at(dmax,I,lm[J]-lm[h[I]])
            k=lm[J]>=cut
            P.append(np.c_[I[k],J[k],R[k],dv[k],np.degrees(th[k])*3600])
            r3=2*np.sin(300/DA[i:i+5000]/2)
            L=Tu.query_ball_point(X[hh],r3); n=np.array([len(x) for x in L])
            I=np.repeat(np.arange(i,i+len(hh)),n); J=un[np.concatenate(L).astype(int)]
            np.logical_or.at(bad,I,mag[J]<mag[h[I]])
        P=np.concatenate(P); I=P[:,0].astype(int); J=P[:,1].astype(int)
        ks=np.minimum(np.digitize(P[:,4],se)-1,len(se)-2)
        w1=0.804/c1[ks,np.digitize(crowd[J],ce)-1]; w3=0.804/c3[ks,np.digitize(crowd[J],ce)-1]; w2=0.804/c2[ks,np.digitize(crowd[h[I]],ce)-1]
        out.update({name+'_'+k:v for k,v in dict(hi=h,z=z[h],lm=lm[h],q=q[h],mag=mag[h],ra=ra[h],de=de[h],dmax=dmax,bad=bad,
              I=I,J=J,R=P[:,2],dv=P[:,3],w1=w1,w2=w2,w3=w3,plm=lm[J],pq=q[J]).items()})
        iso=(dmax<=-0.15)&~bad
        for blue in (1,0):
            s=iso&(q[h]!=bool(blue))
            print(name,'blue' if blue else 'red','isolated hosts',[int((s&(lm[h]>=x)&(lm[h]<y)).sum()) for x,y in ((10.6,10.9),(10.9,11.2),(11.2,11.7))],flush=True)
    np.savez('sky_pairs.npz',**out)
    np.savez('sky_all.npz',z=z,lm=lm,q=q,meas=meas,mag=mag)
    print('time',time.time()-t)
