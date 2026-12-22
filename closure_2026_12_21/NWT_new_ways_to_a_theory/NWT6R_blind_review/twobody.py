"""Attack (c): the exact two-body pull of the QUMOND part, with the external field on, by 3-D quadrature centred on each star in turn
(the angular integral is done first, so the phantom cusp at the star costs nothing). Units G Mtot = 1, a0 = 1.
kappa(y, psi) = (two-body boost - 1)/(one-body boost - 1): multiplies the one-body extra pull."""
from blind_solver import *
import sys
def nodes(Nm,Np):
    m,w=leggauss(Nm); p=(np.arange(Np)+.5)*2*np.pi/Np; st=np.sqrt(1-m*m)
    return np.stack([np.outer(st,np.cos(p)),np.outer(st,np.sin(p)),np.outer(m,np.ones(Np))]).reshape(3,-1),np.outer(w,np.ones(Np)/Np).ravel()/2
D,WT=nodes(64,24)
def nm1(nu,y):
    if nu is nu_simple: q=1/y; return q/(.5+np.sqrt(.25+q))
    t=np.sqrt(np.minimum(y,1e5)); return np.exp(-t)/(-np.expm1(-t))
def pull(nu,m1,m2,r0,n,psi,Nr=500):
    """extra acceleration of star 1 (at the origin) towards star 2 (at +z r0); m2=0 gives a test of self force"""
    r=np.geomspace(1e-3*r0,3e3*max(r0,1),Nr); e=n*np.array([np.sin(psi),0,np.cos(psi)]); tot=np.zeros(Nr)
    for i,x in enumerate(r):
        X=x*D; Y=X-np.array([[0],[0],[r0]]); a=m1*D/x**2+m2*Y/(np.sum(Y*Y,0)**1.5)-e[:,None]
        W=nm1(nu,np.sqrt(np.sum(a*a,0)))*a; tot[i]=(W[2]-3*np.sum(W*D,0)*D[2])@WT
    return -np.trapz(tot,np.log(r))
def boost2(nu,q,y,n,psi):
    M1,M2=1/(1+q),q/(1+q); r0=y**-.5
    return 1+(pull(nu,M1,M2,r0,n,psi)+pull(nu,M2,M1,r0,n,np.pi-psi))/y
def boost1(nu,y,n,psi):
    """light test star: no cusp of its own, so the uniform local W adds its contact term W_z/3 (missing in the first run, which read 2/3)"""
    r0=y**-.5; e=n*np.array([np.sin(psi),0,np.cos(psi)]); a=np.array([0,0,-1/r0**2])-e; W=nm1(nu,np.sqrt(a@a))*a
    return 1+(pull(nu,0.,1.,r0,n,psi)-W[2]/3-(nm1(nu,n)*e[2]/3 if n else 0.))/y
if __name__=="__main__":
    Y=np.array([3.162,5.62,10.,17.8,31.6])
    print("isolated, one body: extra/(nu-1) form B y=1, 10:",[round((boost1(nu_simple,y,0,0)-1)/nm1(nu_simple,y),4) for y in (1.,10.)])
    v=(boost2(nu_simple,1.,1e-5,0,0)*1e-5)/1e-5**.5; print("deep limit equal masses, g/sqrt(y): %.4f (exact virial value %.4f + small correction)"%(v,2/3*(1-2*.5**1.5)/.25))
    for nm,nu in (("Route A",nu_exp),("form B",nu_simple)):
        print(nm,"isolated f = 1/kappa, median of q 0.3 0.5 0.7 1:",[round(float(np.median([nm1(nu,y)/(boost2(nu,q,y,0,0)-1) for q in (.3,.5,.7,1.)])),3) for y in Y],"(record, Route A: 1.60 1.68 1.74 1.69 1.41)",flush=True)
    YY=np.array([.03,.1,.3,1.,2.,3.162,5.62,10.,20.,60.,300.]); PS=np.arccos(leggauss(6)[0])
    out={}
    for ft,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
        for g in (1.778,2.32):
            for nm,nu in (("formB",nu_simple),("routeA",nu_exp)):
                n=newt(g*1e-10/a0,nu)
                K=np.array([[ (boost2(nu,.65,y,n,p),boost1(nu,y,n,p)) for p in PS] for y in YY]); out["%s_%s_%s"%(ft,g,nm)]=K
                w=leggauss(6)[1]/2; print(ft,g,nm,"kappa (angle mean) at y",dict(zip(YY.tolist(),np.round(((K[:,:,0]-1)@w)/((K[:,:,1]-1)@w),3).tolist())),flush=True)
    np.savez("twobody.npz",YY=YY,PS=PS,**out)
