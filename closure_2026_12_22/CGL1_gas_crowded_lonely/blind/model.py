from lib import *
from scipy.stats import ncx2
G_=6.6743e-11; MS=1.98847e30; KP=3.0856775814913673e19; SIG=6.6524587e-29; MC2=8.1871058e-14
RC,BETA=10.,0.37; COMP={'CROWDED':0.89,'LONELY':0.}
def profile(f,Ms,Rg,a0,comp,n=6000):
    """r[kpc], P[Pa], with gas f*Ms inside 250 kpc, cut at Rg"""
    r=np.concatenate([[0],np.geomspace(1e-2,max(Rg,250.),n)]); s=(1+(r/RC)**2)**(-1.5*BETA)
    cum=lambda y:np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(r))])
    I=cum(4*np.pi*r**2*s); k=f*Ms/np.interp(250.,r,I)          # Msun/kpc^3
    if Rg<r[-1]: raise ValueError
    Mb=Ms+k*I+comp*Ms*np.minimum(r/250.,1.)
    gN=np.zeros_like(r); gN[1:]=G_*Mb[1:]*MS/(r[1:]*KP)**2; gN[0]=gN[1]
    g=(gN+np.sqrt(gN**2+4*a0*gN))/2; rho=k*s*MS/KP**3
    dP=rho*g*KP; c=cum(dP); P=c[-1]-c
    vir=(cum(4*np.pi*r**2*P)[-1]*KP**3, cum(4*np.pi*r**2*rho*g*r*KP)[-1]/3*KP**3)
    return r,P,vir
def yprof(R,r,P):
    Rg=r[-1]; t=np.linspace(0,1,1500)**2; out=np.zeros(len(R))
    for i,b in enumerate(R):
        if b>=Rg: continue
        l=np.sqrt(Rg**2-b**2)*t; p=np.interp(np.sqrt(b*b+l*l),r,P); out[i]=np.sum((p[1:]+p[:-1])/2*np.diff(l))*2
    return .52*SIG/MC2*out*KP
SB=1.6/np.sqrt(8*np.log(2)); SP=0.5/np.sqrt(12)
RGRID=np.concatenate([[.05],np.geomspace(.2,1000,500)])
def ringresp(z,sig=np.hypot(SB,SP),R=RGRID):
    """matrix ring x R: mean y in ring = resp @ y(R)"""
    am=np.degrees(1/DA(z))*60; x=R*am; ed=KPC[:4]*am; W=np.array([ncx2.cdf((e/sig)**2,2,(x/sig)**2) for e in ed]); W=np.diff(np.vstack([0*x,W]),axis=0)
    A=np.pi*np.diff(np.r_[0,ed**2]); q=np.zeros(len(x)); q[1:]+=np.diff(x)/2; q[:-1]+=np.diff(x)/2; q[0]+=x[0]
    return W*(2*np.pi*x*q)/A[:,None]
ZC=np.arange(.1125,.5,.025); MC=np.arange(10.925,11.3,.05)
FG=np.array([.25,.5,1,1.5,2,3,4,5,6,7,8,10,12,15,20,30.])
def zmw(d,w):
    return np.histogram2d(d['z'],d['mid'],bins=[np.arange(.1,.5001,.025),np.arange(10.9,11.3001,.05)],weights=w)[0]/w.sum()
RESP=None
def table(H2,Rg,a0,comp):
    """ring averages for each f of FG, averaged over the group"""
    global RESP
    if RESP is None: RESP=np.array([ringresp(np.array([z]).item()) for z in ZC])
    out=np.zeros((len(FG),4)); wz=np.einsum('zm,zkr->mkr',H2,RESP)
    for a,f in enumerate(FG):
        for b,m in enumerate(MC):
            r,P,_=profile(f,10**m,Rg,a0,comp) if Rg>=250 else None
            out[a]+=wz[b]@yprof(RGRID,r,P)
    return out
def mod(T,f):
    a=np.abs(f); return np.sign(f)[...,None]*np.stack([np.interp(a,np.r_[0,FG],np.r_[0,T[:,k]]) for k in range(4)],-1)
def fit(y,C,T,const,h=1.0):
    f=np.linspace(-30,30,6001); Ci=np.linalg.inv(C)*h; r=y-mod(T,f); c2=np.einsum('ni,ij,nj->n',r,Ci,r)
    if const:
        o=np.ones(4); b=r@Ci@o; c2=c2-b**2/(o@Ci@o)
    k=c2.argmin(); ok=np.where(c2-c2[k]<=4)[0]
    cc=0. if not const else b[k]/(o@Ci@o)
    return f[k],f[ok[0]],f[ok[-1]],c2[k],cc,f,c2
