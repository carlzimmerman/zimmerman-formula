"""SYN23 blind repeat, shared parts. Units kpc, km/s, 1e10 Msun; time kpc/(km/s) = 977.79 Myr.
Bodies = stiff round ordinary ball (Gaussians) + halo from the adopted table. Settled starts: the energy distribution f(E)>=0 that best keeps the wanted density, by repeated correction (Lucy)."""
import os,sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
import ctypes as C, numpy as np
from scipy.special import erf
from scipy.optimize import nnls
HERE=os.path.dirname(os.path.abspath(__file__)); SCR=os.environ["RP_SCRATCH"]
G=6.674e-11*1.989e30/3.0857e19/1e6*1e10; TU=3.0857e19/1e3/3.15576e13; ACC=3.0857e19/1e6; A0=dict(can=9.3603e-11*ACC,alt=1.1312e-10*ACC)
X0=np.array([-1.046,-40.616,-27.537]); V0=np.array([-53.95,-228.51,217.55]); D0=np.linalg.norm(X0); VR0=V0@X0/D0; VT0=np.sqrt(V0@V0-VR0**2); SUN=np.array([-8.122,0,.0208])
L=C.CDLL(SCR+"/rp_tree.so"); d_=np.ctypeslib.ndpointer(float,flags="C"); D=C.c_double
L.gravity.argtypes=[C.c_int,d_,d_,C.c_int,d_,D,D,D,d_,d_]; L.gravity.restype=C.c_long; L.ball.argtypes=[d_,D,D,C.c_int,d_,C.c_int,d_,C.c_void_p,d_,d_]; L.direct.argtypes=[C.c_int,d_,d_,C.c_int,d_,D,D,d_]
TAB=np.load(HERE+"/rp_halo_tables.npz"); R=np.geomspace(.02,3000,1400); LR=np.log(R)
gin=lambda x:erf(x)-2/np.sqrt(np.pi)*x*np.exp(-x*x)
def mw_ball(f=1.,rc=None):
    """RFX1's census inside each radius, as Gaussians no narrower than 0.8 kpc (own fit)"""
    st=1. if rc is None else dict(can=7.08e10,alt=6.42e10)[rc]/5.4838e10; r=np.geomspace(1,60,60); disc=lambda m,h:m*(1-(1+r/h)*np.exp(-r/h)); M=(st*(disc(3.52e10,2.5)+disc(1.0484e10,3.02)+9.23e9*r*r/(r+.7)**2)+disc(1.1883e10,7.5))
    s=np.geomspace(.8,30,14); A=gin(r[:,None]/np.sqrt(2)/s); c,_=nnls(A/M[:,None],np.ones(60)); k=c>0; T=(st*5.4838e10+1.1883e10); return c[k]*T/c[k].sum()*f/1e10,s[k]
def cl_ball(m): return np.array([.6,.4])*m/1e10,np.array([1.,3.])
def m_ball(b,r): return (b[0]*gin(np.asarray(r)[...,None]/np.sqrt(2)/b[1])).sum(-1)
def m_halo(ft,nm,b,cut=None,R3only=False):
    """adopted halo inside r: the law with the ball's own spread inside R_3, the junction's layout outside; cut"""
    Mb=b[0].sum(); R3=float(TAB[f"{ft}_{nm}_R3"]); t=np.interp(R,TAB["r"],TAB[f"{ft}_{nm}"])/1e10; mb=m_ball(b,R); gN=G*mb/R**2; law=(gN/2+np.sqrt(gN**2/4+gN*A0[ft]))*R*R/G-mb; m=np.where(R<R3,law,t); 
    m=np.maximum.accumulate(m); c=R3 if R3only else cut; return np.minimum(m,np.interp(c,R,m)) if c else m
def hern(m,a,cut): x=m*R**2/(R+a)**2/1e10; return np.minimum(x,np.interp(cut,R,x))
def pot(Mtot): g=G*Mtot/R; y=g; c=np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(LR))]); return c-c[-1]-G*Mtot[-1]/R[-1]
class Settled:
    """isotropic f(E) in a given potential for a wanted mass inside r (or a density of test stars)"""
    def __init__(s,phi,mwant=None,rho=None,rmax=None,nit=300,beta=0.):
        s.phi=phi; s.beta=beta; dv=4*np.pi*R**3
        if rho is None: rho=np.gradient(mwant,LR)/dv
        rho=np.maximum(rho,0); s.rho=rho; k=(R>.1)&(rho>0); k&=R<(rmax or 1e9); i=np.flatnonzero(k); i=i[::4]; top=phi[i[-1]] if rmax else phi[-1]; s.top=top
        E=np.linspace(0,1,361)[1:]; j=np.interp(np.linspace(0,1,361),np.linspace(0,1,len(R[(R>.1)&(R<(rmax or R[-1]))])),phi[(R>.1)&(R<(rmax or R[-1]))]); e0,e1=j[:-1],j[1:]
        # f constant in each energy bin: density = 4 pi Int sqrt(2(E-phi)) f dE  (beta: weight r^-2b handled by the caller for b=0 only)
        P=phi[i][:,None]; F=lambda e:(2*np.maximum(e-P,0))**1.5/3; K=4*np.pi*(F(e1)-F(e0)); t=rho[i]; f=np.ones(len(e0)); f*=1.; w=np.ones(len(i))
        # scale columns so the correction starts from a fair guess
        f=np.interp((e0+e1)/2,phi[i],t/(np.maximum(top-phi[i],1e-9))**1.5); f=np.maximum(f,1e-30)
        N=(K/t[:,None]).sum(0); N[N==0]=1e300
        for _ in range(nit): q=K@f; f=f*((K/np.maximum(q,1e-300)[:,None]).sum(0)/N)
        s.f,s.e0,s.e1=f,e0,e1; q=K@f; s.i=i; s.real=q; P=phi[:,None]; s.rho_real=(4*np.pi*(F2:=((2*np.maximum(e1-P,0))**1.5-(2*np.maximum(e0-P,0))**1.5)/3))@f
        m=s.rho_real*dv; s.m=np.concatenate([[0],np.cumsum((m[1:]+m[:-1])/2*np.diff(LR))])
    def speeds(s,r,rng):
        """speed at each radius from v^2 f(E)"""
        ph=np.interp(np.log(r),LR,s.phi); out=np.empty(len(r)); u=rng.random(len(r)); o=np.argsort(r)
        for b in np.array_split(o,max(1,len(r)//4000)):
            p=ph[b][:,None]; c=np.cumsum(((2*np.maximum(s.e1-p,0))**1.5-(2*np.maximum(s.e0-p,0))**1.5)*s.f,1); t=u[b]*c[:,-1]; j=(c<t[:,None]).sum(1); a=np.arange(len(b)); lo=np.where(j>0,c[a,np.maximum(j-1,0)],0); x=(t-lo)/np.maximum(c[a,j]-lo,1e-300)
            v0=(2*np.maximum(s.e0[j]-ph[b],0))**1.5; v1=(2*np.maximum(s.e1[j]-ph[b],0))**1.5; out[b]=(v0+x*(v1-v0))**(1/3)
        return out
def iso(n,g): z=g.uniform(-1,1,n); a=g.uniform(0,2*np.pi,n); q=np.sqrt(1-z*z); return np.c_[q*np.cos(a),q*np.sin(a),z]
def make_halo(mb,mh,n,g,wexp=.6,w0=3.,w1=150.,mirror=True):
    """settled tracers: lighter ones inside (mass ~ r^wexp between w0 and w1). The potential is that of the halo actually reached."""
    m=mh.copy(); rc=R[np.searchsorted(mh,mh[-1]*(1-1e-9))]*1.01          # no tracer may have the energy to pass the cut
    for _ in range(4): S=Settled(pot(mb+m),mh,rmax=rc); m=S.m*1.
    w=np.clip(R,w0,w1)**wexp; dn=np.diff(S.m)/((w[1:]+w[:-1])/2); c=np.concatenate([[0],np.cumsum(dn)]); u=(np.arange(n)+g.random(n))/n*c[-1]; r=np.exp(np.interp(u,c,LR)); k=np.interp(np.log(r),LR,w); mi=k*S.m[-1]/k.sum()
    if mirror:                                                             # every tracer with its mirror twin (-x,-v): no net push by chance at the start
        r=r[::2]; g.shuffle(r); mi=np.clip(r,w0,w1)**wexp; mi*=S.m[-1]/mi.sum()/2; x=r[:,None]*iso(len(r),g); v=S.speeds(r,g)[:,None]*iso(len(r),g); return np.r_[x,-x],np.r_[v,-v],np.r_[mi,mi],S
    g.shuffle(r); mi=np.clip(r,w0,w1)**wexp; mi*=S.m[-1]/mi.sum(); return r[:,None]*iso(n,g),S.speeds(r,g)[:,None]*iso(n,g),mi,S
def make_stars(phi,n,g,beta=0.,lo=12.,hi=500.):
    """massless halo stars, density r^-4, even in ln r with weight 1/r, each with three mirror stars"""
    n//=4; r=lo*np.exp(g.uniform(size=n)*np.log(hi/lo)); e=iso(n,g)
    if beta==0: S=Settled(phi,rho=(R*R+4.)**-2,nit=400); V=S.speeds(r,g)[:,None]*iso(n,g)
    else:       # balance equation, Gaussian speeds, radial spread larger
        gr=np.gradient(phi,LR)/R; y=R**(2*beta-4)*gr*R; I=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(LR))[::-1])[::-1],[0]])/R**(2*beta-4); sr=np.sqrt(np.interp(r,R,I)); w=g.normal(size=(n,3)); rad=(w*e).sum(1)[:,None]*e; V=sr[:,None]*(rad+np.sqrt(1-beta)*(w-rad))
    X=r[:,None]*e; return np.concatenate([X,X,-X,-X]),np.concatenate([V,-V,V,-V]),np.tile(1/r,4)
class Ball:
    def __init__(s,mfun): s.l0=np.log(1e-6); s.dl=.01; l=s.l0+s.dl*np.arange(3400); r=np.exp(l/2); s.tab=np.log(np.maximum(G*mfun(r)/r**3,1e-300))
    def pull(s,c,x,m,a): q=np.zeros(3); L.ball(s.tab,s.l0,s.dl,len(s.tab),np.ascontiguousarray(c,float),len(x),x,None if m is None else m.ctypes.data,a,q); return q
def drift(x,v,w,lo=40.,hi=120.,kind="3d"):
    """disc against stars: whole velocity (rotation taken off) or line of sight (a mean in/out motion taken off) from the centre or the Sun"""
    r=np.linalg.norm(x,axis=1); k=(r>lo)&(r<hi); x,v,w,r=x[k],v[k],w[k],r[k]; n=x/r[:,None]; q=np.sqrt(w); I=np.eye(3)
    if kind=="s22":  # SYN22's own fit: travel + turning about the axis + in/out + over the pole (the terms Petersen and Penarrubia use)
        ph=np.stack([-n[:,1],n[:,0],0*r],1); A=np.concatenate([np.repeat(I[None],len(r),0),ph[:,:,None],n[:,:,None],np.cross(ph,n)[:,:,None]],2); A=(A*q[:,None,None]).reshape(-1,6); b=(v*q[:,None]).ravel()
    elif kind=="3d": A=np.zeros((len(r),3,6)); A[:,:,:3]=I; A[:,:,3:]=np.stack([np.cross(I[j],n) for j in range(3)],2); A=(A*q[:,None,None]).reshape(-1,6); b=(v*q[:,None]).ravel()
    else: s=x-SUN if kind=="sun" else x; s=s/np.linalg.norm(s,axis=1)[:,None]; A=np.c_[s,np.ones(len(r))]*q[:,None]; b=(v*s).sum(1)*q
    return -np.linalg.lstsq(A,b,rcond=None)[0][:3]
def lb(v): return [round(float(np.degrees(np.arctan2(v[1],v[0]))),1),round(float(np.degrees(np.arcsin(v[2]/np.linalg.norm(v)))),1)]
def turn(x,v):
    """matrix that carries the run's frame into the Galaxy's: line to the Clouds and orbit plane as today"""
    def B(a,b): e=a/np.linalg.norm(a); n=np.cross(a,b); n/=np.linalg.norm(n); return np.stack([e,np.cross(n,e),n])
    return B(X0,V0).T@B(x,v)
BINS=[(20,40),(40,50),(50,60),(60,80),(80,120),(40,120),(50,120),(90,110)]
def table(x,v,w):
    o={}
    for kd in ("3d","s22","gc","sun"):
        for a,b in BINS: u=drift(x,v,w,a,b,kd); o[f"{kd}_{a}_{b}"]=[round(float(np.linalg.norm(u)),2)]+lb(u)
    return o
