"""Blind repeat, part B: AQUAL and QUMOND pull of real neighbours on a point galaxy at the origin.
AQUAL: energy minimised on a stretched Cartesian grid (nodes x = a sinh xi, same on each axis), Newton steps, CG with a
tensor-product fast Poisson preconditioner. QUMOND: direct integral over the exact Newtonian sum. Units: Mpc, a0 = 1."""
import os, sys, time, ctypes as ct
for k in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[k]="1"
import numpy as np, scipy.linalg as la
from numpy.ctypeslib import ndpointer
G=6.6743e-11; MS=1.98892e30; MPC=3.0856775814913673e22; A0=9.3603e-11; CONV=G*MS/(A0*MPC**2)   # Msun -> GM/a0 in Mpc^2
lib=ct.CDLL(os.environ.get("BLINDSO","./blind_kern.so")); D=ndpointer(np.float64,flags="C"); I=ct.c_int; F8=ct.c_double
lib.coeffs.argtypes=[I,D,D,D,D,D,I]; lib.coeffs.restype=F8; lib.energy.argtypes=[I,D,D,D,D]; lib.energy.restype=F8
lib.grad.argtypes=[I,D,D,D,D]; lib.hess.argtypes=[I,D,D,D,D,D,D,D]; lib.nodeavg.argtypes=[I,D,D,D]
lib.stress.argtypes=[I,D,D,D,D,F8,F8,D]; lib.qshell.argtypes=[I,D,D,F8,I,D,D,F8,F8,F8,D,D]
for f in ("grad","hess","nodeavg","stress","qshell"): getattr(lib,f).restype=None
RBG=25.; RCYL=float(os.environ.get('BLINDCYL','0'))   # BLINDCYL>0: uniform density only inside this distance from the z axis (test)
np.seterr(divide='ignore',over='ignore',invalid='ignore')   # spurious Accelerate matmul flags; finiteness asserted on every pull
_GL={}
class Grid:
    def __init__(s,N,a,L):
        s.N=N; s.a=a; s.L=L; xi=np.linspace(-1,1,N)*np.arcsinh(L/a); s.x=a*np.sinh(xi); s.x[N//2]=0.; s.h=np.diff(s.x); s.rh=1/s.h
        s.w=np.zeros(N); s.w[:-1]+=s.h/2; s.w[1:]+=s.h/2; n=N-2
        K=np.diag(s.rh[:-1]+s.rh[1:])-np.diag(s.rh[1:-1],1)-np.diag(s.rh[1:-1],-1); wi=s.w[1:-1]
        sc=1/np.sqrt(wi); lam,V=la.eigh(K*sc[:,None]*sc); s.V=V*sc[:,None]; s.lam=lam
        s.den=lam[:,None,None]+lam[None,:,None]+lam[None,None,:]; s.in_=(slice(1,-1),)*3; s.sh=(N,)*3
        X=np.meshgrid(s.x,s.x,s.x,indexing='ij',sparse=True); s.r=np.sqrt(X[0]**2+X[1]**2+X[2]**2); s.X=X
        s.bf=None
    def poisson(s,r):   # solve 7-point -lap (tensor weights) u = r on the interior nodes, u=0 on the edge
        V=s.V; n=s.N-2; t=(V.T@r.reshape(n,-1)).reshape(n,n,n); t=np.matmul(V.T,t); t=np.matmul(t,V); t/=s.den
        t=np.matmul(t,V.T); t=np.matmul(V,t); return (V@t.reshape(n,-1)).reshape(n,n,n)
    def load(s,X,q):
        rho=np.zeros(s.sh); idx=[];wt=[]
        for d in range(3):
            i=np.clip(np.searchsorted(s.x,X[:,d],side='right')-1,0,s.N-2); f=(X[:,d]-s.x[i])*s.rh[i]; idx.append(i); wt.append((1-f,f))
        for a in range(2):
            for b in range(2):
                for c in range(2): np.add.at(rho,(idx[0]+a,idx[1]+b,idx[2]+c),q*wt[0][a]*wt[1][b]*wt[2][c])
        return rho
    def bgfrac(s):      # mass of a unit-density ball of radius 25 on the nodes, normalised exactly
        if s.bf is None:
            m=6; e=np.r_[s.x[0],(s.x[1:]+s.x[:-1])/2,s.x[-1]]; sub=(e[:-1,None]+np.diff(e)[:,None]*(np.arange(m)+.5)/m); s2=sub**2; f=np.zeros(s.sh)
            for a in range(m):
                for b in range(m):
                    for c in range(m): f+=(s2[:,a][:,None,None]+s2[:,b][None,:,None]+s2[:,c][None,None,:])<RBG**2
            f*=(s.w[:,None,None]*s.w[None,:,None]*s.w)/m**3; s.bf=f*(4*np.pi/3*RBG**3/f.sum())
            if RCYL: s.bf=s.bf*(np.hypot(s.X[0],s.X[1])<RCYL)
        return s.bf
def phi_mono(Q,r):      # simple-mu field of a lone mass Q, potential from log-spaced integration
    t=np.linspace(np.log(1e-6),np.log(max(r.max(),1)*1.01),20001); R=np.exp(t); y=abs(Q)/R**2; g=np.sign(Q)*(y+np.sqrt(y*y+4*y))/2*R
    P=np.r_[0,np.cumsum((g[1:]+g[:-1])/2*np.diff(t))]; return np.interp(np.log(np.maximum(r,1e-6)),t,P-P[-1])
class Field:
    """grid solutions for point masses (own at the origin node)"""
    def __init__(s,g,X,q,own,qbg=0.,centre=None):
        s.g=g; s.X,s.q,s.own,s.qbg=X,q,own,qbg; rho=g.load(np.r_[X,[[0,0,0]]],np.r_[q,own])
        if qbg: rho-=qbg*g.bgfrac()
        s.rho=4*np.pi*rho; s.Q=rho.sum()
        s.c=np.zeros(3) if centre is None else centre
    def dist(s): x=s.g.X; return np.sqrt((x[0]-s.c[0])**2+(x[1]-s.c[1])**2+(x[2]-s.c[2])**2)
    def lin(s,b,edge):  # -L0 u = -b with Dirichlet edge values
        g=s.g; Vm=np.zeros(g.sh); dm=np.zeros(g.sh); lib.coeffs(g.N,g.h,g.rh,edge,Vm,dm,2); u=edge.copy(); u[g.in_]=0; r=np.zeros(g.sh); lib.grad(g.N,g.rh,Vm,u,r)
        u[g.in_]=g.poisson((-b-r)[g.in_]); return u
    def qumond(s):
        g=s.g; r=s.dist(); r=np.maximum(r,1e-6); s.phN=s.lin(s.rho,-s.Q/r); s.edge=phi_mono(s.Q,r)
        Vm=np.zeros(g.sh); t=np.zeros(g.sh); lib.coeffs(g.N,g.h,g.rh,s.phN,Vm,t,1); d=np.zeros(g.sh); lib.grad(g.N,g.rh,Vm,s.phN,d); s.phQ=s.lin(-d,s.edge); return s.central(s.phQ)
    def central(s,p):
        c=s.g.N//2; h=s.g.x[c+1]; return -np.array([p[c+1,c,c]-p[c-1,c,c],p[c,c+1,c]-p[c,c-1,c],p[c,c,c+1]-p[c,c,c-1]])/(2*h)
    def aqual(s,tol=1e-6,verb=False,maxit=40):
        g=s.g; N=g.N; I_=g.in_; u=s.phQ.copy(); Vm,Vf,t,Hd,gr=(np.zeros(g.sh) for _ in range(5)); Dn=np.zeros(g.sh); s.ncg=0; last=None
        E=lib.coeffs(N,g.h,g.rh,u,Vm,Vf,0)+(s.rho*u).sum()
        for it in range(maxit):
            lib.coeffs(N,g.h,g.rh,u,Vm,Vf,0); lib.grad(N,g.rh,Vm,u,gr); r=np.zeros(g.sh); r[I_]=-(gr+s.rho)[I_]
            lib.nodeavg(N,Vm,g.w,Dn); sD=1/np.sqrt(Dn[I_]+1e-9); rn=np.abs(r).sum()/np.abs(s.rho).sum()
            # CG on the Newton system
            x=np.zeros(g.sh); z=np.zeros(g.sh); z[I_]=sD*g.poisson(sD*r[I_]); p=z.copy(); rz=(r*z).sum(); rz0=rz; eta=min(.1,max(1e-3,np.sqrt(rn)))
            for k in range(80):
                lib.hess(N,g.rh,Vm,Vf,u,p,t,Hd); al=rz/(p[I_]*Hd[I_]).sum(); x+=al*p; r[I_]-=al*Hd[I_]; z[I_]=sD*g.poisson(sD*r[I_]); rz1=(r*z).sum(); s.ncg+=1
                if rz1<eta**2*rz0: break
                p=z+(rz1/rz)*p; rz=rz1
            a=1.
            while True:
                E1=lib.energy(N,g.h,g.rh,u+a*x,t)+(s.rho*(u+a*x)).sum()
                if E1<=E+1e-13*abs(E) or a<1e-4: break
                a/=2
            u+=a*x; pl=s.central(u); dp=1. if last is None else np.abs(pl-last).max()/np.linalg.norm(pl); dE=E-E1; E=E1; last=pl
            if verb: print("   it %d cg %d step %.3g resid %.2e dE %.2e pull %s"%(it,k+1,a,rn,dE,pl),flush=True)
            if a==1 and dp<tol**.5*1e-1 and rn<1e-3: break
        s.it=it+1; s.u=u; return s.central(u)
    def force(s,u,r1,r2):
        F=np.zeros(3); g=s.g; lib.stress(g.N,g.x,g.h,g.rh,u,r1,r2,F); assert np.isfinite(F).all(); return F/s.own
def gauss_dirs(nt,rng):
    c,w=_GL.setdefault(nt,None) or _GL.__setitem__(nt,np.polynomial.legendre.leggauss(nt)) or _GL[nt]; ph=(np.arange(2*nt)+rng.random())*np.pi/nt; st=np.sqrt(1-c*c)
    n=np.stack([np.outer(st,np.cos(ph)),np.outer(st,np.sin(ph)),np.outer(c,np.ones(2*nt))],-1).reshape(-1,3); Rm=la.qr(rng.normal(size=(3,3)))[0]
    return np.ascontiguousarray(n@Rm),np.repeat(w/2/(2*nt),2*nt)
def qumond_exact(X,q,own,qbg=0.,nt=64,dl=.06,seed=0,rmin=1e-5,rmax=3e3):
    """pull at the origin: g_N,ext(0) + curl-free part of (nu-1) g_N"""
    rng=np.random.default_rng(seed); r2=(X**2).sum(1); gN=(q[:,None]*X/r2[:,None]**1.5).sum(0); xs=np.ascontiguousarray(X.T.copy()); lr=np.arange(np.log(rmin)+dl*rng.random(),np.log(rmax),dl)
    out=gN.copy(); A=np.zeros(3);B=np.zeros(3)
    for i,l in enumerate(lr):
        n,w=gauss_dirs(nt,rng); lib.qshell(len(n),n,w,np.exp(l),len(q),xs,q.astype(float),own,qbg,RBG,A,B)
        if i==0: out+=B
        out+=dl*A
    out-=B; assert np.isfinite(out).all(); return out
def two_body(q1,q2,r): return 2/3*((q1+q2)**1.5-q1**1.5-q2**1.5)/r/q1
