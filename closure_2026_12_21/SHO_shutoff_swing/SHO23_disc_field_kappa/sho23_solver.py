"""SHO23 solver: axisymmetric field of a flattened mass, non-linear (AQUAL) and quasi-linear (QUMOND) equation. Own code.
Units kpc, km/s, Msun; a0 in (km/s)^2/kpc inside, m/s^2 in the callers. Finite volumes in x = ln r and theta (upper half)."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
G=4.30091e-6; ACC=1e6/3.0856775814913673e19          # (km/s)^2/kpc -> m/s^2
def nu_s(s): return 0.5+np.sqrt(0.25+1/np.maximum(s,1e-300))
def mu_s(x): return x/(1+x)
_ls=np.linspace(-40,40,40001); _su=np.exp(_ls); _nuu=1/(-np.expm1(-np.sqrt(_su))); _lx=_ls+np.log(_nuu)   # usual law, x = s nu(s)
def nu_u(s): return 1/(-np.expm1(-np.sqrt(np.maximum(s,1e-300))))
def mu_u(x): return np.exp(-np.interp(np.log(np.maximum(x,1e-16)),_lx,np.log(_nuu)))
LAW=dict(simple=(mu_s,nu_s),usual=(mu_u,nu_u))
class Grid:
    def __init__(s,rmin,rmax,nr=160,nt=48):
        s.nr,s.nt=nr,nt; s.xf=np.linspace(np.log(rmin),np.log(rmax),nr+1); s.dx=s.xf[1]-s.xf[0]; s.xc=s.xf[:-1]+s.dx/2; s.rf=np.exp(s.xf); s.rc=np.exp(s.xc)
        u=np.linspace(0,1,nt+1); s.tf=np.pi/2*(1-(1-u)**2); s.tc=(s.tf[1:]+s.tf[:-1])/2; s.dtc=np.diff(s.tc); s.dc=np.cos(s.tf[:-1])-np.cos(s.tf[1:])
        s.ar=(s.rf[1:]**2-s.rf[:-1]**2)/2/s.rc; I=np.arange(nr*nt).reshape(nr,nt); a,b=I[:-1].ravel(),I[1:].ravel(); c,d=I[:,:-1].ravel(),I[:,1:].ravel()
        s.p=np.concatenate([a,c]); s.q=np.concatenate([b,d]); s.last=I[-1]; s.N=nr*nt
        s.row=np.concatenate([s.p,s.p,s.q,s.q,s.last]); s.col=np.concatenate([s.p,s.q,s.q,s.p,s.last])
        n=6; v=(np.arange(n)+.5)/n; r=np.exp(s.xf[:-1,None]+v*s.dx); t=s.tf[:-1,None]+v*np.diff(s.tf)[:,None]
        s.R=r[:,None,:,None]*np.sin(t)[None,:,None,:]; s.z=r[:,None,:,None]*np.cos(t)[None,:,None,:]
        s.w=2*np.pi*(r**3)[:,None,:,None]*np.sin(t)[None,:,None,:]*(s.dx/n)*(np.diff(s.tf)/n)[None,:,None,None]; s.lu=None
    def mass(s,rho): return (rho(s.R,s.z)*s.w).sum((2,3))                      # upper half
    def grads(s,P):
        """squared field on the radial faces (nr) and on the angular faces (nt-1)"""
        d=np.empty((s.nr,s.nt)); d[:-1]=np.diff(P,axis=0)/s.dx; d[-1]=-2*P[-1]/s.dx; fr=d/s.rf[1:,None]
        t=np.diff(P,axis=1)/s.dtc; ft=t/s.rc[:,None]                            # on angular faces
        T=np.zeros((s.nr,s.nt+1)); T[:,1:-1]=ft; tc=(T[:,1:]+T[:,:-1])/2       # zero on axis and plane by symmetry
        tr=np.empty_like(tc); tr[:-1]=(tc[:-1]+tc[1:])/2; tr[-1]=tc[-1]
        F=np.zeros((s.nr+1,s.nt)); F[1:]=fr; rc=(F[1:]+F[:-1])/2; rt=(rc[:,1:]+rc[:,:-1])/2
        return np.sqrt(fr**2+tr**2),np.sqrt(ft**2+rt**2)
    def op(s,mr,mt):
        cr=2*np.pi*s.rf[1:,None]*s.dc*mr/s.dx; ct=2*np.pi*np.sin(s.tf[1:-1])*s.ar[:,None]*mt/s.dtc
        c=np.concatenate([cr[:-1].ravel(),ct.ravel()]); return sp.csc_matrix((np.concatenate([-c,c,-c,c,-2*cr[-1]]),(s.row,s.col)),shape=(s.N,s.N))
    def newton(s,M):
        if s.lu is None: s.lu=sl.splu(s.op(np.ones((s.nr,s.nt)),np.ones((s.nr,s.nt-1))))
        return s.lu.solve(4*np.pi*G*M.ravel()).reshape(s.nr,s.nt)
    def aqual(s,M,a0,law="simple",tol=1e-6,P=None,maxit=80):
        mu=LAW[law][0]; b=4*np.pi*G*M.ravel(); nb=np.linalg.norm(b); P=s.newton(M) if P is None else P
        for it in range(maxit):
            a,c=s.grads(P); A=s.op(mu(np.maximum(a/a0,1e-12)),mu(np.maximum(c/a0,1e-12))); res=np.linalg.norm(A@P.ravel()-b)/nb
            if res<tol: return P,res,it
            P=P+2/3*(sl.spsolve(A,b).reshape(s.nr,s.nt)-P)
        return P,res,maxit
    def qumond(s,M,a0,law="simple"):
        PN=s.newton(M); a,c=s.grads(PN); nu=LAW[law][1]; S=s.op(nu(a/a0),nu(c/a0))@PN.ravel(); return s.lu.solve(S).reshape(s.nr,s.nt)
    def gplane(s,P,R):
        """radial pull in the plane, positive inwards"""
        return np.interp(np.log(R),s.xf[1:-1],np.diff(P[:,-1])/s.dx/s.rf[1:-1])
