"""Coordinating session's own check of SYN15's ring table: AQUAL field of a thick exponential disc with an outside field along its axis. Axisymmetric P1 finite elements, full nonlinear Newton steps; half the
difference of an upward and a downward outside field, which cancels the mesh's own lopsidedness. Units G = M = R_d = 1, a0 = 1/y0, y0 = G M/(a0 R_d^2). Checks the ring pushes only, not the stiffness, the neighbours or the fit.
    python3 -B aqual_ring_check.py PULL/a0 y0,y0,... THICKNESS MESH     (runs of aqual_ring_check.out: 0.02 0.3,3,30 0.2 0.05 ; 0.005 0.3,0.46,3 0.2 0.05 ; 0.02 0.3,3 0.1 0.03)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; the footing enters only through y0."""
import numpy as np, scipy.sparse as sp, sys
from scipy.sparse.linalg import spsolve
def grid(d0,g,xm):
    x=[0.];d=d0
    while x[-1]<xm: x.append(x[-1]+d); d*=g if x[-1]>1 else 1.03
    return np.array(x)
def solve(y0,ge_over_a0,h=.2,d0=.04,gr=1.12,xm=3000.,form="aqual"):
    a0=1/y0; ge=abs(ge_over_a0)*a0; sg=1 if ge_over_a0>0 else -1; R=grid(d0,gr,xm); zp=grid(d0*.6,gr,xm); z=np.concatenate([-zp[:0:-1],zp]); nR,nz=len(R),len(z); idx=np.arange(nR*nz).reshape(nR,nz); RR,ZZ=np.meshgrid(R,z,indexing="ij"); X=np.column_stack([RR.ravel(),ZZ.ravel()])
    a,b,c,d=idx[:-1,:-1].ravel(),idx[1:,:-1].ravel(),idx[1:,1:].ravel(),idx[:-1,1:].ravel(); T=np.concatenate([np.column_stack([a,b,c]),np.column_stack([a,c,d])]); P=X[T]
    e1,e2=P[:,1]-P[:,0],P[:,2]-P[:,0]; D=e1[:,0]*e2[:,1]-e1[:,1]*e2[:,0]; A=.5*np.abs(D); w=2*np.pi*P[:,:,0].mean(1)*A
    G=np.empty((len(T),3,2)); G[:,1,0]=e2[:,1]/D; G[:,1,1]=-e2[:,0]/D; G[:,2,0]=-e1[:,1]/D; G[:,2,1]=e1[:,0]/D; G[:,0]=-G[:,1]-G[:,2]
    rho=lambda R_,z_:np.exp(-R_)/np.cosh(np.clip(z_/h,-300,300))**2/(4*np.pi*h)           # surface density exp(-R)/2pi
    m=np.zeros(len(X)); q=[(1/6,1/6,2/3),(1/6,2/3,1/6),(2/3,1/6,1/6)]
    for l in q: l=np.array(l); p=(P*l[None,:,None]).sum(1); v=rho(p[:,0],p[:,1])*2*np.pi*p[:,0]*A/3; [np.add.at(m,T[:,k],v*l[k]) for k in range(3)]
    print(f"   mass on the mesh {m.sum():.4f}, nodes {len(X)}",end="; "); m/=m.sum(); bd=np.zeros(nR*nz,bool); bd[idx[-1]]=bd[idx[:,0]]=bd[idx[:,-1]]=True; fr=np.where(~bd)[0]
    def newton(mu,dmu,phi,src,nit=200):
        for it in range(nit):
            g=np.einsum("tk,tki->ti",phi[T],G); s=np.sqrt((g**2).sum(1))+1e-14*a0; M=mu(s); r=-src*4*np.pi; F=np.einsum("tki,ti->tk",G,g)*(M*w)[:,None]; res=4*np.pi*src.copy(); [np.add.at(res,T[:,k],F[:,k]) for k in range(3)]
            gG=np.einsum("tki,ti->tk",G,g/s[:,None]); K=np.einsum("tki,tli->tkl",G,G)*(M*w)[:,None,None]+np.einsum("tk,tl->tkl",gG,gG)*(dmu(s)*s*w)[:,None,None]
            S=sp.csr_matrix((K.ravel(),(np.repeat(T,3,1).ravel(),np.tile(T,(1,3)).ravel())),shape=(len(X),)*2); dp=np.zeros(len(X)); dp[fr]=spsolve(S[fr][:,fr].tocsc(),-res[fr]); t=1.; 
            n0=np.abs(res[fr]).max(); phi=phi+(1. if it>3 else .7)*dp
            if np.abs(dp[fr]).max()<1e-9*(1+np.abs(phi).max()): break
        return phi,it
    r=np.hypot(X[:,0],X[:,1])+1e-9; mue=ge/(a0+ge); Le=a0/(a0+ge); mu=lambda s:s/(a0+s); dmu=lambda s:a0/(a0+s)**2
    phi0=-sg*ge*X[:,1]-1/(np.maximum(mue,1e-9)*np.sqrt((1+Le)*0+1)*np.hypot(r,2)) if ge>0 else np.sqrt(a0)*np.log(r+2)
    if form=="aqual": phi,it=newton(mu,dmu,phi0,m)
    ph=phi.reshape(nR,nz); az=-(ph[:,2:]-ph[:,:-2])/(z[2:]-z[:-2]); zz=z[1:-1]; k=np.abs(zz)<12*h; W=1/np.cosh(zz[k]/h)**2*np.gradient(zz)[k]; push=(az[:,k]*W).sum(1)/W.sum()/ge; f=R*np.exp(-R)*np.gradient(R); mean=(push*f).sum()/f.sum()
    return R,push,f
for y0 in map(float,sys.argv[2].split(",")):
    e=float(sys.argv[1]); a=[solve(y0,q*e,h=float(sys.argv[3]),d0=float(sys.argv[4])) for q in (1,-1)]; R,f=a[0][0],a[0][2]; p=(a[0][1]-a[1][1])/2; mean=(p*f).sum()/f.sum(); p/=mean
    print(f"\nGM/(a0 Rd^2) = {y0}, outside pull {e} a0, thickness {sys.argv[3]}: mean push / outside pull {mean:.4f}; pull on ring over mean at 0,1,2,3,5,8 R_d: {np.interp([0.05,1,2,3,5,8],R,p).round(3)}",flush=True)
